import os
import csv
import json
import uuid
import scanpy as sc
from mdvtools.conversions import convert_scanpy_to_mdv
from mdvtools.mdvproject import datasource_display_name
from mdvtools.telemetry import traced

# Validate against a bounded sample so large uploads still flow through the
# existing lazy Polars ingestion path without loading the entire file into memory.
TABULAR_VALIDATION_SAMPLE_ROWS = 50


def _is_empty_or_numeric(value: str) -> bool:
    """Return True when a value is empty or numeric-like."""
    cleaned = (value or "").strip()
    if not cleaned:
        return True
    try:
        float(cleaned)
        return True
    except ValueError:
        return False


def _first_row_looks_like_data(row: list[str]) -> bool:
    """
    Detect likely missing-header files where first row is data.
    We keep this conservative to avoid false positives.
    """
    if not row:
        return True

    cleaned = [cell.strip() for cell in row]
    non_empty = [cell for cell in cleaned if cell != ""]
    if not non_empty:
        return True

    lowered = [cell.lower() for cell in non_empty]
    if len(set(lowered)) != len(lowered):
        return True

    if len(non_empty) < 2:
        return False

    data_like_count = sum(1 for cell in non_empty if _is_empty_or_numeric(cell))
    return data_like_count >= max(2, int(len(non_empty) * 0.6))


def _get_delimiter_from_extension(original_filename: str) -> str:
    """Choose delimiter from extension: csv -> comma, tsv/tab/txt -> tab."""
    lower = (original_filename or "").lower()
    if lower.endswith(".csv"):
        return ","
    if lower.endswith((".tsv", ".tab", ".txt")):
        return "\t"
    return ","


def _delimiter_label(delimiter: str) -> str:
    return "tab-separated" if delimiter == "\t" else "comma-separated"


def _read_rows_without_blanks(filepath: str, delimiter: str, max_rows: int | None = None) -> list[list[str]]:
    """Read file rows, skipping blank lines and optionally stopping after a small sample."""
    rows: list[list[str]] = []
    with open(filepath, "r", encoding="utf-8-sig", errors="replace", newline="") as file:
        reader = csv.reader(file, delimiter=delimiter)
        for row in reader:
            if not any(cell.strip() for cell in row):
                continue
            rows.append(row)
            if max_rows is not None and len(rows) >= max_rows:
                break
    return rows


def _rows_have_consistent_width(rows: list[list[str]]) -> bool:
    if not rows:
        return False

    expected_width = len(rows[0])
    return all(len(row) == expected_width for row in rows)


def _detect_obvious_delimiter_mismatch(
    filepath: str,
    original_filename: str,
    rows: list[list[str]],
    delimiter: str,
) -> None:
    """
    Reject files that collapse to one column under the extension-based delimiter
    when the alternate common delimiter clearly parses them as multi-column data.
    """
    if not rows or len(rows[0]) != 1:
        return

    alternate_delimiter = "," if delimiter == "\t" else "\t"
    try:
        alternate_rows = _read_rows_without_blanks(
            filepath,
            alternate_delimiter,
            max_rows=TABULAR_VALIDATION_SAMPLE_ROWS,
        )
    except Exception:
        return

    if not alternate_rows:
        return

    alternate_header = alternate_rows[0]
    if len(alternate_header) <= 1 or not _rows_have_consistent_width(alternate_rows):
        return

    expected = _delimiter_label(delimiter)
    detected = _delimiter_label(alternate_delimiter)
    raise ValidationError(
        f"'{original_filename}' looks {detected}, not {expected}. "
        "Please export the file with the expected delimiter and try again.",
        status_code=400,
    )


def _validate_tabular_structure(filepath: str, original_filename: str, delimiter: str):
    """Fail fast on common malformed tabular inputs before datasource creation."""
    try:
        rows = _read_rows_without_blanks(
            filepath,
            delimiter,
            max_rows=TABULAR_VALIDATION_SAMPLE_ROWS,
        )
    except Exception as e:
        raise ValidationError(f"Unable to read '{original_filename}': {str(e)}", status_code=400)

    if not rows:
        raise ValidationError(f"'{original_filename}' appears to be empty.", status_code=400)

    header = rows[0]
    non_empty_header_cells = [cell.strip() for cell in header if cell.strip()]
    if not non_empty_header_cells:
        expected = _delimiter_label(delimiter)
        raise ValidationError(
            f"'{original_filename}' is not a valid {expected} file with a header row.",
            status_code=400,
        )

    _detect_obvious_delimiter_mismatch(filepath, original_filename, rows, delimiter)

    if len(set(cell.lower() for cell in non_empty_header_cells)) != len(non_empty_header_cells):
        raise ValidationError(
            f"'{original_filename}' contains duplicate column names in the header row.",
            status_code=400,
        )

    # Check a small sample of rows for shape mismatches; this catches obvious
    # delimiter/quoting problems without scanning the full file up front.
    expected_width = len(header)
    for sample_row in rows[1:]:
        if len(sample_row) != expected_width:
            raise ValidationError(
                f"'{original_filename}' has inconsistent columns between header and data rows. "
                "Please verify delimiter and quoting.",
                status_code=400,
            )

    # This heuristic is intentionally conservative. We only want to reject
    # files that strongly look like they are missing a header row.
    if _first_row_looks_like_data(header):
        raise ValidationError(
            f"'{original_filename}' appears to be missing a valid header row. "
            "Please ensure the first row contains column names.",
            status_code=400,
        )


@traced("mdv.upload.datasource")
def datasource_processing(project, filepath, original_filename, view, replace, supplied_only, resume=False):
    """
    Enhanced datasource processing with resumption capability.
    
    Args:
        project (Any): The project instance to which the datasource will be added.
        filepath (str): Path to the CSV file.
        original_filename (str): Original name of the uploaded file.
        view (str): The view to associate the datasource with.
        replace (bool): Whether to replace existing data.
        supplied_only (bool): Whether to use only supplied columns.
        resume (bool): Whether to attempt resuming an interrupted upload.

    Returns:
        dict: A dictionary containing 'success' and metadata on success.
        
    Raises:
        ValidationError: If any exception occurs during the processing, encapsulating
                         the error message with a 400 status code.
    """
    print(f"Processing datasource: {original_filename} in view: {view} (resume={resume})")
    print(f"Filepath: {filepath}")
    print(f"Replace: {replace}, Supplied only: {supplied_only}")

    try:
        # Check for existing progress if resuming
        progress_file = f".{original_filename}_upload_progress.json"
        progress_path = os.path.join(project.dir, progress_file)
        
        if resume and os.path.exists(progress_path):
            print("Found existing progress file, attempting to resume...")
            # The add_datasource_polars method will handle the resumption logic
        
        has_existing_datasources = len(project.datasources) > 0

        add_to_view_param = None if has_existing_datasources else (view or "default")
        delimiter = _get_delimiter_from_extension(original_filename)
        _validate_tabular_structure(filepath, original_filename, delimiter)
        
        # Add the datasource to the project with resume flag
        result = project.add_datasource_polars(
            name=original_filename,
            dataframe=filepath,
            add_to_view=add_to_view_param,
            supplied_columns_only=supplied_only,
            replace_data=replace,
            separator=delimiter,
            preserve_views_on_replace=True
        )

        dodgy_columns = result[0]
        created_view = result[1] if len(result) > 1 else None
        
        # Get and return the metadata
        metadata = project.get_datasource_metadata(original_filename)
        
        result = {"success": True, "metadata": metadata}
        if dodgy_columns:
            result["dodgy_columns"] = dodgy_columns
            result["warning"] = f"Some columns could not be processed: {dodgy_columns}"

        if created_view:
            result["created_view"] = created_view
        
        return result
        
    except Exception as e:
        print(f"Error in datasource_processing: {str(e)}")
        raise ValidationError(str(e), status_code=400)

@traced("mdv.upload.anndata")
def anndata_processing(project, filepath, original_filename):
    """
    Process an AnnData file (.h5ad) for the project.
    
    Args:
        project (Any): The project instance to which the AnnData will be added.
        filepath (str): Path to the .h5ad file.
        original_filename (str): Original name of the uploaded file.

    Returns:
        dict: A dictionary containing 'success' and message on success.
        
    Raises:
        ValidationError: If any exception occurs during the processing, encapsulating
                         the error message with a 400 status code.
    """
    print(f"Processing AnnData file: {original_filename}")
    print(f"Filepath: {filepath}")

    try:
        had_existing_datasources = len(project.datasources) > 0

        # Read the AnnData file
        anndata = sc.read(filepath)
        
        # Convert to MDV format
        convert_scanpy_to_mdv(project.dir, anndata)
        
        result = {"success": True, "message": "AnnData processed successfully"}
        created_view = None

        if had_existing_datasources:
            created_view = project.create_view_with_all_datasources(
                view_name=f"View: {original_filename}", make_default=False
            )
            result["created_view"] = created_view

        return result
        
    except Exception as e:
        print(f"Error in anndata_processing: {str(e)}")
        raise ValidationError(str(e), status_code=400) from e

@traced("mdv.upload.project")
def mdv_project_processing(app, projects_base_dir, filepath, original_filename, project_name=None, owner_user_id=None):
    """
    Process a zip file containing an MDV project.
    
    Args:
        app (Flask): Flask application instance to serve the project.
        projects_base_dir (str): Base directory where projects are stored.
        filepath (str): Path to the zip file.
        original_filename (str): Original name of the uploaded file.
        project_name (str, optional): Name for the imported project.
        owner_user_id (int, optional): User made Owner of the imported project,
            as the HTTP /import_project route does when auth is enabled.

    Returns:
        dict: A dictionary containing 'success', 'project_id', and 'project_name' on success.
        
    Raises:
        ValidationError: If any exception occurs during the processing, encapsulating
                         the error message with a 400 status code.
    """
    import tempfile
    import zipfile
    import shutil
    from mdvtools.mdvproject import MDVProject
    from mdvtools.dbutils.mdv_server_app import is_valid_mdv_project
    from mdvtools.dbutils.dbservice import ProjectService, UserProjectService
    from mdvtools.dbutils.dbmodels import db
    from mdvtools.project_router import ProjectBlueprint

    print(f"Processing MDV project zip file: {original_filename}")
    print(f"Filepath: {filepath}")

    project_path = None
    assigned_id = None
    try:
        # The directory name is opaque. The Project ID is assigned by the database
        # once the files are in place.
        project_path = os.path.join(projects_base_dir, uuid.uuid4().hex)
        os.makedirs(project_path)

        # Using a temp directory for extracting files
        with tempfile.TemporaryDirectory() as temp_dir:
            with zipfile.ZipFile(filepath, 'r') as zip_file:
                # Reject entries with absolute paths or ".."
                for file in zip_file.infolist():
                    if file.filename.startswith('/') or '..' in file.filename:
                        raise ValidationError(f"Invalid ZIP file: unsafe path detected - {file.filename}")
                
                temp_extract_path = os.path.join(temp_dir, "extracted")
                os.makedirs(temp_extract_path, exist_ok=True)
                
                # Extract zip file in temp directory
                zip_file.extractall(temp_extract_path)

                extracted_list = os.listdir(temp_extract_path)
                extracted_project_path = None

                # Check if the directory or sub-directory is valid mdv project
                if is_valid_mdv_project(temp_extract_path):
                    extracted_project_path = temp_extract_path
                else:
                    for e in extracted_list:
                        sub_path = os.path.join(temp_extract_path, e)
                        if os.path.isdir(sub_path) and is_valid_mdv_project(sub_path):
                            extracted_project_path = sub_path
                            break

                # Copy the files to newly created project path, if project is valid
                if extracted_project_path is None:
                    raise ValidationError("The uploaded file is not a valid MDV project")
                shutil.copytree(extracted_project_path, project_path, dirs_exist_ok=True)

        # Initialize the project and register it using project name if valid. With
        # no name supplied, keep the one the archive carries before falling back to
        # the file name.
        archived_name = None
        if not project_name:
            try:
                with open(os.path.join(project_path, "state.json")) as state_file:
                    archived_name = (json.load(state_file) or {}).get('name')
            except Exception:
                archived_name = None
        final_project_name = project_name or archived_name or os.path.splitext(original_filename)[0]
        new_project = ProjectService.add_new_project(path=project_path, name=final_project_name)

        if not new_project:
            raise ValidationError("Failed to register project in database")
        assigned_id = str(new_project.id)

        # Create a new MDV project out of the new path and files copied
        mdv_project = MDVProject(project_path, id=assigned_id, backend_db=True)
        mdv_project.set_editable(True)
        mdv_project.set_display_name(new_project.name)

        # Serve the project through the Flask app
        print(f"Serving new project {assigned_id} through Flask app")
        mdv_project.serve(app=app, open_browser=False, backend_db=True)

        if owner_user_id is not None:
            UserProjectService.add_or_update_user_project(
                user_id=owner_user_id, project_id=new_project.id, is_owner=True
            )
        db.session.commit()
        print(f"Successfully created and served project {new_project.id} at /project/{new_project.id}/ in {project_path}")

        result = {
            "success": True, 
            "message": "MDV project imported successfully",
            "project_id": new_project.id,
            "project_name": new_project.name
        }
        return result
        
    except Exception as e:
        print(f"Error in mdv_project_processing: {str(e)}")
        db.session.rollback()

        # Clean up project directory if it was created. A rejected archive leaves
        # one behind that nothing points at and no scan can tell from a project.
        if project_path and os.path.exists(project_path):
            try:
                shutil.rmtree(project_path)
            except Exception:
                pass

        # Remove the route if it was registered
        if assigned_id is not None:
            ProjectBlueprint.blueprints.pop(assigned_id, None)

        # A rejected archive is already described, so it keeps its own message.
        if isinstance(e, ValidationError):
            raise
        raise ValidationError(f"Failed to process MDV project: {str(e)}", status_code=400)
    
class ValidationError(Exception):
    """
    Custom exception raised when datasource validation fails.

    Attributes:
        message (str): Description of the error.
        status_code (int): HTTP status code to associate with the error.
    """
    def __init__(self, message, status_code=400):
        super().__init__(message)
        self.status_code = status_code

def validate_datasource(project, request_data):
    """
    Validates the incoming request data for a datasource upload.

    Ensures that the project is editable, the required fields are present,
    and checks whether a datasource with the same name already exists unless replacement is allowed.

    Args:
        project (Any): Project instance containing state and datasources.
        request_data (dict): Data from the client to validate.

    Returns:
        dict: Validated and normalized request parameters (name, view, replace, supplied_only).

    Raises:
        ValidationError: If the project is read-only or required fields are missing/invalid.
    """
    if "permission" not in project.state or project.state["permission"] != "edit":
        raise ValidationError("Project is read-only")

    name = request_data.get("name")
    if not name:
        raise ValidationError("Request must contain 'name'")

    view = request_data.get("view") if "view" in request_data else "default"

    replace = request_data.get("replace", False)  # Get replace flag (defaults to False)

    if not replace and name in [ds["name"] for ds in project.datasources]:
        raise ValidationError(
            f"Datasource '{name}' already exists, and 'replace' was not set in request"
        )

    # A renamed datasource is shown under its display name, so a new one called that would
    # look like a second datasource of the same name. `replace` only applies to identifiers.
    # Datasources that were never renamed are covered by the check above, as before.
    normalized = str(name).strip().casefold()
    shown_names = [
        (ds["name"], datasource_display_name(ds)) for ds in project.datasources
    ]
    if any(
        identifier != name and shown != identifier and shown.casefold() == normalized
        for identifier, shown in shown_names
    ):
        raise ValidationError(f"A datasource is already shown as '{name}'")

    supplied_only = request_data.get("supplied_only", False) if "supplied_only" in request_data else False
    
    return {"name": name, "view": view, "replace": replace, "supplied_only": supplied_only}

def validate_anndata(project, request_data):
    """
    Validates the incoming request data for an AnnData upload.

    Ensures that the project is editable.

    Args:
        project (Any): Project instance containing state.
        request_data (dict): Data from the client to validate.

    Returns:
        dict: Validated and normalized request parameters.

    Raises:
        ValidationError: If the project is read-only.
    """
    if "permission" not in project.state or project.state["permission"] != "edit":
        raise ValidationError("Project is read-only")
    
    return {}

def validate_mdv_project(app, projects_base_dir, request_data):
    """
    Validates the incoming request data for an MDV project zip upload.

    Ensures that the projects_base_dir is accessible and validates project name if provided.

    Args:
        app (Flask): Flask application instance.
        projects_base_dir (str): Base directory where projects are stored.
        request_data (dict): Data from the client to validate.

    Returns:
        dict: Validated and normalized request parameters.

    Raises:
        ValidationError: If validation fails.
    """
    if not os.path.exists(projects_base_dir):
        raise ValidationError("Projects base directory not accessible")
    
    # Get project name if provided
    project_name = request_data.get("project_name")
    if project_name:
        # Basic validation for project name
        if len(project_name.strip()) == 0:
            raise ValidationError("Project name cannot be empty")
        # Remove any potentially dangerous characters
        import re
        if not re.match(r'^[a-zA-Z0-9_\-\s]+$', project_name):
            raise ValidationError("Project name contains invalid characters")
    
    return {"project_name": project_name}
