import click
import shutil
import zipfile
import os
from os.path import exists, join, basename
from .diagnostics import format_version_info, report_errors
from .spatial.conversion_options import (
    BROWSER_PRESET_CHOICES,
    DEFAULT_BROWSER_PRESET,
    DEFAULT_POINT_TRANSFORM,
    DEFAULT_TABLE_HANDLING,
    IMAGE_CODEC_CHOICES,
    IMAGE_PRESET_CHOICES,
    POINT_TRANSFORM_CHOICES,
    TABLE_HANDLING_CHOICES,
)

def zip_and_remove(folder):
    """Zip a directory and delete the original."""
    if not exists(folder):
        raise FileNotFoundError(f"{folder} not found")

    zip_filename = f"{folder.rstrip(os.sep)}.zip"
    click.echo(f"Zipping folder: {folder} → {zip_filename}")

    with zipfile.ZipFile(zip_filename, 'w', zipfile.ZIP_DEFLATED) as zipf:
        for root, dirs, files in os.walk(folder):
            for file in files:
                file_path = os.path.join(root, file)
                arcname = os.path.relpath(file_path, start=folder)
                zipf.write(file_path, arcname)

    click.echo(f"Zip created: {zip_filename}")
    click.echo(f"Removing original folder: {folder}")
    shutil.rmtree(folder)
    click.echo("Done.")

class ReportingGroup(click.Group):
    """Group whose subcommands print a full error report on unexpected failures."""

    def invoke(self, ctx):
        return report_errors(super().invoke)(ctx)


def _print_version(ctx, _param, value):
    if not value or ctx.resilient_parsing:
        return
    # eager callbacks run during parsing, before ReportingGroup.invoke
    click.echo(report_errors(format_version_info)())
    ctx.exit()


@click.group(cls=ReportingGroup)
@click.option(
    '--version', '-V',
    is_flag=True,
    expose_value=False,
    is_eager=True,
    callback=_print_version,
    help='Show mdvtools version, build and environment information, then exit.',
)
def cli():
    """MDV Tools CLI"""
    pass

@cli.command()
@click.argument('folder')
@click.argument('scanpy_object')
@click.option('--max_dims', default=3, help='Maximum number of dimensions to include from dimensionality reductions.')
@click.option('--delete_existing', is_flag=True, help='Delete existing project data.')
@click.option('--label', default='', help='Prefix to add to datasource names and metadata columns.')
@click.option('--obs-datasource-name', default='cells', show_default=True, help='Datasource name for observations.')
@click.option('--var-datasource-name', default='genes', show_default=True, help='Datasource name for variables.')
@click.option('--chunk_data', is_flag=True, help='Transpose and flatten in chunks to save memory.')
@click.option('--add_layer_data', is_flag=True, default=True, help='Add layer data (log values etc.).')
@click.option('--gene_identifier_column', default=None, help='Gene column for identification.')
@click.option('--link-name-column', default=None, help='Variable datasource column used as the rows_as_columns name_column.')
@click.option('--add-reverse-link', is_flag=True, help='Add a reverse link from the variable datasource to the observation datasource.')
@click.option('--reverse-link-name-column', default=None, help='Obs column used for reverse link names (defaults to the generated cell id column).')
@click.option('--rows-as-columns-name-column', default=None, help='Column used for rows_as_columns dynamic column names.')
@click.option('--x-data-name', default='Gene Expr', show_default=True, help='Name for the X data matrix.')
@click.option('--x-data-transformation', default='Gene Score', show_default=True, help='Transformation name for the X data.')
@click.option('--compute-x-umap', 'compute_x_umap', is_flag=True, help='Compute neighbors, UMAP, and Leiden clusters directly from adata.X before export.')
@click.option('--leiden-resolution', default=1.0, type=float, show_default=True, help='Leiden resolution used with --compute-x-umap.')
@click.option('--zip', 'zip_output', is_flag=True, help='Zip the output folder and delete the original.')
@click.option('--chatmdv', is_flag=True, help='Include the original Scanpy .h5ad file in the zipped project.')
def convert_scanpy(folder, scanpy_object, max_dims, delete_existing, label, obs_datasource_name, var_datasource_name, chunk_data, add_layer_data, gene_identifier_column, link_name_column, add_reverse_link, reverse_link_name_column, rows_as_columns_name_column, x_data_name, x_data_transformation, compute_x_umap, leiden_resolution, zip_output, chatmdv):
    """Convert Scanpy AnnData object to MDV format."""
    import scanpy as sc
    from .conversions import convert_scanpy_to_mdv

    adata = sc.read_h5ad(scanpy_object)
    convert_scanpy_to_mdv(
        folder,
        adata,
        max_dims,
        delete_existing,
        label,
        obs_datasource_name,
        var_datasource_name,
        chunk_data,
        add_layer_data,
        gene_identifier_column,
        link_name_column=link_name_column,
        add_reverse_link=add_reverse_link,
        reverse_link_name_column=reverse_link_name_column,
        rows_as_columns_name_column=rows_as_columns_name_column,
        x_data_name=x_data_name,
        x_data_transformation=x_data_transformation,
        compute_x_umap=compute_x_umap,
        leiden_resolution=leiden_resolution,
    )

    if chatmdv:
        dest_path = os.path.join(folder, basename(scanpy_object))
        shutil.copy(scanpy_object, dest_path)
        click.echo(f"Included original scanpy file: {dest_path}")

    if zip_output:
        zip_and_remove(folder)

@cli.command()
@click.argument('folder')
@click.argument('mudata_object')
@click.option('--max_dims', default=3, help='Maximum number of dimensions to include from dimensionality reductions.')
@click.option('--delete_existing', is_flag=True, help='Delete existing project data.')
@click.option('--chunk_data', is_flag=True, help='Transpose and flatten in chunks to save memory.')
@click.option('--zip', 'zip_output', is_flag=True, help='Zip the output folder and delete the original.')
def convert_mudata(folder, mudata_object, max_dims, delete_existing, chunk_data, zip_output):
    """Convert MuData object to MDV format."""
    import mudata as mu
    from .conversions import convert_mudata_to_mdv

    mdata = mu.read(mudata_object)
    convert_mudata_to_mdv(folder, mdata, max_dims, delete_existing, chunk_data)
    if zip_output:
        zip_and_remove(folder)

@cli.command()
@click.argument('folder')
@click.argument('vcf_filename')
@click.option('--zip', 'zip_output', is_flag=True, help='Zip the output folder and delete the original.')
def convert_vcf(folder, vcf_filename, zip_output):
    """Convert VCF file to MDV format."""
    from .conversions import convert_vcf_to_mdv

    convert_vcf_to_mdv(folder, vcf_filename)
    if zip_output:
        zip_and_remove(folder)

@cli.command()
@click.argument('folder')
@click.option('--port', default=5050, help='Port to serve on.')
@click.option(
    '--track-dir',
    'track_directories',
    multiple=True,
    help='Extra track directory searched by /tracks after the default track folder. Repeat to add multiple directories.',
)
def serve(folder, port, track_directories):
    """Serve MDV project."""
    from .serverlite import serve_project
    from .mdvproject import MDVProject
    if not exists(folder):
        raise FileNotFoundError(f"{folder} not found")
    ds_path = join(folder, "datasources.json")
    if not exists(ds_path):
        raise FileNotFoundError(f"{folder} does not contain a valid MDV project.")
    serve_project(
        MDVProject(folder),
        port=port,
        track_directories=list(track_directories),
    )


@cli.command("merge-project")
@click.argument("base_project")
@click.argument("extra_project")
@click.option(
    "--prefix",
    default=None,
    help="Prefix applied to imported datasource names. "
    "If omitted, a prefix derived from EXTRA_PROJECT is used.",
)
@click.option(
    "--view-prefix",
    default=None,
    help="Prefix applied to imported view names. Defaults to the datasource prefix.",
)
def merge_project(base_project, extra_project, prefix, view_prefix):
    """Merge an existing MDV project into another project."""
    from .conversions import merge_projects

    merge_projects(base_project, extra_project, prefix=prefix, view_prefix=view_prefix)
    click.echo(f"Merged '{extra_project}' into '{base_project}'.")

@cli.command("patch-spatial-annotations")
@click.argument("project_dir")
@click.argument("annotation_csv")
@click.option("--datasource", default="cells", show_default=True, help="MDV datasource to patch.")
@click.option("--spatialdata-path", default=None, help="SpatialData store to read. Defaults to auto-detecting under PROJECT_DIR/spatial.")
@click.option("--table-name", default=None, help="SpatialData table name. Required if more than one table exists.")
@click.option("--annotation-key", default=None, help="Column in ANNOTATION_CSV to use as the table instance key. Defaults to the SpatialData instance key.")
@click.option("--separator", default=",", show_default=True, help="Annotation CSV delimiter.")
@click.option("--missing-value", default="ND", show_default=True, help="Value used for cells missing from the annotation CSV.")
@click.option("--apply", "apply_changes", is_flag=True, help="Write changes. Without this flag, only a dry-run report is produced.")
@click.option("--overwrite-preserved", is_flag=True, help="Replace an existing preservation column such as cell_index.")
def patch_spatial_annotations(project_dir, annotation_csv, datasource, spatialdata_path, table_name, annotation_key, separator, missing_value, apply_changes, overwrite_preserved):
    """Patch an existing spatial MDV project with instance-key annotations."""
    from .spatial.annotations import patch_spatial_annotations as patch_annotations

    report = patch_annotations(
        project_dir,
        annotation_csv,
        datasource=datasource,
        spatialdata_path=spatialdata_path,
        table_name=table_name,
        annotation_key=annotation_key,
        separator=separator,
        missing_value=missing_value,
        apply_changes=apply_changes,
        overwrite_preserved=overwrite_preserved,
    )
    click.echo(report.to_text())

@cli.command("convert-spatial")
@click.argument('output_folder')
@click.argument('spatialdata_path')
@click.option('--batch', is_flag=True, help='Convert all child SpatialData stores in the given directory.')
@click.option('--preserve-existing', 'preserve_existing', is_flag=True, help='Preserve existing project data in the output folder instead of recreating it.')
@click.option('--link', is_flag=True, help='Symlink the original SpatialData source into the project instead of copying it.')
@click.option(
    '--spatial-url',
    default=None,
    metavar='URL',
    help='Read the store from URL instead of copying it into the project: each region\'s spatial.url is set to URL '
    'and nothing is written under spatial/. Single store only; not compatible with --batch, --link or browser '
    'store rewrites.',
)
@click.option('--output_geojson/--no-output_geojson', 'output_geojson', default=True, help='Write transformed GeoJSON region files into the project images directory.')
@click.option('--density', is_flag=True, help='Include density fields for gene expression in the default spatial view.')
@click.option('--serve', is_flag=True, help='Serve the generated project after conversion.')
@click.option('--obs-datasource-name', default='cells', show_default=True, help='Datasource name for observations.')
@click.option('--var-datasource-name', default='genes', show_default=True, help='Datasource name for variables.')
@click.option('--link-name-column', default=None, help='Variable datasource column used as the rows_as_columns name_column.')
@click.option(
    '--compute-x-umap',
    'compute_x_umap',
    is_flag=True,
    help='Compute neighbors, UMAP, and Leiden clusters separately for each source table from that table\'s adata.X before merge. These per-table helper embeddings are not globally comparable.',
)
@click.option('--leiden-resolution', default=1.0, type=float, show_default=True, help='Leiden resolution used with --compute-x-umap.')
@click.option(
    '--table-handling',
    type=click.Choice(TABLE_HANDLING_CHOICES),
    default=DEFAULT_TABLE_HANDLING,
    show_default=True,
    help='How SpatialData tables become MDV datasource pairs.',
)
@click.option(
    '--point-transform',
    type=click.Choice(POINT_TRANSFORM_CHOICES),
    default=DEFAULT_POINT_TRANSFORM,
    show_default=True,
    help='Strategy for transforming table point coordinates to image coordinates.',
)
@click.option(
    '--browser-preset',
    type=click.Choice(BROWSER_PRESET_CHOICES),
    default=DEFAULT_BROWSER_PRESET,
    show_default=True,
    help='Rewrite the copied store for SpatialData.js. "standard": pyramids, CSC tables, Morton-sorted points, '
    'all readable by any SpatialData reader. "compact": standard plus HTJ2K images (balanced), which '
    'Python readers can only decode with spatialdata-js-util installed. "experimental": compact plus points-zarr copies. '
    'The options below override the preset. Not compatible with --link or --spatial-url.',
)
@click.option('--pyramids/--no-pyramids', 'pyramids', default=None, help='Add overview levels to images and labels whose coarsest level is too large to load whole.')
@click.option('--image-codec', type=click.Choice(IMAGE_CODEC_CHOICES), default=None, help='Recompress images with this codec ("none" to keep them as written). Either needs spatialdata-js-util to read back in Python.')
@click.option('--image-preset', type=click.Choice(IMAGE_PRESET_CHOICES), default=None, help='Quality preset for --image-codec.')
@click.option('--csc-tables/--no-csc-tables', 'csc_tables', default=None, help='Store table matrices in CSC layout for per-gene reads.')
@click.option('--morton-points/--no-morton-points', 'morton_points', default=None, help='Morton-sort points for viewport reads.')
@click.option('--points-zarr/--no-points-zarr', 'points_zarr', default=None, help='Add an experimental points-zarr copy beside each points element.')
@click.option('--verbose', is_flag=True, help='Show detailed per-dataset conversion output, transform decisions, and merged summaries.')
def convert_spatial(spatialdata_path, output_folder, batch, preserve_existing, link, spatial_url, output_geojson, density, serve, obs_datasource_name, var_datasource_name, link_name_column, compute_x_umap, leiden_resolution, table_handling, point_transform, browser_preset, pyramids, image_codec, image_preset, csc_tables, morton_points, points_zarr, verbose):
    """Convert one SpatialData store to MDV format, or use --batch for a directory of stores."""
    import tempfile
    from .spatial.browser_store import resolve_browser_store_options
    from .spatial.conversion import convert_spatialdata_to_mdv, SpatialDataConversionArgs

    browser_store = resolve_browser_store_options(
        browser_preset,
        pyramids=pyramids,
        image_codec=image_codec,
        image_preset=image_preset,
        csc_tables=csc_tables,
        morton_points=morton_points,
        points_zarr=points_zarr,
    )
    if link and browser_store.enabled:
        raise click.UsageError(
            f"Browser store rewrites ({browser_store.describe()}) apply to the project's copy of the "
            "store and cannot be combined with --link."
        )
    if spatial_url is not None:
        if not spatial_url.strip():
            raise click.UsageError("--spatial-url must not be empty.")
        if batch:
            raise click.UsageError("--spatial-url applies to a single store and cannot be combined with --batch.")
        if link:
            raise click.UsageError("--spatial-url and --link cannot be combined.")
        if browser_store.enabled:
            raise click.UsageError(
                f"Browser store rewrites ({browser_store.describe()}) apply to the project's copy of the "
                "store and cannot be combined with --spatial-url."
            )

    with tempfile.TemporaryDirectory() as temp_folder:
        args = SpatialDataConversionArgs(
            spatialdata_path=spatialdata_path,
            output_folder=output_folder,
            batch=batch,
            preserve_existing=preserve_existing,
            temp_folder=temp_folder,
            link=link,
            spatial_url=spatial_url,
            output_geojson=output_geojson,
            density=density,
            serve=serve,
            verbose=verbose,
            obs_datasource_name=obs_datasource_name,
            var_datasource_name=var_datasource_name,
            link_name_column=link_name_column,
            compute_x_umap=compute_x_umap,
            leiden_resolution=leiden_resolution,
            table_handling=table_handling,
            point_transform=point_transform,
            browser_store=browser_store,
        )
        convert_spatialdata_to_mdv(args)


@cli.command("export-spatial")
@click.argument("project_dir")
@click.argument("output_dir")
@click.option("--datasource", default="cells", show_default=True, help="Datasource that holds cells, regions, and marker column groups.")
@click.option(
    "--rename-channel",
    "channel_renames",
    multiple=True,
    metavar="OLD=NEW",
    help="Rename an image channel before writing. Repeat for more than one.",
)
@click.option(
    "--as-project",
    is_flag=True,
    help="Write OUTPUT_DIR as an MDV project. Stores go in OUTPUT_DIR/spatial. "
    "Marker columns become a markers datasource, and other datasources are copied. "
    "A Spatial view with one SpatialData chart is added.",
)
@click.option(
    "--region",
    "regions",
    multiple=True,
    metavar="NAME",
    help="Export only this region's store. Repeat for more than one.",
)
@click.option(
    "--resume",
    is_flag=True,
    help="Write only the stores that do not exist yet. With --as-project, OUTPUT_DIR must be "
    "a project an earlier --as-project run wrote.",
)
@click.option(
    "--missing-image",
    type=click.Choice(["error", "omit"]),
    default="error",
    show_default=True,
    help="What to do when a region's image file is missing: stop before writing anything, "
    "or write that region's store with shapes and a table only.",
)
@click.option(
    "--views",
    type=click.Choice(["copy", "none"]),
    default="copy",
    show_default=True,
    help="With --as-project, copy the source views (marker fields rewritten, Viv charts "
    "unchanged) or start with the Spatial view only.",
)
@click.option(
    "--markers-datasource",
    default="markers",
    show_default=True,
    help="Name of the variable datasource written with --as-project.",
)
@click.option(
    "--segmentation-parts",
    is_flag=True,
    help="Add a segmentation_parts column counting GeoJSON features merged into each cell.",
)
def export_spatial_cmd(
    project_dir,
    output_dir,
    datasource,
    channel_renames,
    as_project,
    markers_datasource,
    segmentation_parts,
    regions,
    resume,
    missing_image,
    views,
):
    """Write one SpatialData store per image region, or a converted MDV project with --as-project."""
    from .spatial.mdv_to_spatialdata import (
        export_converted_project,
        export_mdv_to_spatialdata,
        parse_channel_renames,
    )

    try:
        renames = parse_channel_renames(channel_renames)
    except ValueError as exc:
        raise click.UsageError(str(exc)) from exc
    if as_project:
        project = export_converted_project(
            project_dir,
            output_dir,
            datasource=datasource,
            markers_datasource=markers_datasource,
            channel_renames=renames,
            segmentation_parts=segmentation_parts,
            regions=list(regions) or None,
            resume=resume,
            copy_views=views == "copy",
            omit_missing_images=missing_image == "omit",
        )
        click.echo(project)
        return
    for path in export_mdv_to_spatialdata(
        project_dir,
        output_dir,
        datasource=datasource,
        channel_renames=renames,
        segmentation_parts=segmentation_parts,
        regions=list(regions) or None,
        skip_existing=resume,
        omit_missing_images=missing_image == "omit",
    ):
        click.echo(path)


@cli.command("create-default-views")
@click.argument("project")
@click.option(
    "--skip-markers",
    is_flag=True,
    help="Do not compute or attach top-20 / factor-varying marker tables.",
)
@click.option(
    "--recompute-markers",
    is_flag=True,
    help="Recompute cluster and factor markers even if a cache exists.",
)
def create_default_views_cmd(project, skip_markers, recompute_markers):
    """Infer experimental-design fields and write template views into an MDV project."""
    from .template_views import create_default_views

    create_default_views(
        project,
        skip_markers=skip_markers,
        recompute_markers=recompute_markers,
    )


if __name__ == '__main__':
    cli()
