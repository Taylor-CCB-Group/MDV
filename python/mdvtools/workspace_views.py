"""Workspace views, as the workspace saves them (ADR 0028).

The format is defined once, as a zod schema in the browser code
(``src/charts/schemas/WorkspaceViewSchema.ts``). ``pnpm build:schemas`` writes it as JSON Schema
into ``mdvtools/schemas/workspace-view.schema.json``, which is what this module checks views
against, so Python never keeps its own copy of the format.
"""

from __future__ import annotations

import json
from functools import cache
from importlib import resources
from typing import Any

from jsonschema import Draft202012Validator

SCHEMA_FILE = "schemas/workspace-view.schema.json"


class WorkspaceViewError(ValueError):
    """A workspace view that this MDV can't accept: not valid, or written by a newer MDV."""


@cache
def workspace_view_schema() -> dict[str, Any]:
    """The JSON Schema of a workspace view, generated from the zod one."""
    text = resources.files("mdvtools").joinpath(SCHEMA_FILE).read_text(encoding="utf-8")
    schema = json.loads(text)
    Draft202012Validator.check_schema(schema)
    return schema


def workspace_view_version() -> int:
    """The format's version, as the schema fixes it."""
    return int(workspace_view_schema()["properties"]["version"]["const"])


@cache
def _validator() -> Draft202012Validator:
    return Draft202012Validator(workspace_view_schema())


def check_workspace_view(view: Any) -> dict[str, Any]:
    """Return ``view`` if it is a valid workspace view, else raise ``WorkspaceViewError``.

    A view with a newer version than this MDV reads is refused as such, rather than reported as
    invalid: it may well be valid for the MDV that wrote it.
    """
    if not isinstance(view, dict):
        raise WorkspaceViewError("A workspace view must be a JSON object")
    version = view.get("version")
    current = workspace_view_version()
    if isinstance(version, (int, float)) and not isinstance(version, bool) and version > current:
        raise WorkspaceViewError(
            f"This workspace view has version {version}, and this MDV reads version {current}: "
            "it was saved by a newer MDV"
        )
    try:
        # JSON Schema has no NaN or infinity, but Python reads and writes them: a view holding one
        # would be stored, and then be refused by the workspace, which reads only JSON
        json.dumps(view, allow_nan=False)
    except (TypeError, ValueError) as e:
        raise WorkspaceViewError(f"Not a valid workspace view: {e}") from e
    errors = sorted(_validator().iter_errors(view), key=lambda error: list(error.absolute_path))
    if errors:
        first = errors[0]
        where = "/".join(str(part) for part in first.absolute_path) or "the view"
        more = f" (and {len(errors) - 1} more)" if len(errors) > 1 else ""
        raise WorkspaceViewError(f"Not a valid workspace view: {where}: {first.message}{more}")
    return view
