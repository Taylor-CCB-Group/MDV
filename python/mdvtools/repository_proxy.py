"""
A generic object proxy over a project's Icechunk repository folder.

See ADR-0033. For now the browser commits, with `@earthmover/icechunk` and a
custom storage whose calls arrive here. This module stores bytes and keeps the one
guarantee Icechunk's commit protocol needs from storage: the conditional update of
`repo` is atomic across greenlets, threads, processes and (on GPFS) nodes. It never
parses Icechunk objects, so anything that writes the same layout (analyses, and
later v2 views, #792) can use it.

The contract comes from docs/research/icechunk-object-proxy-contract.md (#791):

- Only `repo` is ever updated conditionally. It is served with a content-hash ETag
  and `Cache-Control: no-store`.
- PUT with `If-None-Match: *` creates only if absent; PUT with `If-Match` replaces
  only if the current content hash matches; an unconditional PUT to `repo` is
  refused (428), because Icechunk never sends one.
- Copy (PUT with `X-Copy-Source`) is conditional on the source's content hash
  (`X-Copy-Source-If-Match`), and the destination must be new.
- Every write goes to a temporary file outside the repository root, is fsynced, then
  renamed into place. Nothing but Icechunk objects ever sits under the root, because
  `Repository.create` requires it to be empty.
"""

from __future__ import annotations

import hashlib
import os
import re
import tempfile
import threading
from contextlib import contextmanager
from dataclasses import dataclass
from email.utils import formatdate
from typing import TYPE_CHECKING, Iterator, Optional
from zlib import adler32

import fasteners
from flask import Response, jsonify, request
from werkzeug.exceptions import RequestedRangeNotSatisfiable

from mdvtools.server_utils import send_file_ranged

if TYPE_CHECKING:
    from mdvtools.mdvproject import MDVProject
    from mdvtools.project_router import ProjectBlueprintProtocol

# The one mutable object in a spec-2 Icechunk repository.
REPO_KEY = "repo"

# Icechunk object ids are Crockford base32 (no I, L, O or U).
_ID = r"[0-9A-HJKMNP-TV-Z]{1,64}"
_KEY_PATTERN = re.compile(
    rf"^(?:repo|(?:snapshots|manifests|transactions|chunks)/{_ID}|overwritten/repo\.\d+\.{_ID})$"
)
# Spec-1 layout that `Repository.open` probes for. It must read as absent.
_SPEC1_PROBE = re.compile(r"^(?:config\.yaml|refs/.+)$")
_LIST_PREFIX = re.compile(r"^(?:|repo|snapshots|manifests|transactions|chunks|overwritten)$")


class PreconditionFailed(Exception):
    """The object's current state doesn't match the request's precondition (412)."""


@dataclass(frozen=True)
class RepositoryPaths:
    """Where a project's repository, its lock file and its temporary files live.

    The lock file and the temporary directory are siblings of the root, in the
    project folder: outside the root (which must hold only Icechunk objects) but on
    the same filesystem, so a rename never crosses filesets.
    """

    root: str
    lock_file: str
    tmp_dir: str

    @staticmethod
    def for_project(project_dir: str) -> "RepositoryPaths":
        return RepositoryPaths(
            root=os.path.join(project_dir, "repository"),
            lock_file=os.path.join(project_dir, "repository.lock"),
            tmp_dir=os.path.join(project_dir, "repository.tmp"),
        )

    def object_path(self, key: str) -> str:
        if not is_valid_key(key):
            raise ValueError(f"not a repository object key: {key!r}")
        return os.path.join(self.root, *key.split("/"))


def is_valid_key(key: str) -> bool:
    return bool(_KEY_PATTERN.match(key))


def content_etag(data: bytes) -> str:
    """The strong ETag of an object's bytes: equal bytes give equal ETags on every node."""
    return f'"sha256-{hashlib.sha256(data).hexdigest()}"'


def _metadata_etag(path: str, stat: os.stat_result) -> str:
    # The value werkzeug's send_file derives from a path, so a PUT's ETag agrees with
    # what a later GET serves. Only `repo` ETags are ever compared.
    return f'"{stat.st_mtime}-{stat.st_size}-{adler32(path.encode()) & 0xFFFFFFFF}"'


# --- locking -------------------------------------------------------------------

_process_locks: dict[str, threading.Lock] = {}
_process_locks_guard = threading.Lock()


def _process_lock(lock_file: str) -> threading.Lock:
    key = os.path.realpath(lock_file)
    with _process_locks_guard:
        lock = _process_locks.get(key)
        if lock is None:
            lock = _process_locks[key] = threading.Lock()
        return lock


@contextmanager
def _exclusive(paths: RepositoryPaths) -> Iterator[None]:
    """Hold the repository's write lock against every other writer.

    fcntl locks belong to a process, so they don't separate greenlets or threads in
    one gunicorn worker: those are excluded by an in-process lock taken first.
    """
    with _process_lock(paths.lock_file):
        with fasteners.InterProcessLock(paths.lock_file):
            yield


# --- writes --------------------------------------------------------------------


def _fsync_dir(path: str) -> None:
    fd = os.open(path, os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


# Group-writable, as `save_json_atomic` does for project JSON, so other users' servers
# can read and replace objects in a group-shared project. `mkstemp` would give 0600,
# and the rename keeps it.
_OBJECT_MODE = 0o664


def _write_temp(paths: RepositoryPaths, data: bytes) -> str:
    """Write and fsync a temporary file outside the root; return its path."""
    os.makedirs(paths.tmp_dir, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=paths.tmp_dir)
    try:
        with os.fdopen(fd, "wb") as f:
            f.write(data)
            f.flush()
            os.fsync(f.fileno())
        os.chmod(tmp, _OBJECT_MODE)
    except BaseException:
        _remove_quietly(tmp)
        raise
    return tmp


def _remove_quietly(path: str) -> None:
    try:
        os.remove(path)
    except FileNotFoundError:
        pass


def _install(paths: RepositoryPaths, tmp: str, target: str) -> None:
    """Rename a written temporary file into place and make the rename durable.

    New directories are synced up to the project folder, so the root and its
    subfolders survive a crash. Writing `repo` syncs the root and the project folder
    too: a commit only counts once `repo` is written, so that also covers folders
    another writer created but hadn't synced yet.
    """
    parent = os.path.dirname(target)
    created = not os.path.isdir(parent)
    if created:
        os.makedirs(parent, exist_ok=True)
    os.replace(tmp, target)
    _fsync_dir(parent)
    if created or os.path.samefile(parent, paths.root):
        project_dir = os.path.dirname(os.path.abspath(paths.root))
        directory = os.path.abspath(parent)
        while directory != project_dir and os.path.dirname(directory) != directory:
            directory = os.path.dirname(directory)
            _fsync_dir(directory)


def _read_or_none(path: str) -> Optional[bytes]:
    try:
        with open(path, "rb") as f:
            return f.read()
    except FileNotFoundError:
        return None


def _check_and_install(
    paths: RepositoryPaths,
    tmp: str,
    target: str,
    *,
    create_only: bool = False,
    if_match: Optional[str] = None,
) -> None:
    """The repository's compare-and-swap: under the lock, check the target, then rename.

    This is the only place writers exclude each other. When Icechunk ships a safe
    local-filesystem commit (earth-mover/icechunk#804), this is what moves to that
    mechanism, so Python and browser commits exclude each other too.
    """
    with _exclusive(paths):
        current = _read_or_none(target)
        if create_only and current is not None:
            raise PreconditionFailed("object already exists")
        if if_match is not None and (current is None or content_etag(current) != if_match):
            raise PreconditionFailed("object has changed")
        _install(paths, tmp, target)


def put_object(
    paths: RepositoryPaths,
    key: str,
    data: bytes,
    *,
    create_only: bool = False,
    if_match: Optional[str] = None,
) -> str:
    """Store an object and return its new ETag.

    With neither condition the write is unconditional and takes no lock: every
    object but `repo` is written once under a fresh random id.
    """
    target = paths.object_path(key)
    tmp = _write_temp(paths, data)
    try:
        if create_only or if_match is not None:
            _check_and_install(paths, tmp, target, create_only=create_only, if_match=if_match)
        else:
            _install(paths, tmp, target)
    finally:
        _remove_quietly(tmp)
    return etag_for(key, target, data)


def copy_object(
    paths: RepositoryPaths, source: str, destination: str, *, if_match: Optional[str] = None
) -> str:
    """Copy an object to a new key, only if the source's ETag still matches."""
    source_path = paths.object_path(source)
    destination_path = paths.object_path(destination)
    if if_match is None:
        data = _read_or_none(source_path)
        if data is None:
            raise FileNotFoundError(source)
        return put_object(paths, destination, data, create_only=True)
    with _exclusive(paths):
        data = _read_or_none(source_path)
        if data is None:
            raise FileNotFoundError(source)
        if content_etag(data) != if_match:
            raise PreconditionFailed("copy source has changed")
        if os.path.exists(destination_path):
            raise PreconditionFailed("copy destination already exists")
        tmp = _write_temp(paths, data)
        try:
            _install(paths, tmp, destination_path)
        finally:
            _remove_quietly(tmp)
    return etag_for(destination, destination_path, data)


def delete_object(paths: RepositoryPaths, key: str) -> None:
    if key == REPO_KEY:
        raise PermissionError("repo can't be deleted")
    _remove_quietly(paths.object_path(key))


def list_objects(paths: RepositoryPaths, prefix: str) -> list[dict]:
    """Objects under `prefix`, with ids relative to it, mtime (seconds) and size."""
    base = os.path.join(paths.root, prefix) if prefix else paths.root
    if not os.path.isdir(base):
        return []
    found = []
    for dirpath, _dirnames, filenames in os.walk(base):
        for name in filenames:
            full = os.path.join(dirpath, name)
            try:
                stat = os.stat(full)
            except FileNotFoundError:
                continue
            found.append(
                {
                    "id": os.path.relpath(full, base).replace(os.sep, "/"),
                    "modified": stat.st_mtime,
                    "size": stat.st_size,
                }
            )
    found.sort(key=lambda entry: entry["id"])
    return found


def etag_for(key: str, path: str, data: Optional[bytes] = None) -> str:
    if key == REPO_KEY:
        if data is None:
            data = _read_or_none(path) or b""
        return content_etag(data)
    return _metadata_etag(path, os.stat(path))


# --- HTTP ----------------------------------------------------------------------


def _error(message: str, status: int):
    return jsonify({"status": "error", "message": message}), status


def _bad_key(key: str):
    if _SPEC1_PROBE.match(key):
        return _error(f"no such object: {key}", 404)
    return _error(f"not a repository object key: {key}", 400)


def _serve(paths: RepositoryPaths, key: str):
    path = paths.object_path(key)
    if key != REPO_KEY:
        if not os.path.isfile(path):
            return _error(f"no such object: {key}", 404)
        response = send_file_ranged(path)
        response.cache_control.private = True
        response.cache_control.no_cache = True
        return response
    # `repo` is read whole, so its ETag is the hash of exactly the bytes served.
    data = _read_or_none(path)
    if data is None:
        return _error(f"no such object: {key}", 404)
    response = Response(data, mimetype="application/octet-stream")
    response.set_etag(content_etag(data)[1:-1])
    response.headers["Last-Modified"] = formatdate(os.stat(path).st_mtime, usegmt=True)
    response.headers["Cache-Control"] = "no-store"
    try:
        return response.make_conditional(request, accept_ranges=True, complete_length=len(data))
    except RequestedRangeNotSatisfiable:
        # Returned rather than raised, so the project router doesn't turn it into a 500.
        return Response(status=416, headers={"Content-Range": f"bytes */{len(data)}"})


def register_repository_routes(project: "MDVProject", project_bp: "ProjectBlueprintProtocol") -> None:
    """Serve the project's repository under `/repository`.

    Reads need project access; writes need `editable` and an editable project.
    """
    paths = RepositoryPaths.for_project(project.dir)

    def project_is_editable() -> bool:
        return project.state.get("permission") == "edit"

    @project_bp.route("/repository", methods=["GET"])
    def repository_list():
        prefix = request.args.get("prefix", "").strip("/")
        if not _LIST_PREFIX.match(prefix):
            return _error(f"not a repository prefix: {prefix}", 400)
        return jsonify({"objects": list_objects(paths, prefix)})

    @project_bp.route("/repository/<path:key>", methods=["GET"])
    def repository_get(key: str):
        if not is_valid_key(key):
            return _bad_key(key)
        return _serve(paths, key)

    @project_bp.route("/repository/<path:key>", methods=["PUT", "DELETE"], access_level="editable")
    def repository_write(key: str):
        if not project_is_editable():
            return _error("This project is read-only and cannot be modified.", 403)
        if not is_valid_key(key):
            return _bad_key(key)
        if request.method == "DELETE":
            try:
                delete_object(paths, key)
            except PermissionError as e:
                return _error(str(e), 403)
            return Response(status=204)
        return _put(paths, key)


def _put(paths: RepositoryPaths, key: str):
    if_none_match = request.headers.get("If-None-Match")
    if_match = request.headers.get("If-Match")
    copy_source = request.headers.get("X-Copy-Source")
    copy_if_match = request.headers.get("X-Copy-Source-If-Match")
    if if_none_match is not None and if_none_match.strip() != "*":
        return _error("If-None-Match must be '*' (create only if absent)", 400)
    if if_match is not None and if_none_match is not None:
        return _error("send If-Match or If-None-Match, not both", 400)
    if if_match is not None and key != REPO_KEY:
        # Only `repo` serves the content-hash ETag that a condition compares against.
        return _error("If-Match is only supported on repo", 400)

    try:
        if copy_source is not None:
            if if_match is not None:
                return _error("a copy's precondition goes in X-Copy-Source-If-Match", 400)
            if not is_valid_key(copy_source):
                return _error(f"not a repository object key: {copy_source}", 400)
            if copy_if_match is not None and copy_source != REPO_KEY:
                return _error("X-Copy-Source-If-Match is only supported on repo", 400)
            try:
                etag = copy_object(paths, copy_source, key, if_match=copy_if_match)
            except FileNotFoundError:
                return _error(f"no such object: {copy_source}", 404)
            return _written(etag, 201)

        if key == REPO_KEY and if_match is None and if_none_match is None:
            return _error("repo is only written conditionally (If-Match or If-None-Match: *)", 428)
        etag = put_object(
            paths, key, request.get_data(), create_only=if_none_match is not None, if_match=if_match
        )
    except PreconditionFailed as e:
        return _error(str(e), 412)
    return _written(etag, 200)


def _written(etag: str, status: int) -> Response:
    response = Response(status=status)
    response.headers["ETag"] = etag
    response.headers["Cache-Control"] = "no-store"
    return response
