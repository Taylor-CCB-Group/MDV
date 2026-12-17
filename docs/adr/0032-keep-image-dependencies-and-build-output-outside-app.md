# Keep the image's dependencies and frontend build outside /app

**Status:** accepted. Supersedes the venv location in ADR-0031. ADR-0034 splits the app
stage described here into a dev stage and a production stage.

## Context

The dev compose file mounts the checkout over `/app`, so server code reloads on
change. That mount hides whatever the image put under `/app`, including
`node_modules`, `python/.venv` and the frontend build in `dist/flask`. It also
exposes the host's copies, built for another platform.

These directories used to be kept in volumes, so the image's copies showed through.
Docker fills a volume from the image only when the volume is created, so after that
they no longer followed the lockfiles (#804). Anonymous volumes behaved the same way
whenever Compose recreated the container, and named ones (#769) always did.

## Decision

Volumes in the dev compose file hold state only: the database, logs and project data.
Everything the image builds lives outside `/app`:

- The Dockerfile builds the frontend in its own stage. The app stage copies in
  only the built assets, at `/opt/mdv/static`, which `MDV_STATIC_FOLDER` points
  the server at. The app stage has no `node_modules`.
- uv installs into `/opt/mdv/venv` (`UV_PROJECT_ENVIRONMENT`), which is on `PATH`.
- BuildKit cache mounts hold the pnpm and uv caches, so a rebuild after a
  lockfile change downloads only what changed.

A changed lockfile or frontend therefore takes effect when the image is rebuilt.
`pnpm docker:dev` builds before it starts.

## Considered and rejected

- **Sync dependencies into the volumes on every start**, in an entrypoint. It
  works only where it is turned on, and it hides the drift instead of removing it.
- **Anonymous volumes, renewed with `up -V`.** Each rebuild leaves the old
  volumes behind, several GB each, and the volumes still only match the lockfile
  the image was built with.

## Consequences

- The dev container has no JS tooling of its own (biome, tsgo, vitest). Frontend
  work runs on the host, with `pnpm dev` proxying to the container's server.
- The host's `node_modules` and `python/.venv` are visible under `/app` in the
  container, but nothing there uses them.
- Python run outside `uv run` uses `/opt/mdv/venv`, through `PATH`. The dev
  container's interpreter setting points there.
