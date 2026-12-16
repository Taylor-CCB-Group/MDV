# The image's dependencies and frontend build live outside /app (ADR-0032). The dev
# compose file mounts the checkout over /app, so anything installed there would be
# hidden, and keeping it in volumes instead lets it drift from the lockfiles (#804).

# --- Frontend: install JS dependencies and build the assets Flask serves ---
FROM nikolaik/python-nodejs:python3.12-nodejs24 AS frontend

USER pn
WORKDIR /build

# Copy package manager metadata first so the install is cached until it changes.
COPY --chown=pn:pn package.json pnpm-lock.yaml pnpm-workspace.yaml ./
# The pnpm store is a BuildKit cache, not part of any layer. It is set explicitly
# because pnpm moves the store next to the project when it can't hard link from it.
ENV npm_config_store_dir=/pnpm-store
RUN --mount=type=cache,target=/pnpm-store,uid=1000,gid=1000 \
    corepack enable && pnpm install --frozen-lockfile

# Only the files the frontend build needs, so other changes don't invalidate it
COPY --chown=pn:pn src/ ./src/
COPY --chown=pn:pn vite.config.mts tsconfig.json index.html postcss.config.js biome.jsonc ./
COPY --chown=pn:pn public/ ./public/

# Build information, passed in by CI and the dev container and shown in the app.
# Declared here, just before the build, so new values don't invalidate the
# dependency layers above.
ARG GIT_COMMIT_DATE="unknown"
ARG GIT_BRANCH_NAME="unknown"
ARG GIT_COMMIT_HASH="unknown"
ARG GIT_LAST_COMMIT_MESSAGE="unknown"
ARG BUILD_DATE="unknown"
ARG GIT_DIRTY="false"
ENV VITE_GIT_COMMIT_DATE=$GIT_COMMIT_DATE
ENV VITE_GIT_BRANCH_NAME="$GIT_BRANCH_NAME"
ENV VITE_GIT_COMMIT_HASH=$GIT_COMMIT_HASH
ENV VITE_GIT_LAST_COMMIT_MESSAGE="$GIT_LAST_COMMIT_MESSAGE"
ENV VITE_BUILD_DATE=$BUILD_DATE
ENV VITE_GIT_DIRTY=$GIT_DIRTY

RUN pnpm run build:flask-docker

# --- App: Python server, with the built frontend copied in ---
FROM nikolaik/python-nodejs:python3.12-nodejs24 AS app

# Install system packages as root (these require root privileges)
# this layer will change less frequently than the others, so it's good to have it first
# Install HDF5 library, for some reason Python dependency tools can't install it in this context as of now
# see https://github.com/h5py/h5py/issues/2146 for similar-ish issue
RUN apt-get update && apt-get install -y --no-install-recommends \
        libhdf5-dev \
    && apt-get clean && rm -rf /var/lib/apt/lists/* \
    || (cat /var/log/apt/term.log && exit 1)

# Latest uv, at least the minimum in python/pyproject.toml (tool.uv.required-version).
# Base image ships uv via pip, so --upgrade is needed or pip keeps the bundled version.
# `uv self update` only works for standalone installs.
RUN pip install --no-cache-dir --upgrade "uv>=0.11.14"

RUN mkdir -p /opt/mdv && chown pn:pn /opt/mdv

# Switch to the pn user early in the process to avoid permission issues
USER pn
WORKDIR /app

# uv installs into a venv, as the pn user cannot write to the system packages (ADR-0031).
# The venv is on PATH, so python and the tools it installs work in any shell or exec.
# UV_LINK_MODE=copy: the uv cache is a BuildKit cache mount, which uv can't hard link from.
# MDV_STATIC_FOLDER is where the server finds the frontend build.
ENV PIP_PREFER_BINARY=1 \
    UV_PROJECT_ENVIRONMENT=/opt/mdv/venv \
    UV_LINK_MODE=copy \
    VIRTUAL_ENV=/opt/mdv/venv \
    PATH=/opt/mdv/venv/bin:$PATH \
    MDV_STATIC_FOLDER=/opt/mdv/static

# Install Python dependencies using uv
# This should be early in the process because it's less likely to change.
# Copy uv/lock files first to cache the dependency sync step (with correct ownership).
COPY --chown=pn:pn python/pyproject.toml python/uv.lock python/README.md ./python/
WORKDIR /app/python
# The first layer does not include the full source tree yet,
# so we sync dependencies without installing the project itself.
RUN --mount=type=cache,target=/home/pn/.cache/uv,uid=1000,gid=1000 \
    uv sync --no-install-project --frozen --group dev --extra app --extra genomics

COPY --from=frontend --chown=pn:pn /build/dist/flask /opt/mdv/static

WORKDIR /app
COPY --chown=pn:pn . .

WORKDIR /app/python
# installing again so we have mdvtools as a module, on top of the previous install layer with dependencies
# this step should be very fast
# if we don't have this, the server itself runs, but anything that doesn't run from this workdir will fail to import mdvtools
RUN --mount=type=cache,target=/home/pn/.cache/uv,uid=1000,gid=1000 \
    uv sync --frozen --group dev --extra app --extra genomics

# Expose the port that Flask will run on
EXPOSE 5055

# Interactive shells start in the repository root
RUN echo 'cd /app' >> ~/.bashrc

USER root
RUN mkdir -p /app/mdv /app/dev-db && chown -R pn:pn /app/mdv /app/dev-db
USER pn

# Command to run Gunicorn
# Keep -w 1. MDV does not support more than one worker:
# - Flask-SocketIO is created without a message_queue, so sockets cannot be shared
#   across workers. Nothing reads REDIS_URL, so setting it does not change this.
# - Each worker keeps its own registry of served projects (ProjectBlueprint.blueprints),
#   so a project created through one worker is missing from the others.
CMD ["uv", "run", "--", "gunicorn", "-k", "gevent", "-t", "0", "-w", "1", "-b", "0.0.0.0:5055", "--reload", "--capture-output", "--log-level", "info", "mdvtools.dbutils.safe_mdv_app:app"]
