# Builds 2 images: `--target dev` is the dev container, and the last stage, which a
# build without a target produces, is the production image.
#
# The image's dependencies and frontend build live outside /app (ADR-0032). The dev
# compose file mounts the checkout over /app, so anything installed there would be
# hidden, and keeping it in volumes instead lets it drift from the lockfiles (#804).

# Images are pinned by digest, so they change only when this file does.
# Dependabot (.github/dependabot.yml) proposes new digests and uv versions.

# uv, at least the minimum in python/pyproject.toml (tool.uv.required-version)
FROM ghcr.io/astral-sh/uv:0.13.16@sha256:492bbd8e3e2c99944a4c1d7b27710e89394d969552b744997797029223094c09 AS uv

# --- Frontend: install JS dependencies and build the assets Flask serves ---
FROM node:24-slim@sha256:115c0283a4266dd3efe6c0cd3841738842d8fd66fb8b4fd2eebbaee2ff7d27b8 AS frontend

RUN corepack enable && mkdir -p /build && chown node:node /build

USER node
WORKDIR /build

# Copy package manager metadata first so the install is cached until it changes.
COPY --chown=node:node package.json pnpm-lock.yaml pnpm-workspace.yaml ./
# The pnpm store is a BuildKit cache, not part of any layer. It is set explicitly
# because pnpm moves the store next to the project when it can't hard link from it.
ENV pnpm_config_store_dir=/pnpm-store
RUN --mount=type=cache,target=/pnpm-store,uid=1000,gid=1000 \
    pnpm install --frozen-lockfile

# Only the files the frontend build needs, so other changes don't invalidate it
COPY --chown=node:node src/ ./src/
COPY --chown=node:node vite.config.mts tsconfig.json index.html postcss.config.js biome.jsonc ./
COPY --chown=node:node public/ ./public/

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

# --- Python dependencies: shared by the dev and production images ---
# The full Python image has the compilers that packages without a wheel need.
FROM python:3.12-trixie@sha256:b6c8b3cdda79aab46623f5a2c4a2262cc0f01d430dd5aab7f704c6f39d4bb1ba AS python-deps

COPY --from=uv /uv /usr/local/bin/uv

# uid 1000 owns the files in existing project volumes.
RUN useradd --create-home --uid 1000 --shell /bin/bash pn \
    && mkdir -p /opt/mdv /app/python && chown -R pn:pn /opt/mdv /app

USER pn

# uv installs into a venv, as the pn user cannot write to the system packages (ADR-0031).
# The venv is on PATH, so python and the tools it installs work in any shell or exec.
# UV_LINK_MODE=copy: the uv cache is a BuildKit cache mount, which uv can't hard link from.
# UV_PYTHON_DOWNLOADS=never: the venv has to point at the image's own Python, which the
# production image has at the same path.
ENV UV_PROJECT_ENVIRONMENT=/opt/mdv/venv \
    UV_LINK_MODE=copy \
    UV_PYTHON_DOWNLOADS=never \
    VIRTUAL_ENV=/opt/mdv/venv \
    PATH=/opt/mdv/venv/bin:$PATH

# mdvtools is installed as an editable package, so the venv records this path. Every
# stage has to keep the source here.
WORKDIR /app/python
# Only the files that decide the dependencies, so other changes don't reinstall them.
COPY --chown=pn:pn python/pyproject.toml python/uv.lock python/README.md ./
RUN --mount=type=cache,target=/home/pn/.cache/uv,uid=1000,gid=1000 \
    uv sync --no-install-project --frozen --no-dev --extra app --extra genomics

# --- Dev: the dev container, with the checkout mounted over /app ---
FROM python-deps AS dev

RUN --mount=type=cache,target=/home/pn/.cache/uv,uid=1000,gid=1000 \
    uv sync --no-install-project --frozen --group dev --extra app --extra genomics

# Where the server finds the frontend build
ENV MDV_STATIC_FOLDER=/opt/mdv/static
COPY --from=frontend --chown=pn:pn /build/dist/flask /opt/mdv/static

# Install mdvtools itself, on top of its dependencies
COPY --chown=pn:pn python/ ./
RUN --mount=type=cache,target=/home/pn/.cache/uv,uid=1000,gid=1000 \
    uv sync --frozen --group dev --extra app --extra genomics

# The mount points have to exist and belong to pn, or Docker creates them as root.
# Interactive shells start in the repository root.
RUN mkdir -p /app/mdv /app/dev-db && echo 'cd /app' >> ~/.bashrc

EXPOSE 5055

# As in production, plus --reload. `uv run` installs what the mounted uv.lock adds.
CMD ["uv", "run", "--", "gunicorn", "-k", "gevent", "-t", "0", "-w", "1", "-b", "0.0.0.0:5055", "--reload", "--capture-output", "--log-level", "info", "mdvtools.dbutils.safe_mdv_app:app"]

# --- Production: what the server runs, without Node, compilers, uv or dev tools ---
FROM python:3.12-slim-trixie@sha256:5b5fe805d367f8f5a359ded6ab2652b7f9a206453ee6ee789c0045ba6ec15016 AS production

# libgomp1: numba's OpenMP threading layer loads it. media-types: without its
# /etc/mime.types, Python does not know file types such as .webp and .woff2, and Flask
# serves them with the wrong Content-Type. The slim image has neither.
RUN apt-get update && apt-get install -y --no-install-recommends libgomp1 media-types \
    && rm -rf /var/lib/apt/lists/*

# uid 1000 as in the python-deps stage. pn owns /app because chat opens its log files in
# the working directory, and is disabled when it can't.
RUN useradd --create-home --uid 1000 --shell /bin/bash pn \
    && mkdir -p /opt/mdv /app/python /app/mdv && chown -R pn:pn /opt/mdv /app

USER pn
WORKDIR /app/python

ENV VIRTUAL_ENV=/opt/mdv/venv \
    PATH=/opt/mdv/venv/bin:$PATH \
    MDV_STATIC_FOLDER=/opt/mdv/static

# The dependencies change least, so they come first. Servers then download this layer
# again only when they change.
COPY --from=python-deps --chown=pn:pn /opt/mdv/venv /opt/mdv/venv
COPY --from=frontend --chown=pn:pn /build/dist/flask /opt/mdv/static
COPY --chown=pn:pn python/ ./

# Install mdvtools itself into the copied venv. uv is mounted for this step only.
RUN --mount=type=bind,from=uv,source=/uv,target=/usr/local/bin/uv \
    --mount=type=cache,target=/home/pn/.cache/uv,uid=1000,gid=1000 \
    UV_PROJECT_ENVIRONMENT=/opt/mdv/venv UV_LINK_MODE=copy UV_PYTHON_DOWNLOADS=never \
    uv sync --frozen --no-dev --extra app --extra genomics

EXPOSE 5055

# Keep -w 1. MDV does not support more than one worker:
# - Flask-SocketIO is created without a message_queue, so sockets cannot be shared
#   across workers. Nothing reads REDIS_URL, so setting it does not change this.
# - Each worker keeps its own registry of served projects (ProjectBlueprint.blueprints),
#   so a project created through one worker is missing from the others.
CMD ["gunicorn", "-k", "gevent", "-t", "0", "-w", "1", "-b", "0.0.0.0:5055", "--capture-output", "--log-level", "info", "mdvtools.dbutils.safe_mdv_app:app"]
