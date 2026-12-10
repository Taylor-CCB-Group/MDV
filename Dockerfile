FROM nikolaik/python-nodejs:python3.12-nodejs22 AS app

# ARG and ENV for build information, to be passed in from the CI pipeline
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

# Switch to the pn user early in the process to avoid permission issues
USER pn
WORKDIR /app

# uv installs into a venv in python/.venv, as the pn user cannot write to the system packages.
# .bashrc activates the venv for terminal use.

# Prefer binary wheels to avoid slow/fragile source builds (e.g., numcodecs on arm64)
ENV PIP_PREFER_BINARY=1

# Install Python dependencies using uv
# This should be early in the process because it's less likely to change.
# Copy uv/lock files first to cache the dependency sync step (with correct ownership).
COPY --chown=pn:pn python/pyproject.toml ./python/
COPY --chown=pn:pn python/uv.lock ./python/
COPY --chown=pn:pn python/README.md ./python/
WORKDIR /app/python
# The first layer does not include the full source tree yet,
# so we sync dependencies without installing the project itself.
RUN uv sync --no-install-project --frozen --group dev --extra app --extra genomics

WORKDIR /app
# copy package manager metadata as a separate step so dependency install can be cached (with correct ownership)
COPY --chown=pn:pn package.json pnpm-lock.yaml ./
## Install JS dependencies
RUN corepack enable && pnpm install --frozen-lockfile

# Copy only frontend-related files needed for the build
# This ensures the frontend build cache only invalidates when frontend files change
COPY --chown=pn:pn src/ ./src/
COPY --chown=pn:pn vite.config.mts ./
COPY --chown=pn:pn tsconfig.json ./
COPY --chown=pn:pn index.html ./
COPY --chown=pn:pn public/ ./public/
COPY --chown=pn:pn postcss.config.js ./
COPY --chown=pn:pn biome.jsonc ./

RUN mkdir -p dist
## Run the JS build script for Flask and Vite
# This step will be cached unless frontend-related files change
RUN pnpm run build-flask-dockerjs

# Copy the complete project again to ensure all directories exist in final container
COPY --chown=pn:pn . .

WORKDIR /app/python
# installing again so we have mdvtools as a module, on top of the previous install layer with dependencies
# this step should be very fast
# if we don't have this, the server itself runs, but anything that doesn't run from this workdir will fail to import mdvtools
RUN uv sync --frozen --group dev --extra app --extra genomics

# Expose the port that Flask will run on
EXPOSE 5055

# pnpm runs package scripts with bash rather than sh
RUN pnpm config set script-shell "/bin/bash"

# Add automatic uv venv activation for terminal use
RUN echo 'cd /app/python && source .venv/bin/activate' >> ~/.bashrc && \
    echo 'cd /app' >> ~/.bashrc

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
