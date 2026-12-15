# Install the image's Python dependencies into a venv

**Status:** accepted. The venv's location is superseded by ADR-0032: it is now
`/opt/mdv/venv`, outside the dev container's mount of the checkout.

## Context

The container already isolates MDV from the host, so a virtual environment
inside it looks redundant.

The image runs as the `pn` user from the base image
`nikolaik/python-nodejs:python3.12-nodejs22`. The system `site-packages`
directory in that image belongs to root, and `pn` cannot write to it. The image
used to install into the system Python with Poetry and
`virtualenvs.create false`. The venv arrived with the switch to `pn`, in commit
`55b4366e`, while MDV still used Poetry. uv later replaced Poetry (ADR-0002).

## Decision

The Dockerfile runs `uv sync` as `pn`, which installs into `python/.venv`, uv's
default location for a project. The container's start command goes through
`uv run`, and `.bashrc` activates the venv for terminal use.

## Considered and rejected

- **Install into the system Python as root, then switch to `pn`.** Python
  commands would work without activation, but `pn` could not add or upgrade a
  package in the running container.
- **Run the whole image as root.** This also removes the need for a venv, but
  the server process would then have root rights inside the container.

## Consequences

- A command that does not read `.bashrc`, such as `docker exec` with a program
  name, has to use `uv run` or `/app/python/.venv/bin/python`.
- The dev container sets `/app/python/.venv/bin/python` as its Python
  interpreter, so moving the venv means changing `.devcontainer/devcontainer.json`
  too.
