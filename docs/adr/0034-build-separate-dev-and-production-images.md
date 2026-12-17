# Build separate dev and production images from one Dockerfile

**Status:** accepted. Builds on ADR-0032, which keeps dependencies and the frontend
build outside `/app`.

## Context

One image served both the dev container and production. Deployed containers therefore
carried Node, compilers, uv and the Python dev tools, and gunicorn ran with `--reload`.
The image took 3.66 GB unpacked on arm64.

## Decision

The Dockerfile has a `dev` stage and a `production` stage:

- `python-deps` installs the production packages into `/opt/mdv/venv`, on the full
  Python image, because some packages have no wheel and need a compiler.
- `dev` starts from `python-deps` and adds the dev dependency group. It keeps uv and
  `--reload`, and the dev compose file selects it with `target: dev`.
- `production` starts from the slim Python image. It copies in the venv, the frontend
  build and `python/`, and runs gunicorn straight from the venv.

`production` is the last stage, so a build that names no target produces the image to
deploy. Every image the Dockerfile uses is pinned by digest, and Dependabot proposes
updates.

The production image takes 1.89 GB unpacked on arm64 and 2.07 GB on amd64.

## Considered and rejected

- **A separate Dockerfile for each image.** The frontend build and the production
  packages would be described twice, and the copies could drift apart.
- **An option to leave the genomics packages out of production.** It saves about
  130 MB, and an image built that way cannot convert VCF files.
- **Copying the venv after installing `mdvtools` into it.** Every code change would
  then change the 1.6 GB venv layer, and servers would download it again. The
  production stage copies the venv first and installs `mdvtools` in a layer of its own.

## Consequences

- Commands in a deployed container use `python`, which is the venv's through `PATH`.
  `uv`, `git`, `curl`, `node` and `pytest` are not there.
- A code change inside a running production container takes effect after a restart.
- `mdvtools` is an editable install, so the source has to be at `/app/python` in every
  stage.
- A system library or file that the full Python image has can be missing from the slim
  one. `libgomp1`, for numba, and `media-types`, for file types such as `.webp`, are
  installed for that reason.
- An image built on top of the production image has to bring its own build tools.
- The image workflows build only `production`, so `dev_image.yml` builds and starts
  `dev` when a pull request changes what goes into it.
