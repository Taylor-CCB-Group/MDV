# Multi Dimensional Viewer


![logo](images/mdv_logo.png)

The Multi-Dimensional Viewer (MDV) is a web-based application designed to help users analyse, annotate, and share multi-dimensional data from various sources (e.g., biological, statistical, etc.). MDV supports fast, interactive analysis even with large datasets (up to 10 million data items), thanks to its use of web workers, shared array buffers, and native arrays.
&nbsp;

![summary](images/summary.png)

## Key Features

* Large assortment of interactive charts/widgets may be used and embedded in an analysis. These include:
    * Scatter plots (2D and 3D)
    * Box plots
    * Heat maps
    * Histograms
    * Pie charts
    * Violin plots
    * Annotation tools
    * Interactive spatial biology charts 

* Multiple views or pages of data may be created to tell a story with the data

* Charts/Widgets can pop out into separate windows to take advantage of multiple screens

* Multiple data sources (tables) and can loaded and links defined between them, for instance refering to gene expression matrix data in cells

* Data can added and/or modified by the user (for example, to edit annotations)

* Diverse range of data sources (API calls, static files) can be used by implementing custom data loaders 

* Runs in a web browser (installation not required for uploading and viewing data)

### System Requirements

- **Browser**: A modern browser (e.g., Chrome, Firefox, Safari, or Edge)
- **Memory**: At least 4 GB of RAM, even for handling large datasets (~10 million items), due to the lazy loading of data in raw bytes

For information about using MDV and uploading your data please go to the [MDV Website](https://mdv.ndm.ox.ac.uk/).

To install MDV using Docker see [MDV Installation](https://mdv.ndm.ox.ac.uk/docs/installation/installation-manual).

You can browse existing projects an old [MDV Projects Website](https://mdv.molbiol.ox.ac.uk/projects)

### For Development or Running a Local Version from the Repository:

The server runs in Docker, and front-end work runs on the host against it.

Running the server needs only:
- **Git** for cloning the repository and version control
- **Docker** for running the server and its Python dependencies
- **WSL if running in Windows** there can be filesystem issues with Docker in Windows, and it is recommended to clone the repo into a WSL distro in this case.

```sh
git clone https://github.com/Taylor-CCB-Group/MDV.git
cd MDV
docker compose -f docker-compose.dev.yml up -d --build   # server on http://localhost:5055
```

The first build takes a few minutes. With VS Code, the [dev container](#dev-container-optional) does the same in one step.

Front-end work also needs **Node.js 20.19+ or 22.12+** (what Vite 8 supports; CI reads `.node-version`, currently 24, and the Dockerfile uses the same major) and **pnpm** on the host. `corepack enable` provides the pnpm version pinned in `package.json`. Node.js 25 and later no longer include Corepack: install it with `npm install -g corepack`, or install pnpm directly.

Then:

```sh
pnpm install
pnpm run dev   # vite dev-server on http://localhost:5170, proxying to the server
```

With pnpm installed, `pnpm docker:dev` runs the `docker compose` command above, and `pnpm docker:dev --vite` starts the vite dev-server after it.

The container stores its database in SQLite, in a Docker volume that belongs to the compose project, so each checkout gets its own database. On first start, the app adds every project folder it finds in `~/mdv` to that database. To use Postgres instead, put these 2 lines in a `.env` file at the root of the repository and start the server again with one of the commands above:

```sh
COMPOSE_PROFILES=postgres   # starts the mdv_db and mdv_pgadmin services
DB_BACKEND=postgres         # switches the app to Postgres
```

Removing both lines switches back to SQLite and leaves any existing Postgres container and its data where they are. Start the server again the same way after any change to this setup, because the image creates the folder that holds the SQLite database.

The container's Python environment and front-end build come from the image, outside the mounted checkout (see [ADR-0032](docs/adr/0032-keep-image-dependencies-and-build-output-outside-app.md)). Server code reloads on change, but after changing `pnpm-lock.yaml`, `uv.lock` or the front-end build, rebuild the image: `pnpm docker:dev`, the `docker compose` command above, or rebuilding the dev container all do.

The vite dev-server serves the front-end from source and proxies API requests to the container. It uses port 5170, or the next free port; `PORT=<port>` pins one.

Each checkout, including each git worktree, is its own compose project with its own container and database, and all of them share the project folders in `~/mdv`. Compose names the project after the checkout's folder, so 2 checkouts in folders with the same name need different `COMPOSE_PROJECT_NAME=<name>` lines in their root `.env` files. Its container takes the first free host port from 5055 (`MDV_PORT=<port>` pins one), and `pnpm run dev` proxies to this checkout's container when it is running, otherwise to port 5055 (`MDV_FLASK_URL=<url>` overrides both). So `pnpm docker:dev --vite` in a worktree runs that worktree's Python and front-end next to any other checkout's.

For Python editor tooling, tests and scripts on the host, `pnpm python:setup` creates a uv environment in `python/.venv` (see [python/README.md](python/README.md)).

#### Dev container (optional)

The repository also has a [devcontainer](https://containers.dev/) configuration. VS Code with the devcontainer extension offers to reopen the folder in it: this starts the same container, and points VS Code's Python tooling at the container's environment. That makes it useful in two ways:

- **Running MDV from source with nothing but Docker and VS Code** installed: no Node, pnpm or uv on the host.
- **Python work in the container's Linux environment**, for example on Windows, where some dependencies, such as pysam in the `genomics` extra, don't install.

It has no front-end tooling of its own, so front-end work still needs pnpm on the host. Rebuilding the dev container rebuilds the image.


### Alternative steps for running locally

To run MDV without Docker, or to integrate it into other workflows, see the [MDV documentation website](https://mdv.ndm.ox.ac.uk/).

On native Windows, outside WSL, `pnpm run fix:pnpm-windows` makes pnpm run scripts with `cmd`. It changes your global pnpm configuration, so it affects every project on the machine. To undo it, run `pnpm config delete script-shell`.

To build the TypeScript API reference, run `pnpm run docs:tsdocs`. It uses the settings in `typedoc.json` and writes the pages to `docs/typedoc/`.

## Deployment Scripts (Local Docker)

The repository includes two deployment entrypoints:

- `deploy.sh` for Linux, macOS and Windows WSL
- `deploy.bat` for Windows

`deploy.sh` asks its questions in the terminal. Run `./deploy.sh --gui` to answer them in zenity dialogs instead, which needs [zenity](https://help.gnome.org/users/zenity/stable/) installed.

Both support:

- database backend selection (`sqlite` default, `postgres` optional)
- deployment mode (`new` or `replace`)
- deployment name (Compose project name)
- custom app host port
- automatic suggested host port (next free from `5055`)

### Backend behavior

- **sqlite (default)**:
  - runs `mdv_app` without `mdv_db`
  - uses `SQLITE_DB_PATH` (default `/app/mdv/mdv.sqlite3`)
- **postgres**:
  - runs `mdv_app` + `mdv_db`
  - postgres container is pinned to `mdv-db` for easier reuse detection across deployments
  - uses `DB_USER`, `DB_PASSWORD`, `DB_HOST`
  - uses a shared database name `mdv` by default
  - sets `DB_SCHEMA` to the deployment name by default
  - can also run in **reuse** mode (app only), where `mdv_db` is not started and `DB_HOST` points to an existing Postgres instance
  - deploy scripts auto-detect running Postgres containers and default to `reuse` mode when found

At startup, application logs will include the selected backend (for example `Database backend selected: sqlite (...)`).

### Running multiple deployments side-by-side

To keep multiple instances without replacing an existing one, use:

- mode: `new`
- a unique deployment name (for example `mdv_a`, `mdv_b`)
- different host ports (for example `5055`, `5056`)

Each deployment writes its own env file (`.env.<deployment_name>`) and runs under its own Compose project name.

### Local image vs Docker Hub image

Deploy scripts now prefer a local `mdvadmin/mdv:stable` image if it already exists, and skip pulling `mdv_app` in that case.

If no local image is available, scripts pull from Docker Hub as before.

To test local code changes:

```sh
docker compose -f docker-compose.yml build mdv_app
```

Then run your deploy script and choose backend/settings as needed.
