# MDV Context Glossary

Canonical terms for MDV. Glossary only: no implementation detail, no decisions.
Decisions that are hard to reverse live in `docs/adr/`.

## Packaging terms

- **mdvtools**: the single Python package published to PyPI (`pip install mdvtools`).
  There is one package and one version; "slim" and "full" are *consumption modes* of it,
  not separate products.

- **Slim core**: the **required** dependency set: what a bare `pip install mdvtools`
  gives you. Targeted at the majority of users (manipulating / viewing MDV projects).
  Includes the spatial feature (spatialdata is a required dependency, not an extra).

- **Extra**: an optional dependency group declared under
  `[project.optional-dependencies]`, installed on request via `mdvtools[<name>]`. Heavy /
  minority features only.

- **`app` extra**: the single extra. Pulls the entire optional cluster: database/server
  (sqlalchemy, psycopg2, gunicorn), chat/LLM (langchain, faiss, matplotlib), and auth
  (authlib, jose, auth0, redis). These three are a runtime import *cycle*
  (`auth → dbutils → llm → auth`), so they cannot be installed independently; they are
  one bundle. `mdvtools[app]` == the full app; there is no coherent middle ground between
  slim core and `app`.

- **Full install**: slim core **plus the `app` extra**. What the root `Dockerfile` builds
  and runs (database, view gallery, chat, auth). Never the default for a PyPI user.

- **Guarded import**: a top-level heavy import in a leaf module wrapped so that, on a slim
  install, calling the feature raises a friendly "install `mdvtools[<extra>]`" error
  instead of an `ImportError` at import time.

## Tooling terms (kept distinct: the proposal conflated them)

- **Build backend**: the tool that turns the source tree into a wheel/sdist
  (e.g. `uv_build`, `hatchling`, `poetry-core`). Determines how files are selected into
  the wheel.

- **Installer / lockfile manager**: the tool that resolves, locks, and installs
  dependencies into an environment (e.g. `uv`, `pip`, `poetry`). Produces the lockfile
  (`uv.lock`). Independent of the build backend.

## Database-backed catalog terms

**Independent MDV deployment**:
One MDV application with its own PostgreSQL or SQLite database, lifecycle, Project IDs,
permissions, and endpoint. Two of them may share a Project root without sharing anything else.
_Avoid_: replica, copy, instance

**Project ID**:
The database-local integer identity of a project in one deployment's catalog.
_Avoid_: directory name, folder ID, UUID, global project identity

**Project root**:
The configured filesystem root that contains project directories. May be shared between
Independent MDV deployments, by mount or by bucket sync.
_Avoid_: project ID, catalog

**Recovery copy**:
The fields a rescan needs to rebuild a catalog row, written into the project directory
(`state.json`): the display name and the permission. Read only when no row exists.
_Avoid_: sidecar, source of truth, project metadata

**Route registry**:
A process-local, disposable projection of active projects used to dispatch project requests.
Rebuilt from the catalog at startup.
_Avoid_: catalog, source of truth, shared routing table

**Shared project**:
Project files visible to more than one Independent MDV deployment.
_Avoid_: replica storage, collaborative project, globally identified project

**Storage name**:
The directory name a project occupies under the Project root. Never parsed and never derived
from the Project ID. New projects get a random one; directories that already exist keep the
names they have.
_Avoid_: project folder ID, project slug, directory ID

**Unowned project**:
A project with a catalog row and no `user_projects` row marking an owner. A project copied
into the Project root arrives this way, because the scan that finds it has no user to
attribute it to. Startup and rescan give every administrator ownership of one, since the
project list only shows a user the projects they hold a permission row for.
_Avoid_: orphan, public project, shared project

## Access terms

**User**:
A person who can sign in to one Independent MDV deployment, tied to the Auth0 account they
first signed in with. A User on one deployment means nothing to another.
_Avoid_: account, member, Auth0 user

**Admin**:
A User who can invite people and manage every User's access on their deployment. A deployment
always keeps at least one active Admin.
_Avoid_: administrator, superuser, Auth0 admin

**Invitation**:
An Admin's offer of access to one email address, naming the Sign-in method the person must use
and a Project role on each chosen project. An Invitation sent to an existing User moves them to a
new Sign-in method. It lasts 14 days, and a resend starts a new 14 days.
_Avoid_: pending user, invite request, access request

**Sign-in method**:
The Auth0 connection a person signs in through: the deployment's password connection, or a
Microsoft connection for an organisation whose staff sign in with their own work accounts.
_Avoid_: provider, login type, Oxford login, Oxford user

**Project role**:
What a User may do in one project: Viewer, Editor or Owner.
_Avoid_: permission level, access level

**Deactivated user**:
A User whose access an Admin removed. The deployment keeps them for history, and an Admin can
reactivate them.
_Avoid_: deleted user, blocked user, pending user

## Project storage terms

**Source store**:
A zarr store a project reads bulk data from and never writes: a SpatialData store, AnnData zarr,
or another zarr layout. May be copied into the project, linked, or remote.
_Avoid_: original data, backing store, input zarr

**Project repository**:
The project's Icechunk repository, which holds everything MDV writes for the project and its
history.
_Avoid_: datafile, project store, h5 file

**Project column**:
A column whose values live in the Project repository: edits, annotations, job outputs, and every
column of a project upgraded from h5.
_Avoid_: editable column (editability is a permission, not a location), shadow column, h5 column

**Source column**:
A column whose values are read from a Source store.
_Avoid_: zarr column, original column

**Stored type**:
The data type a column's values are kept in, at the precision they arrived with.
_Avoid_: datatype (the legacy field, which mixes storage and treatment), original dtype

**Column kind**:
How charts and filters treat a column: numeric, categorical, unique or multi-valued. Follows from
its Stored type and encoding.
_Avoid_: datatype, column type

**Date column**:
A numeric column whose values are calendar dates, counted in days. It is shown as dates, while
charts and filters treat it as numbers.
_Avoid_: datetime column, date type

**Legacy h5 project**:
A project whose columns are in `datafile.h5`. Opened as before until it is upgraded.
_Avoid_: old project, classic project

## Deployment terms

**Deployable image**:
An MDV image that CI built from one commit and published to Docker Hub under a tag named after that commit. It is deployed by its digest.
_Avoid_: build, latest image, tarball

**Release image**:
A deployable image that passed the Playwright gate and carries the `v<version>` tag of a GitHub Release.
_Avoid_: stable image, production build

**Preview**:
One of the SQLite instances on bia running a labelled pull request's deployable image until the label comes off, when the instance goes back to `:sqlite` and its database is restored.
_Avoid_: staging, test instance, dev deployment

## Workspace terms

**Pane workspace**:
The current project view: one split pane per data source, each with its own menu bar and
layout (absolute or gridstack). Views saved in `views.json`.
_Avoid_: old view, classic view, legacy workspace

**Workspace preview**:
The browser preference that opens every view in the one-grid workspace instead of the Pane
workspace. Listed while Feature previews is on.
_Avoid_: new UI, redesign flag, beta

**View's data sources**:
The data sources a view is about: the keys of its `dataSources` when it opens, plus any a chart
is added for. Highlights and filter tracking follow this set, not which charts exist.
_Avoid_: panes, view members, active data sources

**v2 view**:
A view saved by the Workspace preview in `views_v2.json`: a flat chart list where each chart
names its data source, and one 12-column layout in grid units.
_Avoid_: new view, converted view (a converted view is a pane view opened in the preview and
not yet saved)

**Layout engine**:
The module that shows a view's charts in its 12-column layout and reports the whole new layout
when a drag or resize ends. The saved format, `flow`, keyboard moves, the chart host and saving
sit outside it, so one engine can replace another (ADR 0027).
_Avoid_: grid manager, gridstack (the library is one possible engine)

## SpatialData.js integration terms

Canonical rendering vocabulary lives in [SpatialData.js CONTEXT.md](https://github.com/Taylor-CCB-Group/SpatialData.js/blob/main/CONTEXT.md). MDV chart code uses the same terms:

- **Render Stack**: saved draw order on chart config (`renderStack.entries`), not parallel `layerOrder` arrays
- **Stack Entry**: one ordered item (`kind: spatial | host | group`)
- **Host Overlay**: MDV deck layer referenced by `hostLayerId` in the stack, resolved at runtime
- **Runtime Attachment**: `hostLayerResolver`, tooltip hooks, `deckProps`; not serialized in `entry.props`
- **Image Layer Registry**: chart-owned runtime attachment (`SpatialDataMdvReact`): callbacks that expose loaded Viv image data (`getImageLoadedDataByElementKey`, load state) from the spatial renderer. The viewer populates it; the layer dialog consumes it via `ImageLayerContextProvider`. Bridges separate React trees (chart vs dialog portal) without duplicating image load paths.
- **Spatial Image Panel Context**: React context on [`ImageLayerPanel`](src/react/components/spatialLayers/ImageLayerPanel.tsx): wraps `ImageLayerContextProvider` (upstream loaded-image defaults) and exposes `useLayerChannelState` write API (`setChannels`, `addChannel`, `removeChannel`) to channel UI. Persisted field edits go through the hook, not zustand `channelsStore`.
- **Image Layer Runtime Bridge**: pure helpers in `image_layer_runtime.ts`: `channelId`-keyed stats cache (`domains`, `raster`), viewer parallel-array sync (`channelOptions`, loading flags), and tone to `vivLayerProps` helpers. Not a second MobX persistence bridge.
- **MobX Control Island**: layer dialog UI that patches `config.renderStack` directly
- **Layer Channel Config**: serializable image channel state on `renderStack.entries[].props.channels` (`ChannelConfig` in `@spatialdata/vis`): colors, contrast limits, visibility, selections, and extension-related data fields. Tone (brightness/contrast) is **not** part of `channels`; it persists in `entry.props.vivLayerProps`. Distinct from runtime UI state in avivatorish stores.
- **Root Viv Config**: MDV-only legacy path where `VivMdvReact` serializes `config.viv.channelsStore` on the chart root. Not used by the SpatialData chart; not an upstream SpatialData.js concern.
- **App Viv Extensions**: runtime attachment: host app supplies Viv `LayerExtension` instances (and passes related props into the renderer). Extension classes are not serialized; extension data may live on Layer Channel Config when persistence is needed.
