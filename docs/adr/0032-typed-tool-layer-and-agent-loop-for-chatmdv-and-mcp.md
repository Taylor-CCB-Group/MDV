# Typed tool layer and agent loop for ChatMDV and MCP

**Status:** proposed.

## Context

ChatMDV runs a fixed single-shot workflow (`python/mdvtools/llm/`): a contextualiser, a pandas agent, FAISS template retrieval, Python script generation, AST preflight, and execution via `subprocess.Popen` in `code_execution.py` with no OS, memory, or network sandbox. Every user turn generates a full project script, including chart construction, and always creates a new view rather than editing the open view or continuing a multi-step analysis.

This architecture creates four structural problems:

- chart construction is brittle because the model writes boilerplate against partial Python wrappers (`python/mdvtools/charts/`) rather than filling in declarative chart configs validated against MDV's Zod chart schemas (`src/charts/schemas/ChartConfigRegistry.ts`)
- running arbitrary generated Python in the app container is unsafe on multi-user deployments and encourages loading whole datasources or `.h5ad` files into memory
- the fixed workflow cannot support conversational multi-step analysis (for example, running differential gene expression on lassoed cells, inspecting top markers, defining a computed column or derived table, and updating a chart)
- external clients such as Claude Code, Codex, and ChatGPT cannot share MDV capabilities because there is no typed tool surface separate from ChatMDV's prompt pipeline

At the same time, MDV has reusable pieces that fit a declarative, tool-driven architecture inspired by [Data Formulator 2](https://arxiv.org/abs/2408.16119):

- `src/charts/schemas/ChartConfigSchema.ts` and `ChartConfigRegistry.ts` register Zod schemas for 35 chart types, and ADR 0028 establishes Zod → JSON Schema (`pnpm build-schemas`) → generated Python models as the single schema contract between TypeScript and Python
- `src/computed/computedSpec.ts` and `docs/design/computed-columns.md` define a project-level computed graph (`computed_graph.json`, persisted via `MDVProject.computed_graph`) covering computed columns, derived datasources, values, and computed spatial elements
- `polars>=1.31.0,<2` is a required dependency in slim core (`python/pyproject.toml`), and ADR 0024 defines the zarr-v3-based column-type contract that replaces legacy dtype mappings such as `map_polars_to_mdv_type`

## Decision

Replace ChatMDV's fixed RAG and script-generation workflow with one shared typed tool layer (`mdvtools.tools`) and a multi-turn tool-calling agent loop. The same tool layer serves both an MCP server and the rebuilt in-app ChatMDV, and keeps an interface that MDV's Add Chart dialog can call later for a blended chart-builder UI.

### Shared typed tool layer

All project operations available to models live in `mdvtools.tools` inside slim core, exposing five tool groups over one schema contract:

| Tool group | Representative tools | Validation and execution |
| --- | --- | --- |
| Schema inspection | `list_datasources`, `describe_columns`, `list_views`, `list_computed_nodes` | Read project, subgroup, and computed-graph metadata from `MDVProject` |
| Read-only queries | `query_summary` | Structured group-by, aggregations, row limit, and filter expression |
| Charts and views | `create_view`, `add_chart`, `update_chart`, `remove_chart` | Declarative chart configs checked against ADR 0028's exported JSON Schema |
| Computed data | `create_computed_node`, `update_computed_node`, `remove_computed_node` | `ComputedNodeSpec` nodes in `computed_graph.json` (`columns`, `datasource`, `value`, `element`), including restricted `expression` ops |
| Async jobs | Projected job tools (`run_umap`, `run_dge`, `build_image_pyramids`, `convert_spatial_to_zarr`), `get_job_status` | Projected from typed job specs in the shared job registry and dispatched via job executors |

### Declarative chart schemas and views

Chart validation builds directly on ADR 0028 rather than introducing a separate export from `BaseChart.types`:

- Zod schemas in `ChartConfigRegistry` are the single source of truth. `pnpm build-schemas` emits the checked-in JSON Schema verified in CI, and a standard generator (per ADR 0028) replaces the legacy hand-written Pydantic emitter in `scripts/generate-schemas.ts`.
- A config that matches its Zod schema is by definition a valid serialised chart config. The rollout boundary is therefore schema completeness and strictness, not `BaseChart.types` `init(...)` hooks. Several of the 35 registered schemas still use `.passthrough()` or `z.unknown()` (for example `renderStack` on `SpatialDataMdvRegionReact`), and a few chart types still rely on `AddChartDialog` `init(...)` helpers to populate initial creation defaults.
- Start with a curated subset of the 35 registered chart types whose Zod schemas are complete and strict and whose creation defaults are declarative, while tracking schema tightening across the remaining chart types in a dedicated issue. Existing `python/mdvtools/charts/` wrappers stay untouched for backwards compatibility with Python scripts, but the new tool layer does not generate code against them.
- In v1, `create_view`, `add_chart`, `update_chart`, and `remove_chart` target `views.json` (which the workspace preview converts on open per ADR 0026), and move to ADR 0028's workspace view format once its persistence format and generated Python models settle.

### Computed data without arbitrary Python in v1

Derived-data tools author and edit `ComputedNodeSpec` nodes in the project's computed graph (`computed_graph.json`, via `MDVProject.computed_graph`) rather than writing one-off h5 columns via `set_column`:

- **All four output shapes from `computedSpec.ts` are supported:** `columns` (on an existing datasource), `datasource` (a derived datasource whose row count can change with params), `value` (chart-owned tensors), and `element` (computed spatial elements such as shapes/annotations and their annotating tables).
- **Restricted expressions without arbitrary Python:** For formula-based derived columns, an `expression` op accepts a formula parsed with `ast.parse(..., mode="eval")` against a strict allowlist of operators and pure functions (arithmetic, comparisons, boolean logic, `if_else`, `case_when`, `log1p`, `log2`, `clip`, `zscore`, string helpers, and per-group window stats), never calling Python `eval()`, and aligned with ADR-0007's Expression IR as it lands. Read-only `query_summary` filters reuse the same boolean expression subset (or equivalent structured filters). Keeping formulas pure and non-Turing-complete avoids building and operating a container sandbox in v1. If real workloads later require multi-step imperative transforms that neither formulas nor registered ops/jobs cover, a sandboxed Python runner can be added behind a dedicated op or job without changing the surrounding tool layer.
- **Execution placement and headless MCP clients:** The runtime decides where a node executes (`worker`, `gpu`/intraspatial in the browser, or Python/Polars on the server). Because every `ComputedNodeSpec` declares its `OutputSpec` upfront, both ChatMDV and headless MCP clients can create nodes and immediately build charts against their declared columns. For reading values back in `query_summary` without a browser:
  - ops with a server-side evaluator (such as the Polars-backed `expression` op, loading only referenced columns including linked expression-matrix subgroup fields like `col("gs|CD4")` with row-count and memory checks) evaluate on demand on the server;
  - browser-only intraspatial/WebGPU ops compute when a user opens the project in MDV, and become queryable headlessly only once a server-side runner exists or their results are materialised in Icechunk (ADR 0023). Per `docs/design/computed-columns.md`, no new h5 materialisation path is added for computed nodes.
- **Provenance:** Computed nodes already record their own provenance (`op`, `opVersion`, `inputs`, `params`, and content key) in the computed graph, so no separate column-metadata `provenance` format is invented. Agent-created or edited chart configs and computed nodes stamp a small pointer (`kind: "agent"`, `conversation_id`, `turn_id`).

### Async jobs (analysis and data processing)

Both heavy analytical compute (UMAP, differential gene expression, reclustering) and data-processing/maintenance operations (data cleaning, generating missing image pyramids or compressing image tiles, converting legacy parquet shapes/points to zarr spatial elements) live in a new shared async jobs registry (`python/mdvtools/jobs/`), modeled as data-only `JobToolSpec` definitions with typed parameter schemas (JSON Schema / Pydantic, avoiding collision with intraspatial's UI `ParamSpec` and Python's `typing.ParamSpec`, while allowing optional UI hints).

Each registered `JobToolSpec` projects automatically into a first-class typed tool in `mdvtools.tools` alongside `get_job_status`, so MCP clients and local models receive exact parameter schemas rather than an untyped dict. Each spec declares its mutation class: additive/analytical jobs require edit permission (`can_edit`), whereas destructive or hard-to-reverse data-processing jobs (such as in-place data cleaning or storage format conversion) require `is_owner` or an explicit user confirmation step before execution.

### Execution model and concurrency

[Issue #738](https://github.com/Taylor-CCB-Group/MDV/issues/738) describes how CPU work in one chat request stalls unrelated HTTP requests on MDV's single gevent worker. Keep one Gunicorn web worker (`-k gevent -w 1`) initially. Dispatch each server-side tool call independently so an expensive operation gets the same treatment whether it comes from ChatMDV, MCP or the MDV UI.

```mermaid
flowchart TD
    Chat["ChatMDV agent"] --> Tools["Shared typed tools<br/>Validate inputs and check access"]
    MCP["MCP clients"] --> Tools
    UI["MDV interface"] --> Tools
    Tools --> Dispatch["Execution dispatcher"]
    Dispatch -->|Lightweight| Web["Gevent web worker<br/>Metadata and cooperative I/O"]
    Dispatch -->|Short blocking calls| Pool["Bounded native thread pool<br/>Polars scans and summaries"]
    Dispatch -->|Long-running jobs| Jobs["Separate job process<br/>DGE, UMAP and conversions"]
    Web --> Reply["Return a result"]
    Pool --> Resume["Resume the waiting request"]
    Jobs --> Store["Persist status and result references"]
    Store --> Progress["Notify the UI or read via get_job_status"]
```

The host supplies the dispatcher. Tool definitions stay independent of Flask, gevent and Socket.IO so local stdio MCP can use the same schemas and access rules. The server chooses where work runs based on the registered operation and validated inputs.

- **Web worker.** Run bounded metadata reads and cooperative I/O on the request greenlet. Keep model streaming and ordered Socket.IO delivery on the web side. Check that slow provider calls yield to other requests.
- **Native threads.** Offload short blocking operations and wait cooperatively. A `query_summary` returning ten rows can still scan millions. Bound input size, memory and concurrency. Reject over-budget queries with an actionable limit or direct the caller to a registered job.
- **Job process.** Submit expensive analysis and storage work to an independent executor. Bound the queue and report overload to the caller when full. Never fall back to running the job on the web worker.

#### Job lifecycle

For example, a user asks for differential expression on a lasso selection and then a chart of the top markers.

1. Authorise `run_dge`, retain the selected input for the job's lifetime and persist the job with its project, caller and originating tool call. Return `{job_id, status}` on acceptance. ChatMDV records the ID in the conversation and can pause the turn without holding a request or thread open.
2. The executor records progress and persists the terminal state (`succeeded`, `failed` or `cancelled`) and any result references before publishing updates. Coordinate writes per project across processes and recheck write access before committing changes.
3. A disconnect leaves the job running. Authorised clients can recover status through `get_job_status` or request cancellation. A running job reports cancellation only after it has stopped safely.
4. On success, the user or an optional completion hook can resume the conversation with the marker results and provenance. Use the job and tool-call IDs to prevent duplicate completion events from applying the chart edit twice.

The web worker can relay progress to Socket.IO clients. An external publisher can instead use `SOCKETIO_MESSAGE_QUEUE` for notifications. Job scheduling and persistent status remain separate responsibilities. The queue implementation, job store, pool sizes and resource limits are deployment decisions.

### Agent loop and contextual selections

In-app ChatMDV replaces the rigid workflow with a standard multi-turn tool-calling agent loop driven by direct OpenAI-compatible SDK calls, with no LangChain and no FAISS.

- Native tool calling only in v1, paired with JSON-schema constrained decoding for local Ollama and vLLM models. A CodeAct-style Python surface ([arXiv 2402.01030](https://arxiv.org/abs/2402.01030)) is deferred unless evals show local models still struggle with native tool calls.
- One agent loop serves both the ChatMDV sidebar and on-demand prompts triggered from a chart or lasso selection. Requests carry an optional `ui_context` payload naming the active view, `chart_id`, datasource, and an opaque `selection_id` handle backed by a compact 4-bytes-per-row sidecar file, so raw row indices never enter the LLM context window.
- The agent can pause after submitting a job and resume from its stored result as described in [Job lifecycle](#job-lifecycle).
- Multi-turn conversation history and tool-call logs are persisted per session so follow-up turns can reference prior differential expression results, computed nodes, and views.

### Mutations, live updates, MCP transport, auth, and packaging

- Mutations write directly to the project in v1 (matching existing ChatMDV and job writes), while keeping tool outputs shaped so they can target an Icechunk draft branch (ADR 0023) or session scope later.
- In-app ChatMDV avoids full-page `needs_refresh` reloads when adding views, editing the active view, or updating computed nodes by refreshing view/project configs (`/get_configs` and `computed_graph.json`) in place and updating `DataStore`s (via `dataStore.addColumn` for stored columns and `DataStore` replacement for derived datasources). Creating or deleting a stored server-backed datasource still reloads in v1.
- MCP is served over Streamable HTTP inside the MDV server for remote clients (Claude Code, Codex, ChatGPT), plus a thin stdio bridge or CLI entrypoint for local projects.
- Every write tool call, whether from MCP or ChatMDV, enforces the same write-access guard as `can_edit_project` (`python/mdvtools/auth/authutils.py`): `access_level == "editable"` from the project catalog for database-backed projects, or `state.json` `permission == "edit"` for file-backed projects (including local/stdio MCP), and this check stays active even when authentication is disabled. When authentication is enabled, every tool call must also resolve to an authenticated MDV `User` and enforce `ProjectRole` (`python/mdvtools/auth/permissions.py`): `can_view` (`Viewer`) for schema inspection and read-only queries, `can_edit` (`Editor` or `Owner`) for view/chart edits, computed-graph edits, and additive jobs, and `is_owner` (or explicit user confirmation) for destructive/storage-rewriting data-processing jobs. OAuth 2.1 and bearer-token mechanics for remote HTTP MCP are left to a dedicated authentication ADR.
- Core tool implementations (`mdvtools.tools`) live in slim core because they depend only on `MDVProject`, Polars, and the checked-in chart/computed JSON Schemas. The MCP SDK and LLM client dependencies live in the `app` extra, preserving ADR 0001's single `app` extra.
- The rebuilt ChatMDV ships side-by-side behind a feature flag until an evaluation suite confirms parity or better against legacy ChatMDV, at which point legacy `python/mdvtools/llm/` code, LangChain, FAISS, and runtime `ruff` are removed.

## Out of scope

Explicitly out of scope for this ADR:

- live browser push commands from external MCP clients into an open tab
- runtime creation or deletion of stored server-backed datasources without page reload (client-side derived datasources in `computed_graph.json` are already supported)
- executing browser-only WebGPU/intraspatial ops headlessly on the server in v1
- arbitrary sandboxed Python execution for computed nodes (deferred until formula + registered op/job limits are hit in practice)
- CodeAct Python invocation alongside native tool calling
- chart-level version history and undo or redo UI (builds later on persisted tool-call logs and Icechunk history)
- OAuth 2.1 and bearer-token flow details for remote Streamable HTTP MCP

## Considered options

- Arbitrary LLM-generated Python inside a container or microVM sandbox from day one: more expressive for one-off statistical scripts, but requires building and maintaining sandbox infrastructure across multi-user deployments before shipping basic derivations, and still invites memory blowups from LLM-written data loaders.
- Standalone `derive_column` writing fixed h5 columns via `set_column` with separate column-metadata provenance: simpler for single-column formulas, but forks MDV's computed-graph design (`docs/design/computed-columns.md`), cannot express derived datasources or computed spatial elements, and adds an h5 write path that ADR 0023 and the computed-columns design explicitly avoid.
- Exposing every chart type in `ChartConfigRegistry` before tightening its Zod schema: several registered schemas still rely on `.passthrough()` or `z.unknown()` (such as `renderStack`), so starting with a curated subset that already has complete, strict Zod schemas and declarative defaults delivers reliable validation immediately while the remaining schemas are tightened.
- Generic `list_job_tools` and `run_job(tool_id, params)` meta-tools instead of projected typed tools: keeps the tool count fixed, but strips parameter types from the tool schema and weakens validation and constrained decoding for local models.
- Shipping both native tool calling and a CodeAct Python API in v1: doubles the execution and testing surface before evidence shows constrained JSON-schema decoding is insufficient for local models.
- Staging AI mutations in Icechunk branches from day one: avoids visible draft clutter in multi-user projects, but couples the tool layer to Icechunk migration (ADR 0023) before the tool contract itself is validated.
- Keeping LangChain in the rebuilt agent: carries heavy transitive dependencies and legacy compatibility shims for a simple tool-calling loop that direct OpenAI-compatible SDK calls handle with less indirection.

## Consequences

- The web and job processes need a shared way to read job status and coordinate project writes. During rollout, test concurrent HTTP and MCP requests during a large summary and a running job, including queue saturation, cancellation and reconnects.
- ChatMDV stops maintaining prompt policies, FAISS template indices, script preflight, and subprocess execution wrappers once the side-by-side rollout finishes and legacy ChatMDV is retired.
- Any new analysis or data-processing job registered in the shared job registry becomes available to the MDV UI, in-app ChatMDV, and MCP clients from one `JobToolSpec` definition, with destructive processing jobs gated separately from routine edits.
- Computed columns, derived datasources, values, and computed spatial elements all use one `ComputedNodeSpec` contract in `computed_graph.json`; multi-row transforms are no longer blocked on server-backed datasource creation, while headless MCP queries over browser-only ops wait for either a server-side runner or Icechunk materialisation (ADR 0023).
- Chart validation reuses ADR 0028's CI-checked Zod → JSON Schema → Python pipeline rather than maintaining a separate schema export, so drift between TypeScript chart schemas and Python server validation is caught in CI.
