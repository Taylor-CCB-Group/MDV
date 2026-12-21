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

- `src/charts/schemas/ChartConfigSchema.ts` and `ChartConfigRegistry.ts` register Zod schemas for 35 chart types. Draft ADR 0028 proposes exporting JSON Schema from Zod and generating Python models from that contract.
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
| Charts and views | `create_view`, `add_chart`, `update_chart`, `remove_chart` | Declarative chart configs validated against the planned JSON Schema export |
| Computed data | `create_computed_node`, `update_computed_node`, `remove_computed_node` | `ComputedNodeSpec` nodes in `computed_graph.json` (`columns`, `datasource`, `value`, `element`), including restricted `expression` ops |
| Async jobs | Projected job tools (`run_umap`, `run_dge`, `build_image_pyramids`, `convert_spatial_to_zarr`), `get_job_status` | Projected from typed job specs in the shared job registry and dispatched via job executors |

### Declarative chart schemas and views

Chart tools depend on the schema pipeline proposed in ADR 0028. The existing `scripts/generate-schemas.ts` generates local outputs and still uses a hand-written Pydantic emitter. The generated files are ignored by Git.

- Before enabling chart writes, adopt ADR 0028’s schema contract, check in the JSON Schema exported from the registered Zod schemas and add a CI check that regenerates the schema and fails on drift. Python will validate against that export. A standard generator will replace the hand-written emitter for typed Python models.
- A config that matches its Zod schema is by definition a valid serialised chart config. The rollout boundary is therefore schema completeness and strictness, not `BaseChart.types` `init(...)` hooks. Several of the 35 registered schemas still use `.passthrough()` or `z.unknown()` (for example `renderStack` on `SpatialDataMdvRegionReact`), and a few chart types still rely on `AddChartDialog` `init(...)` helpers to populate initial creation defaults.
- Start with a curated subset of the 35 registered chart types whose Zod schemas are complete and strict and whose creation defaults are declarative, while tracking schema tightening across the remaining chart types in a dedicated issue. Existing `python/mdvtools/charts/` wrappers stay untouched for backwards compatibility with Python scripts, but the new tool layer does not generate code against them.

#### View writes during migration

Under ADR 0026’s proposed lookup rule, the workspace opens a saved v2 view in preference to converting the same name from `views.json`. A legacy edit could therefore succeed without appearing in the workspace. Apply the following rules to ChatMDV, MCP and the UI in rollout order.

1. First add a guard shared by `create_view`, `add_chart`, `update_chart` and `remove_chart`. Check both formats by name and perform the write as one atomic operation. Reject creation if the name exists in either format. For new names and edits to legacy-only views, write `views.json`.
2. If the view already has a v2 entry (`views_v2.json` in ADR 0026’s candidate layout), reject legacy edits with an explicit unsupported-format error and leave both copies unchanged. Apply this rule regardless of the caller’s preview preference.
3. Once the workspace format and its validated writer are available, route edits to saved v2 views through that writer alone. Keep legacy-only views on the existing path until migration. Never mirror a v2 edit back into `views.json`.

### Computed data without arbitrary Python in v1

Derived-data tools author and edit `ComputedNodeSpec` nodes in the project's computed graph (`computed_graph.json`, via `MDVProject.computed_graph`) rather than writing one-off h5 columns via `set_column`:

- **All four output shapes from `computedSpec.ts` are supported:** `columns` (on an existing datasource), `datasource` (a derived datasource whose row count can change with params), `value` (chart-owned tensors), and `element` (computed spatial elements such as shapes/annotations and their annotating tables).
- **Restricted expressions without arbitrary Python:** For formula-based derived columns, an `expression` op accepts a formula parsed with `ast.parse(..., mode="eval")` against a strict allowlist of operators and pure functions (arithmetic, comparisons, boolean logic, `if_else`, `case_when`, `log1p`, `log2`, `clip`, `zscore`, string helpers, and per-group window stats), never calling Python `eval()`, and aligned with ADR-0007's Expression IR as it lands. Read-only `query_summary` filters reuse the same boolean expression subset (or equivalent structured filters). Keeping formulas pure and non-Turing-complete avoids building and operating a container sandbox in v1. If real workloads later require multi-step imperative transforms that neither formulas nor registered ops/jobs cover, a sandboxed Python runner can be added behind a dedicated op or job without changing the surrounding tool layer.
- **Execution placement and headless MCP clients:** The runtime decides where a node executes (`worker`, `gpu`/intraspatial in the browser, or Python/Polars on the server). Because every `ComputedNodeSpec` declares its `OutputSpec` upfront, both ChatMDV and headless MCP clients can create nodes and immediately build charts against their declared columns. For reading values back in `query_summary` without a browser:
  - ops with a server-side evaluator (such as the Polars-backed `expression` op, loading only referenced columns including linked expression-matrix subgroup fields like `col("gs|CD4")` with row-count and memory checks) evaluate on demand on the server;
  - browser-only intraspatial/WebGPU ops compute when a user opens the project in MDV, and become queryable headlessly only once a server-side runner exists or their results are materialised in Icechunk (ADR 0023). Per `docs/design/computed-columns.md`, no new h5 materialisation path is added for computed nodes.
- **Agent provenance.** Before enabling agent edits, declare `agent?: { kind: "agent", conversation_id: string, turn_id: string }` in `ComputedNodeSpecSchema` and the supported chart config schemas. Keep the field optional so existing records remain valid. Store it outside `params` so attribution does not change the computation’s content key. Bump the computed graph schema version for graphs that carry the field so older readers refuse them instead of silently stripping it. Require a round-trip test through `parseComputedGraph`, `ComputedGraphRuntime.load`, `toJSON()` and reload that preserves all three fields, plus a legacy graph without `agent`.

### Async jobs (analysis and data processing)

Both heavy analytical compute (UMAP, differential gene expression, reclustering) and data-processing/maintenance operations (data cleaning, generating missing image pyramids or compressing image tiles, converting legacy parquet shapes/points to zarr spatial elements) live in a new shared async jobs registry (`python/mdvtools/jobs/`), modeled as data-only `JobToolSpec` definitions with typed parameter schemas (JSON Schema / Pydantic, avoiding collision with intraspatial's UI `ParamSpec` and Python's `typing.ParamSpec`, while allowing optional UI hints).

Each registered `JobToolSpec` projects into a typed tool in `mdvtools.tools` alongside `get_job_status`. Each spec declares its mutation class.

- Additive and analytical jobs require project write access. With authentication enabled, the caller must have `can_write` or `is_owner`.
- Destructive or hard-to-reverse jobs, such as in-place cleaning or storage conversion, require the same write access **and** either verified ownership (`is_owner`) or explicit user confirmation of that operation before execution. If ownership cannot be established, require confirmation. Confirmation never grants write access.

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
- Every write, including local stdio MCP and jobs, must pass the project guard used by `can_edit_project` in `python/mdvtools/auth/authutils.py`. Database-backed projects require catalog `access_level == "editable"`. File-backed projects require `permission == "edit"` in `state.json`. These checks also apply when authentication is disabled.
- With authentication enabled, resolve the caller to an MDV `User` and check their current `ProjectRole` in `python/mdvtools/auth/permissions.py`. Reads require `can_view(role)`. All writes require `can_write` or `is_owner`, including chart edits, computed-graph changes and job submissions. Destructive jobs additionally require `is_owner` or explicit confirmation of that operation. OAuth 2.1 and bearer-token handling for remote MCP remain a separate decision.
- Core tool implementations (`mdvtools.tools`) live in slim core and depend on `MDVProject`, Polars and the planned schema exports. The MCP SDK and LLM client dependencies live in the `app` extra, preserving ADR 0001’s single `app` extra.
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
- Chart tools depend on adoption of ADR 0028’s Zod-to-JSON Schema contract and a CI check for schema drift. Until both land, chart writes remain disabled.
