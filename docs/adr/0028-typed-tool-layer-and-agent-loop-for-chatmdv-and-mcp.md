# Typed tool layer and agent loop for ChatMDV and MCP

Status: proposed.

## Context

ChatMDV currently runs a fixed single-shot workflow (`python/mdvtools/llm/`): a contextualiser, a pandas agent, FAISS template retrieval, Python script generation, AST preflight, and execution via `subprocess.Popen` in `code_execution.py` with no OS, memory, or network sandbox. Every user turn generates a full project script, including chart construction, and always creates a new view rather than editing the open view or continuing a multi-step analysis.

This architecture creates four structural problems:

- chart construction is brittle because the model writes boilerplate against 21 partial Python wrappers (`python/mdvtools/charts/`) rather than filling in the declarative chart configs that `BaseChart.types` already defines on the client
- running arbitrary generated Python in the app container is unsafe on multi-user deployments and encourages loading whole datasources or `.h5ad` files into memory
- the fixed workflow cannot support conversational multi-step analysis (for example, running differential gene expression on lassoed cells, inspecting top markers, deriving a ratio column, and updating a chart)
- external clients such as Claude Code, Codex, and ChatGPT cannot share MDV capabilities because there is no typed tool surface separate from ChatMDV's prompt pipeline

At the same time, MDV already has reusable pieces that align with a declarative, tool-driven architecture inspired by [Data Formulator 2](https://arxiv.org/abs/2408.16119):

- `BaseChart.types` across `src/charts/` declares 54 chart registrations with parameter schemas (13 of which currently rely on JS `init(...)` hooks)
- the jobs framework on `feature/dge_poc_local` already models heavy compute as data-only `ToolSpec` and `ParamSpec` definitions (`python/mdvtools/jobs/registry.py`), runs jobs on named row selections backed by compact 4-bytes-per-row sidecar files (ADR-0017), stamps provenance pointers onto output columns (ADR-0009), and syncs new columns into an open page without reload (`src/react/jobs/useJobColumnSync.ts`)
- `polars>=1.31.0,<2` is already a required dependency in slim core (`python/pyproject.toml`), and `MDVProject` already maps Polars dtypes via `map_polars_to_mdv_type`

## Decision

Replace ChatMDV's fixed RAG and script-generation workflow with one shared typed tool layer (`mdvtools.tools`) and a multi-turn tool-calling agent loop. The same tool layer serves both an MCP server and the rebuilt in-app ChatMDV, and keeps an interface that MDV's Add Chart dialog can call later for a blended chart-builder UI.

### Shared typed tool layer

All project operations available to models live in `mdvtools.tools` inside slim core, exposing five tool groups over one schema contract:

| Tool group | Representative tools | Validation and execution |
| --- | --- | --- |
| Schema inspection | `list_datasources`, `describe_columns`, `list_views` | Read project and subgroup metadata directly from `MDVProject` |
| Read-only queries | `query_summary` | Structured group-by, aggregations, row limit, and safe filter expression |
| Charts and views | `create_view`, `add_chart`, `update_chart`, `remove_chart` | Declarative chart configs checked against exported `BaseChart.types` JSON |
| Derived columns | `derive_column` | Restricted formula string compiled via allowlisted AST to a Polars `Expr` |
| Async analysis jobs | Projected job tools (such as `run_umap`, `run_dge`), `get_job_status` | Projected from `jobs/registry.py` `ToolSpec` and dispatched via job executors |

### Declarative chart schemas

Export chart parameter schemas from `BaseChart.types` to JSON at build time so the server validates every chart config before saving it to a view. Start with a curated subset of standard analytical charts whose defaults are purely declarative, deferring charts with complex imperative `init(...)` hooks or external viewer state (such as SpatialData, IGV, UCSC, and Viv) until their specs are declarative. Existing `python/mdvtools/charts/` wrappers stay untouched for backwards compatibility with Python scripts, but the new tool layer does not generate code against them.

### Derived columns without arbitrary Python in v1

In v1, `derive_column` is the only tool that accepts a formula expression, and no arbitrary LLM-generated Python is executed. The tool parses the formula string with `ast.parse(..., mode="eval")` against a strict allowlist of operators and pure functions (arithmetic, comparisons, boolean logic, `if_else`, `case_when`, `log1p`, `log2`, `clip`, `zscore`, string helpers, and per-group window stats), never calling Python `eval()`.

The compiler extracts all referenced column identifiers before reading data, loads only those columns from `MDVProject` (including linked expression-matrix subgroup fields such as `col("gs|CD4")`), evaluates the compiled Polars expression with row-count and memory checks, and writes one same-length `Project column` via `set_column`. Read-only `query_summary` filters reuse the same boolean expression subset (or equivalent structured filters). Keeping formulas pure and non-Turing-complete avoids building and operating a container sandbox in v1, while allowing the Add Chart dialog to plug into `derive_column` later. If real workloads later require multi-step imperative transforms that neither formulas nor registered jobs cover, a sandboxed Python runner can be added behind `derive_column` without changing the surrounding tool layer.

### Heavy analysis jobs

Heavy compute (UMAP, differential gene expression, reclustering, and future analytical pipelines) stays in `python/mdvtools/jobs/registry.py`. Each registered `ToolSpec` projects automatically into a first-class typed tool in `mdvtools.tools` alongside `get_job_status`, so MCP clients and local models receive exact parameter schemas rather than an untyped dict.

### Agent loop and contextual selections

In-app ChatMDV replaces the rigid workflow with a standard multi-turn tool-calling agent loop driven by direct OpenAI-compatible SDK calls, with no LangChain and no FAISS.

- Native tool calling only in v1, paired with JSON-schema constrained decoding for local Ollama and vLLM models. A CodeAct-style Python surface ([arXiv 2402.01030](https://arxiv.org/abs/2402.01030)) is deferred unless evals show local models still struggle with native tool calls.
- One agent loop serves both the ChatMDV sidebar and on-demand prompts triggered from a chart or lasso selection. Requests carry an optional `ui_context` payload naming the active view, `chart_id`, datasource, and an opaque `selection_id` handle backed by ADR-0017's sidecar file, so raw row indices never enter the LLM context window.
- Async job tools submit work and return `{job_id, status}` immediately so web workers never block. The UI displays live job progress, and an optional auto-resume hook can wake the agent loop with job outputs and provenance once a job finishes, or let the user continue manually.
- Multi-turn conversation history and tool-call logs are persisted per session so follow-up turns can reference prior DGE results, derived columns, and views.
- Column and chart provenance extends ADR-0009's pointer pattern: `derive_column` stamps a `provenance` pointer (`kind: "derived"`, formula, input columns, optional selection) onto the column metadata, and agent chart mutations stamp a small pointer (`kind: "agent"`, `conversation_id`, `turn_id`) onto the chart config.

### Mutations, live updates, MCP transport, auth, and packaging

- Mutations write directly to the project in v1 (matching current ChatMDV and jobs), while keeping tool outputs shaped so they can target an Icechunk draft branch (ADR-0023) or session scope later.
- In-app ChatMDV avoids `needs_refresh` reloads when adding views, editing the active view, or deriving columns by refreshing the active view in place and reusing `useJobColumnSync` (`fetchConfigs` plus `dataStore.addColumn`). Creating or deleting a datasource still reloads because `ChartManager` constructs `DataStore` instances only in its constructor.
- MCP is served over Streamable HTTP inside the MDV server for remote clients (Claude Code, Codex, ChatGPT), plus a thin stdio bridge or CLI entrypoint for local projects.
- Every tool call, whether from MCP or ChatMDV, must resolve to an authenticated MDV `User` when auth is enabled and enforce `Project role`: `Viewer` for schema inspection and read-only queries, `Editor` or `Owner` for chart edits, derived columns, and jobs. OAuth 2.1 and bearer-token mechanics for remote HTTP MCP are left to a dedicated authentication ADR.
- Core tool implementations (`mdvtools.tools`) live in slim core because they depend only on `MDVProject`, Polars, and the exported chart schema JSON. The MCP SDK and LLM client dependencies live in the existing `app` extra, preserving ADR-0001's single `app` extra.
- The rebuilt ChatMDV ships side-by-side behind a feature flag until an evaluation suite confirms parity or better against legacy ChatMDV, at which point legacy `python/mdvtools/llm/` code, LangChain, FAISS, and runtime `ruff` are removed.

## Out of scope

Explicitly out of scope for this ADR:

- live browser push commands from external MCP clients into an open tab
- runtime datasource creation or deletion without page reload in `ChartManager`
- arbitrary sandboxed Python execution for derived columns (deferred until formula limits are hit in practice)
- CodeAct Python invocation alongside native tool calling
- chart-level version history and undo or redo UI (builds later on persisted tool-call logs and Icechunk history)
- OAuth 2.1 and bearer-token flow details for remote Streamable HTTP MCP

## Considered options

- Arbitrary LLM-generated Python inside a container or microVM sandbox from day one: more expressive for one-off statistical scripts, but requires building and maintaining sandbox infrastructure across `bia`, Oceanus, Oranus, and Workbench before shipping basic column derivations, and still invites memory blowups from LLM-written data loaders.
- Exporting all 54 `BaseChart.types` up front: blocked by 13 imperative JS `init(...)` hooks and complex spatial and genome browser configs, whereas starting with a curated analytical subset delivers immediate value while keeping the export pipeline extensible.
- Generic `list_job_tools` and `run_job(tool_id, params)` meta-tools instead of projected typed tools: keeps the tool count fixed, but strips parameter types from the tool schema and weakens validation and constrained decoding for local models.
- Shipping both native tool calling and a CodeAct Python API in v1: doubles the execution and testing surface before evidence shows constrained JSON-schema decoding is insufficient for local models.
- Staging AI mutations in Icechunk branches from day one: avoids visible draft clutter in multi-user projects, but couples the tool layer to Icechunk migration (ADR-0023) before the tool contract itself is validated.
- Keeping LangChain in the rebuilt agent: carries heavy transitive dependencies and legacy compatibility shims for a simple tool-calling loop that direct OpenAI-compatible SDK calls handle with less indirection.

## Consequences

- ChatMDV stops maintaining prompt policies, FAISS template indices, script preflight, and subprocess execution wrappers once the side-by-side rollout finishes and legacy ChatMDV is retired.
- Any new analytical job registered in `jobs/registry.py` becomes available to the MDV UI, in-app ChatMDV, and MCP clients from one `ToolSpec` definition.
- Derived columns are restricted to same-row-count expressions in v1, so multi-row table transforms (pivots and reshaped summary tables) either return bounded tables via `query_summary` or wait for runtime datasource creation.
- Chart schema export becomes a build-time artifact shared between the frontend build and the Python package, so schema drift between JS chart types and server validation is caught at build time rather than at runtime.
