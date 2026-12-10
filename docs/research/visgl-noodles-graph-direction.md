# Where luma.gl, deck.gl and noodles.gl are heading for MDV's computed graph

Research note for [#779](https://github.com/Taylor-CCB-Group/MDV/issues/779) (map [#777](https://github.com/Taylor-CCB-Group/MDV/issues/777)).
Checked 2026-12-10 against the repos' default branches, release notes and npm.
Builds on [xinaesthete/intraspatial#83](https://github.com/xinaesthete/intraspatial/issues/83) (luma 10 review: shared device, primitive overlap, upstream gaps); that issue is not repeated here.

## Decision-relevant facts

1. **`@luma.gl/graph` is an explicitly compiled and run GPU program, not a reactive dataflow graph.** `graph.compile(device)` then `run()`/`prepare()`; no change notification, memo or dirty tracking across runs. Full `GPUGraph` execution is WebGPU-only. It can sit *under* an MDV/intraspatial op graph as an execution layer; it does not replace the graph MDV shows the user. ([graph README](https://github.com/visgl/luma.gl/blob/master/docs/packages/graph/README.md), [GPUGraph](https://github.com/visgl/luma.gl/blob/master/docs/packages/graph/api/gpu-graph.md))
2. **luma 10 cannot be adopted on its own.** deck.gl 9.4.2 depends on `@luma.gl/* ^9.4.2` ([npm `@deck.gl/core@9.4.2`](https://www.npmjs.com/package/@deck.gl/core/v/9.4.2)); luma 10 pairs only with deck 10, which is **alpha** (10.0.0-alpha.3, 2026-11-29) with an open tracker and no release date ([releases](https://github.com/visgl/deck.gl/releases), [#10712](https://github.com/visgl/deck.gl/issues/10712)). `WebGPUAdapter.attach()` is still a throwing stub on luma 9.4.3 ([source at v9.4.3](https://github.com/visgl/luma.gl/blob/v9.4.3/modules/webgpu/src/adapter/webgpu-adapter.ts#L248-L250)).
3. **MDV's deck 10 move is gated by dependencies, not by MDV code.** viv and SpatialData.js both pin deck `~9.4` (table below). Plan for the graph view on deck 9.4.
4. **noodles.gl re-architected on 2026-11-12** ([noodles.gl#802](https://github.com/joby-aviation/noodles.gl/pull/802)). The 2026-10-07 facts are out of date: projects are now JSON `EditorDoc` documents, compiled by a cost-based planner into DuckDB SQL + JS + one WGSL kernel, run in a worker, and only a few "host" operators still use the zod `Operator`/`Field` classes. The editor is **still private**; the planner is a publishable package but **not on npm**.
5. **For drawing MDV's graph view, React Flow fits; graph-layers does not.** React Flow 13 (2026-11-16) gives HTML/React nodes, which the per-node inspector, controls and explanations need, and it is what both noodles.gl and the intraspatial composer already use. graph-layers draws nodes as deck layers, is "semi-maintained", and its current line targets deck 10 alpha.

## luma.gl 10 and `@luma.gl/graph`

| Fact | Source |
|---|---|
| 10.0.0 released 2026-11-29; 10.0.3 on 2026-12-09; 9.4.3 on 2026-12-08 (fixes only) | [luma.gl releases](https://github.com/visgl/luma.gl/releases) |
| 10.0.1 "consolidate GPU data and graph execution under Graph"; old `/gpu-data`, `/gpu-tables`, `/gpu-core`, `/gpu-graph` entries collapse into `@luma.gl/graph/api` | [v10.0.1](https://github.com/visgl/luma.gl/releases/tag/v10.0.1), [deck upgrade guide](https://github.com/visgl/deck.gl/blob/master/docs/upgrade-guide.md#lumagl-v10) |
| Package consolidation: `@luma.gl/webgl`/`webgpu` → `@luma.gl/core/webgl`/`/webgpu`; `constants` → `core/webgl-constants`; `shadertools` → `@luma.gl/shaders`; `gltf` → `engine/gltf`; `gpgpu` → Graph | [luma upgrade guide](https://github.com/visgl/luma.gl/blob/master/docs/upgrade-guide.md#update-package-imports) |
| Four layers, not interchangeable: `GPUGraph` (logical ops, named ports, WebGPU), `GPUSimpleGraph` (portable WebGL/WebGPU; reusable mode or lazy "evaluator recipes"), `GPUCommandGraph` (passes, hazards, transient reuse), `Kernel` | [graph README "Choose an interface"](https://github.com/visgl/luma.gl/blob/master/docs/packages/graph/README.md) |
| Control flow on GPU scalars: `graph.if`, `graph.loop`, reusable scopes | [GPUGraph](https://github.com/visgl/luma.gl/blob/master/docs/packages/graph/api/gpu-graph.md) |
| **Textures are now graph inputs/outputs** (`addInput(name, {type: 'texture'})`, `gpuCopy`, fullscreen passes). This narrows the "textures and tiled rasters" gap in intraspatial#83 §3 | [texture values](https://github.com/visgl/luma.gl/blob/master/docs/packages/graph/api/gpu-graph-textures.md) |
| `gpu-raster`: nodata-aware bands, tiles with halos, analytic overviews, **replayable global tiled statistics** (histogram, quantiles, Otsu), tile residency leased under CPU/GPU budgets. Marked experimental, WebGPU | [gpu-raster](https://github.com/visgl/luma.gl/blob/master/docs/packages/graph/gpu-raster/README.md), [statistics](https://github.com/visgl/luma.gl/blob/master/docs/packages/graph/gpu-raster/operations-statistics.md) |
| `gpu-crossfilter`: linked selections over GPU-resident rows, self-excluding histograms, stable compaction; "invalidation-driven updates". Experimental, WebGPU. Directly comparable to MDV's planned WebGPU filter engine (#433) | [gpu-crossfilter](https://github.com/visgl/luma.gl/blob/master/docs/packages/graph/gpu-crossfilter/README.md) |
| Operation **metadata**: logical inputs/outputs, workload, constraints, deliberately separate from lowering. Closest upstream analogue to MDV's readable op descriptors | [operation metadata](https://github.com/visgl/luma.gl/blob/master/docs/packages/graph/api/gpu-operation-metadata.md) |
| Diagnostics: `inspectGPUGraphCompilation`, `GPUCommandGraphInspector`, `GPUBufferCapture`; examples ship a `?panel=graph` inspector. No documented serialised (JSON) graph form | [diagnostics](https://github.com/visgl/luma.gl/blob/master/docs/packages/graph/api/diagnostics.md) |
| [#3761](https://github.com/visgl/luma.gl/issues/3761) audit tracker **closed 2026-12-06**. All listed gaps landed; open: downstream centrality perf measurements (#3999, #4003). Texture snapshots remain a "possible follow-up" | [#3761](https://github.com/visgl/luma.gl/issues/3761) |
| `WebGPUAdapter.attach()` merged 2026-10-02 ([#3313](https://github.com/visgl/luma.gl/pull/3313)); explicit native handle ownership 2026-11-19 ([#3791](https://github.com/visgl/luma.gl/pull/3791)). 10.x only | PRs |
| luma repo also holds `@deck.gl-community/gpu-layers` and `arrow-layers` (both `private`) | [modules/](https://github.com/visgl/luma.gl/tree/master/modules) |

What this means for the computed graph:

- The [dataflow-graph.md](../design/dataflow-graph.md) question "change notification or explicitly run?" is answered: **explicitly run**. Invalidation, memo and on-demand evaluation stay MDV/intraspatial's job. `GPUSimpleGraph` evaluator recipes are lazy only in the sense of deferred materialisation within one compile ([gpu-simple-graph](https://github.com/visgl/luma.gl/blob/master/docs/packages/graph/gpu-simple-graph/README.md)).
- WebGPU-only `GPUGraph` means a WebGL fallback still needs a CPU or worker path for every computed node.
- Descriptor vocabulary worth aligning with: luma's operation metadata (inputs, outputs, workload, constraints) and noodles' `PortSpec`/param kinds (below).

## deck.gl 10 and what leaving 9.4 would take

Status: 10.0.0-alpha.1 (2026-11-12), alpha.2 (2026-11-24), alpha.3 (2026-11-29, first on luma `^10.0.0`). Latest stable is 9.4.2 (2026-11-24). Open 10.0 items include WebGPU parity, deep picking and attribute formats; follow-ups go to [#11362](https://github.com/visgl/deck.gl/issues/11362). ([releases](https://github.com/visgl/deck.gl/releases), [#10712](https://github.com/visgl/deck.gl/issues/10712))

Breaking changes that touch MDV ([upgrade guide, v10](https://github.com/visgl/deck.gl/blob/master/docs/upgrade-guide.md#upgrading-to-v10)) and MDV's exposure (counted in `src/` on main, 2026-12-10):

| Change | MDV exposure |
|---|---|
| luma package moves (above) | `@luma.gl/core` imported in 11 places, `engine` 2, `shadertools` 5; 7 luma packages in `package.json` |
| `@deck.gl/react` becomes a React renderer (layers as elements, React ≥19.2); old API at `@deck.gl/react/legacy` | 4 files import `@deck.gl/react`; MDV is on React 19.2.6, so `/legacy` is a cheap first step |
| Shader `inject` → `ShaderPlugin` descriptors; `getDefaultShaderAssembler()` removed | `src/webgl/ScatterDeckExtension.ts`, `ImageArrayDeckExtension.ts`, `VivContrastExtension.ts`; `getShaders` in 8 files |
| `Layer.getModels()` returns `GPUVectorModel`; `WebGLAggregator` returns `GPUVector`s; custom WebGPU `draw()` must forward pipeline params | custom layers, WebGPU paths |
| WebGPU picking: hover/click picking async, `pickObjectAsync` | may retire parts of `deckMonkeypatch.ts` / sd.js picking fixes; needs checking |

Dependencies that pin deck 9.4:

| Dependency | deck/luma pin | Source |
|---|---|---|
| `@hms-dbmi/viv` 0.23.0 (MDV pins it) | deck `~9.4.0` in its catalog | [viv pnpm-workspace.yaml](https://github.com/hms-dbmi/viv/blob/main/pnpm-workspace.yaml) |
| `@spatialdata/layers` 0.18.0 | deck `~9.4.2`, luma `~9.4.2` | npm |
| `@deck.gl-community/editable-layers` | latest 9.4.10; `10.0.0-alpha.4` on `beta` tag | npm |
| intraspatial `packages/deck` | deck `~9.4.0`, luma `~9.4.2` | [package.json](https://github.com/xinaesthete/intraspatial/blob/main/packages/deck/package.json) |

Verdict: the move is a coordinated viv + SpatialData.js + intraspatial + MDV upgrade after deck 10.0 is stable. Nothing in the computed-graph map should wait for it.

## noodles.gl: then and now

| 2026-10-07 fact | Now (2026-12-10) | Source |
|---|---|---|
| Editor is a private app package | Still `"private": true` (`noodles-editor`, `noodles-mcp`, `noodles-validate`). New `packages/planner` (`@noodles.gl/planner`, MIT, zero runtime deps) is not private but **not published** (npm 404) | [noodles-editor/package.json](https://github.com/joby-aviation/noodles.gl/blob/main/noodles-editor/package.json), [planner/package.json](https://github.com/joby-aviation/noodles.gl/blob/main/packages/planner/package.json) |
| Host JS data only | Graph runs in an engine **worker over DuckDB-Wasm**; relations memoised by hash; per-row values reach deck as binary attribute buffers. Host operators reduced to Code, Geocoder, Directions, Chart, tiles | [#802](https://github.com/joby-aviation/noodles.gl/pull/802), [engine.ts](https://github.com/joby-aviation/noodles.gl/blob/main/noodles-editor/src/runtime/engine.ts) |
| Pull-based dirty-flag executor | Planner: analyse → price every legal SQL/CPU/GPU assignment → emit SQL + JS + one fused WGSL kernel. A value drag rebinds without replanning; a structural edit recompiles through the memo. Host operators run in dependency order and reuse output when inputs are identical | [planner README](https://github.com/joby-aviation/noodles.gl/blob/main/packages/planner/README.md), [host-runner.ts](https://github.com/joby-aviation/noodles.gl/blob/main/noodles-editor/src/runtime/host/host-runner.ts) |
| Operators with zod `Field`s | `Operator`/`Field` (zod v4, RxJS `BehaviorSubject`) survive only for host operators. Planner operators declare `PortSpec` (`table`/`layer`/`number`/`value`, value shapes) and a parameter schema where each param is `value` (rebind), `prop` (deck uniform) or `structural` (recompile) | [operators.ts (editor)](https://github.com/joby-aviation/noodles.gl/blob/main/noodles-editor/src/noodles/operators.ts), [operators.ts (planner)](https://github.com/joby-aviation/noodles.gl/blob/main/packages/planner/src/operators.ts) |
| Outputs deckProps | Still: `EngineVis.deckProps` with layer instances plus MapLibre props | [engine.ts](https://github.com/joby-aviation/noodles.gl/blob/main/noodles-editor/src/runtime/engine.ts) |
| — | Projects are `EditorDoc` JSON: nodes with stable ids, names, subnets, bypass/display flags, params as literal / `{expr}` / `{ref}`, edges port to port; `noodles-project.schema.json`; schema 1–23 projects migrate on open | [doc.ts](https://github.com/joby-aviation/noodles.gl/blob/main/packages/planner/src/doc.ts), [#802](https://github.com/joby-aviation/noodles.gl/pull/802) |
| — | Stack: deck `^9.4.1`, luma 9.4, `@xyflow/react ^12.11`, React 19.2, zod 4. Does not use `@luma.gl/graph` | [noodles-editor/package.json](https://github.com/joby-aviation/noodles.gl/blob/main/noodles-editor/package.json) |

Relevance to MDV: not a dependency candidate (private app, deck 9.4, geo-focused operator set). Worth borrowing as **design**: a serialisable document separate from the runtime graph; the three parameter kinds (`value`/`prop`/`structural`) as a declared cost class per parameter, which maps onto "what does changing this control recompute?" in MDV's inspector; and one expression IR with SQL/WGSL/JS backends, which overlaps intraspatial's ADR-0007 expression IR.

## Drawing the graph view

| | `@xyflow/react` (React Flow) | `@deck.gl-community/graph-layers` |
|---|---|---|
| Latest | 13.1.0 (2026-12-10); 13.0.0 2026-11-16 (breaking: split stores replace `useStore`, `getNodeConnections`, parent order no longer required, system colour mode default) | 9.4.10 (`latest`), 10.0.0-alpha.4 (`beta`, deck 10 alpha.3) |
| Peers | React ≥18; MIT | deck.gl + luma; MIT |
| Nodes | Arbitrary React/HTML components, handles per port, a11y descriptions | deck layers (circles, rects, labels, edge decorators) |
| Layout | Bring your own (dagre/elk/d3-dag) | Built-in d3-force, GPU force, d3-dag (Sugiyama, chain collapsing), radial, hive |
| Stated purpose | Node-based UIs and editors | "GPU-powered visualization of large graphs" |
| Maintenance | Active, frequent releases | "semi-maintained"; README says "TBD" |
| Already used by | noodles.gl editor (v12), intraspatial composer (v12) | — |
| Sources | [releases](https://github.com/xyflow/xyflow/releases/tag/%40xyflow%2Freact%4013.0.0), npm | [docs](https://github.com/visgl/deck.gl-community/blob/master/docs/modules/graph-layers/README.md), [d3-dag layout](https://github.com/visgl/deck.gl-community/blob/master/docs/modules/graph-layers/api-reference/layouts/d3-dag-layout.md), npm |

MDV's graph view is a read-only DAG of tens of nodes with an inspector, explanations and contextual controls per node ([#777](https://github.com/Taylor-CCB-Group/MDV/issues/777)): React Flow 13 matches; graph-layers suits large *data* networks (cf. [network-graph.md](../network-graph.md)), not this UI. Start on 13 rather than 12; intraspatial's composer would need the 12 → 13 migration to share node components.

## Follow-ups for intraspatial#83

- §3 "textures and tiled rasters": partly answered by graph texture values and `gpu-raster` (tiled global statistics, residency budgets). Re-check before raising upstream.
- §2 primitive comparison: add `gpu-crossfilter` (filter engine, MDV #433) and `gpu-raster` statistics (zonal/patch stats) to the benchmark list.
- §1 shared device: still blocked on deck 10 for MDV, since luma 9.4.3 has no `attach()`.
