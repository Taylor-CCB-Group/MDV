# What intraspatial offers for op descriptors, serialised graphs and the composer

Research for Taylor-CCB-Group/MDV#778 (map: #777). Checked 2026-12-10 against:

- intraspatial `main` at `92cbeda` (released as `intraspatial@0.6.0`);
- intraspatial's local branches, and its open PRs and issues;
- MDV PR #739 (`claude-pjt/distracted-morse-110305` at `6a5af713f`).

Paths of the form `src/…` and `playground/…` are in intraspatial unless they are marked MDV.

**Status key:** **main** = on intraspatial `main`. **branch** = committed on an intraspatial branch, not merged. **local** = on a branch that was never pushed (no remote ref, no PR). **WIP** = uncommitted.

## Answer first

| Question | Answer | Status |
|---|---|---|
| Can MDV reuse `OpType` / `ParamSpec` metadata? | Yes, the metadata types: `ParamSpec`, `OpHelp`, `category` and `Warp`/units helpers are public, from `intraspatial/graph`. `OpType` as a whole is not reusable: it bundles GPU `execute` and shape inference. | main |
| Does `GraphNode.toJSON` match `ComputedNodeSpec`? | Only the four core fields (`id`, `op`, `params`, `inputs`). Their `inputs` value types differ, there is no `fromJSON`, no version and no output declaration, and sources are dropped. It is not an exchange format today. | main |
| Is there a composer that could open an MDV graph? | A React Flow playground with a palette, a KaTeX help tooltip, a param inspector, groups, and reusable defs. It is a private package and has no save/load. It is driven by the op registry and has no external-JSON import. | main (private) |
| Could the wiring DSL be an exchange format? | Possibly later. ADR-0024 is **proposed**, on one unpushed commit, and lacks host-data inputs, which are what MDV nodes are mostly made of. | local |
| Bundles and leases (ADR-0023)? | They are GPU-runtime internals: a named-part `bundle` shape and borrow-tracked leases. They are not relevant to MDV's spec or storage. Beware the number clash with MDV's own ADR-0023 (Icechunk). | main |
| `signal` for `zonalStatsTiled` | **Done** in 0.5.0 (#88). MDV #739 already passes it. #739's design doc is stale on this. | main + #739 |
| Generic OME-Zarr → `TiledRaster` adapter | **Not filed, not done.** Only a display-oriented playground loader and two hand-rolled TIFF adapters in scripts exist. | — |
| Decode a multi-channel chunk once | **Not filed, not done.** No issue, branch or doc mentions it. | — |

## 1. Op descriptors (`src/gpu/graph/op.ts`, `registry.ts`)

| Item | What it is | Ref |
|---|---|---|
| `PortSpec` | `{ name, kind: ShapeKind \| "any", dtype?, bundle?: { name, parts } }` | `op.ts:16-27` |
| `ParamType` | `"number" \| "int" \| "enum" \| "bool"` only. There is **no string**, so column or element pickers do not fit. | `op.ts:29` |
| `ParamSpec` | `name, type, default, min, max, step, options, describe, tags, warp, delta, units` | `op.ts:31-65` |
| `warp` | SuperCollider ControlSpec names: `lin`, `exp`, `amp`, `db`, or a curve number. Helpers `warpMap`/`warpUnmap`/`warpValid` are exported. | `op.ts:46-51`, `src/gpu/graph/warp.ts:15-71`, `index.ts:54-55` |
| `units` | A fixed unit name, or a relative unit (`cells`, `world`) resolved by `UnitResolver`. `convertUnit`/`resolveUnit` are exported. Ops do not convert units yet (ADR-0024 "Not yet"). | `op.ts:58-64`, `index.ts:52-53` |
| `OpHelp` | `{ detail?: string; math?: string }`, where `math` is KaTeX source | `op.ts:69-76` |
| `OpType` | `name, label, describe, category, help, inputs, outputs, params`, plus `inferShapes` (required), `infer{Elements,Basis,Axes,Role,Placement}`, `resident`, `slices`, `execute(ctx, FieldValue[])` and `cpuGolden` | `op.ts:82-163` |
| Registry | A global `Map`. `registerOp` throws on a duplicate. `getOp`, `hasOp`, `listOps`. No versioning. | `registry.ts:6-28` |
| Package surface | `intraspatial/graph` re-exports all of the above, and the root re-exports `./gpu/graph`. | `package.json` `exports["./graph"]`, `src/index.ts:7`, `src/gpu/graph/index.ts:42-55` |

Coverage of the metadata on `main`:

- `category:` appears 39 times in `src/` (Springs 14, Dance forces 5, Statistics 4, Manifold 4, Filter 4, Regions 3, Channels 3, Spatial & TDA 2).
- `help:` appears 31 times.
- `units: "…"` appears 11 times.
- Most core ops get their category and help from the UI-side map instead (`playground/src/opMeta.ts:8-50` `OP_CATEGORY`, `:66-129` `OP_HELP`). `specs.ts:31` prefers the op's own value.

**For MDV:**

- `ComputedOp` (MDV `src/computed/ops.ts:30-39`) has `id`, `version`, a zod `params` schema, and `run` per runtime. It has no UI metadata yet, while MDV's design doc (MDV `docs/design/computed-columns.md` §"Params belong to the op") wants `ParamSpec`-style metadata.
- MDV could adopt the following directly, as optional fields beside the zod schema:
  - `ParamSpec` (minus `name`, which is the zod key);
  - `OpHelp`;
  - `category`;
  - `warpMap`/`warpUnmap`.
- MDV PR #739 does not import any of these today: its exp-warp slider is hand-written (MDV `src/computed/ui/patchGridControls.tsx:10`).
- What does not carry over:
  - `OpType.execute`/`inferShapes`, because they are GPU field-typed;
  - `ParamType`'s lack of string or column types.

## 2. Serialised graph vs `ComputedNodeSpec`

| Aspect | intraspatial `GraphNode` / `toJSON` | MDV `ComputedNodeSpec` (#739) |
|---|---|---|
| Ref | `src/gpu/graph/graph.ts:31-57`, `:276-287` | MDV `src/computed/computedSpec.ts:102-119` |
| Container | `{ nodes: [...] }`, unversioned | `{ schemaVersion, nodes }`. A newer version is refused (`:121-133`, `:269-284`). |
| Node ids | Generated, `${op}#${seq}` (`graph.ts:79-81`), so they are unstable across builds. Canvas and DSL ids are the React Flow ids. | Stable, user-meaningful, and unique per project |
| `op` | Registry name | Registry name, plus **`opVersion`** |
| `params` | `Record<string, unknown>` | Same; validated by the op's zod schema |
| `inputs` | `Record<port, { node, port }>`: node edges only (`graph.ts:26-37`) | `Record<port, InputRef>`: `node` (`port` optional) **or** `column`, `columns`, `rows`, `domain`, `frame`, `raster`, `regions` references (`computedSpec.ts:32-65`) |
| Data sources | `source` nodes carry a host `FieldValue`, **not serialised** (`graph.ts:38-39`, `:276-277`) | Every non-node input is a by-reference address. That address is the whole point. |
| Output | Not stored. It comes from `inferShapes` at build time. | `output`: `columns`, `datasource`, `value` or `element`, declared before running |
| Other | Inferred `outBases`/`outAxes`/`outRoles`/`outPlacements` are runtime only, not in JSON. `stableKey` is for feedback. | `label`, `live.filters`, `materialised` |
| Deserialise | **None**: there is no `Graph.fromJSON` anywhere in `src/` or `playground/src/` on main | `parseComputedGraph` |
| Content key | `memo.ts:1-10`: hash of op, `stableJSON(params)` and input keys. Sources are keyed by bytes or identity (`:75`). | `nodeKey`/`contentKeys` (`computedSpec.ts:337-372`): the same rule plus `opVersion`, with recipe-by-digest |

**For MDV:**

- The claim in MDV's design doc (around line 65) that "the shape matches intraspatial's serialised `GraphNode`" holds only for the four field names.
- MDV's spec is strictly richer. intraspatial has no versioning, no by-reference inputs and no loader, so there is nothing on the intraspatial side to align *to*.
- The memo-key rule is already borrowed, and adds `opVersion`.
- If interchange matters, the direction is intraspatial gaining a host-input node kind and a versioned JSON. That is ADR-0024's "host-data inputs", and it is not built.

## 3. The React Flow composer (`playground/`)

| Feature | What exists | Ref |
|---|---|---|
| Package | `intraspatial-playground`, **`private: true`**, not published | `playground/package.json:2-3` |
| Node metadata | `NodeSpec` unifies registry ops and playground-only "source generators" | `playground/src/specs.ts:9-74`, `sources.ts` |
| Palette | Grouped by `category` in `CATEGORY_ORDER`, plus a `/` command palette | `opMeta.ts:53-63`, `CommandPalette.tsx` |
| Help tooltip | Label, category, describe, `help.detail` and KaTeX `help.math`, with port names | `HelpTooltip.tsx:9-35`, `Math.tsx:7-17` |
| Param inspector | `bool` → checkbox, `enum` → select, number → slider only when both `min` and `max` are set. **It ignores `warp` and `units`**, so sliders are linear. | `App.tsx:1087-1133` |
| Port/value inspector | Hovering a port shows the last value: shape, dtype and bundle parts | `App.tsx:159-175`, `PortHover.tsx` |
| Groups (subnets) | Explicit Input/Output interface nodes. No edge crosses scopes. Flattened by `resolveSource`. | `grouping.ts:1-15` |
| Defs (reusable subgraphs) | `SubgraphDef { name, label, nodes, edges }` in a `DefLibrary`. Instances are live-linked and expanded per instance before the build. | `subgraphs.ts:1-50`, `buildGraph.ts:37-50` |
| Canvas → IR | `buildGraph(nodes, edges, defs)` → `Graph` | `buildGraph.ts` |
| Save / load | **None on main.** Examples are hand-built React Flow arrays in code (`examples.ts:15-31`). The defs comment says "serialised with the graph", but nothing serialises it. A re-run signature uses `JSON.stringify` only for change detection (`App.tsx:603-613`). | — |
| SpatialData table source | A store panel and table registry for loading a SpatialData table as a composer source. It notes `ParamType` has no string, so the URL lives in the sidebar, and sources are sync, so loads happen outside the graph. | WIP (uncommitted, on `claude/composer-spatialdata-source`, which has no commits past an older main) |

**For MDV:**

- The composer cannot open an MDV graph without three additions: a JSON import, host-input nodes for MDV's `InputRef` kinds, and MDV ops registered as `OpType`s.
- The last of those means giving MDV ops `inferShapes`/`execute` over `FieldValue`, which they do not have.
- MDV's own UI should copy the patterns rather than the code. Worth copying:
  - the category palette;
  - KaTeX help;
  - "slider only with both bounds";
  - port hover with the last value;
  - groups whose interface nodes keep edges within one scope.
- MDV's inspector should honour `warp`/`units`, which intraspatial's does not.

## 4. Wiring DSL (ADR-0024): local only

- **Where:** a single commit, `405583c` (2026-12-01), on `claude-pjt/dsl-revival-85faf5`. It is **not pushed** (there is no `dsl` head on origin) and has no PR. Its base `a25a533` (#57) is 10 commits behind `main`.
- **ADR:** `docs/decisions/0024-graph-wiring-language.md`, status **proposed**. It amends ADR-0007.
- **Code:**
  - `src/dsl/{lexer,parse,print,doc}.ts`, 856 lines, with no dependencies;
  - `playground/src/dslCanvas.ts` and `GraphTextPanel.tsx`;
  - the six examples rewritten as text, with a round-trip test.

| Property | Detail | Ref (`405583c`) |
|---|---|---|
| Round-trips with | The canvas document (ops, groups, defs, instances, interface ports), not the flat `Graph` | ADR-0024 table, row 1 |
| Document model | `GraphDoc { defs, body: Stmt[], sink }`. `OpStmt { id, op, params, inputs: Record<port, PortRef> }`. `PortRef` = node port, or an enclosing-scope input. | `src/dsl/doc.ts` |
| Catalog seam | `Catalog = (op) => { inputs, outputs, params: {name, default}[] }`. The parser uses it to tell inputs from params, and the printer uses it to drop defaults. | `src/dsl/doc.ts` |
| Canonical form | One statement per node, producers first, defaults dropped, nested calls hoisted. Text → canvas → text is a fixpoint. | ADR-0024 table, last row |
| Layout | Not in the text. Auto-layout, and surviving ids keep their positions. | ADR-0024 |
| Not yet | Host-data inputs (`input cells: points`), a DSL node on the canvas, units in params, and an `intraspatial/dsl` export | ADR-0024 "Not yet" |

**As an exchange format for MDV:**

- In its favour:
  - the core is pure TypeScript with a pluggable `Catalog`;
  - ADR-0024 says MDV "can emit text and parse it against [its] own `Catalog`".
- Against it:
  - MDV nodes are mostly host-data inputs (columns, rasters, regions, frames), which the language cannot express yet;
  - it drops `opVersion`, `output`, `live` and `materialised`;
  - it is unpushed and unexported.
- Realistic use: a **read-only rendering** of an MDV graph, for a methods section or "Copy spec", once host inputs exist. MDV's JSON stays the stored form.

## 5. Bundles and leases (intraspatial ADR-0023): accepted, on main

`docs/decisions/0023-composite-values-and-borrowed-leases.md` was accepted on 2026-10-07. It makes four changes to the GPU runtime:

- **`bundle` shape:** a `bundle` shape kind with named parts, typed nominally by `name` (`:31-50`).
- **Borrowed leases:** extract ops borrow the part's `ResidentBuffer`. The executor records borrow edges, so a lender is not released while it has live borrowers (`:52-74`).
- **Typed factories:** per-bundle-type `extractOp`/`combineOp` factories keep ports static (`:94-106`).
- **Ports name their parts:** `PortSpec.bundle` names the parts statically, for the palette and tooltips (`:108-113`, `op.ts:22-26`).

**For MDV:**

- These are runtime internals of intraspatial's GPU executor, which MDV uses only *inside* GPU ops (MDV design doc, around line 226). They do not touch MDV's spec, keys or storage.
- The one transferable idea: a port that carries several things that must travel together should be one named value, not sibling ports. Compare MDV's `output.kind: "element"`, which pairs geometry with its table.
- **Name clash:**
  - **ADR-0023 in MDV** is the Icechunk write path, referenced by `materialised` (MDV `computedSpec.ts:114`).
  - **ADR-0023 in intraspatial** is this ADR.
  - **ADR-0024 in each repo** is also different: in MDV it relates to Icechunk, and in intraspatial it is the DSL.
  - Qualify them by repo in cross-references.

## 6. The upstream items #739 proposed

| Item | State | Evidence |
|---|---|---|
| `signal` option for `zonalStatsTiled` | **Done**, shipped in `intraspatial@0.5.0`. MDV #739 depends on `^0.6.0` and already passes `signal: ctx.signal`. | intraspatial `ab66b99` (#88, 2026-12-08); `src/gpu/spatial/zonalTiled.ts:92-94`, `:149-164`; `CHANGELOG.md` 0.5.0. `Loader.getChunk` also takes `{ signal }`. MDV `src/computed/ops/zonalStats.ts:163` at `6a5af713f`. |
| Generic OME-Zarr → `TiledRaster` adapter in `intraspatial/datasource` | **Not filed, not done.** | `TiledRaster` is `{ ms, loader, cache? }` (`zonalTiled.ts:46-51`). No implementation in `src/`. `playground/src/datasource/spatialDataLoader.ts` is display-only: at most 4 channels (`:219`), values normalised to [0,1] (`:231`), demo placement, and private package. `scripts/zonal-simba-parity.ts:37` and `scripts/patch-grid-simba-parity.ts:127` each hand-roll a TIFF `tiffRaster`. MDV #739's `src/computed/raster/pixelSourceRaster.ts` is the candidate to upstream. No issue in `gh issue list -R xinaesthete/intraspatial`. |
| Decode a multi-channel chunk once for all channels | **Not filed, not done.** | No issue, branch, commit message or doc on intraspatial matches. `ZonalTiledChannel` takes one `source: TiledRaster` per channel (`zonalTiled.ts:53-59`). MDV's adapter calls `getTile` once per channel (`pixelSourceRaster.ts:102-113` at `6a5af713f`), so a `[c,y,x]` chunk is decoded once per channel. The fix spans zarrextra's `getTile` and the adapter, and could also need a multi-lane `TiledRaster` option. |

MDV #739's own doc is **stale** on the first item:

- `docs/design/computed-columns.md:868` says "`zonalStatsTiled` takes no signal".
- `:894-895` lists it as still to do upstream.

## 7. Other open intraspatial work that bears on this

| Ref | Relevance |
|---|---|
| intraspatial#83 (open) | Review luma.gl 10 `@luma.gl/graph` (`GPUCommandGraph`, named-port operations) against intraspatial's `graph.ts`/`memo.ts`/`executor.ts`, and the shared device. It could change what "intraspatial's graph" means as an execution layer. |
| intraspatial#46 (open) | Packaging: `sideEffects`, documented deep imports. MDV deep-imports `intraspatial/gpu/spatial/zonalTiled`. |
| intraspatial#54 (open) | Review of plans in docs that aren't implemented, which covers ADR-0007's expression IR, still only proposed. |
| intraspatial#81 (open PR) | Patch-grid playground page (prototype). This is the composer page nearest to MDV's patch-stats panel. |
| intraspatial#94 (open PR) | Changesets "Version packages" bot PR. Nothing beyond 0.6.0 is pending in it that affects this. |

## Suggested follow-ups (for the map, not decided here)

1. Give MDV's `ComputedOp` optional `ui: { params: Partial<ParamSpec>[], help?: OpHelp, category? }`, typed from `intraspatial/graph`, and use `warpMap` in MDV's param controls.
2. File the OME-Zarr → `TiledRaster` adapter upstream, seeded from MDV's `pixelSourceRaster.ts`, together with the decode-once question. The latter may belong in zarrextra.
3. Fix the stale `signal` lines in MDV's `computed-columns.md`.
4. Treat interchange with the composer and the DSL as deferred. It needs intraspatial host-input nodes plus a versioned JSON or `fromJSON`, none of which exists.
