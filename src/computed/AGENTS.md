# Computed graph: rules for new work

Direction: `docs/design/computed-columns.md` and the wayfinder map
[Computed graph view and per-unit storage](https://github.com/Taylor-CCB-Group/MDV/issues/777).
MDV's graph is converging with intraspatial's, so new code here should not add MDV-only shapes
that the shared model will have to undo.

- **Ops:** zod v4 object params and a required integer `version`. Bump the version when the same
  params and inputs would give a different result.
- **Ops are intraspatial op descriptors.** Make each with `defineOp(descriptor, runtime)`: the
  descriptor (`intraspatial/graph/descriptor`) gives name, version, label, one-line `describe`,
  `category` (`OP_CATEGORIES` where one fits), `help`, and the inputs whose names are fixed, each
  with a label and description; the runtime is MDV's (`run`, `sizeOf`). Don't add an MDV
  descriptor type or fields beside the descriptor's. Param UI metadata goes in zod `.meta()`.
- **Edges for graph data:** when a node uses data another node makes, give it a `node` input to
  that node, with `port` naming a column. `column` and `columns` inputs that name a derived
  datasource are refused when inputs are bound; only a `rows` input may name one, to follow its
  filter. Until port groups land (xinaesthete/intraspatial#98), a variable set of columns from
  one edge is a param (anchor screen's `features`).
- **Host refs for everything else:** stored columns, rows and filters, gates, frames, images
  and regions are `kind`-tagged input refs that only MDV resolves. Keep them free of node ids.
  An `image` ref names only the image source: which channels, at what level and where pixels
  count (acquired area, mask) are the reading node's params, so two nodes can read one image
  differently. A host ref with no region (a frame, an image) is the sample's, in a node
  partitioned by sample.
- **No legacy coupling:** new computed or datasource state goes in `src/computed/` or the
  `ProjectData` model (`docs/design/workspace/datasource-model.md`), never in `ChartManager` or
  legacy charts.
