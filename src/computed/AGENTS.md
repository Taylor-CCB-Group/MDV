# Computed graph: rules for new work

Direction: `docs/design/computed-columns.md` and the wayfinder map
[Computed graph view and per-unit storage](https://github.com/Taylor-CCB-Group/MDV/issues/777).
MDV's graph is converging with intraspatial's, so new code here should not add MDV-only shapes
that the shared model will have to undo.

- **Ops:** define them with `defineOp`, with zod v4 params and a required integer `version`. Bump
  the version when the same params and inputs would give a different result.
- **No MDV op descriptor type.** intraspatial owns the op descriptor (label, category, help,
  ports, params). Don't add an interim one here; wait for the upstream one and import it.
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
