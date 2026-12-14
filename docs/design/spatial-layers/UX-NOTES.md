# Spatial layers UX notes

Ideas beyond the POC, taking cues from **10x Xenium Explorer** and from MDV’s own
Avivator-style image controls. None of these are decided; they are candidates to try
after the inline-catalog direction lands.

## Patterns from Xenium Explorer that travel well

### Always-on layer catalog

Explorer lists tissue images, cell boundaries, transcripts, and analysis overlays in one
sidebar. Visibility is a checkbox; unused layers stay visible as muted rows. MDV’s POC
adopts that for SpatialData store elements. Worth extending to computed layers and
“suggested” overlays (e.g. density) with the same muted treatment.

### Controls live with the layer

Channel colours, opacity, and point size sit under the layer they affect. Selection is
optional highlight, not a gate to see settings. Prefer expand/collapse over a second pane
unless the control set is very large (multi-channel images may still need a focused
sub-panel, but it should open from the row).

### Feature / gene search as a first-class filter

Explorer’s transcript colouring is driven by a searchable gene list, not buried in a
generic “color by column” dropdown. For MDV points/transcript layers:

- Promote feature search above generic column pickers when the associated table looks like
  a gene panel.
- Remember recent features; support multi-feature colour modes later.

### Legend-driven visibility

Cell-type (or category) legends double as filters: click a class to show/hide. MDV already
has category colour elsewhere; surfacing a compact legend beside spatial shapes/labels
would reduce trips into the layer properties for “hide this type”.

### Overview / navigator

A tissue thumbnail with the current FOV keeps orientation when zoomed in. Candidate for
the SpatialData chart chrome (not the layer dialog), next to scale bar and backend badge.

### Bulk actions

Show all / hide all / show only this type. The POC’s bulk toggles are a start; Explorer
also benefits from “solo” (isolate one layer). MDV groups already have isolate/compositing —
expose a one-click **Solo** on leaf rows that temporarily hides siblings.

## MDV-specific improvements

| Idea | Why |
|---|---|
| **Status chip on greyed rows** | Distinguish “in stack, hidden”, “available, not loaded”, and “load failed” without opening the row. |
| **Lazy expand = lazy load** | Expanding an inactive image row could start the loader so histograms appear when the user cares, without drawing on the canvas until visibility is on. |
| **Keep compositing on the row** | Today’s `CompositingButton` on the list is good; don’t push blend/mask into the nested property block. |
| **Type icons + table badge** | Keep `ElementTableBadge`; add a small type glyph (image / points / shapes / labels) so a long catalog scans. |
| **Sticky section headers** | Spatial elements / MDV data / Computed — sticky while scrolling a tall catalog. |
| **Search filter on the catalog** | Xenium-scale stores have many elements; a filter box above the tree is cheap insurance. |
| **Default seed policy** | Prefer “list all, enable a sensible default set” over “seed one image and hide the rest”. Defaults can still prefer first image + data points visible. |
| **Don’t debounce cosmetic writes** | Same rule as production image channels (`AGENTS.md`): contrast/tone/histogram stay immediate if this UI is wired for real. |

## QuPath / multiplex tropes

Common display patterns from QuPath (and napari/ImageJ): named **channel display presets**
(Settings dropdown), bulk show/hide + Solo, Auto/Reset contrast, digit-key toggles, typed
min/max, grayscale isolate, channel probe strip.

**Shipped:** chart-level `imageChannelPresets` — save/load marker-keyed snapshots (colors,
contrast, visibility, tone) from the image channel list Settings bar. Shared across image
layers on the same chart when omero labels match.

## Competitors for a second look

- **Vitessce** — coordinated views and layer configs as JSON; good for multi-view sync ideas.
- **napari** — layer list with inline opacity/visibility; strong mental model for scientists who already use it.
- **CELLxGENE Explorer** — gene search and embedding ↔ spatial linking.
- **QuPath** — Brightness/Contrast Settings presets; channel viewer; digit toggles.

## Suggested trial order after the POC

1. ~~Inline expand + full greyed catalog~~ — in production (`SpatialLayerDialogComponent`).
2. ~~Feature search, Solo, status chips~~ — in production (points search always on; Solo dialog-local).
3. Tissue navigator in chart chrome.
4. Category legend as visibility filter for shapes/labels.
