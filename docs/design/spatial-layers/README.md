# Spatial layers UX POC

Standalone prototype for a clearer SpatialData layer dialog: every store element listed
up front, properties nested under each layer row, inactive layers greyed rather than
hidden behind “Add”.

Open the HTML files via a local static server (remote IDEs often cannot use `file://`).
Throwaway mock data.

```bash
python3 -m http.server 8765 --bind 127.0.0.1 --directory docs/design/spatial-layers
# then http://127.0.0.1:8765/prototype.html
#      http://127.0.0.1:8765/prototype-solo-status-search.html
```

## Documents

| Document | Purpose |
|---|---|
| [prototype.html](prototype.html) | v1 — full catalog, inline props, reorder, Proposed vs Current |
| [prototype-solo-status-search.html](prototype-solo-status-search.html) | v2 — Solo, status chips, feature search (+ catalog filter) |
| [UX-NOTES.md](UX-NOTES.md) | Further improvements, including Xenium Explorer–style patterns |

## Goals under test

1. **Inline hierarchy.** Expand a layer in the Spatial elements tree to edit its
   properties there. No bottom “Select a layer to view its properties” pane.
2. **Full catalog.** List every spatial element from the start. Layers that are not
   drawn yet stay in the list, greyed and unloaded, until the user enables them.
3. **Reorder.** Grab the ⋮⋮ handle to drag Spatial elements (same idea as production).
   MDV data stays fixed. List order drives canvas stacking (later rows paint above).
4. **Compare.** Toggle **Proposed** vs **Current** to feel the difference against today’s
   select-then-inspect dialog ([`SpatialLayerDialogComponent`](../../../src/react/components/SpatialLayerDialogComponent.tsx)).

### v2 extras ([prototype-solo-status-search.html](prototype-solo-status-search.html))

5. **Solo.** One-click isolate a layer; Exit solo restores prior visibility.
6. **Status chips.** Distinct `on` / `hidden` / `available` / `loading` / `error` / `solo`.
7. **Feature search.** Transcripts row: searchable gene list + recent chips (Xenium-style).
8. **Catalog filter.** Quick filter box above the tree.

## Previous production pain (pre-inline dialog)

These described the dialog **before** the shipped catalog/inline work below. Still useful
as context for why the prototypes existed:

- Only the first image was seeded into `renderStack`; other elements had to be discovered
  via **Add** (`createDefaultRenderStack` in `render_stack_defaults.ts`). Default seeding
  still prefers a small initial set; the dialog now lists the rest as available rows.
- Appearance controls lived in a separate properties pane gated on `selectedEntryId`.
- Available-but-not-added elements were invisible in the list, so the catalog of the
  store was hard to survey.

## Out of scope for this POC

- Wiring to real `renderStack` / MobX / SpatialData.js loaders.
- Groups or compositing operators (kept as sketches only). Spatial element **reorder**
  via drag handle is in the prototype (MDV data stays fixed above SpatialData).
- Image histogram / Viv channel fidelity (mock channel rows only).

## Production

Shipped in [`SpatialLayerDialogComponent`](../../../src/react/components/SpatialLayerDialogComponent.tsx):
inline properties, greyed available catalog rows, Solo, status chips, catalog filter, and
always-on feature search in the points panel. Prototypes remain the visual reference.
