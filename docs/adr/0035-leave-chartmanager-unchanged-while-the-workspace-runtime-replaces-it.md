# Leave ChartManager unchanged while the workspace runtime replaces it

**Status:** accepted. Applies the merge rule in `docs/design/workspace/plan.md`: the
workspace merges behind the Workspace preview while the preview-off behaviour is unchanged.

## Context

The workspace runtime is replacing `ChartManager` for workspace views, one step at a time
(`docs/design/workspace/runtime-plan.md`). The first step, #843, moved code out of
`ChartManager` into shared functions, and made review-driven fixes to old code: the genome
browser, live queries, and the list of columns a chart needs. Each of those changed, a
little, what the app does with the preview off. Each also brought more review comments,
because a reviewer judging new code also judged the old code it had been moved from.

## Decision

1. **`ChartManager.js` is not edited** for the workspace. Code the runtime needs from it is
   copied into the runtime and typed there, not moved. The two copies may drift; the old one
   goes when the workspace is the default (the v2 release).
2. **Code both runtimes use** (`BaseChart`, the chart classes, `DataStore`, live queries)
   **changes only as a seam whose default keeps the old behaviour**. For example, a chart
   asks `this.host` where it used to ask `window.mdv.chartManager`, and the default host is
   `ChartManager`. A comment or type that describes what the code already does counts too.
3. **A bug found in old code goes to an issue**, not into a workspace PR. In review, "the old
   path does the same; out of scope" is a complete answer.
4. **Workspace code does not import `ChartManager`** beyond the adapters in
   `src/react/workspace/legacy/`, which the architecture guards check.

How the runtime opens views follows from rule 1. With the "Workspace runtime" developer
setting on, `project_bootstrap` gives `ChartManager` a copy of the project's config whose first
view is an empty stand-in, and a view loader that returns that view with no datasources and
no charts (`src/react/workspace/legacy/standInView.ts`). `ChartManager` starts as it always
does: it sets up the datasources on its first view, builds no panes and no charts, and
reports `view_loaded`. The workspace starts then, and the runtime opens the real views. The
bootstrap drops `ChartManager`'s saves while the setting is on: it saves its stand-in once
on opening, by when the runtime may show a real view, so that save would empty the view.

## Considered and rejected

- **An option on `ChartManager` not to open views.** It needs an `if` in its constructor,
  and the one-off datasource setup moved out of `_init` so it can run without a view. Both
  change `ChartManager.js`, against rule 1.
- **`ChartManager` opening each view with its charts removed.** The runtime and
  `ChartManager` then both own the view: empty panes showed, `ChartManager` warned about
  datasources not in its view, and the workspace waited for every chart.

## Consequences

- With the setting off, every file the old path runs matches main, apart from seams that
  keep its behaviour.
- `ChartManager` believes its stand-in is open. Anything that acts on its current view, such
  as its own save, must be kept from doing so while the setting is on.
- A derived table first computed for the runtime's first view misses the one-off datasource
  setup (column offsets, colours synced between datasources), which `ChartManager` ran on
  its stand-in before that table existed.
- Some of #843, merged before these rules, does not follow them, and stays as a known
  exception. `ChartManager._getColumnsRequiredForChart` calls the shared
  `columnsRequiredForChart`, which skips an unknown chart type instead of throwing and passes
  on only column names and saved column queries. `GenomeBrowser.js` waits for its browser
  before colouring tracks, and cleans up a chart removed before its links load; the runtime
  builds genome browsers on these. Both are on main and pass the sweep with the preview off,
  so reverting them would only bring back the old faults. The rules apply from this ADR on.
