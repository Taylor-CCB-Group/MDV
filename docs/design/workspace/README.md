# Workspace redesign

Start here. This folder contains the plan and evidence for bringing the
[workspace prototype](prototype.html) into MDV: one workspace view containing charts from
several data sources, responsive layout, a docked inspector and one colour-token system.

The prototype is the visual starting point, not a decision on the lasting layout model,
persistence format, project/data lifecycle or final mobile experience.

## Documents

| Document | Purpose |
|---|---|
| [plan.md](plan.md) | Showcase scope, architecture guardrails, implementation sequence, checkpoints and open decisions |
| [research.md](research.md) | Consolidated inventory of current layout, view, chart-chrome and theme code |
| [layout-evaluation.md](layout-evaluation.md) | Layout-lab evidence and the next grid/tiling/hybrid comparison |
| [datasource-model.md](datasource-model.md) | `ProjectData`, derived datasources and the #736 fix |
| [runtime-plan.md](runtime-plan.md) | A workspace runtime without backward compatibility, and the order of work |
| [chartmanager-audit.md](chartmanager-audit.md) | Every use of `ChartManager`, sorted into host context and app-level, and the order of replacing it |
| [prototype.html](prototype.html) | Executable visual reference; open it directly in a browser |
| [ADR 0026](../../adr/0026-preview-one-view-workspace-saved-to-views-v2.md) | Preview boundary, in-memory model and candidate persistence |
| [ADR 0027](../../adr/0027-build-the-workspace-grid-on-the-prototypes-own-engine.md) | In-house engine as the initial baseline behind a replaceable seam |

## Destination

A real-project showcase and the evidence needed to choose the workspace architecture. If the
team agrees with the direction, the next destination is a spec (PRD), ADRs for the durable
decisions and an ordered set of build-slice issues.

## Current status

- **Research completed:** the integration boundary; layout candidates; every current
  view-layout reader and writer; chart chrome, settings and filters; theme and colour
  ownership; two layout bake-off rounds.
- **Agreed direction:** build a real-project showcase behind a browser preview; choose the
  preview path in `project_bootstrap`; reuse current charts through a compatibility adapter;
  do not make `ChartManager` own the new workspace; keep one legacy runtime behind the adapter;
  make preview activation reload-only; leave the pane workspace unchanged.
- **Working choices:** use the in-house grid first because it already hosts real charts;
  deterministically convert pane views into an in-memory workspace model; prioritise desktop
  and responsive laptop/tablet behaviour, with a safe basic phone fallback.
- **Open decisions:** scrolling grid, tiling or hybrid; canonical saved schema and Python
  derivation; how saved views refer to tables, rows and categories; longer-term project/data
  lifecycle, including several samples in one view (owned by the data-layer work); specialised
  inspector panels; filters, theming, undo and rollout.

## Decision history

- ADR 0026 records the preview preference, deterministic pane-view conversion and a candidate
  flat workspace model. Review reopened the durable format, canonical schema, Python
  derivation, row-index highlights, the row-height rule and detailed responsive rules.
- ADR 0027 records the in-house engine as the showcase baseline behind a narrow seam. Its
  gridstack and react-grid-layout findings stand; review reopened scrolling grid versus tiling
  or a hybrid.
- New durable decisions get new ADRs. An accepted ADR is superseded rather than silently
  rewritten. The working plan can be edited while PR #719 is under review.

## Route

1. **Complete:** the Day 0 investigation established the `view_loaded` readiness boundary,
   workspace-session and legacy-chart-adapter ownership, the future project-data seam, and the
   small #706/HMR prerequisite.
2. **Complete:** the bounded first slice in [plan.md](plan.md): real charts mounted through the
   agreed boundary, on the in-house grid, with pane views converted in memory.
3. **In progress:** the workspace frame and card chrome, then the docked inspector, Add chart and
   filter bar (days 2–4 in [plan.md](plan.md)).
4. Run the [layout checkpoint](layout-evaluation.md) with shared Playwright scenarios and human
   trials; choose grid, tiling or hybrid.
5. Agree the canonical schema, Python derivation and durable format; then implement save/reload.
6. Settle chart chrome, inspector, tools, filters, theme, undo and rollout with the showcase
   running.
7. Team verdict, then the PRD and independently pickable build slices.

## Working rules

- Two gates (see "Merging and the v2 release" in [plan.md](plan.md)): the workspace merges to
  `main` behind the preview setting once nothing changes for people who have not opted in, and
  becomes the default only in the v2 release, once the team has tried it and the layout and
  persistence checkpoints are resolved.
- ADR 0030 applies: extract legacy UI into React in place; restyling is a separate change.
- Keep engine details behind the layout seam and find cards in tests by roles and
  `data-chart-id`, not engine classes.
- A workspace session owns view, layout, selection, dirty state and persistence. Reach existing
  chart machinery through the smallest legacy adapter; do not add workspace orchestration to
  `ChartManager`.
- Preserve the chart-hosting findings in [layout-evaluation.md](layout-evaluation.md).
- Keep project names and data from development servers out of this public repository.
- Every implementation must work on the hosted Flask/Docker server. Static-build support is a
  rollout decision and must be settled before the legacy workspace retires.

## Running the lab

- Front end: `pnpm install`, then `pnpm run dev` (Vite on port 5170, or set `PORT=…`).
- Backend: Flask is expected at `http://127.0.0.1:5055`; run it normally, for example in Docker.
- Open a project with `?layoutLab=inhouse` or `?layoutLab=gridstack` in a development build.
- Checks are in `src/react/prototypes/layoutLab/checks/`. Read
  `docs/playwright/guide.md` before Playwright work.
- Use three kinds of private test project: spatial, on the WebGPU backend; a dense
  view (the lab used 23 charts); and a view over three data sources with mixed old pane layouts.
  Never commit their names.

## Out of scope for the showcase

- Catalog-page redesign.
- A full phone workspace beyond a safe basic fallback.
- The desktop app (`mdv_desktop`) and embedding MDV in other pages.

Before changing the workspace, read this file, [plan.md](plan.md), ADRs 0026 and 0027, and open
[prototype.html](prototype.html). Then explain what is agreed, what is only a working baseline
and which checkpoint the proposed work belongs to.
