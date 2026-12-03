- only run `pnpm exec tsgo` when TypeScript files or TS-facing configs changed
- for Python checks in worktrees, prefer the local `venv`:
- tests: `./venv/bin/python -m pytest python/mdvtools/tests -m "not performance"`
- pyright: from `python/`, run `../venv/bin/pyright`
- avoid `as` casts where possible
- prefer follow-up PRs for wider type-system cleanups
- when composing commit messages, avoid words like "enhance" and favour conciseness and clarity
- for any Playwright work, read `docs/playwright/PLAYWRIGHT_AGENT.md` first — it has rules, commands, and prompt templates for agents

## Workspace redesign

On the `docs/workspace-redesign-plan` (PR #719) branch, the workspace redesign is planned and
built in `docs/design/workspace/`. Read `docs/design/workspace/README.md` and
`docs/design/workspace/PLAN.md` before working on it. The prototype is the visual starting
point; durable decisions become ADRs that are superseded rather than silently edited. The
workspace merges to main behind the Workspace preview setting once the preview-off behaviour is
unchanged; making it the default is the v2 release. See "Merging and the v2 release" in
`PLAN.md`.

## Agent skills

### Issue tracker

Issues are tracked in GitHub Issues for this repository. See `.agents/issue-tracker.md`.

### Triage labels

Triage uses the default labels: `needs-triage`, `needs-info`, `ready-for-agent`, `ready-for-human`, and `wontfix`. See `.agents/triage-labels.md`.

### Domain docs

Domain docs are configured as a single-context layout. See `.agents/domain.md`.

### Spatial image channel controls

For the SpatialData chart image layer panel (`ImageLayerPanel`, `ColorChannelComponents` spatial branch, `image_layer_runtime.ts`):

- Contrast limits, tone, and histogram brush must update **immediately** — do not debounce these writes.
- Persistence is MobX `renderStack` entry props (`channels`, `vivLayerProps`) via `useLayerChannelState` / `patchLayer`; the canvas reads those props through the Render Stack Adapter.
- Per-panel zustand (`VivProvider`) is a one-way UI projection only, not a second persistence path.
- If controls lag or the histogram brush fights itself, fix state ownership/wiring (see `docs/spatialdata-vis-integration.md` § Image channel controls). Debouncing here masks design problems.
- Do not bump `renderStackGeneration` on in-place `props` patches (channels, tone, opacity); that recreates `vivPassthrough` and stalls the spatial renderer.

### Spatial performance

- Measure before changing anything. `src/react/spatialdata/perf.ts` is the **only**
  instrumentation mechanism for this path — add a label there rather than a second one.
  It documents each label and what a healthy capture looks like.
- Enable with `localStorage.MDV_SPATIAL_PERF = "1"` and a reload; disable with
  `__disableSpatialPerf()` and a reload. **It is sticky** — it survives reloads and branch
  switches, it warns loudly on every load while set, and a capture taken with a flag someone
  else set last week is how you end up measuring the instrumentation. Turn it off when done.
- A cosmetic prop edit (opacity, colour, stroke) must not reload geometry. If
  `shapes.loadRenderData` appears more than once per element in a capture, something is
  re-entering the render-data effect — usually a fresh array or object identity reaching its
  deps, because the adapter shallow-copies the layer record on every props bump by design.
- Layer configs are mutated **in place** for cosmetic props. Anything that derives from
  `layerInputs.layers` therefore has to be keyed by value, not identity, or it will churn on
  every edit; and anything that hands the canvas *copies* has to keep re-copying, so cache the
  expensive work inside it rather than skipping the whole step.

### Telemetry names

The Grafana dashboards live in a separate operations repository and query the metric, label,
browser measurement and log names listed in `docs/telemetry.md`. Nothing in this repository
catches a mismatch, so when a change renames, removes or relabels one of those names (usually in
`python/mdvtools/telemetry.py`, `python/mdvtools/logging_config.py`,
`src/utils/browserTelemetry.ts` or `src/react/spatialdata/perf.ts`):

- update `docs/telemetry.md` in the same change
- in your final message, list each old and new name and say the stack's dashboards need the
  matching change
