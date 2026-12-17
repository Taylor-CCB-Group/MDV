- Only run `pnpm exec tsgo` when TypeScript files or TS-facing configs changed.
- Run Python checks from `python/` via `make test` and `make type`.
- Prefer follow-up PRs for wider type-system cleanups.
- Keep commit messages concise and clear; avoid filler words like "enhance".
- Before working in `src/computed/`, read `src/computed/AGENTS.md`.

## Styling (provisional)

Provisional until `docs/design/workspace/plan.md` settles which single source the colour tokens
come from (open questions, "Theme, undo and rollout").

- For new React UI, use Tailwind utilities for layout, spacing and colour, with theme tokens:
  `lab-*` (`bg-lab-surface text-lab-muted border-lab-line`) in the workspace, from
  `src/tailwind-theme.css`. Combine classes with `cn()` from `src/lib/utils.ts`. Outside
  `.lab-root` the `lab-*` utilities have no value unless an ancestor sets the `--lab-*`
  variables, as `src/computed/ui/graphView.css` does.
- Keep CSS files for third-party DOM (React Flow, SlickGrid), legacy non-React charts, and
  selectors utilities can't express.
- Add no new hard-coded colours; use or add a token.
- Don't mass-convert existing CSS. Convert it only in code you're already changing.
- Utilities sit in a cascade layer, so any unlayered legacy rule on the same element beats them,
  whatever its specificity. Check the result in the browser, light and dark.
