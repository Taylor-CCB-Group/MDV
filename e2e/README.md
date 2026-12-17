# Playwright Tests

Playwright tests live in this directory.

**Guide:** `docs/playwright/guide.md` — quickstart, running tests, writing tests, debugging, troubleshooting.

Reference docs:

- `docs/playwright/architecture.md` — fixtures, project lifecycle, execution policy
- `docs/playwright/writing-tests.md` — how to add and extend tests
- `docs/playwright/history.md` — background and prior failure modes
- `docs/playwright/roadmap.md` — planned work (CI, coverage, speed, playwright-cli)

Directory layout:

- `catalog/`: route-mocked browser tests
- `project/`: backend-backed project tests
- `utils/`: shared helpers and project fixtures
- `test-data/`: checked-in test inputs

## Running against the production image

`docker-compose.ci.yml` builds the Dockerfile's default target, which is the image that gets deployed, and runs the tests against it with Postgres. The app container has no source mount. The Playwright Tests workflow runs the same commands:

```bash
docker compose -f docker-compose.ci.yml build
docker compose -f docker-compose.ci.yml run --rm playwright_test
docker compose -f docker-compose.ci.yml down -v
```

To run part of the suite or another browser, give the command to run instead of the default one:

```bash
docker compose -f docker-compose.ci.yml run --rm playwright_test pnpm run playwright:test-project --project=firefox --reporter=list
```

The stack publishes no ports and keeps its projects in its own volume, so it can run beside a dev stack and never touches your `~/mdv`.

The project fixtures write to `~/mdv` and expect the app to find the project there. In this stack, the `playwright_test` container generates projects from its checkout of `python/`, with the core `mdvtools` dependencies from `uv.lock`, and shares the folder with the app through the `mdv-projects` volume. The app image needs no test code or dev dependencies.
