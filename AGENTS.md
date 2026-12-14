# APB ProteoBench — agent rules

The closest `AGENTS.md` wins. Explicit user instructions override this file.

## Testing on the Mac and on 39

Local tests on the Mac may use uncommitted changes. 39 is our CI host. Commit and push all required repositories first. Build Docker from those revisions on 39 or in remote CI, verify the digest and source revisions, then deploy that image on 39. Test only inside the deployed image. Never copy local code, builds or images to 39. Record the digest, revisions and workflow with the results.

For Custom entrapment, select `pb_custom_entrapment` without vendor parameters. Compare its `layers.q_value` FDP curve with the original DIA-NN `var.library_q_value` curve. Quantification runs provide no evidence of entrapment coverage.

## Verified commands

| Task | Command |
| --- | --- |
| Synchronize | `uv sync --group dev --group docs` |
| Format | `.venv/bin/ruff format src tests && .venv/bin/ruff check --fix src tests` |
| Lint | `.venv/bin/ruff check src tests` |
| Typecheck | `.venv/bin/pyright` |
| Dependencies | `.venv/bin/deptry .` |
| Tests | `.venv/bin/pytest --cov --cov-branch` |
| Build | `uv build && .venv/bin/twine check dist/*` |
| Full gate | `make check` |

## Architecture

- `api.py` exposes in-memory ProteoBench analysis over canonical `ParsedLevels`; it owns no paths,
  APB2 compilation, FASTA loading, persistence, logging, or CLI behavior.
- `cli/` composes APB2 conversion, FASTA verification, ProteoBench analysis, persistence, and
  presentation through `api.py` only; presentation never reopens a result.
- `integration.py` is the only module translating `ParsedLevels` into calculation inputs or
  attaching calculated outputs.
- `workflow.py` owns the client-side diagnostic and scoring protocols and composes concrete
  calculations explicitly.
- `calculation/` contains no AnnData, MuData, result I/O, logging, or CLI behavior.
- `configuration/` is the inward Pydantic/TOML/SDRF boundary and imports no outer package module; it reads SDRFs only through `apb2.api.SdrfSource`.
- `cli/result_performance.py` and `cli/timings.py` write the CLI's compatibility and timing files
  from completed values; they import neither the CLI application nor its presentation.
- APB2 is an inward dependency through `apb2.api`; APB2 must never import this package.
- Import `ParsedLevels` from `apb2.api` in the public API. Only the CLI may import APB2 compilation,
  quantification-level, and result-I/O operations; only integration may import lower-level result
  types and projection helpers.
- The only permitted APB dependencies are `apb2`, `apb-fasta` and `apb-catalog`. Never import any other
  sibling APB package.
- Keep HYE and HY configuration-driven. Do not add benchmark-name branches or preset catalogues.
- Preserve the tool-owned layout: root `proteobench.provenance.annotation`, `.scoring` and `.entrapment` hold common configuration, beside the record's `schema_version` 4; level `proteobench.result.scoring[quantity_name]` holds each layer's roles and scores, `.result.entrapment["<location>.<key>"]` the entrapment scores, `summary` their headline metrics and `details` the `varm` slots. Sample matching evidence sits in the level's `prolfquapp` record. No `layers` wrapper, `X` score alias or duplicated selection list; keep reversible layer-name escaping. See [result layout](docs/results.md).

## Compatibility policy

- Pre-1.0 breaking API, CLI, and persisted-schema changes are explicitly allowed when they produce a cleaner public design.
- Do not add compatibility aliases, migration facades, or duplicate persistence layouts unless the user explicitly requests them.
- Record breaking changes in `CHANGES.md`, update callers and documentation in the same change, and fail explicitly on unsupported legacy result layouts.

## Code conventions

- Fully annotate every function and method in `src/` and `tests/`, including
  private functions, callbacks, generators, fixtures, and special methods.
- Standard Pyright strict and Ruff are mandatory. Do not create baselines,
  blanket exclusions, file-wide ignores, or unqualified `# type: ignore`.
- Ruff is the sole formatter and linter. Do not add Black, isort, Flake8, mypy,
  or another overlapping formatter/type checker.
- Keep `__init__.py` empty and import from defining modules inside this package. Other anndata_bridge packages import this one only from `apb_proteobench.api`, and it imports them only from theirs. The CLI imports this package only from `apb_proteobench.api` too.
- Use Google-style docstrings for public APIs and the configured 100-character
  line length.

## Dependency rules

### Required

- Declare every imported runtime dependency directly in `[project.dependencies]`.
- Put tests, linting, typing, building, and documentation tools in dependency
  groups; optional user-facing capabilities belong in extras.
- Update `pyproject.toml` and run `make check`; the repository commits no `uv.lock`.

### Recommended

- Prefer the standard library, then an existing direct dependency, then a small,
  maintained, typed dependency.
- Keep source independent of test, build, documentation, and CLI-only packages.

### Forbidden

- Depend on unpinned branches or undeclared transitive dependencies.
- Add parallel manifests, lockfiles, formatters, type checkers, or test runners.
- Silence a dependency or typing defect instead of fixing its source.

## Workflow

1. Preserve unrelated worktree changes.
2. Add or update focused tests with each behavioral change.
3. Run the smallest relevant check while iterating.
4. Run `make check` before handoff and report its actual result.

## Output style

Every reply must follow the output style that `outputStyle` selects in [settings.json](/Users/wolski/.claude/settings.json), currently [Answer-first](/Users/wolski/.claude/output-styles/answer-first.md). Read that file if your harness does not load it. No exceptions for long, investigative or follow-up replies.
