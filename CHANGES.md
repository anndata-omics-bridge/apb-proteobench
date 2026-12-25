# Changes

## 0.2.1

- Add `--infer-proteins` to `run quant` for Prozor protein assignments and a separate inference timing. Species, contaminants and scores still follow `--proteins`.

- `run entrapment` scores FragPipe 25 (FragDIA) by its global precursor q-value. Requires the matching `q_value` entry in apb-catalog's `proteobench` set.

- `run entrapment` leaves out precursors the vendor marks as decoys, as ProteoBench does. A FragPipe result that also reports its decoys was refused, because decoy peptides are not in the entrapment FASTA.

- Sort species before averaging so repeat submissions produce identical floating-point metrics.

- Paired FDP now compares best ranks within each modified peptide pair and precursor charge. Equal q-values still share a rank.

- Added `dia_astral_lowinput` and `dia_timstof_lowinput` for twelve-run HYE scoring. The archived HY module remains available as `dia_singlecell`.

- `run entrapment --software pb_custom_entrapment` scores Custom tables without search parameters. Requires the corresponding APB2 rule and apb-catalog q-value mapping.

## 2026-12-12

- **Breaking:** apb-catalog merges `proteobench_entrapment_alpha`, `proteobench_fasta_alpha` and `proteobench_vendor_alpha` into one set, `proteobench`. Entrapment reads its `q_value` and `library_q_value`; `--proteins matched` reads `matched_organisms`, `matched_contaminant` and `matched_proteins`, `--proteins vendor` their `vendor_` counterparts plus `marked_contaminant`; both read `decoy`. The catalog snapshot sits under `metadata["catalog"]["proteobench"]`
- Requires apb-catalog with the `proteobench` set

## 2026-12-09

- The dependency is `apb2[duckdb]`: apb2 0.1.4 made DuckDB an extra, so `pip install apb-proteobench` left `.duckdb` targets failing with "DuckDB result I/O requires pip install 'apb2[duckdb]'"

## 2026-12-08

- **Breaking:** scoring reads every column through apb-catalog: `--proteins matched` the set `proteobench_fasta_alpha`, `--proteins vendor` the set `proteobench_vendor_alpha`, both with the keys `organisms`, `contaminant_fasta`, `decoy` and `proteins`; the vendor set adds `contaminant_vendor`. No column role and no fixed column name is read, so FragPipe, PEAKS and i2MassChroQ results, whose rules lost `protein_assignment` in apb2 `68d4d51`, score again
- **Breaking:** `--proteins matched` no longer adds the vendor's own contaminant mark (`apb_Contaminant`); contaminants come from the FASTA alone. `--proteins vendor` keeps it
- **Breaking:** the reported proteins are the set's `proteins`: the FASTA proteins containing the peptide for `matched`, the vendor's protein list for `vendor` (DIA-NN `Protein_Ids`, not `Protein_Group`). `column_roles.Proteins` follows, and the ProteoBot `id` and `intermediate_hash` change with them
- A software that marks no decoys has no `decoy` row; its features are not decoys
- The chosen set's snapshot is stored under the root `catalog` record
- Requires apb-catalog with `proteobench_fasta_alpha` and `proteobench_vendor_alpha`
- The files the CLI writes, `scores.json`, `result_performance.csv`, the ProteoBot JSON and the timing files, get the mode `open()` gives under the umask instead of `mkstemp`'s owner-only `0600`, so a file server running as another user reads them

## 2026-11-21, release 0.2.0

- Releases every change below since 0.1.1, among them breaking ones: ProteoBench record schema 4, generic names for the plasma metrics, `--contaminants` and `--proteins` choices, the module key `abundance_normalization`
- `--params` repeats, for tools that write two parameter files (quantms, MetaMorpheus)
- Requires apb2 0.1.3, apb-catalog 0.1.5 and apb-fasta 0.1.2

## 2026-11-15

- **Breaking:** ProteoBench's plasma metrics get generic names, since every quantitative module computes them: `*_abs_log2_fc_error_spike_ins_global` and `_eq_species` become `*_abs_epsilon_changed_global` and `_eq_species`, `nr_quantified_spike_ins` becomes `nr_quantified_changed`, and `dynamic_range_human_plasma_A`, `_B`, `_mean` become `dynamic_range_HUMAN_A`, `_B` and `dynamic_range_HUMAN`. The duplicates `*_abs_log2_fc_error_spike_ins` and `*_abs_epsilon_human_plasma` are gone; `*_abs_epsilon_HUMAN` carries the latter. `ProteoBenchScores` follows: `median_abs_epsilon_changed_global`, `nr_quantified_changed`, `dynamic_range_HUMAN`, and `median_abs_epsilon_HUMAN`, which is null rather than 0.0 when no HUMAN feature passes the default cutoff. The `--scores` document and the `--result-performance` ProteoBot datapoint carry the new keys. Scoring method `proteobench-compatible` becomes version 3; results scored before keep the old keys until rescored. The name map is in `docs/compatibility.md`
- Dynamic range is now scored for every module species, as `dynamic_range_<SPECIES>_A`, `_B` and their mean `dynamic_range_<SPECIES>`, not for HUMAN only
- The changed species are all but the one whose expected ratio is closest to 1:1, the species `roc_auc` already treats as unchanged, instead of all but HUMAN; that species is HUMAN in every packaged module, so values are unchanged

## 2026-11-09

- Scoring reads apb-fasta's species and contaminants through apb-catalog 0.33's `fasta_peptides_alpha` set, not `varm["fasta_validation"]` by name; a result that does not record apb-fasta's peptide verification is refused as before

## 2026-11-08

- **Breaking:** apb-catalog 0.32 names its sets `abundance_alpha` and `proteobench_entrapment_alpha`; the catalogue snapshots sit under `metadata["catalog"]["abundance_alpha"]` and `["proteobench_entrapment_alpha"]`
- Entrapment scores every key the catalog offers: a catalog now composes only the sets named, so no `apb` key needs filtering out

## 2026-11-02

- **Breaking:** apb-catalog asks by key. Entrapment scores are named `<location>.<key>`, since `q_value` now names both the per-run layer and the experiment-wide `var` column (apb-catalog's former `global_q_value`): `layers.q_value`, `var.q_value`, `var.library_q_value`, in `result.entrapment`, the `summary` layers, `--scores` and the provenance's `q_values` (was `kinds`)
- A module's `abundance_normalization` selects apb-catalog's `abundance` key: `intensity` for `none`, `normalized_intensity` for `run_setting`

## 2026-10-26

- **Breaking:** APB2's level `ion` is now `peptidoform_ion`. Module settings, `--level` and `QuantificationLevel` take the new name; the packaged module TOMLs say `level = "peptidoform_ion"` and are re-pinned

## 2026-10-23

- Entrapment scoring takes q-value kinds from both `catalog.layer` and `catalog.var`: a kind stored per run is scored from its best value across runs, one stored per precursor (DIA-NN's library and global q-values, Spectronaut 21's library q-value) from that value.

## 2026-10-22

- **Breaking:** the module `[general]` key `abundance_normalisation` becomes `abundance_normalization`, and so does the level summary entry of that name, as apb-catalog's `abundance` qualifier becomes `normalization` (vocabulary 0.8). `ModuleGeneral` ignores unknown keys, so a TOML still spelling `abundance_normalisation` scores the primary layer without the summary entry. `dia_plasma` follows; its submission settings name the new key, so its ProteoBot `id` and `intermediate_hash` change. Results scored before keep the old entry until rescored.

## 2026-10-21

- Module TOMLs take `[general] abundance_normalisation` (`none` or `run_setting`, APB only). The module then scores the level's `intensity` layer with that normalisation, which apb-catalog's `abundance` set names per software; where the set names none, or cannot say, the primary layer is scored and the level summary entry `abundance_normalisation` needs attention. The catalogue snapshot is stored under `metadata["catalog"]["abundance"]`. `--layer X` means the module's layer; a named `--layer` still overrides.
- `dia_plasma` sets `abundance_normalisation = "none"`: `--layer X` now scores DIA-NN's `Precursor_Quantity`, as ProteoBench's plasma module does, without `--layer Precursor_Quantity`. Its submission settings, and so its ProteoBot `id` and `intermediate_hash`, now include the key; modules without it hash as before.
- The CLI and tests build compilers with apb2's `ParseRuleCompiler.detect(...)`, which replaces the `ParseRuleCompiler(...)` constructor.
- ProteoBot datapoints read `ident_fdr_psm`, `ident_fdr_peptide` and `ident_fdr_protein` as the numbers apb2 now stores, and the unwrapping of apb2's former `{"value": x}` objects is gone. The datapoint values are unchanged.

## 2026-10-20

- **Breaking:** `--contaminants apb-fasta|vendor` becomes `--proteins matched|vendor`, and `ProteoBenchAnalyzer` `contaminants` becomes `proteins`. `vendor` now decides species as well as contaminants from the proteins the vendor reports, which apb-fasta resolves in the FASTA (`reported_member_organisms`, `reported_members_contaminant`), as ProteoBench decides them without its `mapper.csv`. Provenance and submission settings record `proteins`.
- **Breaking:** module TOMLs no longer take `[general] contaminant_flag`, and `--protein-group-separator` is gone: apb2 writes every protein list `;`-separated.

## 2026-10-19

- `run quant` and `benchmark` accept `--contaminants apb-fasta|vendor`, and `ProteoBenchAnalyzer` `contaminants`. `apb-fasta`, the default, keeps FASTA-matched contaminants; `vendor` marks features whose protein IDs (apb2's `fasta_accessions` column) contain the module's `contaminant_flag`, as ProteoBench does. Both add `apb_Contaminant`. Scoring provenance and the ProteoBot submission settings record the choice, so the submission hash changes.
- **Breaking:** module TOMLs require `[general] contaminant_flag`; every packaged quantitative module sets `"Cont_"`, ProteoBench's value.

## 2026-10-08

- **Breaking:** the `proteobench` record has `schema_version` 4 at the root. Level scores move to `result.scoring` and `result.entrapment`, with a `summary` per layer and q-value kind and `details` naming the `varm` slots; nested schema versions and `diagnostics` strings are gone, and entrapment scores store NaN as null.
- **Breaking:** `--il-equivalent` is gone: apb-fasta now always accepts a peptide's other I/L spelling when its exact spelling misses, and exactly matched peptides keep exactly their proteins.
- Scoring drops the decoys apb2 marks `apb_Decoy` (the `decoys` mask was all false), and counts as contaminants the features apb2 marks `apb_Contaminant` besides apb-fasta's FASTA contaminants, so contaminants that MaxQuant and others add themselves, absent from the FASTA, are excluded too. A result without the two apb2 columns is refused.

## 2026-10-05

- `uv.lock` is no longer committed: `make sync` and CI resolve the environment from `pyproject.toml`, `make check` drops `uv lock --check`, CI caches by `pyproject.toml`, and the dev group pins `ruff==0.16.10` and `pyright==1.1.414` so lint and type results stay stable.
- README shows the Zenodo DOI badge, linking the concept DOI that resolves to the latest archived release, and the PyPI version badge.
- 0.1.1: `CITATION.cff` records the author's ORCID, so the Zenodo archive of each GitHub release carries complete citation metadata and a DOI. The README names `apb-catalog` among the declared APB dependencies. CI checks out the 0.1.1 siblings and protein-fasta 0.3.1.
- PyPI release setup: `.github/workflows/publish.yml` builds and checks the distributions, then publishes to PyPI through trusted publishing for a published GitHub release tagged `v<version>`; a manual run only builds and checks. README links point at the documentation site so they resolve on PyPI, README gains an installation section, and `pyproject.toml` adds keywords and classifiers.

## 2026-10-04

- `run quant`, `run entrapment` and `benchmark` accept `--scores PATH`, writing the ProteoBench datapoint JSON in the layout of the upstream datapoints, one per q-value kind for entrapment, so APB scores can be compared with ProteoBench's.
- The CLI imports the package only through `api.py`: it moves to `apb_proteobench.cli.app` (console script unchanged) with its presentation, timing and result-performance writers beside it in `cli/`. `ProteoBenchAnalysisResult.submission(layer_name)` returns the submission content the CLI used to assemble from internals; `api.py` exports `LoadedModule` and `SubmissionContent`.
- `api.py` exports `load_module`. `ProteoBenchAnalyzer`, `EntrapmentAnalyzer` and `load_module` drop the `/` and `*` signature markers; every call that worked before still works.
- **Breaking:** apb-proteobench reads FASTA only through apb-fasta and no longer depends on protein-fasta. `EntrapmentAnalyzer(module, fasta)` takes the `FastaAnnotator` of the entrapment FASTA and derives its pairs, so `fasta_pairs` stays internal; the CLI reads FASTA with `FastaAnnotator.read`. The entrapment module drops `mapping_file`, which only located ProteoBench's pair file, from its settings, provenance and packaged TOML, and `run entrapment`'s `load_module` timing now measures module loading. `api.py` exports `load_packaged_module` and `load_packaged_entrapment_module`, which build both analyzers from packaged modules. `available_modules()` and `packaged_module_names()` are gone; the configuration guide's tables list the modules, and the API guide no longer offers `analyze_level()` as a second, lower-level path.

## 2026-10-03

- **Breaking:** `run entrapment` drops `--pairs`: labels and pairs come from the entrapment FASTA, which reproduces ProteoBench's pair file exactly (see [compatibility](docs/compatibility.md)). `fasta_pairs(proteins)` replaces `read_pairs(path)`; `pair` becomes text, the unmodified pair index plus each modification site. The FASTA argument of `run quant` and `run entrapment` may be a protein-fasta database Parquet file.
- Sample annotation runs through `apb2.api.AnnotationCompiler(unmatched="error")` with the module samples as a prolfquapp table keyed by `raw_file`. The annotated obs gains `sample_name` and `condition`, no longer a duplicate `raw_file`; APB2's per-level annotation report moves from the `proteobench` to the `prolfquapp` metadata section, and the module record stays under `proteobench.provenance.annotation`.
- **Breaking:** `ProteoBenchAnalyzer(layers=...)` takes abundance layer names; `None`, the default, scores every abundance layer. `selection=` and `ProteoBenchAnalysisResult.selection` are gone, and scoring provenance records `layers` instead of `selection_mode`. apb2 is imported only through `apb2.api`.
- Use APB2 abundance selections and typed var roles; missing abundance roles fail instead of selecting primary.

## Unreleased

- `entrapment_dia_astral` ships an SDRF for its three HeLa runs; the TOML names it with `sdrf`, and `EntrapmentModuleSettings` records `sdrf` and `sdrf_sha256`, so entrapment provenance identifies it.

- **Breaking:** species and contaminants come from apb-fasta's per-feature FASTA matches (`varm["fasta_validation"]`: `fasta_matching_organisms`, `fasta_matches_contaminant`) instead of the `protein_assignment` column mapped through ProteoBench's `mapper.csv`. Scoring therefore requires peptide verification and fails without it. Deleted `mapper.csv`, `map_reported_proteins` and the level record `protein_mapping`, whose remaining `species_mapper` duplicated the root configuration. The ProteoBot content hash drops the mapper checksum and moves to version 2.

- **Breaking:** `run` is now `apb-proteobench run quant`, with unchanged options; `apb-proteobench run entrapment` scores ProteoBench's entrapment module (`entrapment_dia_astral`) from vendor files, a FASTA and ProteoBench's pair file. `EntrapmentAnalyzer` and `EntrapmentAnalysisResult` are the in-memory API; `load_packaged_entrapment_module` and `read_pairs` load the module and pair file. Each precursor q-value kind that apb-catalog's `proteobench_entrapment` set offers is scored (DIA-NN `q_value`, `library_q_value`, `global_q_value`). Ported from ProteoBench `1147290`; equal q-values share a rank, which differs from ProteoBench only for tied entrapment/target pairs. apb-catalog becomes a dependency.

- Documented the remaining differences from ProteoBench in `docs/compatibility.md`: feature exclusion by the `protein_assignment` column rather than ProteoBench's per-tool `Proteins` column, and the caller-chosen scored layer, with the plasma measurements.

- **Breaking:** `run` and `benchmark` score one abundance layer: `--layer NAME`, default `X` for the APB primary layer. `--x` is removed, and the CLI no longer scores every abundance layer by default; the Python API's `ALL_ABUNDANCE_LAYERS` still does. `--result-performance` therefore needs no extra selector, and exit status 2 for conflicting layer options is gone.

- Every quantitative module's scores now include ProteoBench's plasma metrics, ported from `QuantDatapointPYE` at v0.18.0 with unchanged key names and formulas: spike-in error, per-species and spike-in counts, HUMAN dynamic range and HUMAN error per cutoff, plus four top-level projections. Spike-ins are all species other than HUMAN. Compatibility version moves to 0.18.0 (`cd2a8f00`), whose HYE scoring equals 0.17.0; scoring method `proteobench-compatible` becomes version 2. `ScoreConfig` requires the module `species`. Across 198 corpus intermediates the new metrics equal upstream within 3e-15 relative.

- `dia_plasma` is now a supported module: a TOML plus SDRF for the 12 timsTOF runs of PYE9 (Distler et al. 2025), `max_nr_observed = 12`, the HYE FASTA, and the Custom-format run names as aliases.

- `benchmark` and `run --module` accept a packaged module name such as `dda_qexactive`; a value ending in `.toml` is still read as a module TOML path.

- **Breaking:** a module is now a TOML plus the SDRF-Proteomics table it names (`sdrf = "…"`). The SDRF owns the sample design and species quantities; expected A/B ratios are computed from `characteristics[spiked compound]` quantities. The TOML replaces `species_expected_ratio`/`species_mapper` with `[species.<NAME>]` (`organism`, `suffix`, `color`) and `[[samples]]` with SDRF rows plus `[run_aliases]`. `SampleSettings.raw_file_alias` becomes the list `raw_file_aliases`. Provenance `source` gains `sdrf` (name, checksum) and format `proteobench-module-toml-sdrf`. Resolved settings, matching and scores of all eight packaged modules are unchanged, except `dda_peptidoform`, whose `raw_file` is now the QExactive raw-file name; its former `abundance_*` identifiers remain aliases. sdrf-pipelines joins the dev group to validate the packaged SDRFs.

- **Breaking:** ProteoBot export now names its JSON and dataset with a versioned SHA-256 content hash of the selected abundance layer and scoring inputs. Historical SHA-1 submissions are not matched by the new identity. Scoring no longer computes or persists an upload hash; the optional bundle writer owns it. Species mean and median reductions use Polars while condition reductions remain NumPy.

- **Breaking:** `run` uses one `--software` parameter-grammar hint; removed `--params-software`. APB2 restricts result recognition to the hinted vendor and its declared quantification software (including FragPipe → DIA-NN), or recognizes all vendors when no hint is supplied. Scoring and compatibility exports are unchanged.

- `run --timings-dir DIR` optionally publishes three independent version-1 tool-timing JSON files for in-process APB2 conversion, FASTA verification, and ProteoBench benchmarking. Existing timing targets are refused before conversion; scored results and compatibility exports are unchanged.

- **Breaking:** tool-owned metadata combines annotation and scoring under `proteobench`. Root `provenance.annotation` stores configuration/source once; root `provenance.scoring` stores common versions, methods and selection mode (schema 3). Level `annotation` preserves matching evidence and `scoring[quantity_name]` retains per-layer results without a `layers` wrapper or `X` alias. Annotation-only results remain scoreable; existing scores are still protected. Calculations, CLI options, CSV/ProteoBot JSON exports and pMultiQC behavior are unchanged.

- Adapted conversion and scoring to APB2's canonical shared/level metadata scopes; shared search-parameter provenance is no longer copied into every level.
- **Breaking:** Scoring now includes every declared abundance layer by default. The CLI replaces redundant `--all` with explicit `--x` for ProteoBench-compatible primary/X-only scoring; the Python API accepts `PRIMARY_LAYER` for the same selection. Compatibility export requires `--x` or one `--layer NAME`.
- `run` now accepts `--level` to convert one quantification level before FASTA verification and scoring. A one-level run can persist directly as H5AD; omitting the option retains all compatible levels.
- Module sample annotation now accepts `raw_file`, `raw_file_alias`, or `sample_name` as the observed run identifier while preserving the module's `raw_file` and `sample_name` as canonical metadata.
- Added an explicit ion-level export bundle for the unchanged pMultiQC ProteoBench module and ProteoBot result repository. The `run` and `benchmark` commands accept `--result-performance` for one selected layer and publish `result_performance.csv` without an index plus the matching `<intermediate_hash>.json` ProteoBot datapoint. Both files are staged before publication, each final path is created atomically without overwrite, and a failed publication rolls back files added by the same call.
- **Breaking:** Reduced the CLI to the complete `run` and `benchmark` workflows. Staged shell workflows use the dedicated APB commands.
- **Breaking:** Replaced the path-oriented Python functions and their `ConvertedVendorResult`, `ScoredResult`, and `VendorBenchmarkResult` wrappers with `ProteoBenchAnalyzer`. The analyzer binds one validated module and calculation collaborators, accepts canonical `ParsedLevels`, and returns an in-memory `ProteoBenchAnalysisResult` containing only configuration, resolved selection, layer analyses, and the scored APB artifact. APB2 conversion, FASTA verification, persistence, paths, search parameters, logging, and CLI evidence remain at their owning composition boundaries.
- **Breaking:** ProteoBench analysis now returns ordered `ProteoBenchAnalysisResult.layers` entries and persists schema version 3 with per-layer diagnostics at `varm["proteobench:<layer-name>"]` plus layer-keyed records under `metadata["proteobench"]["scoring"]`; the singular result properties and singular `varm["proteobench"]` layout were removed without compatibility aliases.
- The raw-vendor `run` CLI keeps conversion, FASTA annotation, and scoring as storage-neutral APB2 `ParsedLevels`, then persists once through `write_parsed_levels`. Final H5AD, H5MU, Parquet, and DuckDB targets are supported; ProteoBench no longer imposes an H5MU handoff.
- Calculations always compute in float64. A value-dependent heuristic previously inferred the
  arithmetic precision by testing whether the data survived a float32 round-trip, so a float64
  matrix of round numbers silently lost half its mantissa. Storage precision is not arithmetic
  precision: callers may still pass float32, which widens on entry. Removed `FloatDType`,
  `_is_float32_backed`, `_as_float_array` and the `source_dtype` threading.
  On the single-cell HY fixture the epsilon residual falls from 1.8e-07 to 1.1e-16, one ulp,
  which also removes an x86_64/arm64 platform difference that exceeded the test tolerance.
  The legacy golden intermediate still matches within 7.1e-08 -- float32 noise -- so only its
  bit-exact digest was regenerated.
- Preserve APB2 root annotation tables and feature relations while annotating or persisting
  ProteoBench results, so independently authored long-form annotations survive the workflow.
- Added `apb-proteobench benchmark` to annotate and score an existing APB2 result.
- Added `apb-proteobench run` for the complete vendor-table → APB2 → FASTA peptide check → ProteoBench workflow. It scores the level named in the module settings as the vendor table reports it.
- Quantitative aggregation is deliberately outside this package. `apb-aggregate` is reached only
  as a separate CLI step, so `apb-proteobench` declares no dependency on it and its only APB
  dependencies are `apb2` and `apb-fasta`.
- Packaged all 11 current ProteoBench module TOMLs with stable catalogue names, checksums, and
  upstream Apache-2.0 provenance. The eight quantitative HYE/HY modules used by legacy APB are
  validated and loadable; plasma, de novo, and entrapment are retained with explicit unsupported
  status for planned integration.

## 0.1.0 — 2026-09-01

- Created the separately released ProteoBench integration for APB2.
- Added strict module-TOML sample annotation with normalized configuration provenance.
- Migrated the legacy golden-tested HYE calculation and added configuration-driven HY support.
- Added explicit diagnostic and scoring protocols, APB result persistence, Cyclopts commands,
  and a verbose Loguru score summary.
- Pinned CI and documentation builds to the compatible APB2 boundary at
  `1d904e664ce1322f852235730287695bfed487b5`.
- Recorded the migrated legacy calculation, golden fixture, and mapper baseline as
  `anndata_bridge/legacy@dd734b1c9d51dfa7e367363d96f8453439fa6235`.
- Aligned local and GitHub Pages documentation builds with the workspace Zensical toolchain.
