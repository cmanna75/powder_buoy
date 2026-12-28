# Research records

Follow the work from literature to equations, code, experiments, validation, and conclusions. Start with the [scientific review guide](../docs/scientific_review.md) for a short overview or the [Phase 1 protocol](../docs/scientific_protocol.md) for the full methods.

| Record | Location |
| --- | --- |
| Questions and outcomes that would support them | [Phase 1 hypotheses](hypotheses/phase-1.md) |
| Equations, assumptions, and implementation links | [Phase 1 method registry](methods/phase-1.md) |
| Protocol, code revision, data sources, validation, and conclusions from a run | [Experiment template](experiments/template.md) |
| Completed Phase 1 reference run | [EXP-001 results](experiments/EXP-001.md) |
| Snowbird clock correction | [EXP-004](experiments/EXP-004.md) |
| GEFS forecasts and added observations | [EXP-003](experiments/EXP-003.md), [EXP-005](experiments/EXP-005.md), and [EXP-006](experiments/EXP-006.md) |
| Independent Phase 1 study by Claude | [EXP-002 results](experiments/EXP-002.md) and [methods](methods/phase-1-exp002.md) |
| Runnable walkthrough of both methods | [Notebook source](notebooks/phase-1-methods.py). Build it with `uv run --locked jupytext --to ipynb --execute research/notebooks/phase-1-methods.py` |
| Both studies side by side | [Phase 1 comparison](experiments/phase-1-comparison.md) |
| Measurement definitions, units, and source fields | [Data dictionary](data_dictionary.qmd) |
| Citation keys | [BibTeX bibliography](references.bib) |

Assign a new `HYP-NNN`, `MET-NNN`, or `EXP-NNN` after checking the existing records. Keep the IDs stable across revisions. For a material change to a definition or model, record its version or assign a new method ID and link the earlier method. A new experiment gets a new ID even if it repeats the same methods on a different data snapshot.

## Reproduce EXP-001

EXP-001 preserves the original timestamp interpretation. Its Quarto report can be rendered from the archived `data/phase1/` outputs. The commands below run Phase 1 with the audited clock for [EXP-004](experiments/EXP-004.md). Reuse the original raw archive at `data/phase1_corrected/raw/` to replay the exact snapshot.

The [recorded design](experiments/EXP-001-design.md) and [data inventory](../docs/data_sources.md) explain the source timing, eligibility rules, and study comparisons. From the repo root, run each stage in order.

```sh
uv sync --locked
uv run --locked python -m pytest -q tests/test_phase1.py tests/test_phase2.py
uv run --locked python -m src.wasatch_wave_watch.phase1 acquire --root data/phase1_corrected
uv run --locked python -m src.wasatch_wave_watch.phase1 coverage --root data/phase1_corrected
uv run --locked python -m src.wasatch_wave_watch.phase1 develop --root data/phase1_corrected
uv run --locked python -m src.wasatch_wave_watch.phase1 verify --root data/phase1_corrected
uv run --locked python -m src.wasatch_wave_watch.figures --root data/phase1_corrected
```

Development writes a frozen selection and input signatures. Verification checks that snapshot, settings, and source code correspond to the selection. For a separate trial, use a new experiment ID and pass a different `--root` to both Python modules. The first fetch into a new root requests current revisions of the historical archives. Compare its checksums with the original manifest to establish whether the input snapshots match.

## Run the Snowbird forecaster

The [forecast methods](methods/phase-2.md) describe model availability, accumulation windows, and the matched comparisons. Reuse the original Phase 1 raw archive under `data/phase1_corrected/raw` to reproduce the clock replay. From a fresh checkout, the commands below retrieve and prepare the input data before building the pilot.

```sh
uv sync --locked
uv run --locked python -m src.wasatch_wave_watch.phase1 acquire --root data/phase1_corrected
uv run --locked python -m src.wasatch_wave_watch.phase1 coverage --root data/phase1_corrected
uv run --locked python -m src.wasatch_wave_watch.gefs
uv run --locked python -m src.wasatch_wave_watch.phase2 verify
uv run --locked python -m src.wasatch_wave_watch.phase2_sensitivity
uv run --locked python -m src.wasatch_wave_watch.phase2_gauge
uv run --locked quarto render research/experiments/EXP-003-report.qmd
```

To issue a forecast, fetch a single 00 UTC run and request the buoy observations for that date. After the first fetch, reissuing uses the local snapshots. Replace the example date with the desired UTC initialization date.

```sh
uv run --locked python -m src.wasatch_wave_watch.gefs --date 2026-12-27
uv run --locked python -m src.wasatch_wave_watch.phase2 issue --date 2026-12-27 --refresh-buoys
```

The CSV identifies the issue, verifying windows, eligible members, buoy availability, and forecasts by model. It is written to `data/phase2/forecast_YYYY-MM-DD.csv`. A new date beyond the pinned training archive snapshot can be acquired with `gefs --root data/phase2/gefs_latest --date YYYY-MM-DD` and passed to `phase2 issue` using `--forecast-parquet data/phase2/gefs_latest/gefs_YYYY-MM-DD.parquet`. The [EXP-003 manifest](experiments/EXP-003-manifest.json) pins the original GEFS snapshot and extracted file checksums.

## Local tooling

Install the locked Python tools with `uv sync --locked`. Use `uv run ruff check .` for linting, `uv run ruff format --check .` for formatting, and Jupytext's paired `py:percent` notebooks for reviewable source. Track notebook source in Git and generate the paired notebook when needed.

Quarto is a separate CLI. With Quarto on your PATH, run the following from the repository root. [Official Quarto downloads](https://quarto.org/docs/download/)

```sh
uv run --locked quarto render research
```

For the repo-local Linux install, run `uv run --locked .tools/quarto/bin/quarto render research`. The rendered dictionary is written to `research/_output/data_dictionary.html`. Its worked unit conversion uses Pint inside the locked Python environment.

| When | Tools |
| --- | --- |
| Available now | uv for environments, Ruff for linting and NumPy-style docstrings, Pandera for schemas, Pint for units, SciPy and Statsmodels for scientific computation and inference, Jupytext for notebook source, and Quarto for executable research documents. |
| As methods need them | Pyright for static type checking, Hypothesis for invariant testing, SymPy for symbolic derivations, Pint-xarray for gridded units, MetPy for atmospheric calculations, and xskillscore for forecast verification. |
| Model training and tracking | Scikit-learn for initial predictive models, LightGBM when justified by the baselines, and MLflow once model training and comparisons need a run registry. |
| Literature and data management | Zotero with Better BibTeX for citation management, OpenAlex or Semantic Scholar for discovery, and DVC when data snapshots become difficult to manage with manifests and local files. |
