# Research records

Follow the work from literature to equations, code, experiments, validation, and conclusions. Start with the [scientific review guide](../docs/scientific_review.md) for a short overview or the [Phase 1 protocol](../docs/scientific_protocol.md) for the full methods.

| Record | Location |
| --- | --- |
| Questions and outcomes that would support them | [Phase 1 hypotheses](hypotheses/phase-1.md) |
| Equations, assumptions, and implementation links | [Phase 1 method registry](methods/phase-1.md) |
| Protocol, code revision, data sources, validation, and conclusions from a run | [Experiment template](experiments/template.md) |
| Measurement definitions, units, and source fields | [Data dictionary](data_dictionary.qmd) |
| Citation keys | [BibTeX bibliography](references.bib) |

Assign a new `HYP-NNN`, `MET-NNN`, or `EXP-NNN` after checking the existing records. Keep the IDs stable across revisions. For a material change to a definition or model, record its version or assign a new method ID and link the earlier method. A new experiment gets a new ID even if it repeats the same methods on a different data snapshot.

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
