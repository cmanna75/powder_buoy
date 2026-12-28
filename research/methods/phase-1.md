# Phase 1 method registry

The [scientific protocol](../../docs/scientific_protocol.md) is the current source for equations and interpretation. The [data dictionary](../data_dictionary.qmd) defines measurement fields and units. Add implementation and validation links as each method is built.

| ID | Method | Definition | Implementation status |
| --- | --- | --- | --- |
| `MET-001` | Derive verified precipitation increments and event labels. | [Observation intervals and storm labels](../../docs/scientific_protocol.md#from-source-records-to-a-storm-label) | [Dataset transformations](../../src/wasatch_wave_watch/dataset.py) |
| `MET-002` | Detect a buoy pop using wave heights available at issue time. | [Wave observations and pop rule](../../docs/scientific_protocol.md#from-source-records-to-a-storm-label) | [Trailing features](../../src/wasatch_wave_watch/dataset.py) and [episode detection](../../src/wasatch_wave_watch/lag.py) |
| `MET-003` | Estimate season-matched risk differences by lag. | [Lag analysis and uncertainty](../../docs/scientific_protocol.md#lag-analysis-and-uncertainty) | [Matched analysis and time blocks](../../src/wasatch_wave_watch/lag.py) |
| `MET-004` | Score standalone and network forecasts on matched dates. | [Forecast validation](../../docs/scientific_protocol.md#forecast-validation) | [Walk-forward models and scores](../../src/wasatch_wave_watch/forecast.py) |
| `MET-005` | Detect a pop as a rise from the three-day low. | [EXP-002 methods](phase-1-exp002.md) | [`data.py`](../../src/exp002/data.py) |
| `MET-006` | Matched risk differences tested by shuffling winters. | [EXP-002 methods](phase-1-exp002.md) | [`association.py`](../../src/exp002/association.py) |
| `MET-007` | Ridge correction to a seasonal climatology. | [EXP-002 methods](phase-1-exp002.md) | [`forecast.py`](../../src/exp002/forecast.py) |

The [EXP-001 design](../experiments/EXP-001-design.md) records the run-specific choices and the [verification tests](../../tests/test_phase1.py) cover label boundaries, episode timing, and matched scores.
