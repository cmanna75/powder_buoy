# Phase 1 method registry

The [scientific protocol](../../docs/scientific_protocol.md) is the current source for equations and interpretation. The [data dictionary](../data_dictionary.qmd) defines measurement fields and units. Add implementation and validation links as each method is built.

| ID | Method | Definition | Implementation status |
| --- | --- | --- | --- |
| `MET-001` | Derive verified precipitation increments and event labels. | [Observation intervals and storm labels](../../docs/scientific_protocol.md#from-source-records-to-a-storm-label) | The USDA fetcher supplies the accumulated counter. The research transformation is planned. |
| `MET-002` | Detect a buoy pop using wave heights available at issue time. | [Wave observations and pop rule](../../docs/scientific_protocol.md#from-source-records-to-a-storm-label) | The NOAA fetcher supplies wave height. Pop detection is planned. |
| `MET-003` | Estimate season-matched risk differences by lag. | [Lag analysis and uncertainty](../../docs/scientific_protocol.md#lag-analysis-and-uncertainty) | Proposed for `HYP-001`. |
| `MET-004` | Score standalone and network forecasts on matched dates. | [Forecast validation](../../docs/scientific_protocol.md#forecast-validation) | Proposed for `HYP-002` and `HYP-003`. |
