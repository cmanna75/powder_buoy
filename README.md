# Powder Buoy

See the [Wasatch Wave Watch roadmap](docs/research_plan.md) for the Powder Buoy
research, Wasatch snowfall forecasting, live storm tracking, Raspberry Pi
deployment, and the website and alerts.

For scientific review, start with the [review guide](docs/scientific_review.md)
and use the [Phase 1 methods protocol](docs/scientific_protocol.md) for equations,
assumptions, and the planned validation.
See the [research directory](research/README.md) for tool setup, the data
dictionary, citations, and the hypothesis, method, and experiment records.

The first completed study is [EXP-001](research/experiments/EXP-001.md). It
evaluates the standalone Powder Buoy and a six-station Pacific network on
four reserved winters. [EXP-002](research/experiments/EXP-002.md) is an independent
study of the same questions, and the [comparison](research/experiments/phase-1-comparison.md)
puts both side by side.

The [corrected Phase 1 replay](research/experiments/EXP-004.md) verifies
Snowbird's accumulation clock. The [Phase 2 forecast pilot](research/experiments/EXP-003.md)
compares archived GEFS forecasts with and without buoy observations.

Run either script from the repository root. Each script creates `data/` as needed.

```sh
uv run fetch_powder_buoy.py
uv run fetch_snowbird_data.py
```

`data/powder_buoy_51101_wave_height.csv` contains the available NOAA CoastWatch
records for station `51101` dating back to 2008. It includes `time (UTC)` and
`sea_surface_wave_significant_height (m)`, NOAA's total significant wave height
measurement (`WVHT`).

`data/snowbird_snotel_full.csv` contains daily USDA observations for station
`766:UT:SNTL`. `SNWD` is snow depth and `WTEQ` is snow water equivalent, both in
inches. `prec_water_year_inches` is the water-year precipitation total reported
each day. The total resets at the start of the water year on October 1. Blank
cells indicate missing observations.
