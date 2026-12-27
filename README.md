# Powder Buoy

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
