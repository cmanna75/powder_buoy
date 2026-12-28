# Phase 1 data sources and coverage

The reference snapshot ends at the start of 27 December 2026 UTC for the ocean observations. The USDA request includes the station-labelled date of 27 December. The retrieval manifest under `data/phase1/raw/2026-12-27/` records the exact requests, retrieval times, file lengths, and SHA-256 checksums. The archived bytes are inputs to the analysis and are kept outside Git.

## Measurements

| Source | What was archived | How it is used |
| --- | --- | --- |
| NOAA CoastWatch NDBC standard meteorology | Six station series plus station and dataset metadata. Hourly and subhourly source records include total significant wave height, periods, wave and wind directions, wind speed, pressure and tendency, air and sea temperatures, and dew point when available. | Hourly median bins and trailing summaries. Standard meteorological fields come from the provider's historical and near-real-time compilation. Per-observation quality flags and publication times are unavailable in this product. [Dataset metadata](https://coastwatch.pfeg.noaa.gov/erddap/info/cwwcNDBCMet/index.html) |
| AxDS IOOS ERDDAP for `51101` | Swell height, period, and direction, local wind-wave height and period, and the height quality flags. | Additional experiments at `51101`. Height flags 1 and 2 are eligible, with 2 meaning unassessed. The newer AxDS record supplies extra fields; the long CoastWatch `WVHT` series supplies total height throughout. [Station dataset metadata](https://erddap.sensors.axds.co/erddap/info/gov-ndbc-51101/index.html) |
| USDA AWDB Snowbird `766:UT:SNTL` | Daily `PREC`, `WTEQ`, `SNWD`, observed temperature, and summarized daily temperature, with revised and original values and quality flags when available. | Labels come from `PREC` in inches. Direct comparison with hourly gauge readings verifies that this daily counter closes at **08:00 UTC the day after its date label**, using the fixed station offset of UTC−08. The September 30 close preserves the pre-reset counter. [Clock audit](../research/methods/phase-2.md#met-008--align-the-snowbird-daily-counter) · [USDA station information](https://wcc.sc.egov.usda.gov/nwcc/site?sitenum=766) |

The snapshot begins 1 October 2007 to cover the beginning of `51101` and matching data at the other stations. This request covers the study period. Older records are available at some comparison stations.

## Coverage

| NOAA station | First valid wave bin in snapshot (UTC) | Valid hourly wave bins | Eligible issue dates in the four reserved winters |
| --- | --- | ---: | ---: |
| `51101`, Northwestern Hawaii Two | 2008-02-21 04:00 | 142,459 | 538 |
| `51001`, Northwestern Hawaii One | 2007-10-01 01:00 | 108,980 | 605 |
| `46001`, Gulf of Alaska | 2007-10-01 01:00 | 153,568 | 454 |
| `46005`, West Washington | 2007-10-01 01:00 | 107,792 | 294 |
| `46050`, Stonewall Bank, Oregon | 2007-10-01 01:00 | 159,392 | 518 |
| `46059`, West California | 2007-10-01 01:00 | 114,056 | 454 |

There were 605 scheduled November–March issue dates in winters ending 2023–2026. All 605 had a valid Snowbird increment. Only 143 dates had joint coverage at all six buoys, so complete network coverage would discard most verification cases. The network models can issue with a subset of stations and are compared against the reference on matched dates. `51001` had no eligible issue dates in the winters ending 2011–2015 in this particular archive. The first `51101` winter with enough study coverage was 2010, and `51101` supplied only 84 of 151 issues in winter 2026. The missing runs are recorded as gaps in this snapshot. Station, mooring, and archive changes require independent verification before attributing the cause of any gap.

The daily Snowbird snapshot produced 7,007 valid reconstructed precipitation intervals. Twenty intervals labelled October 1 were excluded because the snapshot does not identify the amount across the reset. Their corrected closing timestamps fall on October 2. Forecast comparisons use complete verifying windows and retain missing values. Snow depth and SWE describe snowpack conditions. Direct measurements of fresh snow at Snowbird and nearby stations are a separate verification need.

## Reproduction

Run the [Phase 1 commands](../research/README.md#reproduce-exp-001). The coverage stage creates `coverage.csv`, `station_variable_coverage.csv`, `gaps.csv`, and `snowbird_interval_counts.csv` under `data/phase1/processed/`. It also saves station-day and hourly Parquet tables. Coverage by winter uses the January year label and counts study issue dates from November through March.

Source values can be revised. Historical timestamps show when observations were taken, while the original release times are unavailable. EXP-001 uses a one-hour proxy after a NOAA hourly bin closes and a 24-hour verification availability buffer, and tests a six-hour buoy delay. This is a retrospective forecast experiment using revised archives. Reproducing the exact results requires the archived bytes identified in the run manifest.
