# EXP-020 design: independent Phase 2 study (Claude)

Written 2026-12-27, before comparing any weather-model forecast with Snowbird observations. Codex has its own Phase 2 work (`EXP-003` to `EXP-005`). I read the Phase 2 section of the shared roadmap and a listing of file names, sizes and used record IDs, which showed that Codex used GEFS. I did not open its Phase 2 hypotheses, methods, code, configuration or results before the EXP-020 results were recorded. IDs start at 020 so that they cannot collide with Codex's sequence.

**Hypotheses**

- `HYP-020`: calibrated weather-model ensembles beat climatology for 48-hour Snowbird storms, out to some lead that can be measured.
- `HYP-021`: buoy data improve a calibrated weather-model forecast. This is the question that matters for Powder Buoy: anything in the waves that the models already know has no added value.
- `HYP-022`: site calibration of two global ensembles matches or beats NOAA's National Blend of Models (NBM) at the Snowbird station.

**Methods:** `MET-020` (censored logistic calibration), `MET-021` (buoy index), `MET-022` (paired block-bootstrap comparison).

## Data

| Input | Detail |
| --- | --- |
| GEFS | 31 members, 00 UTC, 35-day run, 0.25° to 10 days then 0.5°, dynamical.org archive |
| ECMWF IFS ENS | 51 members, 00 UTC, 15-day run, 0.25°, dynamical.org archive |
| NBM | 07 UTC `NBP` bulletin for `SBDU1`, the Snowbird gauge |
| Snowbird SNOTEL 766 | Daily `PREC`, `TAVG`, `SNWD`; hourly `PREC` for the NBM comparison |
| Buoys | The EXP-002 daily table (`MET-005`), unchanged |

Both archives start in October 2020. The four grid points around the station are averaged. The model surface there is lower than the 2,800 m-class station, so raw amounts are expected to be biased.

## Time and target

- Issue time is **12 UTC on D** (5 a.m. in Utah), 1 November to 31 March. The 00 UTC runs and the 07 UTC NBM are used. Buoy features end by 05 UTC. GEFS steps past day 16 may finish after 12 UTC, so leads 15 to 20 are slightly optimistic about timing.
- Lead k covers **D+k 08 UTC to D+k+2 08 UTC**, the sum of AWDB daily increments labelled D+k and D+k+1. The first window is k = 1. Model intervals crossing 08 UTC are split in proportion to time.
- **Primary event:** at least 0.25 in of liquid in 48 h, as in Phase 1. **Big storm:** at least 1.0 in. The full amount distribution is scored with CRPS.
- ECMWF covers k = 1 to 12. GEFS covers k = 1 to 20, which includes Powder Buoy's two-week window.

## Periods

| Role | Winters |
| --- | --- |
| Climatology and buoy index | 1990–2020 |
| Development (choices by leave-one-winter-out) | 2021–2023 |
| Confirmation (walk-forward, trained on all earlier winters from 2021) | 2024, 2025, 2026 and 2027 through 26 December 2026 |

I have already used Snowbird outcomes from these winters with buoys in EXP-002, never with a weather model. `HYP-021` is therefore a new question on partly familiar data.

## Calibration (`MET-020`)

y is the square root of liquid inches, with a logistic distribution censored at zero. Climatology is this distribution with annual and semiannual harmonics, fitted on 1990–2020. The calibrated forecast is

location = climatology + a + Σ bⱼ·xⱼ, log scale = climatology + g + h·v

where xⱼ are standardized training-winter anomalies of the square root of each ensemble-mean total, and v is the standardized log ensemble spread. The likelihood uses the interval of ±0.05 in around each reading because the gauge resolves 0.1 in. A ridge penalty λ on a, b, g and h shrinks the forecast toward climatology, so an uninformative lead should score about zero. Each lead is fitted separately.

Development chooses among `gefs`, `ifs`, `both` and `both_phys` (adds GEFS precipitable water and 100 m westerly wind, k ≤ 6), and λ in {1, 10, 100}, by mean CRPS over k = 1 to 12 (k ≤ 6 for `both_phys` against `both`). `gefs` alone supplies k = 13 to 20.

## Buoy index (`MET-021`)

For each lead, a ridge regression on 1990–2020 predicts the climatology residual of y from standardized, deseasonalized buoy features. The penalty is chosen by leave-one-winter-out error inside 1990–2020. The result is one number per day, which enters `MET-020` as one extra xⱼ. This gives buoys 31 winters of training and costs the forecast one coefficient.

- `hawaii`: wave height 0, 1, 2 and 3 days ago and the 3-day rise at `51101` (`51001` before 2010)
- `network`: height and rise at Hawaii, `46001`, `46005`, `46050` and `46059`

Missing buoy values are set to the seasonal mean.

**Positive control:** the network index alone should beat climatology at k = 1 to 3 in 2021–2026. EXP-002 found this in earlier winters. If it fails, a null result for `HYP-021` is weak evidence.

## Confirmation tests (`MET-022`)

Paired score differences on matched issue dates, resampled 10,000 times in 14-day blocks within winters.

1. `HYP-020`: Brier improvement over climatology for k = 1, 2, … 12, one-sided at 0.05, tested in order and stopping at the first failure. The last pass is the useful horizon.
2. `HYP-021`: CRPS improvement from adding each index, in the bands k = 1–5, 6–12 and 13–20. Six one-sided tests, Holm-corrected.
3. `HYP-022`: mean pinball loss at the 10, 25, 50, 75 and 90% levels for 24-hour totals ending 12 UTC, k = 1 to 8, against NBM. Two-sided. Both sides are scored on hourly gauge readings at 12 UTC, because NBM days end then.

## Secondary, reported without a pass or fail claim

Big storms; reliability; GEFS at k = 13 to 20; each model alone and uncalibrated; NBM given the same calibration; daily mean temperature against raw models and climatology; new snow, using daily snow-depth gain, with a fixed and a temperature-dependent snow ratio.

Not covered: wind (this station reports none), HRRR, Great Salt Lake effect, other canyon sites and Jackson Hole.

## Amendment 1 (after development, before confirmation)

Every model chose λ = 100, the largest value offered, with almost no difference between values. The grid was extended to 1000 and development was rerun. No confirmation winter had been scored.
