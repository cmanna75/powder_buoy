# EXP-021 design: storm direction, storm speed and machine learning (Claude)

Written 2026-12-28, before fitting anything. The user's idea: use the direction and speed of the storm behind a pop, add the unused buoy measurements, and let a machine-learning model look for a signal beyond two weeks.

**Hypotheses**

- `HYP-023`: swell direction, period and storm motion from the buoys improve on climatology for Snowbird precipitation 8 to 27 days ahead.
- `HYP-024`: slow climate signals (MJO and El Niño) do so.

**Methods:** `MET-023` (storm features), `MET-024` (nested winter cross-validation).

**Status: exploratory.** All these Snowbird winters were used in earlier experiments. Anything found here is a lead that needs future winters. Codex's EXP-006 exists and was not opened.

## Targets

Total liquid at Snowbird, issued at 12 UTC on D, 1 November to 31 March. Windows use AWDB day labels: days **8–13**, **14–20** and **21–27**. Week-long windows are forgiving about timing, which gives a vague long-range signal its best chance. Days 1–3 are a positive control. The model predicts the square root of the total, minus its seasonal mean.

Winters 2006–2026 (21), because Hawaiian wave direction starts in 2005. `51001` supplies Hawaii through winter 2009, then `51101`.

## Features (`MET-023`)

All use observations up to 05 UTC on D, 24-hour means unless noted, at 0, 1, 2 and 4 days ago.

| Set | Features |
| --- | --- |
| `basic` | Hawaiian wave height and 3-day rise |
| `swell` | `basic` + dominant and average period, wave power, wave power split into parts moving toward and across the line to Snowbird, period change, estimated distance to the parent storm, local wind and pressure |
| `motion` | Five-buoy pressure map: gradient, 24-hour change, pattern speed, and the speed toward Snowbird; plus height, rise and period at the four mainland buoys |
| `buoys` | `swell` + `motion` |
| `climate` | MJO (RMM1, RMM2, two days old) and weekly Niño 3.4 anomaly (at least 7 days old) |
| `everything` | `buoys` + `climate` |

## Model (`MET-024`)

Each winter is predicted by models trained on the other 20. Inside those 20, five-fold cross-validation by winter picks one of: climatology (no signal), ridge regression, boosted trees or extremely randomized trees, each with a few settings. Climatology is a candidate so that the model can decline to predict.

## Tests

Score: percent reduction in squared error against climatology. One value per winter, tested with a one-sided sign-flip test over 21 winters.

1. **Primary, nine tests, Holm-corrected:** `buoys`, `climate` and `everything` in the three long windows.
2. **Positive control:** `buoys` at days 1–3.
3. **Could we have seen it?** Add an artificial signal that depends on swell power moving toward Snowbird, explaining 2, 5 and 10% of the variance at days 14–20, and rerun.
4. **Descriptive:** every set and every single model type.
5. **Against GEFS and ECMWF:** for winters 2021–2026, does the buoy prediction improve a regression on the weather models' own totals?

If anything passes, the fitted rule is locked and logged for future winters before being believed.
