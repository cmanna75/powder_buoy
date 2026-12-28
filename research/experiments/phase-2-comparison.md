# Phase 2 side by side: Codex and Claude

Codex: [EXP-003](EXP-003.md) and [EXP-005](EXP-005.md). Claude: [EXP-020](EXP-020.md), whose results were written before its author opened Codex's. Claude wrote this comparison, so read its judgments as one side's view.

## Shared conclusion

Weather models carry the forecast. Buoys do not measurably improve it.

## Results

| Question | Codex | Claude |
| --- | --- | --- |
| How good are the weather models? | Brier 0.099 against 0.241 for climatology, days 0–3 | 63% better than climatology at day 1, 34% at day 7, 10% at day 12 |
| Do buoys improve them? | Main test: worse by 0.025 (0.014 to 0.038). Smaller correction: +0.0003 (−0.0026 to +0.0028) | No gain in days 1–5, 6–12 or 13–20. All Holm p = 1.0 |
| Does calibration help? | +0.007 over raw GEFS (−0.011 to +0.023) | Better than raw GEFS and raw ECMWF at days 1–12 |
| Do moisture and wind help? | No (−0.003) | No (not selected in development) |
| Against NOAA's NBM | Not tested | About equal: 3.2% better, p = 0.39 |

## Methods

| Choice | Codex | Claude |
| --- | --- | --- |
| Weather models | GEFS | GEFS and ECMWF |
| Leads | 0–3 days | 1–20 days |
| Issue time | 08 UTC | 12 UTC |
| Test winters | 2025, 2026 | 2024, 2025, 2026 and part of 2027 |
| Forecast | Chance of 0.25 in | Full amount distribution |
| Buoy training | 2021–2024, many inputs | 1990–2020, condensed to one number |
| Other models | Boosted trees | None |

## Same days, same storms

Both studies cover days 1–3 in winters 2025 and 2026 with identical windows and observed totals (302 dates). This check was made after both results were known.

| Forecast | Brier (lower is better) | Gain over Codex's calibrated GEFS (95% interval) |
| --- | --- | --- |
| Claude, GEFS + ECMWF | 0.0938 | +0.014 (+0.006 to +0.022) |
| Claude, GEFS only | 0.0991 | +0.008 (+0.001 to +0.017) |
| Codex, boosted trees | 0.1034 | +0.004 (−0.005 to +0.013) |
| Codex, calibrated GEFS | 0.1075 | Reference |
| Codex, with West Coast buoys | 0.1324 | −0.025 (−0.035 to −0.016) |

My 2026 forecasts also trained on winter 2025, which Codex held out. That gives mine some advantage.

## Where they differ

**Codex's buoys made things worse and mine did nothing.** Codex fitted many buoy inputs on four winters, which invites fitting noise. EXP-005 shrank that correction and the harm went away. Mine used one number learned from 31 earlier winters. All three versions agree that there is no gain.

**Only Codex covers day 0**, meaning storms starting at the issue time. **Only Claude covers days 4–20**, which includes the two-week window that Powder Buoy talks about.

## Combined reading

- Use calibrated weather models. Adding ECMWF is the clearest improvement available to Codex's forecaster.
- Leave buoys out of the forecast.
- Treat anything past 12 days as the seasonal average for now.
- Both studies saved a forecast on 27 December 2026 before the outcome. For windows starting 29 and 30 December, Codex's calibrated GEFS gives 55% and 78%, and mine gives 65% and 85%.
