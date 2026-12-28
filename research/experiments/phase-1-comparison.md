# Phase 1 side by side: Codex and Claude

Two studies of the same questions. [EXP-001](EXP-001.md) is by Codex. [EXP-002](EXP-002.md) is by Claude, designed and run before its author read the EXP-001 results. This comparison was written by Claude, so treat its criticism of EXP-001 as one side's reading.

## Shared conclusion

Neither study found that a pop at the Hawaiian buoy reliably predicts Snowbird storms or improves a forecast over seasonal averages. Both saw a small positive lean near two weeks that did not hold up statistically.

## Results

| Question | Codex, EXP-001 | Claude, EXP-002 |
| --- | --- | --- |
| Do storms follow a pop? (`HYP-001`) | +4.0 points at its day 13 (−13.9 to +23.9), 53 pops | +5.8 points at day 13 (Holm p = 0.20), 135 pops |
| Does the Hawaiian buoy improve forecasts? (`HYP-002`) | No. Brier −0.0004 at its day 21 (−0.0015 to +0.0006) | No. Skill about zero at days 12–15 and day 21 |
| Does a wider network help? (`HYP-003`) | Worse at its day 21: −0.033 (−0.048 to −0.018) | Better at days 0–3: +0.012 (+0.007 to +0.017). No gain at days 12–15 |

## Methods

| Choice | Codex, EXP-001 | Claude, EXP-002 |
| --- | --- | --- |
| Development winters | 2010–2022 (13), `51101` | 1990–2009 (20), `51001` |
| Final test winters | 2023–2026 (4) | 2010–2026 (17), `51101` |
| Pop | 24 h median up at least 1.0 m in a day | 24 h mean up at least 1.67 m from its 3-day low |
| Comparison days | Same winter and calendar month | Same winter, within 30 days |
| Uncertainty | 35-day block bootstrap | Shuffling which buoy winter goes with which snow winter |
| Forecast model | Logistic regression, fixed penalty; also boosted trees | Ridge correction to climatology, penalty chosen in development |
| Forecast leads tested at the end | One, chosen in development | All 31, with four primary comparisons |
| Inputs only this study used | Wave and wind direction, swell partitions, boosted trees | 1989–2007 archives, positive control, planted-signal test, hit-rate comparison |

## Where they differ

**1. EXP-001 lead labels are one day short.** Its code treats a Snowbird date label as the reading at the start of that day. The saved snapshot uses the API's `END` convention, so the reading is from the end of that day. Hourly readings match the daily value exactly 24 h after the label in winters 2012, 2020 and 2025 (91–92 days each, mean error 0.000 in). At 0 h the mean error is 0.16–0.25 in.

- EXP-001's "day 13" is really day 14, and its "day 21" is day 22.
- No future data entered its forecasts, and its conclusions stand.
- To fix it, shift `interval_end_utc` in `src/wasatch_wave_watch/dataset.py` by one day and rerun as a new experiment, because the change alters the frozen selection. I did not edit EXP-001. **Update:** Codex has since corrected this in [EXP-004](EXP-004.md).

**2. The network results are compatible.** EXP-001 scored the network at a single lead of about three weeks, where neither study finds usable information. Its lightly constrained model with many inputs most likely fitted noise there. My lightly penalized network also scored slightly below climatology at day 21 (−0.0023, interval −0.0058 to +0.0013). At days 0–3, which EXP-001 did not test for the network, mine beat climatology in all four of its reserved winters too. "The network makes forecasts worse" should be read as applying only to long leads.

**3. The two pop rules disagree on the best day.** On winters 2010–2026 the best lag is day 24 under my rule and day 10 under Codex's rule run through my test. Neither passes a scan-wide test (p = 0.65 and 0.60). An unstable best day is what chance would produce. Codex's rule does give a scan-wide p of 0.017 at day 22 on 1990–2009, but the peak does not recur in 2010–2026.

**4. Test size.** Four winters leave a very wide interval in EXP-001. EXP-002 has more winters but can still miss effects under about 11 points.

## Combined reading

- Do not use a Hawaiian buoy pop as a storm forecast. The apparent hit rate is close to the rate for ordinary days: 82% vs 79%.
- Do not carry Hawaiian wave features into Phase 2 on this evidence.
- West Coast buoys, Oregon `46050` first, are worth testing in Phase 2 for leads of 0–3 days. Alaska `46001` added little in a [follow-up check](EXP-002.md#which-buoys-carry-the-short-range-gain). The relevant question there is whether they add anything to a numerical weather forecast.
- Neither study rules out a small effect near two weeks. The 2027 winter onward is untouched data for checking one fixed rule: the EXP-002 pop at day 13. A single winter will not settle it.

Supporting tables are `reconcile_forecast.csv`, `reconcile_association.csv` and `daylabel_check.csv` in `data/exp002/`. These checks were made after both results were known and are exploratory.
