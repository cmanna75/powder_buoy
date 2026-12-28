# EXP-002 design: independent Phase 1 study (Claude)

Written 2026-12-27, before computing any relationship between waves and snow. `EXP-001` (Codex) covers the same questions. I read the shared, committed roadmap, protocol, hypotheses and method registry, plus the EXP-001 raw source files and their manifest. The README and directory listing also showed me that EXP-001 used six stations and four reserved winters. I did not open its design, code, configuration, results or report before the EXP-002 results were recorded.

**Hypotheses:** `HYP-001`, `HYP-002`, `HYP-003`. **Methods:** `MET-001` (labels) and new `MET-005`, `MET-006`, `MET-007`.

## Main design choice: two separate eras

Four or five test winters give little power against a small effect. Station `51001` is close to `51101` (daily mean wave heights correlate at 0.975 over 1,768 shared winter days, mean difference 0.02 m) and overlaps Snowbird precipitation from 1989.

| Role | Winters (named by ending year) | Hawaiian station |
| --- | --- | --- |
| Development | 1990–2009 (20) | `51001` |
| Confirmation | 2010–2026 (17) | `51101` |

`51101` has 16 usable winter days in 2008 and none in 2009, so nothing is lost by starting at 2010. The incomplete 2027 winter is excluded.

## Time and target (`MET-001`)

- AWDB daily `PREC` for date D equals the hourly reading 24 h after D 00:00 station time (UTC−8), checked on 91 days with zero mean error. D's increment therefore covers D 08:00 UTC to D+1 08:00 UTC.
- Issue time is 08:00 UTC on each date from 1 November to 31 March. Buoy observations must be at least 3 h old. Every lag uses the same issue dates.
- Lag L targets the increments for dates D+L and D+L+1. An event is a total of at least 0.25 in. The gauge resolves 0.1 in, so this effectively means at least 0.3 in.
- An increment is missing if either reading is missing, is not consecutive, or falls. October 1 is never used.

## Pop (`MET-005`)

H is mean `WVHT` over the latest 24 h (at least 12 valid hours; values must satisfy 0 < WVHT <= 20 m). Rise = H(t) − min[H(t−1 d), H(t−2 d), H(t−3 d)], with at least two of the three present. A pop starts when rise reaches the development 90th percentile and no pop day occurred in the prior 3 days. The percentile is fixed here without tuning.

## Association test (`MET-006`)

For each pop, compare the outcome with the mean outcome on the same winter's days within 30 days that are not within 3 days after a pop day. RD(L) is the average difference. The null comes from 10,000 random re-pairings of buoy winters with Snowbird winters. This keeps each series' autocorrelation and seasonality and breaks only their link. The full 0–30 day scan uses the maximum standardized RD.

Development selects L*, the lag with the largest standardized RD. Three one-sided confirmation tests, Holm-corrected at 0.05:

1. RD at L*.
2. RD at L = 13, whose 48-hour window is centred on day 14.
3. Difference in 7-day precipitation over days 11–17, a tolerant version of "about two weeks".

Also report the share of pops followed by at least one 48-hour event inside days 11–17 against the same share for controls. This tests the informal 66–70% hit rate cited in press coverage. Minimum detectable effect is (1.645 + 0.842) times the null standard deviation.

**Positive control:** the same test on Oregon buoy `46050` should find a signal at short lags. If it does not, a null result for Hawaii is not informative.

## Forecast test (`MET-007`)

Climatology is a logistic curve, quadratic in day of season. Each candidate adds a ridge regression of the climatology residual on standardized, deseasonalized features. Probabilities are clipped to [0.01, 0.99]. Missing features are set to their seasonal mean (zero), and days without Hawaiian wave height are not scored. One ridge penalty per model is selected by leave-one-winter-out Brier score averaged over all leads in development.

| Model | Added inputs |
| --- | --- |
| `pop` | Pop onset today |
| `wave` | Hawaiian H at 0, 1, 2 and 3 days ago, and rise |
| `rich` | `wave` + dominant period, wind speed, pressure, 24 h pressure change |
| `netwave` | `wave` + H and rise at `46001`, `46005`, `46050`, `46059` |
| `netfull` | `rich` variables at all five locations |
| `local` | Snowbird precipitation over the last 48 h (no buoys) |
| `netlocal` | `netfull` + `local` |

Confirmation is walk-forward: each winter is predicted from all earlier winters. Wave direction and swell partitions are excluded because the development era lacks them.

**Primary comparisons** (mean paired Brier improvement, t interval over 17 winter means, Bonferroni over four):

1. `wave` − climatology, leads 12–15.
2. `wave` − climatology, lead L*.
3. `netfull` − `wave`, leads 0–3.
4. `netfull` − `wave`, leads 12–15.

## Interpretation rules

- A hypothesis is supported only if its corrected confirmation test passes. Otherwise report the estimate, the interval, and the effect that could have been detected.
- Sensitivity runs are exploratory: pop percentiles 80 and 95, thresholds 0.10, 0.50 and 1.00 in, windows of 24 and 72 h, a 24 h data delay, and `51001` in the confirmation era.

## Amendment 1 (2026-12-27, after development, before any confirmation winter was scored)

Development selected the largest penalty on the grid (30) for `pop`, `wave` and `rich`. Those models are almost climatology, so their confirmation scores cannot show much harm or benefit. I added `wave_light` and `netfull_light`, which are `wave` and `netfull` with a fixed penalty of 0.1. They are exploratory and do not change the primary comparisons, L*, or any selected penalty.
