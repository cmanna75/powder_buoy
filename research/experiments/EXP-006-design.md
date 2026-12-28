# EXP-006 | Add recent Snowbird gauge observations

This exploratory study was recorded before fitting the new gauge features. It reuses the GEFS and NOAA observations from [EXP-003](EXP-003.md), the clock verified in [EXP-004](EXP-004.md), and the same dates and outcome. Earlier forecast results are available, so these reserved winters do not constitute a fresh prospective test.

- Test whether the last available one-day and three-day gauge precipitation totals add skill over calibrated GEFS.
- Test whether West Coast wave, wind, and pressure measurements add further skill to that same GEFS-plus-gauge model. Use identical logistic regression settings and paired verification dates.
- Apply a 24-hour availability lag to the Snowbird counter. At the 08 UTC forecast issue, the most recent usable interval closes at or before the previous day's 08 UTC. A three-day input requires three complete intervals.
- Fit on winters ending 2021–2024 and score winters ending 2025–2026 by lead and as an average of leads 0–3. Use the same 21-day block procedure as EXP-003. The evaluation remains exploratory and does not promote a model based on a small point improvement.
