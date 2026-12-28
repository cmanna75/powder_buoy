# Scientific review guide

Wasatch Wave Watch asks whether Pacific buoy observations help forecast liquid-equivalent precipitation in Utah's Wasatch Mountains. The first study starts with NOAA buoy `51101` and Snowbird SNOTEL, then asks what a wider Pacific buoy network adds. [EXP-001](../research/experiments/EXP-001.md) records the completed first study, including its development and reserved-winter results, design, and archived sources.

## Where to start

| If you want to understand… | Start here |
| --- | --- |
| The question and what would count as evidence | [Hypotheses and comparisons](scientific_protocol.md#hypotheses-and-comparisons) |
| What a buoy pop or a Snowbird storm means | [From source records to a storm label](scientific_protocol.md#from-source-records-to-a-storm-label) |
| How a lag is discovered and checked | [Lag analysis and uncertainty](scientific_protocol.md#lag-analysis-and-uncertainty) |
| How forecast improvement is measured | [Forecast validation](scientific_protocol.md#forecast-validation) |
| What happened in the first experiment | [EXP-001 results](../research/experiments/EXP-001.md) |
| Where to find identifiers, variables, and citations | [Research records](../research/README.md) |
| How the broader project fits together | [Project roadmap](research_plan.md) |

## Questions for reviewers

- **Atmospheric science.** Is the proposed interpretation of a Hawaii buoy signal plausible for Wasatch precipitation? Which storm tracks, blocking patterns, or remote swell sources would make the observed relationship misleading? What would a useful counterexample look like?
- **Observations and hydrology.** Are the Snowbird reporting windows and water-year reset handled correctly? Are the buoy sampling windows and quality flags adequate? Which gaps, instrument changes, or accumulating gauge corrections could bias which storms enter the sample?
- **Statistics and forecast verification.** Are the matched comparison dates, treatment of overlapping storms, and time-block uncertainty sufficient? Is the seasonal baseline strong enough? Are there enough valid winters and distinct events to support claims at the proposed resolution?
- **Reproducibility.** Can you trace a figure or score from the result to its forecast cases, target definition, raw inputs, and a specific code revision? Which choices need to be pinned down before the final winters are used?

## What each study should publish

Use the same order in every report, with the detailed methods and equations linked from the summary.

1. **One-page summary.** State the question, location, dates, outcome, baseline, effect size or forecast skill, and uncertainty in plain language. Name the most important limitation. Label preliminary and held-out results with the period each used.
2. **Methods and figures.** Show how observations become features and targets, what could have been known at issuance, and how the analysis handles missing data and repeated events. Put a plain-language interpretation and units next to each equation. For each figure, show the sample, time window, comparison, and uncertainty. Include representative hits, misses, and false alarms.
3. **Reproduction record.** Use the [experiment template](../research/experiments/template.md) to record the experiment, hypothesis, and method IDs, code revision, locked environment, source snapshot identifiers or retrieval manifest, configuration, split dates, random seeds, and the exact command that regenerates the report. Link each figure to its input table or export, which should retain case dates, observed outcomes, and forecast or comparison values. Mark data access limits and use small shareable examples where a full snapshot cannot be redistributed.
4. **Decision log.** Record changes to outcomes, lags, controls, or scoring with a date, rationale, and the data already inspected. Keep the original protocol version available and mark follow-up analyses that use a previously opened test period as exploratory.

For feedback, a short issue or annotated copy is enough. Include the section or figure, the concern, whether it could change the conclusion, and a suggested check or reference if available.
