# Experiment record template

Copy this file for each run and replace the placeholders. Allocate a unique `EXP-NNN` ID. An experiment record carries its own data and code references so it can be audited after the methods change.

## Question and design

- **Identifiers** `EXP-NNN`, hypothesis IDs, method IDs and revisions, and related runs.
- **Question** Expected effect, physical justification, and bibliography keys.
- **Verification** Target, units, lead or lag search, baseline, comparison dates, and metrics.
- **Availability and splits** Issuance cutoff, data delay assumptions, training and development dates, reserved winter dates, and the date the protocol was frozen.
- **Uncertainty** Resampling or inference procedure, repeat testing procedure, and sample size or event counts.

## Reproduction

- **Inputs** Source URLs, snapshot or manifest IDs, retrieval times, coverage, and exclusions.
- **Code** Git revision, entry point, exact command, locked environment, configuration, and seeds.
- **Artifacts** Case-level predictions or effect estimates, report and figures, and a link from every figure to its plotted data.

## Validation and conclusion

- **Checks** Schema, units, edge cases, time ordering, and any relevant mathematical invariants.
- **Results** Scores or estimates, intervals, sample sizes, baseline differences, and findings on withheld cases.
- **Interpretation** Physical plausibility, alternative explanations, limitations, and any follow-up.
- **Deviations** Changes from the protocol, when they were made, and which data had already been inspected.
