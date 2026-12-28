# Phase 1 scientific protocol

**Status:** General methods for the completed Phase 1 studies. [EXP-001](../research/experiments/EXP-001.md) preserves the original run and [EXP-004](../research/experiments/EXP-004.md) records its timestamp-corrected replay. The worked examples here use invented numbers. The [review guide](scientific_review.md) gives readers a shorter starting point.

The [hypothesis registry](../research/hypotheses/phase-1.md) and [method registry](../research/methods/phase-1.md) provide stable IDs for experiment records. The [data dictionary](../research/data_dictionary.qmd) documents exported fields and the planned study variables. Citation keys live in the [research bibliography](../research/references.bib).

## Hypotheses and comparisons

| Question | Comparison | Evidence to report |
| --- | --- | --- |
| Does a `51101` buoy pop precede wetter weather at Snowbird? | Storm risk after a pop versus comparable dates without a pop, across daily lags from 0 to 30 days. | Difference in storm probability, lag curve, uncertainty, event counts, and whether the pattern repeats in unseen winters. |
| Does `51101` improve an actual forecast? | A seasonal forecast and a simple pop rule versus a model that uses `51101` wave height, evaluated at historical issuance times. | Held-out Brier score differences, calibration, and forecast coverage. |
| What does a wider network add? | `51101` alone, richer data at `51101`, `51001` alone, both Hawaiian stations, then regional groups off Alaska and the West Coast. | Paired forecast improvement and uncertainty on the same dates, plus the number of dates each setup can serve. |

The physical hypothesis is that winds associated with Pacific storms can generate swell observed near Hawaii, and some large-scale circulation patterns that produce that swell also favor later Wasatch precipitation. Remote swell, local wind waves, storm track changes, and blocking ridges offer alternative explanations for a pop or a missed Utah storm. A lead time inferred from this study describes the statistical timing between observations. Case studies with pressure and wind fields can assess the physical interpretation. They should label the fields used for retrospective diagnosis and identify which fields were available at the forecast issue time. [NOAA wave measurement procedures](https://www.ndbc.noaa.gov/wavemeas.pdf) · [NDBC measurement descriptions](https://www.ndbc.noaa.gov/faq/measdes.shtml)

## From source records to a storm label

| Quantity | Unit and meaning |
| --- | --- |
| `H_s` | Total significant wave height in metres from NDBC `WVHT`. Preserve swell measurements and local wind-wave measurements as distinct variables wherever available. |
| `C_j` | Snowbird `PREC` in inches of water equivalent at station reporting boundary `b_j`. The source is a running water-year total. |
| `P_j` | Liquid-equivalent precipitation in inches for the verified station interval `(b_(j−1), b_j]`. A missing or unresolved interval stays missing. |
| `t` | Forecast issue time or the first eligible issue time when a buoy pop is detected. Store UTC and retain the native station time and source interval. |
| `ℓ`, `W`, `q` | Lead in days, target window length, and precipitation threshold. The starting target uses `W = 48 hours` and `q = 0.25 inches`. |

For NDBC spectral data, the relevant wave-height relationship is $H_s \approx 4\sqrt{m_0}$, where $m_0$ is the integral of the wave elevation spectrum over frequency and has units of square metres. Use NOAA's reported `WVHT` for the primary study. If a later study recomputes height from spectra, publish the frequency bins, units, integration bounds, and comparison with the reported measurement. [NDBC wave-height calculation](https://www.ndbc.noaa.gov/faq/wavecalc.shtml)

**From water-year total to daily accumulation.** Use $P_j = C_j - C_{j-1}$ for consecutive valid observations within the same water year, subject to source quality and revision checks. The daily date label names the accumulation day, and $C_j$ corresponds to the following station midnight except for the archived pre-reset counter. Flag unresolved resets, negative corrections, and gaps. A measured zero is valid, while a missing interval spanning several days does not establish dry conditions on any of those days. [Clock audit](../research/methods/phase-2.md#met-008--align-the-snowbird-daily-counter) · [Snowbird station reports](https://wcc.sc.egov.usda.gov/nwcc/site?sitenum=766)

**From a daily accumulation to a forecast target.** Let $A(t,\ell,W) = \sum_j P_j$, summed over the verified observation intervals that cover the target window beginning at $t+\ell$. Then $Y(t,\ell) = \mathbf{1}[A(t,\ell,W)\ge q]$, with $Y=1$ for an event and $Y=0$ for a complete window below the threshold. Use daily issue times aligned to the verified station interval boundaries for the Phase 1 backtest. Document the native day convention and actual elapsed time. For a nominal two-day window, check whether the source intervals span 48 hours. Flag any differing durations and publish how they are handled. Same-day targets begin at the issue cutoff and cover subsequent observations. Leave targets missing if the window cannot be reconstructed from complete source intervals.

**Worked example.** A valid same-water-year counter goes from 12.10 to 12.24 to 12.43 inches over two complete daily intervals. The two increments are 0.14 and 0.19 inches. The 48-hour total is 0.33 inches, so the 0.25-inch target is met. Record the timestamp convention, comparisons at exactly the threshold, and the accepted numerical precision in the implementation tests.

**From wave observations to a pop.** One starting measure, in metres, is

$$
X_t =
\operatorname{median}_{u \in (t-24\,\mathrm{h},\, t]} H_s(u)
-
\operatorname{median}_{u \in (t-48\,\mathrm{h},\, t-24\,\mathrm{h}]} H_s(u).
$$

Here $u$ is the buoy observation timestamp. Each median uses eligible observations available through time $t$ and a documented minimum coverage rule. A pop starts at the first available issue time that crosses a threshold fitted on development winters. Record the threshold, antecedent window, reporting latency, and the rule for merging repeated crossings into one episode. Elapsed duration through issuance is an eligible feature. The eventual peak and final duration are retrospective diagnostics. Document how the selected rule behaves during long swells, closely spaced events, and data outages.

## Lag analysis and uncertainty

For each daily lag `ℓ = 0,…,30`, compare storm risk in the same forward window on pop dates and matched no-pop dates. Combine the comparisons within strata defined by winter and seasonal timing. A proposed effect is the **risk difference**

$$
\operatorname{RD}(\ell) =
\sum_s w_s(\ell) \left[p_{\mathrm{pop}}(s,\ell) - p_{\mathrm{control}}(s,\ell)\right].
$$

Here `p_pop` and `p_control` are the observed storm proportions within stratum `s` on eligible dates, and `w_s` is the share of eligible matched pops in that stratum at that lag. This estimates the change in storm probability for the mix of seasons and winters represented by those pops. Ten extra storms per 100 comparable cases would be a risk difference of 10 percentage points. Document matching rules and eligible counts by lag, including exclusion of control dates near other pops and the treatment of groups with no valid controls. Repeat the comparison on a common set of dates across lags when coverage permits, since changes in case mix can create apparent peaks.

- **Development winters.** Plot the full lag curve with counts and uncertainty. Check for a peak, a wider window, different timing across seasons or winters, and changes in magnitude when testing alternate target thresholds. Supplement the threshold analysis with lagged correlations and time to storm onset based on the documented storm grouping rule.
- **Dependence and repeated testing.** Resample paired data in time blocks within winters. Pick block lengths using development data and assess sensitivity to plausible lengths. Preserve the dependence from sustained swell, clustered storms, and overlapping target windows. If claiming evidence across the full lag scan, use a prespecified simultaneous inference procedure, such as time-block resampling with bands based on the maximum deviation across lags. Label single-lag intervals as pointwise when reported. Report winter-by-winter sensitivity and limit claims when a small number of winters or events dominates the result. [Künsch on block bootstrap](https://doi.org/10.1214/aos/1176347265) · [Wilks on multiple testing in atmospheric science](https://journals.ametsoc.org/doi/10.1175/BAMS-D-15-00267.1)
- **Held-out winters.** Freeze the selected lag or window, event definitions, matching rules, uncertainty procedure, and criteria for interpretation before opening the reserved winters. Day 14 is one candidate among the 31 daily lags. Report how large the selected effect is and how uncertain it remains. If no credible lead emerges, report the full range examined and the effect sizes the available data can plausibly support.

## Forecast validation

Use walk-forward development folds by winter and reserve later winters for final verification. For each issuance, retain the measurement time, estimated or recorded availability time, and the start and end of the target. Train only on targets whose verification intervals finish and whose outcomes can be known before the next evaluation period. Fit all transformations, thresholds, feature selection, and calibration inside the training process. When historical observation latency is unknown, document the proxy and repeat with conservative delays. Keep any revised archival observations used in those runs identifiable.

**Minimum set of models.** Estimate a seasonal storm probability from prior winters using a smoothed day-of-season rate and the same threshold and lead definition. Fit the pop rule with historical storm frequencies conditional on pop status. Then fit a simple logistic model using the seasonal baseline and the single-buoy feature. A starting specification is $\operatorname{logit}(p_t) = \alpha + g(\mathrm{season}_t) + \beta X_t$, where $p_t$ is the storm probability, $\alpha$ the intercept, $g$ the term for seasonal variation, and $\beta$ the coefficient on the wave-height change $X_t$. Publish the smoothing, coefficients, scaling, and training periods used. A richer network model adds buoy variables on the same calendar and target, so its gain can be measured separately from model or coverage changes.

| Score | Equation | How to read it |
| --- | --- | --- |
| Brier score | $\mathrm{BS} = \frac{1}{n}\sum_t (p_t-Y_t)^2$ | Lower is better. Here $n$ is the number of verified forecasts. A 70% event forecast scores 0.09 when the event happens. |
| Paired Brier improvement | $\Delta\mathrm{BS} = \mathrm{BS}_{\mathrm{reference}}-\mathrm{BS}_{\mathrm{candidate}}$ | Positive values favor the candidate on the same issuance dates and verifying targets. Resample paired errors in time blocks for uncertainty. |
| Brier skill score | $\mathrm{BSS} = 1-\mathrm{BS}_{\mathrm{candidate}}/\mathrm{BS}_{\mathrm{reference}}$ | Positive values indicate gain relative to the reference. The ratio requires a nonzero reference score. |

Show a reliability plot with sample counts, scores by lead and winter, storm base rates, and the share of issue dates with available predictions. Compare each new input group with the standalone forecast and, when appropriate, with another model that differs only by that group. Report common-case skill and actual forecast coverage. Keep the reference forecast and target definition visible on every plot. Use the broader [roadmap scorecard](research_plan.md#4-score-the-standalone-buoy-forecast) for precipitation amounts and event timing. [Gneiting and Raftery on probabilistic scoring rules](https://doi.org/10.1198/016214506000001437)

## Figures, tests, and choices to freeze

Publish a station and winter coverage plot, a worked precipitation example from source rows to label, the complete lag curve, a timeline of a hit, a missed storm and a false alarm, and paired score and reliability plots. In each caption state what the figure answers, the sample and units, the reference, and how uncertainty was estimated. Make the plot data available with the run record.

Before final testing, record the station time convention, permitted reporting delay, valid-data coverage threshold, pop rule and merge gap, storm grouping gap, target and sensitivity windows, winter dates, matching rules, candidate lags, block lengths, estimation method, and score comparisons. Use small tests for reset and gap handling, threshold boundaries, clock alignment, repeat pop crossings, overlapping targets, and deliberately late observations that must be excluded.

## Methods for later phases

Use the same review format as each experiment moves from the [roadmap](research_plan.md) into implementation. Publish its equations, parameter units, expected limitations, baseline, and held-out checks before making scientific claims.

| Study | Scientific specification to publish |
| --- | --- |
| Local forecasting and snow conversion | Define model selection by issue and valid time, the exact blending and bias-correction rules, and how precipitation phase and snow-to-liquid ratio convert liquid-equivalent forecast amounts to fresh-snow depth. Verify against measured fresh snowfall and report uncertainty in both precipitation and conversion. |
| Spatial downscaling | Define the terrain-derived predictors, spatial scale and resolution, distance to verifying stations, and how spatial holdouts and elevation bands test transfer to new locations. Publish a coverage and uncertainty map alongside snowfall. |
| Storm updates and local sensors | Define the rule that combines observed accumulation with remaining forecast precipitation, which time intervals each covers, and how delayed data is treated. Replay past storms as observations arrive and compare with archived unadjusted forecasts. Document calibration and siting before using personal station data. |
