# Wasatch Wave Watch roadmap

*From Pacific swell to Wasatch snow.*

Wasatch Wave Watch is an experimental, open-source project for understanding and forecasting mountain weather in Utah. It starts by testing the Powder Buoy idea and grows toward a Wasatch conditions site with long-range storm outlooks, probabilistic snowfall, live storm tracking, maps, and transparent forecast verification. The project is a personal research and engineering effort, with reproducible science and a manageable local workflow guiding the build.

Start with simple baselines and use atmospheric physics to guide new features. Compare each addition on the same cases, quantify uncertainty, and publish inconclusive results alongside improvements. Preserve raw observations and original forecast runs so experiments can recreate what was available at issuance.

The [scientific review guide](scientific_review.md) explains how to audit a study. The [Phase 1 methods protocol](scientific_protocol.md) defines the proposed math, assumptions, figures, and reproducibility requirements for the first study.

1. [Pacific buoy research](#phase-1--pacific-buoy-research)
2. [Short- and medium-range forecasts](#phase-2--short--and-medium-range-forecasts)
3. [Spatial Wasatch snowfall forecasts](#phase-3--spatial-wasatch-snowfall-forecasts)
4. [Live storm monitoring](#phase-4--live-storm-monitoring)
5. [Personal weather station](#phase-5--personal-weather-station)
6. [Raspberry Pi operations](#phase-6--raspberry-pi-operations)
7. [Website and notifications](#phase-7--website-and-notifications)

## Phase 1 — Pacific buoy research

The reference study is complete. See [EXP-001](../research/experiments/EXP-001.md) for its frozen comparisons, final results, and reproducibility record, and [the source inventory](data_sources.md) for observed coverage.

### Research questions

1. **Test the Powder Buoy on its own.** After a wave-height jump at NOAA station `51101`, when, if at all, do the odds of a Snowbird storm increase after accounting for seasonality? Does that signal improve forecasts over seasonal climatology in winters held out from model development?
2. **Build a better Powder Buoy.** How much do additional measurements at `51101`, a second Hawaiian buoy, and a wider Pacific network improve on the standalone forecast? Run this comparison even if the one-buoy result is inconclusive.

`51101` is the primary test station because the repo already fetches it and Mike Ruzek identified it as the buoy he used after switching from a nearby station. His original tracking began with `51001`, so test that station on its own as a historical comparison before combining the two. The published Powder Buoy method centers on a sharp rise in significant wave height and a roughly two-week lead. [Ski Utah interview](https://www.skiutah.com/blog/authors/lexi/a-swell-buoy) · [KPCW interview](https://www.kpcw.org/summit-county/2024-12-10/powder-buoy-blog-snow-predictions-coincidence-vs-science) · [Powder Buoy method](https://powderbuoy.com/what-is-a-buoypop-101/)

Swell can carry evidence of strong winds far from where the waves were generated. Its period and direction may help distinguish events that look similar in wave height. Treat the timing of swell arrivals at buoys and the timing of precipitation at Snowbird as separate measurements. [NOAA wave measurement procedures](https://www.ndbc.noaa.gov/wavemeas.pdf) · [NDBC measurement descriptions](https://www.ndbc.noaa.gov/faq/measdes.shtml)

### Starting point

| Source | What the repo can fetch today | Next investigation |
| --- | --- | --- |
| NOAA NDBC `51101` | Significant wave height in metres and UTC timestamps from NOAA CoastWatch. A live fetch included observations back to February 2008. | Inventory cadence, gaps, quality flags, station metadata, and additional variables. |
| NOAA NDBC `51001` | Acquisition still to be implemented. | Compare its archive and recent observations with `51101`. Check wind, pressure, and swell fields alongside total wave height. |
| Additional North Pacific buoys | Candidates for the network experiment. | Screen stations off Alaska and the California, Oregon, and Washington coasts. Choose candidates by location, coverage, available measurements, and overlap with the Hawaiian buoys. |
| USDA Snowbird `766:UT:SNTL` | Daily accumulated water-year precipitation (`PREC`), snow water equivalent (`WTEQ`), and snow depth (`SNWD`). A live fetch returned records starting in August 1989. | Verify reporting intervals, units, quality flags, and the usable period for each variable. Check observed and summarized air temperature and identify sources of measured fresh snowfall for later validation. |

The checked-in entry points are [the buoy fetcher](../fetch_powder_buoy.py) and [the Snowbird fetcher](../fetch_snowbird_data.py). They generate local CSVs. The historical overlap for modeling depends on valid observations on both sides of each forecast window.

Snowbird SNOTEL is at approximately 9,170 feet. Use the USDA Air and Water Database (AWDB) for its history and inventory nearby verification sites at Alta-Collins, Brighton, in both Cottonwood canyons, and across the Wasatch as direct snowfall records become available. [Snowbird site information](https://wcc.sc.egov.usda.gov/nwcc/site?sitenum=766) · [AWDB API](https://wcc.sc.egov.usda.gov/awdbRestApi/)

### 1. Verify data coverage

- Inventory both NOAA buoys and Snowbird by station, variable, and winter. Record coordinates and elevation where applicable, units, typical sampling intervals, coverage, missingness, quality flags, known instrument changes, and outages.
- Check NOAA's historical and near-real-time records for total significant wave height, dominant period and wave direction, swell height, period and direction, wind-wave height and period, wind speed and direction, sea-level pressure and pressure tendency, air temperature, dew point, and sea-surface temperature where available. Check spectral coverage and consider regional observing networks for missing fields. [NDBC historical archives](https://www.ndbc.noaa.gov/historical_data.shtml)
- Document what the sources expose about the time an observation became available. Where publication times are unavailable, write down a conservative issuance cutoff and test how sensitive the results are to a reporting delay.
- Compare usable coverage for `51101` alone and for both buoys together. Pick walk-forward folds and final test winters from coverage and data quality before exploring relationships or tuning models.

**Done when** `docs/data_sources.md` documents the sources and limitations, and a repeatable coverage report identifies the winters eligible for each comparison.

### 2. Build the historical dataset

- Extend the existing fetchers to cover both buoy stations and preserve source responses before filtering. Record retrieval time, station, query, original units, quality flags where available, and source identifiers. Keep raw and generated files under the ignored `data/` directory.
- Write cleaned hourly buoy and daily Snowbird Parquet tables. Standardize measurement units and preserve the original timestamp alongside UTC. Flag sensor anomalies and station downtime. Map each Snowbird date to its verified measurement interval before joining with buoy observations.
- Derive daily liquid-equivalent increments from valid consecutive cumulative readings within a water year. Handle the October 1 reset using a documented boundary rule. Flag unresolved resets, negative corrections, and multi-day gaps. Represent uncertain daily increments as missing and leave windows with missing increments unlabelled. Keep measured zeroes.
- Include small regression fixtures for the water-year reset, gaps, negative corrections, missing values, and timestamps near a forecast cutoff.

**Done when** one documented workflow rebuilds the cleaned tables and a quality report shows the records and intervals excluded from research, with reasons.

### 3. Test the Powder Buoy hypothesis and define storms

- Define a buoy pop using the recent rise in `51101` significant wave height. Choose the rise window and threshold on development winters, record the choices, and freeze the rule before evaluating the held-out winters. Measure pop duration using the time elapsed by issuance.
- Start by testing **every daily lag from 0 to 30 days**, with day 14 treated like any other candidate. At each lag, compare the storm probability in the following 48-hour window after a pop with the same window for comparable no-pop days from the same winter and part of the season. Count sustained rises as a single episode. Examine the time to storm onset as well as overlapping 48-hour windows.
- Plot wave-height distributions, Snowbird's seasonal precipitation climatology, conditional precipitation distributions after pops, and the full lag curve on development winters. Explore Pearson and Spearman correlations where appropriate, including lagged relationships between buoys. Report differences in storm probability and event counts. Use block bootstrap intervals and consider seasonally constrained permutations to account for autocorrelation and testing many lags. Check whether the pattern is a narrow peak, a broad window, or varies across winters or parts of the season. If a pattern reaches the edge of the search range, consider extending the range using development data.
- Choose any candidate lead or window on the development winters and record the choice before opening the final test winters. On those winters, check whether the candidate timing repeats and report its effect and uncertainty. An inconclusive result can mean there is no consistent lag in the available data. Track false alarms and missed storms throughout.
- Start with a proposed primary event of at least **0.25 inches of liquid-equivalent precipitation in 48 hours**. Compare thresholds of 0.10, 0.50, and 1.00 inches and windows of 24 and 72 hours as sensitivity checks. For event-level evaluation, choose and document a dry-gap rule to group related periods into a single storm.
- Use precipitation increments for the primary target. Keep snow depth and snow water equivalent as context. Use direct measurements for fresh snowfall validation, since settling, compaction, wind redistribution, and melting also change snow depth.

**Done when** an exploratory notebook and written target definition document the initial choices, uncertainty, and storm examples on development data.

### 4. Score the standalone buoy forecast

- At each daily issuance time, use features available by that cutoff. In development, evaluate each forecast lead in the search range by predicting the probability that the 48-hour window starting at that lead exceeds the primary threshold. Carry the selected leads or windows into the held-out evaluation. Start same-day forecast targets after issuance and verify that target data cannot enter the inputs.
- Fit seasonal storm probability, the frozen `51101` pop rule with training-period event frequencies for probability scoring, and a `51101` wave-height-only logistic model. Compare expected precipitation from seasonal climatology and simple lagged linear regression. Once event definitions are stable, evaluate storm arrival windows and liquid accumulation across a storm cycle. Record the skill of the simple pop rule separately from that of the fitted one-buoy model.
- Use walk-forward validation by winter. Fit climatology, thresholds, scaling, feature selection, and hyperparameters using training data only. Exclude training examples whose target windows cross an evaluation boundary. Freeze choices before scoring the final test winters.
- Score each lead on identical issuance dates and winters. Use the Brier score difference with a paired confidence interval as the primary measure of forecast improvement. Report sample sizes and results by winter, including performance during significant storms. Use the scorecard below where each model produces the relevant output.

| Forecast output | Measures |
| --- | --- |
| Storm and threshold probabilities | Brier score and skill against climatology, reliability, precision and recall, precision-recall AUC, ROC-AUC, and false alarm and detection rates. |
| Liquid precipitation amount | MAE, RMSE, mean bias, correlation, and skill against seasonal climatology. |
| Quantiles or predictive distributions | Quantile loss, continuous ranked probability score (CRPS) for distributions, and prediction interval coverage. |
| Individual storms | Detection rate, false alarm ratio, missed storms, arrival timing error, and error in storm-total precipitation. |

**Done when** a repeatable evaluation produces a report and run record with source snapshots, code revision, target definition, issuance schedule, split dates, model settings, scores, and limitations.

### 5. Measure what a wider buoy network adds

- First enrich `51101` with lagged values, rolling mean, minimum, maximum, and standard deviation, rates of change, seasonal anomalies, and percentile-based pop thresholds. Test pop magnitude, duration, frequency, and time since the most recent pop. Add dominant period, wave direction, swell measurements, wind, and pressure anomalies and tendencies, then test interactions among useful variables. Encode directional features with sine and cosine. Compare feature groups to see whether period or direction adds information beyond wave height.
- Run the same wave-height tests on `51001` alone, then combine the two Hawaiian stations. Add Alaska and West Coast stations in groups. Test whether the order and timing of rises across stations, along with wave direction, distinguish events that reach Snowbird from ones that miss it.
- Compare each larger model with the frozen `51101` forecast on the same issuance dates, targets, and test winters. Keep the model family and feature types comparable when testing added stations. Remove one station or feature group at a time to measure its contribution. Report paired skill gains, uncertainty, and how often each forecast can run with the observations available.
- Use development folds for station selection, feature selection, and calibration. Freeze the standalone and network models before scoring both on the reserved winters.
- Evaluate distributed lag models, generalized additive models, quantile regression, and tree-based models such as random forests, LightGBM, and XGBoost once the linear baselines are reproducible. Consider LSTMs and temporal convolutional networks if simpler models show skill and enough training data is available.

**Done when** the report identifies which feature groups help on independent winters, how large their gains are, and whether forecast probabilities are calibrated.

### Phase 1 deliverable

Report which lags or windows show an association, how uncertain their timing is, and whether the pattern repeats in held-out winters. Report forecast skill for `51101` against seasonal climatology and the gain from additional measurements or stations over the standalone forecast. A detectable association can coexist with limited forecast skill. Report any inconclusive or negative findings alongside where and when the models improve.

Use the buoy-only report to decide which buoy features, if any, to carry into forecast post-processing. The local numerical forecast work can proceed even if the buoy signal proves weak. Phase 1 runs locally with the existing Python and `uv` workflow.

### First implementation change

Build the first coverage report from the existing `51101` and Snowbird outputs to establish the longest usable period for the standalone test. Add `51001` coverage and identify the matched windows for the first two-buoy comparison. Inventory the Alaska and West Coast candidates while the single-buoy experiment is under development.

## Phase 2 — Short- and medium-range forecasts

The [first Snowbird forecast pilot](../research/experiments/EXP-003.md) now issues probabilities at leads of 0–3 days using the [audited Snowbird clock](../research/experiments/EXP-004.md). Additional buoy and gauge-input results are in [EXP-005](../research/experiments/EXP-005.md) and [EXP-006](../research/experiments/EXP-006.md).

Develop site-specific precipitation, temperature, wind, and probabilistic snowfall forecasts for Snowbird. Start with archived GFS, GEFS, and HRRR runs. Compare against the NOAA National Blend of Models (NBM), and evaluate ECMWF IFS, AIFS, and ensembles, RRFS, or other models as archive coverage and research needs allow. Candidate access routes include NOAA open data on AWS, the University of Utah HRRR Zarr archive and Weather Center, ECMWF Open Data, the Open-Meteo Previous Runs and Single Runs APIs, and Herbie.

- **Recreate historical issuance.** Store model and version, initialization time, availability time, valid time, lead, ensemble member, grid coordinates, pressure level or height, variable, value, and units. For every hindcast, select the runs and observations available at that issuance. Use reanalysis for historical diagnosis, and include past reanalysis features in operational backtests only when their release timing supports it.
- **Build point forecasts.** Start with quantitative precipitation forecasts, near-surface temperature, and winds from raw model output, simple bias correction, and equal-weight blending. Then test weights based on past performance, lead time, or storm regime, plus ML bias correction, quantile regression, and ensemble calibration. Evaluate liquid precipitation before converting it to snowfall. Score improvements against the raw models and NBM on matched dates, including major storms. Report quantity error and bias, probability calibration, CRPS or quantile loss where appropriate, and interval coverage.
- **Add Wasatch-specific physics.** Test upslope moisture flow, mountain orientation, grid-to-station elevation differences, and stability for orographic precipitation. Evaluate wind perpendicular to the mountain barrier, geopotential height, precipitable water, integrated vapor transport, and wind, humidity, and dew point profiles. For Great Salt Lake effect, test lake temperature and extent, lake-to-air temperature difference, regional temperature gradients, wind and fetch, moisture, instability, and shear. Use Salt Lake Valley and canyon observations to study inversions, lapse rates, humidity gradients, frontal timing, freezing levels, and differences in valley and mountain precipitation.
- **Estimate snowfall and its uncertainty.** Compare a simple snow-to-liquid ratio with estimates using precipitation phase, wet-bulb temperature, temperature and humidity profiles including 700 and 850 hPa, vertical motion, wind, and dendritic growth zone conditions. Verify snowfall against direct fresh-snow observations where available. Use Alta-Collins, Brighton, and other canyon sites to expand the verification record as coverage permits.

### Long-range predictors beyond the buoys

After the buoy-only benchmark, compare archived GFS and ECMWF forecasts with the same forecasts augmented by buoy features on matched issuance dates and supported leads. Test North Pacific sea-level pressure, 500 hPa heights, jet position and strength, integrated vapor transport, atmospheric rivers, sea-surface temperature anomalies, and climate patterns such as PNA, MJO, and ENSO. Candidate sources include archived global runs, ERA5 for historical diagnosis, and NOAA climate indices and ocean data. Remove groups of features in turn to measure what each contributes. Investigate whether ridges explain Wasatch misses and whether buoy patterns help distinguish storms that reach Utah from those that reach Jackson Hole using independent observations at both destinations. [Powder Buoy discussion of ridge-related misses](https://powderbuoy.com/what-is-a-buoypop-101/)

**Deliverable** An issuance-aware Snowbird hindcast, a comparison report by lead and storm regime, and a point forecast with calibrated precipitation and snowfall probabilities wherever observations support verification.

## Phase 3 — Spatial Wasatch snowfall forecasts

Expand from Snowbird to Alta, Brighton, Solitude, Little Cottonwood Canyon, and Big Cottonwood Canyon. Begin with elevation bands and physically informed statistical downscaling. Derive slope, aspect, orientation, wind exposure, topographic shielding, and solar exposure from digital elevation models and meteorological inputs. Combine those features with forecast grids, historical snowfall observations, and station networks.

- Produce spatial snowfall and precipitation estimates with uncertainty by canyon and elevation. Test snow density, solar exposure, wind redistribution, and snow preservation estimates as additional products.
- Validate with independent sites and hold out entire stations where the network supports it. Mark which locations and variables have direct verification and which terrain estimates are experimental. Expand into the northern and southern Wasatch as station coverage supports evaluation.

**Deliverable** A verified pilot map for the two Cottonwood canyons, with a station holdout report and uncertainty attached to the published estimates.

## Phase 4 — Live storm monitoring

Build a nowcast that updates storm estimates as observations arrive. Start with SNOTEL, local weather stations, and updated HRRR forecasts. Evaluate NOAA radar and MRMS precipitation estimates, observed wind, temperature and humidity, and Great Salt Lake observations where they add useful coverage. Track observation time, receipt time, and freshness, including during source outages.

- Track observed precipitation, current intensity, estimated start and end, remaining precipitation, and revised totals and prediction intervals. Preserve the original forecast and each update so the forecast and its revisions can be compared with observations.
- Replay past storms in the order observations would have arrived. Compare timing and accumulation errors against the original forecast, including cases with delayed reports or poor radar coverage.

**Deliverable** A storm timeline showing what was observed, what remains forecast, and whether updates improve on the original outlook.

## Phase 5 — Personal weather station

Run a parallel experiment in the Salt Lake Valley. Start with an ESP32 or STM32, temperature and humidity, pressure, a weatherproof enclosure, and a radiation shield. Add wind speed and direction sensors, solar power, or LoRa when they serve a specific experiment. Sample on a regular interval, send timestamped readings to the Raspberry Pi over MQTT or HTTP, and record siting, calibration, and outages.

Compare readings with professional stations before testing whether the data helps identify frontal passages, pressure changes, inversions, or valley-to-mountain gradients. Evaluate forecast performance with and without the personal station before using it as a model input.

**Deliverable** A documented, quality-checked local feed and a comparison against nearby stations. This experiment can progress independently of the forecast models.

## Phase 6 — Raspberry Pi operations

Keep historical processing and training on the workstation. Deploy versioned models for lightweight inference on the Raspberry Pi. Use cron or systemd timers to fetch buoy, SNOTEL, weather station, and model data, build features, run forecasts, publish and archive the results, and evaluate alert triggers.

Save the model version, issue time, inputs, and forecast for each run. Track job status and data freshness. Keep the last successful forecast visible with its original issuance time during outages, and verify that jobs can recover without duplicate forecasts or notifications. Introduce a lightweight HTTP API when a publishing client needs one.

**Deliverable** An unattended local forecast cycle that archives each forecast and surfaces stale inputs or failed runs, with a documented recovery procedure.

## Phase 7 — Website and notifications

Start with a personal-use site backed by archived forecasts and current observations. Expand toward public access as forecast verification and operational reliability support it. Choose the frontend and backend once the forecast products and publishing needs are clear.

| Site area | What it shows |
| --- | --- |
| Pacific Watch | Live buoy observations, station map, recent and historical buoy pops, supported long-range storm probabilities and arrival windows, and relevant atmospheric patterns. |
| Storm Watch | Hourly and daily snowfall forecasts, storm totals, exceedance probabilities, uncertainty, model comparisons, and changes between runs. |
| Wasatch Map | Snowfall by location and elevation, weather stations, wind and terrain exposure, aspect, and clearly labelled experimental snow quality and preservation estimates. |
| Conditions | Current SNOTEL, recent measured snowfall, wind, temperature, snowpack, official resort conditions, and personal station readings when available. |
| Avalanche information | Official Utah Avalanche Center danger ratings, avalanche problems, observations, and forecasts, with attribution, issuance times, and links to the original products. Present official guidance in its own section and label project maps as experimental weather and terrain estimates. |
| Forecast verification | Archived forecasts alongside observations, skill by lead and winter, model comparisons, calibration, false alarms, missed storms, and performance during major events. |

Add opt-in alerts for long-range storm potential, significant snowfall, overnight powder, major confidence changes, strong winds, and updates to official avalanche products. Give users controls for locations and thresholds, and include the forecast issue time and source in alerts.

**Deliverable** A conditions site that lets a reader check the current outlook, see its uncertainty and update time, and look up how comparable past forecasts performed.

## Technical direction and research records

- **Research.** Use the existing Python and `uv` setup with pandas, Matplotlib, and Jupyter notebooks. Bring in NumPy, SciPy, statsmodels, and scikit-learn as analysis and modeling require them. Evaluate xarray for weather grids, Polars for tabular processing, and boosted trees when the experiment calls for them.
- **Storage.** Use local files first, with raw source snapshots and Parquet for cleaned observations, features, and point forecasts. Add DuckDB for analytical queries and Zarr for multidimensional grids as needed. Revisit services such as PostgreSQL, Redis, distributed queues, and cloud infrastructure when a concrete operational need appears. Keep raw data, credentials, trained model artifacts, and generated outputs out of Git.
- **Experiment record.** Keep stable hypothesis, method, and experiment IDs in the [research directory](../research/README.md). Record source snapshots and coverage, code revision, issue and target times, forecast horizon, feature and model settings, training and verification winters, baseline, metrics, results by lead, uncertainty, and limitations. Introduce MLflow once model training calls for a run registry.

### Proposed repository layout

Keep the current fetchers as the initial entry points. Add these paths as the corresponding tasks begin.

| Path | Purpose |
| --- | --- |
| `docs/data_sources.md` and `docs/experiment_log.md` | Data inventory, coverage and quality notes, and experiment decisions and results. |
| `notebooks/01_data_exploration.ipynb`, `02_buoy_lag_analysis.ipynb`, `03_storm_event_analysis.ipynb`, `04_baseline_models.ipynb` | Exploration in research order. Move reusable transforms and scoring into Python modules. |
| `src/wasatch_wave_watch/` | Ingestion, preprocessing, features, storm detection, models, validation, and forecasting. |
| `data/raw/`, `data/processed/`, and `data/features/` | Source snapshots, cleaned observations, and derived inputs. |
| `configs/`, `experiments/`, and `tests/` | Experiment settings, reproducible runs, and small verification fixtures. |
| `scripts/` and `outputs/` | Operational entry points and generated reports and forecasts. |
| `AGENTS.md` | Repo-specific working instructions when there are conventions worth recording. |
