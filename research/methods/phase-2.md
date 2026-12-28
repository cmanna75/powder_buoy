# Phase 2 methods

See [EXP-003 design](../experiments/EXP-003-design.md) for the model comparisons and evaluation split. The baseline target is 6.35 mm (0.25 in) of liquid-equivalent precipitation at Snowbird in a complete 48-hour window.

## MET-008 — Align the Snowbird daily counter

A present USDA AWDB `PREC` record labelled local date $d$ represents the counter at the close of that accumulation day. For ordinary days, the associated boundary is

$$
b(d) = \mathrm{midnight}_{\mathrm{UTC}-08}(d+1)
     = (d+1)\ 08{:}00\ \mathrm{UTC}, \qquad P(d)=C(d)-C(d-1).
$$

Here $C$ is the water-year counter in inches of water and $P$ is liquid-equivalent precipitation in inches over the labelled day. The start is $b(d)-24$ hours. At the September 30 close, the daily product preserves the pre-reset counter while the hourly midnight record has reset. The September 30 difference uses the two daily counters. The October 1 increment remains unresolved across the reset. The station reports on a fixed UTC−08 clock. [USDA station information](https://wcc.sc.egov.usda.gov/nwcc/site?sitenum=766) · [AWDB API](https://wcc.sc.egov.usda.gov/awdbRestApi/)

**Independent check.** Pin four hourly gauge responses and compare each daily value with the hourly counter at its old and corrected boundaries. The corrected match had zero absolute error on 47 ordinary days versus 18 exact matches out of 47 at the legacy boundary. The September 30 reset boundary is listed separately. The [audit code](../../src/wasatch_wave_watch/clock_audit.py), [interval implementation](../../src/wasatch_wave_watch/dataset.py), and [regression fixture](../../tests/test_phase1.py) record the rule.

## MET-009 — Form GEFS ensemble and atmospheric predictors

Let $t_0$ be the archived 00 UTC model initialization and $t=t_0+8$ h the daily issue. The pilot uses steps through about five days. The provider reports that the first 16 days are usually available just under seven hours after initialization. The eight-hour cutoff is a documented availability proxy for the historical runs. [Archive and variables](https://dynamical.org/catalog/noaa-gefs-forecast-35-day/) · [Archive validation and release timing](https://dynamical.org/catalog/noaa-gefs-forecast-35-day/validation/)

At lead $L$ days, the target window is $(t+24L,\ t+24L+48]$ in hours. Let $R_{mi}$ be GEFS member $m$'s mean precipitation rate (mm/s of liquid water) over model interval $i$, and let $w_i$ be the number of seconds that interval overlaps the verifying window. The member total $Q_m$ and ensemble raw probability $p$ are

$$
Q_m=\sum_i w_iR_{mi},
\qquad
p=\frac{1}{N}\sum_{m=1}^{N}\mathbf{1}[Q_m\ge 6.35\ \mathrm{mm}].
$$

For an 08 UTC start, the 06–09 UTC rate contributes one hour. The last interval contributes only the portion inside the window. This assumes a constant average rate within each model interval. Require every rate interval for a usable member and at least 24 members for a case. Keep a model mean and member standard deviation in mm. The local GEFS point is 40.5° N, 111.75° W. Average forecast precipitable water (kg/m²) and eastward 100 m wind (m/s) over the window and members as moisture and flow features. Average 500 hPa geopotential height in metres at 45° N, 130° W as a simple upstream circulation feature. These are forecast proxies, with limits set by terrain representation and analysis scale. [GEFS reader](../../src/wasatch_wave_watch/gefs.py) · [Integration tests](../../tests/test_phase2.py)

## MET-010 — Learn local probabilities and measure the contribution of buoys

Use separate models by lead. A regularized logistic model estimates a local storm probability from seasonal harmonics and selected inputs. With standardized predictors $x_j$, fitted intercept $a$, and coefficients $\beta_j$,

$$
p_{\mathrm{local}}=\left[1+\exp\left(-a-\sum_j \beta_j x_j\right)\right]^{-1}.
$$

Logistic fits use training medians with missingness indicators, standardized columns, and L2 regularization $\alpha=2$. The seasonal baseline uses annual and semiannual harmonics. The shallow boosting sensitivity uses 70 iterations, at most seven leaves per tree, minimum 25 rows per leaf, learning rate 0.06 and L2 penalty 3. Buoy features retain the Phase 1 trailing observation cutoff and use wave level and rise, dominant period, pressure, and wind speed and circular direction. The closest observation sites tested are Oregon, California, and Washington; the larger set includes Alaska and Hawaii.

Score case-level probabilities using the [Brier definition](../../docs/scientific_protocol.md#forecast-validation) and compare matched forecasts. For the combined 0–3 day estimate, average losses across all four leads on each date before resampling the daily vector in blocks within winters. This keeps overlapping verifying windows together. [Model and scoring code](../../src/wasatch_wave_watch/phase2.py)

## MET-011 — Shrink the buoy adjustment toward the weather forecast

Treat the calibrated GEFS probability $p_0$ as a fixed offset in a logistic model. For standardized buoy predictors $z$ and fitted coefficients $\beta$, use

$$
p_1 = \operatorname{logit}^{-1}\left(\operatorname{logit}(p_0)+z^\top\beta\right).
$$

Fit $\beta$ by minimizing mean binary log loss plus $\lambda\lVert\beta\rVert_2^2/2$. The predictors are the West Coast measurements in MET-010. No intercept is fitted for the adjustment. Training uses out-of-fold GEFS forecasts. Choose the regularization on earlier development winters and allow the adjustment to fall back to $p_0$ if no West Coast wave record is usable or if no penalty improves development scores. This model tests smaller additions from buoys after the unrestricted fits in EXP-003. [Offset model](../../src/wasatch_wave_watch/phase2_sensitivity.py) · [EXP-005](../experiments/EXP-005.md)

## MET-012 — Add recent Snowbird gauge observations

For forecast issue $t$, let $P(u)$ be the verified precipitation increment in inches for the interval ending at $u$. Apply a 24-hour delay. The two gauge features are $P(t-24\,\mathrm{h})$ and $\sum_{j=1}^3 P(t-24j\,\mathrm{h})$. Require all constituent intervals for the three-day sum. Add them to the calibrated GEFS logistic model, then test the same specification with the West Coast buoy features. Keep the output and reference cases paired and reuse the Phase 2 Brier and time-block procedure. The availability delay is a conservative proxy for an observation archive that can be revised. [Implementation](../../src/wasatch_wave_watch/phase2_gauge.py) · [EXP-006](../experiments/EXP-006.md)
