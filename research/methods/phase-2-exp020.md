# EXP-020 methods

Definitions for the methods introduced by [EXP-020](../experiments/EXP-020.md). Bibliography keys refer to [references.bib](../references.bib) and [references-exp020.bib](../references-exp020.bib).

## Windows

Issue date $D$ means 12 UTC. Lead $k$ covers $D{+}k$ 08 UTC to $D{+}k{+}2$ 08 UTC, matching the `MET-001` station day. The archives store a mean rate in kg m⁻² s⁻¹ (mm s⁻¹) over the step ending at each lead. Totals are the integrated rate, with a step that crosses 08 UTC split in proportion to time, divided by 25.4 mm/in. Example: 1 mm/h over 48 h is 48 mm, or 1.89 in.

Code: [`window_sum`](../../src/exp020/data.py).

## `MET-020` Censored logistic calibration

$$\sqrt{Y} = \max(0, Z), \qquad Z \sim \mathrm{Logistic}(\mu, \sigma)$$

$$\mu = \mu_c + a + \sum_j b_j x_j, \qquad \log\sigma = \log\sigma_c + g + h\,v$$

| Symbol | Meaning | Unit |
| --- | --- | --- |
| $Y$ | Liquid precipitation in the window | in |
| $\mu_c, \log\sigma_c$ | Climatology: annual and semiannual harmonics fitted on 1990–2020 | √in, log √in |
| $x_j$ | Square root of each model's ensemble-mean total, standardized on training winters | none |
| $v$ | Log of the member spread of √total plus 0.05, averaged over models, standardized | none |
| $a, b_j, g, h$ | Fitted coefficients | √in for $a, b_j$ |

The fit maximizes the probability of each reading's ±0.05 in interval, or $P(Y<0.05)$ for a zero, minus $\tfrac{\lambda}{2}(a^2 + \sum b_j^2 + g^2 + h^2)$. The storm chance is $P(Y \ge q) = \mathrm{expit}\big((\mu - \sqrt q)/\sigma\big)$.

- **Why this form.** One fit gives every threshold and quantile, and the censoring handles dry days [@messner2014censored]. Spread controls the uncertainty [@messner2014spread]. The penalty returns the forecast to climatology when a lead holds no information.
- **Example.** With μ = 0.7 and σ = 0.2, P(Y ≥ 0.25) = expit((0.7 − 0.5)/0.2) = 0.73.
- **Valid inputs.** Nonnegative totals and complete predictors. Rows missing a predictor get no forecast.
- **Fails when** a model upgrade changes the bias, or an amount lies far beyond the training range.
- **Validation.** A test recovers known coefficients from 6,000 simulated cases within 0.02 (location) and 0.05 (scale). Reliability is in the [report](../experiments/EXP-020-report.qmd).

Code: [`fit`, `exceed`, `quantiles`](../../src/exp020/model.py) and [`Table.predict`](../../src/exp020/run.py).

## `MET-021` Buoy index

$$x_{\text{buoy}}(k) = \mathbf s^\top \hat{\boldsymbol\gamma}_k, \qquad \hat{\boldsymbol\gamma}_k = (S^\top S + \lambda_k I)^{-1} S^\top \mathbf r_k$$

$\mathbf s$ holds wave heights and rises (m), with their seasonal cycle removed and scaled to unit variance over 1990–2020. $\mathbf r_k$ is √Y minus its seasonal mean for those winters. $\lambda_k$, from 1 to 10,000, minimizes leave-one-winter-out squared error. The index enters `MET-020` as one more $x_j$.

- **Why this form.** It trains on 31 buoy winters and spends one coefficient of the short forecast record.
- **Example.** With one feature at 1.5 standard deviations and γ = 0.02, the index is 0.03 √in.
- **Assumes** the 1990–2020 relationship still holds and `51001` can stand in for `51101` before winter 2010. Missing values are set to the seasonal mean.
- **Fails when** the useful signal is not linear in height and rise. Wave direction and period are not included.

Code: [`ridge_index`](../../src/exp020/model.py) and [`add_buoy_index`](../../src/exp020/run.py).

## `MET-022` Paired block bootstrap

$$\bar d = \frac1n\sum_t \big(S_{\text{reference},t} - S_{\text{forecast},t}\big)$$

$S$ is the Brier score, CRPS (in) or quantile loss (in), all lower-is-better [@gneitingRaftery2007]. CRPS is twice the mean quantile loss over the 1% to 99% levels. Each winter is cut into 14-day blocks, and blocks are resampled within winters 10,000 times [@kunsch1989bootstrap]. The one-sided p-value is $(1 + \#\{\bar d^* \le 0\})/10001$.

- **Why this form.** Forecasts issued on neighbouring days share the same storms, so single days are not independent.
- **Example.** Scores of 0.25 and 0.16 on one day contribute 0.09 in favour of the forecast.
- **Assumes** dependence is short compared with 14 days and the tested winters represent others.
- **Fails when** there are few winters. The intervals do not include the chance that future winters differ from these four.

Code: [`block_bootstrap`](../../src/exp020/model.py) and [`compare`](../../src/exp020/evaluate.py).

## Data fields

| Field | Source | Unit | Rules |
| --- | --- | --- | --- |
| `precipitation_surface` | GEFS, IFS ENS | kg m⁻² s⁻¹ | Mean over the step; four grid points averaged; the empty first step is ignored |
| `temperature_2m` | GEFS, IFS ENS | °C | Mean of the steps inside the window |
| `Q24P1` to `Q24P9` | NBM NBP | 0.01 in | 10, 25, 50, 75 and 90% levels, 24 h ending 12 UTC |
| `S24P5` | NBM NBP | 0.1 in | Median snow, 24 h ending 12 UTC |
| Daily `PREC` | SNOTEL 766 | in | `MET-001`; a gap or a fall is missing |
| Hourly `PREC` | SNOTEL 766 | in | 24 h difference at 12 UTC; a fall over 0.15 in is missing, a smaller fall is zero |
| `SNWD` | SNOTEL 766 | in | Daily gain; falls are zero; changes over 40 in are missing |
| `TAVG` | SNOTEL 766 | °F | Kept between −40 and 90 |
