# EXP-002 methods

Definitions for the methods introduced by [EXP-002](../experiments/EXP-002.md). Precipitation labels follow `MET-001` with the end-of-day label convention described below. Bibliography keys refer to [references.bib](../references.bib).

## Label convention for `MET-001`

Let $C_D$ be the AWDB daily `PREC` value labelled $D$, in inches. It equals the hourly reading at the end of station day $D$. So $P_D = C_D - C_{D-1}$ covers $D$ 08:00 UTC to $D{+}1$ 08:00 UTC. For issue date $D$ and lag $\ell$, the target is $Y = \mathbf{1}[P_{D+\ell} + P_{D+\ell+1} \ge 0.25]$. Code: [`data.py`](../../src/exp002/data.py). Check: [`daylabel.py`](../../src/exp002_posthoc/daylabel.py).

## `MET-005` Pop as a rise from the recent low

$$R_t = \bar H_t - \min(\bar H_{t-1}, \bar H_{t-2}, \bar H_{t-3})$$

$\bar H_t$ is mean significant wave height in metres over the 24 h ending 3 h before issue day $t$ [@ndbcWaveCalc]. A pop day has $R_t \ge 1.671$ m, the development 90th percentile. An onset is a pop day with no pop day in the previous three.

- **Why this form.** A swell can build over more than one day, which a one-day difference understates.
- **Example.** Means of 2.0, 1.8, 2.4 and 3.6 m give R = 3.6 − 1.8 = 1.8 m, a pop.
- **Valid inputs.** At least 12 hourly values per window, at least two of the three earlier days, and 0 < H ≤ 20 m.
- **Fails when** an outage hides the start of a swell, or a second swell arrives within three days of the first.

Code: [`daily_buoy` and `pops`](../../src/exp002/data.py).

## `MET-006` Matched difference with shuffled winters

$$\mathrm{RD}(\ell) = \frac{1}{N}\sum_{i=1}^{N}\Big[Y_i(\ell) - \overline{Y}_{\mathrm{controls}(i)}(\ell)\Big]$$

$N$ is the number of pops. Controls are days in the same winter within 30 days of the pop, excluding pop days and the three days after them. RD is a difference in probability. The same formula applied to inches gives a precipitation difference.

For the null distribution, pair each buoy winter with a randomly chosen snow winter, keep the calendar aligned, and recompute RD 10,000 times. The one-sided p-value is $(1 + \#\{\mathrm{RD}^* \ge \mathrm{RD}\})/(10001)$. The scan-wide version compares each lag's standardized RD with the largest standardized RD in each shuffle, which addresses the many-lags problem described by @wilks2016stippling.

- **Why this form.** Shuffling whole winters keeps sustained swells, clustered storms and seasonality intact, like a block method with winter-long blocks [@kunsch1989bootstrap].
- **Example.** One pop followed by a storm, with 4 of 10 control days also followed by storms, contributes 1 − 0.4 = 0.6.
- **Assumes** winters are exchangeable. Each pop needs at least five valid control days.
- **Fails when** there are strong long-term trends, or few winters.

Code: [`association.py`](../../src/exp002/association.py).

## `MET-007` Ridge correction to climatology

$$\hat p_t = \mathrm{clip}\big(c_t + \mathbf z_t^\top \boldsymbol\beta,\ 0.01,\ 0.99\big), \qquad \boldsymbol\beta = \Big(\tfrac1n Z^\top Z + \lambda I\Big)^{-1}\tfrac1n Z^\top(\mathbf y - \mathbf c)$$

$c_t$ is a logistic climatology, quadratic in day of season. $\mathbf z_t$ holds inputs with their training seasonal mean removed, divided by their training standard deviation, so it has no units. $\lambda$ is chosen by leave-one-winter-out Brier score in development. The comparison averages the paired Brier improvement within each winter and forms a t interval over winters [@gneitingRaftery2007].

- **Why this form.** With no useful input the model returns climatology, so failure is graceful and gains are easy to read.
- **Example.** Climatology of 0.42, z = 1.5 and β = 0.04 give 0.48. If the storm happens, the Brier improvement is 0.58² − 0.52² = 0.066.
- **Missing inputs** become 0, their seasonal mean.
- **Fails when** effects are strongly nonlinear, or inputs are missing in a pattern related to storms.

Code: [`forecast.py`](../../src/exp002/forecast.py) and [`run.py`](../../src/exp002/run.py).

## Validation

`uv run --locked python -m pytest -q tests/test_exp002.py` passes six tests. A planted 40-point effect at day 14 is located with scan-wide p < 0.01. With no planted effect, between 2% and 9% of single-lag p-values fall below 0.05, as required by the test.
