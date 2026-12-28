# EXP-021 methods

Definitions for the methods introduced by [EXP-021](../experiments/EXP-021.md). Bibliography keys refer to [references.bib](../references.bib).

## `MET-023` Storm features from buoys

**Directed wave power.** $E = H^2 T$, with $H$ significant wave height (m) and $T$ dominant period (s) [@ndbcWaveCalc]. With $\theta$ the direction waves come from and $\beta$ the bearing to Snowbird (degrees),

$$E_{\text{along}} = E\cos(\theta + 180^\circ - \beta), \qquad E_{\text{across}} = E\sin(\theta + 180^\circ - \beta)$$

Example: 3 m, 15 s waves moving straight toward Snowbird give 135 m² s along and 0 across.

**Distance to the parent storm.** Deep-water waves of frequency $f$ travel at $g/(4\pi f)$. Swell from one storm at distance $R$ therefore rises in frequency at

$$\frac{df}{dt} = \frac{g}{4\pi R}, \qquad R = \frac{g}{4\pi\, df/dt}$$

Example: a rise of 0.0135 Hz per day gives about 5,000 km. Used only for a rising frequency, periods of at least 12 s and 1,000 ≤ R ≤ 12,000 km. It fails when two swells overlap or local wind waves dominate.

**Pressure-pattern motion.** Fit $p = p_0 + g_x x + g_y y$ (hPa; $x$ east and $y$ north in 1000 km) to at least three buoys. With $\Delta p$ the 24-hour change, the pattern moves along its gradient at

$$c = -\frac{\Delta p / 86400}{|\nabla p|}$$

Example: a gradient of 8 hPa per 1000 km and a 24-hour fall of 6.9 hPa give 10 m/s. The gradient is held to at least 2 hPa per 1000 km and speed to ±40 m/s. The estimate assumes one plane covers the whole northeast Pacific, which is crude when several storms are present.

Every feature uses observations up to 05 UTC on the issue date, at lags of 0, 1, 2 and 4 days, with the seasonal cycle removed. Code: [`features.py`](../../src/exp021/features.py).

## `MET-024` Nested winter cross-validation

For each winter $w$, models train on the other winters only. Inside those, five folds of whole winters choose the candidate with the lowest squared error, and one candidate is climatology. Skill is

$$100 \times \frac{\overline{e^2_{\text{clim}} - e^2_{\text{model}}}}{\overline{e^2_{\text{clim}}}}$$

averaged over winters. The p-value randomly flips the sign of each winter's gain 100,000 times.

- **Why this form.** Days within a winter share storms, so whole winters are held out. Choosing the model inside the training winters keeps the choice from leaking into the score.
- **Example.** Errors of 0.10 for climatology and 0.09 for the model give a skill of 10%.
- **Assumes** winters are independent and training on later winters is acceptable for estimating skill. This is not a replay of past forecasts.
- **Fails when** a signal is too weak for 20 winters. The planted-signal test measures this.

Code: [`run.py`](../../src/exp021/run.py). Tests: [`test_exp021.py`](../../tests/test_exp021.py).
