---
title: "Volatility-robust tests: methodology"
blurb: "How each volatility-robust test removes, bypasses or models changing variance, with the formulas and what to know before using it."
order: 1
---
The GSADF test assumes that the variance of the innovations is constant. When the variance changes over time, the standard critical values no longer control the size of the test: it flags bubbles in series that have none, which is called over-rejection. The methods on this page are different remedies for that problem. Each one either removes the volatility from the data, makes the test statistic insensitive to it, or builds critical values that reflect it.

The remedies target non-stationary volatility, meaning a permanent shift or trend in the unconditional variance of the innovations. Stationary GARCH-type volatility has a flat variance profile in large samples and leaves plain `radf()` correctly sized.

| Method | Function | How it deals with volatility | Needs a bootstrap |
|---|---|---|---|
| [Time-transformed test](#time-transformed-test-stadf-and-gstadf) | [`radf_tt()`](/reference/radf_tt) | Stretches calendar time until the variance is constant | No |
| [Kernel-purge test](#kernel-purge-test) | [`radf_kp()`](/reference/radf_kp) | Divides each change by an estimate of the volatility | No |
| [WLS test and union](#wls-test-with-kernel-volatility-and-the-union-statistic) | [`radf_sbz()`](/reference/radf_sbz), [`radf_sbz_union()`](/reference/radf_sbz_union) | Weights observations by their estimated volatility | Yes |
| [Sign-based test](#sign-based-test) | [`radf_sign()`](/reference/radf_sign), [`radf_sign_dm()`](/reference/radf_sign_dm) | Uses only the signs of the changes | No |
| [Skewness-corrected wild bootstrap](#skewness-corrected-wild-bootstrap) | [`radf_wb_cv()`](/reference/radf_wb_cv) | Resamples with a right-skewed multiplier | Yes |
| [Sieve bootstrap](#sieve-bootstrap-for-autocorrelated-innovations) | [`radf_sb_cv()`](/reference/radf_sb_cv) | Resamples from an autoregressive fit | Yes |
| [Stochastic explosive coefficient](#stochastic-explosive-coefficient-test) | [`ssu_test()`](/reference/ssu_test), [`cusum_test()`](/reference/cusum_test) | Tests a different alternative, with a random coefficient | No |
| [SV-ADF dating](#sv-adf-dating) | [`datestamp()`](/reference/datestamp) with `option = "svadf"` | Dating thresholds that tolerate persistent volatility | No |

The [Guide](/volatility) shows each function on an example. The [Replication tab](/volatility/replication) sets our numbers beside the ones in the papers. The papers are listed in the [bibliography](/replication/references#volatility-robustness).

## Time-transformed test (STADF and GSTADF)

Kurozumi, Skrobotov & Tsarev (2024) start from a simple observation. If we knew how the variance moved over the sample, we could stretch calendar time where the variance is high and compress it where it is low, until the rescaled series has constant variance. An ordinary test on the rescaled series would then be valid. The authors show that this still works when the variance path is estimated from the data. The null distribution of the resulting statistic is the same whatever the volatility path was, so the critical values can be simulated once from a plain random walk, with no bootstrap and no dependence on your data. `radf_tt_cv()` does this.

The statistic works on the series with its first observation subtracted, $\check y_t = y_t - y_0$, and fits no intercept. On each window $[r_1, r_2]$ it is the $t$-statistic on $\beta$ in

$$
\Delta \check y_t = \beta\, \check y_{t-1} + e_t .
$$

The supremum over window ends gives STADF, which is the single-supremum counterpart of SADF. The supremum over both window starts and ends gives GSTADF. The estimate of the variance profile comes from a kernel estimate of the local autoregressive coefficient, and the profile is the normalized cumulative sum of the squared local residuals.

What to know before using it:

- The default bandwidth is $h = T^{-2/5}$. The paper chooses it by leave-one-out cross-validation, and we use a fixed rule instead. You can set `h` yourself.
- `radf_tt()` supports no augmentation lags, as in the paper's simulations.
- Because the statistic fits no intercept, its values differ from those of `radf()` on the same data.
- The paper anchors one published critical value, for STADF with a minimum window of $r_0 = 0.1$: 2.319, 2.626 and 3.223 at the 10%, 5% and 1% levels. It gives none for GSTADF, so use `radf_tt_cv()` for those.
- `radf_tt_cv()` also returns the time-varying boundaries that `datestamp()` and `autoplot()` need.

Reference: Kurozumi, Skrobotov & Tsarev (2024), *Journal of Financial Econometrics*.

## Kernel-purge test

Harvey, Leybourne, Taylor & Zu (2024) remove the volatility directly. The test estimates the spot volatility $\hat\sigma_t$ with a Gaussian kernel, divides each first difference by it and cumulates the result into a volatility-standardized series. It then runs the unmodified GSADF test on that series.

The null limit of the purged statistic equals the standard homoskedastic GSADF limit. The Monte Carlo critical values of `radf_mc_cv()` therefore apply as they are, and `tidy()`, `autoplot()` and `datestamp()` work on the result. This is the test that stays closest to plain `radf()`.

`radf_kp()` implements the with-intercept statistic of the paper. The paper's without-intercept variant and the union of the two are not included.

Reference: Harvey, Leybourne, Taylor & Zu (2024), *Journal of Time Series Analysis*.

## WLS test with kernel volatility and the union statistic

Harvey, Leybourne & Zu (2019) keep the data as they are and change the regression. The test is a weighted-least-squares version of the supremum ADF test, with weights from a kernel estimate of the time-varying volatility (a Gaussian kernel, with the bandwidth chosen by leave-one-out cross-validation). Down-weighting the noisy stretches gives the test more power than plain `radf()` when volatility moves.

The null distribution of this statistic still depends on the volatility path, so size is controlled with a wild bootstrap. The bootstrap runs jointly for the classic statistic, $\sup\mathrm{DF}$, and the weighted one, $\sup\mathrm{BZ}$. `radf_sbz()` with `radf_sbz_cv()` returns the weighted test with full `datestamp()` and `autoplot()` support.

Neither statistic dominates, so the paper also proposes rejecting when either one does. The union statistic is

$$
U = \max\!\left(\sup\mathrm{DF},\ \frac{q_{\mathrm{DF}}}{q_{\mathrm{BZ}}}\,\sup\mathrm{BZ}\right) > q_{\mathrm{DF}},
$$

where $q_{\mathrm{DF}}$ and $q_{\mathrm{BZ}}$ are the bootstrap critical values at the chosen level. The scaling constant makes the union correctly sized in large samples. The constant depends on both statistics being computed on the same bootstrap draws, so `radf_sbz_union()` is one bundled call with its own class and has no `datestamp()` or `autoplot()` support beyond its own methods.

Reference: Harvey, Leybourne & Zu (2019), *Econometric Reviews*.

## Sign-based test

The sign of a first difference depends only on which side of zero the innovation falls, so it carries no information about the innovation variance. Harvey, Leybourne & Zu (2020) build the test on the cumulated signs

$$
C_t = \sum_{i \le t} \operatorname{sign}(\Delta y_i)
$$

in place of the level $y_t$. The statistic is the double-supremum recursive Dickey–Fuller construction of PSY, applied to $C_t$ and fitted without an intercept: $C_t = \rho(r_1, r_2)\, C_{t-1} + e_t$. Its null distribution does not depend on the volatility process at all, and this holds exactly in finite samples, not only asymptotically. Critical values are simulated once from a random walk with `radf_sign_cv()`, and no bootstrap is needed.

`radf_sign_dm()` handles a second problem, deterministic level shifts. Harvey, Leybourne, Tatlow & Zu (2025) replace the cumulated sign with a version that subtracts an expanding-window mean,

$$
\tilde C_t = \sum_{i=2}^{t} \left\{ \operatorname{sign}(\Delta y_i) - \frac{1}{i-1} \sum_{j=2}^{i} \operatorname{sign}(\Delta y_j) \right\}.
$$

The standard PSY test is badly oversized once the number of level shifts grows with the sample, even for shifts of moderate size. The sign-based statistics need only a restriction on how many shifts there are, and none on their size.

What to know before using it:

- Both functions return the time-varying boundaries for `datestamp()` and `autoplot()`.
- The correction for serial correlation in the second paper, which adds lagged changes to the regression, is not included. Like the no-shift version, `radf_sign()` assumes serially uncorrelated innovations.
- Invariance has a price in power. In our check, the demeaned version detects less often than `radf_sign()`.

References: Harvey, Leybourne & Zu (2020), *Econometric Theory*; Harvey, Leybourne, Tatlow & Zu (2025), *Oxford Bulletin of Economics and Statistics*.

## Skewness-corrected wild bootstrap

The wild bootstrap of Harvey et al. (2016) resamples the residuals multiplied by random draws, which preserves their volatility pattern. Hafner (2020) changes the multiplier so that the bootstrap works better when returns are both heteroskedastic and right-skewed, as cryptocurrency returns are. The multiplier is

$$
w_t = \frac{u_t}{\sqrt 2} + \frac{v_t^2 - 1}{2}, \qquad u_t, v_t \overset{\text{iid}}{\sim} N(0, 1) \text{ independent},
$$

which has mean 0, variance 1 and third moment 1. It replaces the normal or Rademacher multiplier in the bootstrap $y^*_t = w_t \hat e_t$, and nothing else in the wild bootstrap changes.

Set `dist_skew = TRUE` in `radf_wb_cv()` or `radf_wb_distr()`. The option cannot be combined with `dist_rad = TRUE`. The skewness of the multiplier is fixed. It is not matched to the skewness of your series.

Reference: Hafner (2020), *Journal of Financial Econometrics*.

## Sieve bootstrap for autocorrelated innovations

Autocorrelated innovations distort the size of the test when the lag order of the regression is fixed too low. Pedersen & Montes Schütte (2020) show that choosing the lag order by BIC, with a maximum lag, repairs the size. `radf_sb_cv()` implements the sieve bootstrap that follows from this. It fits an autoregression of order $p$ to the first differences, resamples the residuals and rebuilds bootstrap paths from them.

The `type` argument selects the lag: `"fixed"` keeps the lag you supply, and `"aic"` or `"bic"` choose it for each series up to `max_lag`. The lag used is the largest one chosen across the series, so it is common to all of them, in line with the single `lag` argument of `radf()`.

Reference: Pedersen & Montes Schütte (2020), *Journal of Empirical Finance*.

## Stochastic explosive coefficient test

This family does not address volatility. It is on this page because it comes from the same journal issue and tests a different departure from the standard model. Kurozumi & Nishi (2025) let the explosive coefficient itself be random,

$$
\rho_t = 1 + \frac{c_1}{T} + \frac{a\, u_t}{\sqrt T},
$$

where $u_t$ is i.i.d. with mean zero and unit variance. Every other test in the package assumes the fixed form $1 + c/T^{\alpha}$. The motivation is that the speed of explosion looks unstable within a bubble episode. The innovation variance is constant.

`ssu_test()` computes the stochastic-unit-root statistic. It regresses squared differences on squared lagged levels, $(\Delta y_t)^2 = \mu^2 + \omega\, y_{t-1}^2 + \eta_t$, and tests $\omega$ with a bias-corrected $t$-statistic. The supremum over window ends gives SSU, and the supremum over window starts and ends gives GSSU (`type = "gssu"`). The asymptotic critical values at 10%, 5% and 1% are 2.90, 3.30 and 4.20 for SSU and 4.83, 5.37 and 6.81 for GSSU. The default minimum windows are the ones the paper recommends, and they differ between the two tests.

Neither SSU nor the SADF family dominates, so the paper recommends a union of rejections. `ssu_test(union = TRUE)` computes

$$
\mathrm{UR} = \max\!\left( \frac{\mathrm{SADF}}{cv_{\mathrm{SADF}}},\ \frac{\mathrm{SSU}}{cv_{\mathrm{SSU}}} \right),
$$

compared with 1.16, 1.13 and 1.09 at the three levels, and the analogous GUR with 1.11, 1.10 and 1.08. SSU is better when the coefficient is stochastic ($a \ne 0$) and SADF is better when it is deterministic ($a = 0$).

`cusum_test()` computes four CUSUM-type statistics from the partial sums of $\Delta y_t$ and of $(\Delta y_t)^2$: `"cs"`, `"gcs"`, `"cssq"` and `"gcssq"`. With $\sigma^2 = \operatorname{mean}((\Delta y)^2)$,

$$
S_k = \frac{\sum_{t \le k} \Delta y_t}{\sigma \sqrt T},
$$

and CS is $\max_k S_k$. The squared version works on the centred partial sums of $(\Delta y_t)^2$ and is two-sided. The CUSUM-type tests lose their power once the coefficient is stochastic, whereas SSU and the squared CUSUM keep it.

Reference: Kurozumi & Nishi (2025), *Journal of Time Series Analysis*.

## SV-ADF dating

SV-ADF extends the recursive ADF test to volatility that is itself nearly a unit-root process, for example

$$
\log \sigma_t^2 = \phi_n \log \sigma_{t-1}^2 + \eta_t, \qquad \phi_n \to 1 \text{ slowly}.
$$

The other methods on this page need the volatility to be a fixed function of calendar time. SV-ADF allows it to be random and highly persistent, as in a GARCH model with $\alpha + \beta$ close to 1. The statistic is $\tau(\hat\rho_\tau - 1)$, the number of observations times the estimated autoregressive root minus one, for every expanding window of $\tau$ observations.

Sarkar & Wells (2026) calibrate the thresholds by simulation. Origination is dated where the statistic first stays above $\log(\tau)/10$ for at least `min_duration` consecutive points. Collapse is dated where it first stays below $\log(\tau)/2$ for that long, and the search starts $\log(n)$ periods after the origination. Both thresholds depend only on the sample size. `min_duration` defaults to the $\log(n)$ rule used elsewhere in exuber, in place of the paper's rule in terms of data frequency.

Use `datestamp(data, option = "svadf")`. The option is experimental. The asymptotic theory is in a companion paper that is an arXiv preprint and has not been peer reviewed, which is a lower bar than for the other sources in the package.

Reference: Sarkar & Wells (2026), *Frontiers of Mathematical Finance*.
