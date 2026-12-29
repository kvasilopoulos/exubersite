---
title: "Volatility-robust tests: replication"
blurb: "Tests robust to time-varying innovation variance: time-transformed, kernel-purged, WLS, sign-based, and stochastic-coefficient routes."
order: 2
---
This page sets our numbers beside the published ones for each volatility-robust method, and reports the size and power we measured where a paper gives nothing to compare with. Size is the rejection rate when there is no bubble, and it should sit near the nominal level. Power is the rejection rate when there is one. Every number below comes from a script at the bottom of the page, which you can run yourself. The [Methodology tab](/volatility/methodology) explains the methods, and the papers are listed in the [bibliography](/replication/references#volatility-robustness).

| Method | What we compared | Result |
|---|---|---|
| [Time-transformed test](#time-transformed-test) | STADF critical values against the published triple | Same direction and size of deviation as Monte Carlo noise |
| [Kernel-purge test](#kernel-purge-test) | Critical values against Table I of the paper | Within 0.04 at every level |
| [WLS test and union](#wls-test-and-union) | Size under the null | All three statistics within noise of 5% |
| [Sign-based test](#sign-based-test) | Critical values, invariance, size under level shifts | Matches Table 1 at $T = 200$; ordering of sizes agrees |
| [Wild bootstrap](#wild-bootstrap) | Size and power against Table 1 of Harvey et al. (2016) | Within Monte Carlo error in every cell |
| [Phillips–Shi wild bootstrap](#phillipsshi-wild-bootstrap) | The bootstrap series by hand, size under a volatility shift, the S&P 500 example | Exact match by hand; oversized when volatility rises |
| [Skewness-corrected wild bootstrap](#skewness-corrected-wild-bootstrap) | Multiplier moments, power, size | Conservative in small samples, as the paper finds |
| [Sieve bootstrap](#sieve-bootstrap) | Appendix B of Pavlidis et al. (2016), Table 5.1 of Pedersen & Schütte (2020), panel size and power, four versions of the bootstrap process | Size near 5% in every design; only the version exuber uses holds size |
| [Stochastic explosive coefficient](#stochastic-explosive-coefficient-test) | Size and power against the paper's findings | Reproduces the main finding |
| [SV-ADF dating](#sv-adf-dating) | Date accuracy and false alarms | Detects every simulated bubble; dates collapse less precisely |

## Time-transformed test

The paper gives one anchor, for STADF at a minimum window of $r_0 = 0.1$. We simulated the null distribution with $n = 300$, a minimum window of 30 and 4000 replications.

| | 10% | 5% | 1% |
|---|---|---|---|
| Published (Whitehouse 2019) | 2.319 | 2.626 | 3.223 |
| Simulated | 2.355 | 2.715 | 3.435 |
| Absolute difference | 0.036 | 0.089 | 0.212 |

The simulated values sit a little above the published ones, in the same direction at every level. The published values are asymptotic ($T \to \infty$) and ours are for $T = 300$, so a small gap is expected, and a second seed gave $(2.399, 2.737, 3.346)$. For comparison, the GSTADF statistic, which the paper does not tabulate, has critical values $(3.157, 3.436, 4.302)$ under the same setup.

On a series that follows a unit root, turns explosive ($\rho = 1.04$) and then collapses, `radf_tt()` gives a GSTADF statistic of 5.781, well above every critical value in the table.

Script: [radf_tt_validation.R](#script-radf_tt_validation).

## Kernel-purge test

Table I of Harvey, Leybourne, Taylor & Zu (2024) gives critical values for the $\mathrm{PSY}_\sigma$ statistic. We simulated the null distribution of `radf_kp()` at $n = 400$, which is a row of the table, with 800 replications.

| | 10% | 5% | 1% |
|---|---|---|---|
| Published (Table I, $T = 400$) | 1.712 | 1.935 | 2.296 |
| Simulated ($n = 400$, 800 replications) | 1.752 | 1.944 | 2.324 |
| Absolute difference | 0.040 | 0.009 | 0.028 |

At $n = 300$ the simulated values $(1.685, 1.897, 2.337)$ fall below those of `radf_mc_cv(300)`, which are $(1.873, 2.121, 2.429)$. Dividing by an estimated volatility path, rather than the true one, plausibly shrinks the effective variance a little in finite samples.

Script: [radf_kp_validation.R](#script-radf_kp_validation).

## WLS test and union

The paper reports bootstrap $p$-values for the authors' own FTSE and S&P 500 series and publishes no table of critical values. Those $p$-values cannot be reproduced without their data and their random draws, so the check we can run is the size under the null. We simulated random walks with $n = 150$, 150 replications and 199 bootstrap draws, at a nominal 5%.

| Statistic | Rejection rate |
|---|---|
| $\sup\mathrm{DF}$ | 0.033 |
| $\sup\mathrm{BZ}$ | 0.060 |
| $U$ | 0.053 |

All three rates are within Monte Carlo noise of the nominal level. The paper's own table agrees with its text on the qualitative result: $\sup\mathrm{DF}$ rejects for none of the six series, $\sup\mathrm{BZ}$ rejects at 5% for daily FTSE and for all three S&P 500 frequencies, and $U$ keeps those rejections at a weaker level for monthly S&P 500.

Script: [radf_sbz_validation.R](#script-radf_sbz_validation).

## Sign-based test

**Invariance.** A series and the same series multiplied by a strongly time-varying volatility pattern (factors 0.1, 10 and 1 over three segments) give identical `sadf` and `gsadf` statistics, to the last digit.

**Critical values.** At $T = 200$ and a minimum window of $0.1\,T$, the simulated critical values for $s\mathrm{PSY}$ (`gsadf_cv`) are $(3.482, 3.900, 4.925)$ against $(3.469, 3.901, 4.957)$ in Table 1 of the paper, for 10%, 5% and 1%. For $s\mathrm{PWY}$ (`sadf_cv`) they are $(2.337, 2.665, 3.403)$ against $(2.405, 2.735, 3.434)$. At $T = 100$ the match is looser, and the published 1% value for $s\mathrm{PSY}$ of 13.056 reflects the extreme-value behaviour that the paper notes for small samples and high quantiles. The finite-sample values converge to their limit slowly, so a comparison needs the matching $T$. A simulation at $T = 300$ lies between the paper's rows for $T = 200$ and $T = 400$.

**Power.** With the simulated 95% critical value of `radf_sign_cv()`, the test rejects a mildly explosive alternative 96.7% of the time (30 replications).

**Level shifts.** Table 1 of Harvey, Leybourne, Tatlow & Zu (2025) gives the empirical size at a nominal 5% when the number of level shifts grows at rate $\sqrt T$. We replicated the case with $k = 2$, $\mu = 5$, $p = 0.8$ and $T = 400$, using 500 replications against the paper's 2000.

| Statistic | Published size | Our size |
|---|---|---|
| PSY | 0.337 | 0.302 |
| $s\mathrm{PSY}$ (`radf_sign()`) | 0.121 | 0.090 |
| $\bar s\mathrm{PSY}$ (`radf_sign_dm()`) | 0.050 | 0.036 |

The ordering and magnitudes agree. PSY is badly oversized, $s\mathrm{PSY}$ mildly so, and the demeaned statistic is closest to the nominal level and slightly conservative. The differences are within Monte Carlo noise at 500 replications.

**Dating.** Under a pure random walk ($n = 100$, minimum window 20, 200 test replications) the false-alarm rate of the boundaries used by `datestamp()` is 5.5% for `radf_sign()` and 3.5% for `radf_sign_dm()`, at a nominal 5%. On a synthetic bubble where `radf()` detects 16% of the time, `radf_sign()` detects 20% and `radf_sign_dm()` detects 8%. The demeaned version pays for its robustness to level shifts with lower power.

Scripts: [sign_based_invariance_and_power.R](#script-sign_based_invariance_and_power), [sign_based_finite_T_crosscheck.R](#script-sign_based_finite_T_crosscheck), [radf_sign_dm_levelshift_validation.R](#script-radf_sign_dm_levelshift_validation).

## Wild bootstrap

`radf_wb_cv()` implements the wild bootstrap of Harvey, Leybourne, Sollis & Taylor (2016). The PWY test (the SADF test) is oversized when the volatility of the shocks rises during the sample, because a test calibrated on a homoskedastic random walk reads the rise as explosive behaviour. The wild bootstrap rebuilds the series from its own first differences, each multiplied by an independent $N(0, 1)$ draw, so the bootstrap series keeps the pattern of the variance over time and has a unit root.

With the same random draws, `radf_wb_dgp_hlst()` reproduces Algorithm 1 of the paper exactly, for normal and Rademacher multipliers. We then ran the design of Table 1: $T = 200$, a single volatility shift at fraction $\tau$ of the sample, a minimum window of 20, no lags, 499 bootstrap draws and the 5% level. Size uses 500 replications against the paper's 5000 (Monte Carlo standard error 0.010), and power uses 250.

| $\sigma_1/\sigma_0$ | $\tau$ | PWY | PWY, paper | Wild bootstrap | Wild bootstrap, paper |
|---|---|---|---|---|---|
| 1/6 | 0.3 | 0.020 | 0.022 | 0.036 | 0.035 |
| 1/3 | 0.3 | 0.022 | 0.022 | 0.030 | 0.035 |
| 3 | 0.3 | 0.420 | 0.387 | 0.058 | 0.064 |
| 6 | 0.3 | 0.602 | 0.616 | 0.084 | 0.078 |
| 1/6 | 0.5 | 0.034 | 0.034 | 0.038 | 0.034 |
| 1/3 | 0.5 | 0.040 | 0.034 | 0.048 | 0.034 |
| 3 | 0.5 | 0.404 | 0.372 | 0.052 | 0.065 |
| 6 | 0.5 | 0.630 | 0.615 | 0.064 | 0.074 |
| 1/6 | 0.7 | 0.054 | 0.040 | 0.046 | 0.033 |
| 1/3 | 0.7 | 0.042 | 0.040 | 0.026 | 0.033 |
| 3 | 0.7 | 0.342 | 0.299 | 0.058 | 0.063 |
| 6 | 0.7 | 0.582 | 0.571 | 0.054 | 0.079 |
| 1 | 0.5 | 0.064 | 0.050 | 0.048 | 0.038 |

The PWY test rejects up to 63% of the time when volatility rises, and the wild bootstrap brings it back to between 5% and 8%, as in the paper. Power, with a bubble over $(0.4T, 0.6T]$ and $\tau = 0.5$, also matches:

| $\sigma_1/\sigma_0$ | $\delta_1$ | PWY | PWY, paper | Wild bootstrap | Wild bootstrap, paper |
|---|---|---|---|---|---|
| 1 | 0.04 | 0.660 | 0.637 | 0.636 | 0.621 |
| 1 | 0.06 | 0.868 | 0.857 | 0.860 | 0.852 |
| 3 | 0.04 | 0.788 | 0.746 | 0.516 | 0.456 |
| 3 | 0.06 | 0.888 | 0.876 | 0.756 | 0.729 |

Script: [radf_wb_validation.R](#script-radf_wb_validation).

## Phillips–Shi wild bootstrap

`radf_wb_ps_cv()` implements the composite bootstrap of Phillips & Shi (2020). With a fixed seed, the bootstrap series equals eq. (19) of the paper written out by hand (difference 0) for lag 0 and lag 2, with and without a training sample `tb`. With `adflag = 2`, on data whose differences follow an AR(1) with coefficient 0.6, the critical values are $(2.642, 3.038, 3.793)$ at 90%, 95% and 99%. Lag-2 statistics on separately drawn paths of the same design give $(2.799, 3.149, 3.943)$, so the bootstrap statistics carry the lags. Exuber 2.0.0 and earlier computed them without lags, which put the 95% value of this example at 5.49.

The bootstrap draws each shock at a random date, so the bootstrap shocks have the same variance in every period whatever the data look like. Under a mid-sample volatility shift on the design above (500 replications, 199 draws), the 5% rejection rates are:

| $\sigma_1/\sigma_0$ | SADF, Phillips–Shi | SADF, wild bootstrap | GSADF, Phillips–Shi | GSADF, wild bootstrap |
|---|---|---|---|---|
| 1/3 | 0.018 | 0.044 | 0.008 | 0.018 |
| 1 | 0.034 | 0.028 | 0.012 | 0.010 |
| 3 | 0.360 | 0.080 | 0.156 | 0.062 |
| 6 | 0.596 | 0.094 | 0.324 | 0.084 |

The Phillips–Shi critical values hold size when volatility is constant or falls, and reject far too often when it rises. Use `radf_wb_cv()` when volatility may rise during the sample.

On the S&P 500 price-dividend ratio of the paper (January 1973 to July 2018, $T = 547$, a minimum window of 47, `tb = 71`, lag 0), the 95% critical value is 1.119, against 0.996 from `psymonitor::cvPSYwmboot()`. That function draws a single multiplier and recycles it for every period. Scaling a whole path by one constant leaves every ADF statistic unchanged, so it is in effect an i.i.d. residual bootstrap. With psymonitor's critical value, the BSADF of `radf()` finds all nine published episodes, with ends at most a month apart, although it splits November 1996 to February 1997 in two. With exuber's higher value, the short episodes of 1986, January 1996 and May 1996 drop out.

Script: [radf_wb_ps_cv_paper_validation.R](#script-radf_wb_ps_cv_paper_validation).

## Skewness-corrected wild bootstrap

- The multiplier has the moments that Hafner (2020) states. A simulation with more than 500,000 draws gives a mean near 0, a variance near 1 and a third moment near 1.
- Under a mildly explosive alternative with ordinary innovations, `dist_skew = TRUE` rejects 86.7% of the time (30 replications).
- With the paper's own innovation distribution, the negative log-$\chi^2(1)$ distribution, the rejection rate at a nominal 5% is 3.3% without added heteroskedasticity (60 replications) and 0% with a deterministic volatility pattern added (80 replications). The test is conservative in small samples, which agrees with the paper's finding that it is undersized and that the effect grows with global heteroskedasticity.
- Log-$\chi^2$ innovations with a mild explosive alternative ($\rho = 1.06$) give no power in short samples. That distribution produces occasional extreme single-step outliers, and in a short series one of them can dominate the sum of squared residuals in both the observed and the bootstrap statistics. Normal innovations with the same alternative give strong power, so this is a property of the noise process and not of the correction.

Scripts: [hafner_dist_skew_moments_and_regression.R](#script-hafner_dist_skew_moments_and_regression), [hafner_dist_skew_power_and_size.R](#script-hafner_dist_skew_power_and_size).

## Sieve bootstrap

`radf_sb_cv()` gives critical values for the panel GSADF statistic of Pavlidis et al. (2016), the supremum over time of the cross-sectional mean of the BSADF paths. For each series it fits an autoregression with an intercept to the first differences, resamples whole rows of the residual matrix so that the correlation across series is kept, and rebuilds the paths from them (Appendix B of the paper). A panel with one series is the univariate sieve bootstrap test of Pedersen & Montes Schütte (2020).

**Appendix B.** An independent implementation of Appendix B and `radf_sb_distr()` give the same bootstrap distribution: 95% quantiles of 1.291 and 1.258, and a Kolmogorov–Smirnov $p$-value of 0.863.

**Univariate size.** Pedersen & Schütte (2020, Table 5.1) report the size of the GSADF test with sieve-bootstrap critical values at $T = 100$, with the lag chosen by BIC. With 300 replications (Monte Carlo standard error 0.013):

| Innovations | Mean BIC lag | Size at 5% | Paper |
|---|---|---|---|
| White noise | 0.08 | 0.060 | 0.05 |
| MA(1), 0.5 | 1.45 | 0.047 | 0.04 |
| MA(1), 0.8 | 2.96 | 0.063 | 0.05 |
| MA(3), 0.8, 0.5, 0.3 | 1.40 | 0.053 | 0.03 |
| AR(1), 0.5 | 1.04 | 0.030 | 0.05 |
| AR(1), 0.8 | 1.10 | 0.043 | 0.06 |

Every candidate lag is fitted on the same observations, so the choice does not depend on the units of the series. Until 2026-12-29 each lag was fitted on its own, shorter sample. BIC then chose 1.92 lags on average for white noise, and the size at 5% ranged from 0.020 to 0.063.

**Panel size and power.** With five series, $T = 100$ and 199 draws, the size at 5% is 0.060 for independent random walks, 0.037 with a cross-correlation of 0.8, 0.073 with a drift of 0.2 and 0.040 for AR(1) differences with one lag. When two of the five series contain a bubble, the test rejects 92.7% of the time.

**The bootstrap process.** We compared four versions of the bootstrap process on the same simulated panels: with or without the intercept, and with or without centering each resample of residuals. Exuber uses the intercept with centering. Appendix B keeps the intercept and does not center, and Pedersen & Schütte use neither. Exuber 2.0.0 dropped the intercept, and 2.1.0 restored it. The table gives the size at 5% (400 replications, 199 draws, $T = 100$, lag 0, Monte Carlo standard error 0.011).

| Version | $N = 5$, no drift | $N = 5$, drift 0.2 | $N = 1$, no drift |
|---|---|---|---|
| Intercept, centered (exuber 2.1.0) | 0.043 | 0.040 | 0.050 |
| Intercept, not centered (Appendix B) | 0.013 | 0.025 | 0.028 |
| No intercept, centered (exuber 2.0.0) | 0.135 | 0.703 | 0.102 |
| No intercept, not centered (Pedersen & Schütte) | 0.058 | 0.418 | 0.060 |

`radf()` fits an intercept, so the null distribution of the statistic depends on the drift, and the bootstrap has to reproduce it. Without the intercept, a drift in the data makes the test reject far too often. Without centering, the mean of each resample adds to the estimated drift and the test becomes conservative. Only the version exuber uses holds size in all three designs.

**Lag selection.** On data with AR(2) autocorrelation, `type = "bic"` picks a nonzero lag. On pure random-walk data the most frequent choice is 0 across 8 independent draws. A single draw is not conclusive, because BIC can pick a nonzero lag by chance in any one finite sample.

Scripts: [radf_sb_validation.R](#script-radf_sb_validation), [radf_sb_dgp_variants.R](#script-radf_sb_dgp_variants), [radf_sb_cv_aic_bic_validation.R](#script-radf_sb_cv_aic_bic_validation). The second needs only `install.packages("exuber")` and runs in about five minutes.

## Stochastic explosive coefficient test

We checked the implementation against the asymptotic critical values of Table I of Kurozumi & Nishi (2025) and then measured size and power at a nominal 5% with $n = 200$.

| Statistic | SSU | GSSU | UR | GUR | CS | GCS | CSSQ | GCSSQ |
|---|---|---|---|---|---|---|---|---|
| Size (300 replications) | 0.067 | 0.060 | 0.050 | 0.057 | 0.043 | 0.047 | 0.023 | 0.037 |
| Power, stochastic coefficient ($c_1 = 3$, $a = 4$) | 0.90 | 0.97 | 0.87 | 0.96 | 0.01 | 0.01 | 0.85 | 0.78 |
| Power, deterministic coefficient ($c_1 = 10$, $a = 0$) | 1.00 | 1.00 | 1.00 | 1.00 | 0.53 | 0.53 | 1.00 | 1.00 |

Power uses 100 replications with the bubble over the second half of the sample. A separate SSU run gives rejection rates of 12.0%, 9.0% and 2.7% at the 10%, 5% and 1% levels, so SSU is mildly oversized.

The results reproduce the main finding of the paper. The CUSUM-type tests lose essentially all power once the coefficient is stochastic, SSU and the squared CUSUM keep it, and the union stays close to the better of its two parts. On a deterministic explosive process SSU has 80.0% power against 90.0% for SADF, which is the trade-off the paper describes. On a stochastic-coefficient process SSU has 85.0% power (60 replications).

`ssu_test()` and `cusum_test()` are also available in pyexuber and agree with the R values on a shared input.

Script: [radf_ssu_validation.R](#script-radf_ssu_validation).

## SV-ADF dating

On a synthetic bubble followed by a collapse, `datestamp(option = "svadf")` detected the bubble in 100% of 20 replications. The mean absolute error of the origination date was 4.95 periods and that of the collapse date was 20.25 periods. Collapse is dated less precisely because the expanding window dilutes a downward signal after a collapse more than it dilutes the upward signal at origination, which is a general property of single-recursion statistics.

Under the null (60 replications, pure random walk) the false-alarm rate is 13.3%. This counts any origination crossing in a 150-period path, which offers many more chances to cross than a single-point 10% test, so the figure is not comparable with a per-point level.

Script: [datestamp_svadf_validation.R](#script-datestamp_svadf_validation).
