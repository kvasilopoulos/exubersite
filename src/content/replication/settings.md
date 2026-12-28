---
title: "Paper defaults and our recommendations"
blurb: "Where the defaults of exuber differ from the paper behind each method, what the recommended setting improves, and the script that measures it."
order: 10
---
Most functions of exuber use the settings of the paper they implement. In a few places we recommend something else, because simulations showed that another choice keeps the error rate closer to its nominal level or gives more accurate dates. This page shows those choices with the measured gain and the script behind each number. The later sections list, for every function, where the default differs from the paper and which call gives the version of the authors.

pyexuber has the same arguments and defaults, except where the [last section](#where-pyexuber-differs) says otherwise. Python writes `TRUE` and `FALSE` as `True` and `False`.

Two terms come up throughout. The size of a test is how often it finds a bubble in data that have none. At the 5% level it should be 5%. Power is how often the test finds a bubble that is there.

## Where we recommend a different setting

The first five recommendations are the defaults, so you get them without setting anything. The last two you have to ask for.

| Setting | Paper | We recommend | Measured gain |
|---|---|---|---|
| `center` in `radf_sb_cv()` | `FALSE`, Pavlidis et al. (2016) | `TRUE` (default) | The size for a panel of 5 random walks is 4.3%, against 1.3%. The paper's version misses bubbles because its critical values are too high ([script](/replication/volatility-robustness#script-radf_sb_dgp_variants)) |
| `extra_lag` in `radf_sb_cv()` | `0`, Pavlidis et al. (2016) | `1` (default) | The size is 3.2%, against 24.0%, when the differences are autocorrelated (0.3) and `lag = 0` is too short. Power is the same or slightly higher ([script](/replication/volatility-robustness#script-radf_sb_settings_validation)) |
| `drift` in `radf_sb_cv()` | `FALSE`, Pedersen & Montes Schütte (2020). Pavlidis et al. (2016) keep it | `TRUE` (default) | The size for a panel of 5 random walks with a drift of 0.2 is 4.0%, against 70.3% ([script](/replication/volatility-robustness#script-radf_sb_dgp_variants)) |
| `require_rejection` in `datestamp()` | `FALSE` with a minimum duration of $\log n$, Phillips, Shi & Yu (2015) | `TRUE` with no minimum duration (default) | 89.8% of bubbles are dated, against 86.5%, because short episodes are kept. Random walks are dated equally often, 5.0% against 4.8% ([script](/replication/dating-and-root-inference#script-datestamp_gate_validation)) |
| Rejection of the reverse test in `radf_recovery()` | not required, Phillips & Shi (2014) | required (always) | 4.5% of random walks are dated, against 26.5% ([script](/replication/dating-and-root-inference#script-radf_recovery_validation)) |
| `min_duration` in `radf_recovery()` | $\delta \log n$, and not needed for abrupt crises, Phillips & Shi (2014) | `psy_ds(n)` when the collapse lasts several periods. The default is 0, which suits a sudden crash | For a collapse over 20 of 200 periods the start of the crisis is off by 7.4 periods on average, against 13.8. After a sudden crash `psy_ds(n)` dates only 5% of the series, against 88% ([script](/replication/dating-and-root-inference#script-radf_recovery_min_duration)) |
| Critical values of `radf_kp()` | simulated for the purged statistic, Harvey, Leybourne, Taylor & Zu (2024) | those of the paper. The default uses the ordinary ones | At $n = 300$ the 5% critical value is 1.90, against 2.13 by default, so the default rejects too rarely. Compare `gsadf` with Table I of the paper and use `minw = floor(0.1 * n)` ([script](/replication/volatility-robustness#script-radf_kp_validation)) |

The three rows on the sieve bootstrap change one setting and keep the others at our default. The version of each paper as a whole is in the next table.

| Version of the bootstrap | Call | No drift | Drift of 0.2 |
|---|---|---|---|
| Ours | `radf_sb_cv(y)` | 4.4% | 3.3% |
| Pavlidis et al. (2016) | `radf_sb_cv(y, extra_lag = 0, center = FALSE)` | 1.1% | 2.1% |
| Pedersen & Montes Schütte (2020) | `radf_sb_cv(y, extra_lag = 0, center = FALSE, drift = FALSE)` | 4.7% | 38.4% |

The table gives the size at the 5% level for 1,000 panels of 5 random walks of 100 observations, with `lag = 0` in every call ([script](/replication/volatility-robustness#script-radf_sb_versions_validation)). Pedersen & Montes Schütte study single series and choose the lag by BIC, which the simulation leaves out. Their version works well without a drift and rejects far too often with one.

The dating rule of Sarkar & Wells (2026), `datestamp(option = "svadf")`, needs a choice that the paper makes for daily data only: two months above the first threshold and one month below the second. For other frequencies we use a minimum duration of $\log n$ periods. It dates 12% of random walks of 100 observations, against 38% without a minimum duration ([svadf_dating_validation.py](/replication/volatility-robustness#script-svadf_dating_validation-py)).

These numbers come from samples of 100 observations unless stated otherwise, with 40 to 5,000 simulated series. They can differ in other samples, and each script can be run again with your own sample size.

## Differences common to most methods

The table of each method does not repeat these three:

- **Minimum window.** The default is `psy_minw(n)`, the rule $0.01 + 1.8/\sqrt T$ of Phillips, Shi & Yu (2015). Many of the other papers use 10% of the sample, which is `minw = floor(0.1 * n)`.
- **Replications.** The bootstrap functions draw 500 series and the Monte Carlo functions 1,000. Set `nboot` or `nrep` to the number in the paper.
- **Lags.** The default is no lags. Several papers choose the order by BIC in their applications, often again at each date. exuber takes one order for all windows, which you set with `lag`.


## Tests and critical values

| Function | Paper | Where the default differs | To get the authors' version |
|---|---|---|---|
| `radf()` | Phillips, Shi & Yu (2015) | nothing | default |
| `radf()$sadf` | Phillips, Wu & Yu (2011) | minimum window of 10% and up to 12 lags, tested down, in the paper | `minw = floor(0.1 * n)`. The lag search is not available |
| `radf_mc_cv()` | Phillips, Shi & Yu (2015) | 1,000 replications for 2,000, and no drift for a drift of $1/T$ | `nrep = 2000`. The drift is not available |
| `radf_wb_cv()` | Harvey, Leybourne, Sollis & Taylor (2016) | 500 draws for 499 | `nboot = 499` |
| `radf_wb_ps_cv()` | Phillips & Shi (2020) | the lag order is fixed at `adflag = 0`, and the bootstrap series has the length of the sample | `tb = minw + 24 - 1` for 24 months. BIC in each subsample is not available |
| `radf_sb_cv()` | Pavlidis et al. (2016); Pedersen & Montes Schütte (2020) | one more lag in the sieve, and each resample is centred | `extra_lag = 0, center = FALSE` for Pavlidis et al. For the second paper add `drift = FALSE, type = "bic", max_lag = floor(8 * (n / 100)^0.25)` |
| `radf_tt()` | Kurozumi, Skrobotov & Tsarev (2024) | critical values at the sample size, and the residual variance of each window | compare with the asymptotic values. The full-sample variance is not available |
| `radf_kp()` | Harvey, Leybourne, Taylor & Zu (2024/2025) | critical values of the ordinary test, where the paper simulates them for the purged statistic. Only the version with an intercept | compare `gsadf` with Table I of the paper, using `minw = floor(0.1 * n)`. The union is not available |
| `radf_wb_cv(dist_skew = TRUE)` | Hafner (2020) | the bootstrap series come from first differences, where the paper fits an autoregression chosen by BIC | not available |
| `radf_sbz()` | Harvey, Leybourne & Zu (2019) | nothing in the test. The union scales at the 5% level only | default at 5% |
| `radf_sign()` | Harvey, Leybourne & Zu (2020) | no union with the ordinary test, and the sign of a zero change is 0 | not available |
| `ssu_test()` | Kurozumi & Nishi (2025) | no union with the DF test, which the authors recommend | `union = TRUE` |
| `quantile_test()` | Wu, Shi & Wu (2025) | Gaussian kernel for Epanechnikov, 1,000 replications for 2,000 | `nrep = 2000`. The kernel is not available |
| `lbi_test()` | Breitung & Diegel (2025) | nothing without a trend | default |
| `radf_common_cv()` | Chen, Phillips & Shi (2023) | critical values from independent random walks, where the paper has a common factor and a wild bootstrap | `radf_wb_ps_cv(f, nboot = 5000, tb = psy_minw(n) + 11)` with `f <- attr(res, "prcomp")$x[, 1]` |
| `cobubble_test()` | Evripidou et al. (2022) | short-run variance, where the application has a long-run one | `lag_grid = -12:12, nboot = 5000`. The long-run variance is not available |
| `contagion_reg()` | Greenaway-McGrevy & Phillips (2016) | the delay is `d = 0`, where the paper searches 0 to 12 | not available |

## Dating

| Function | Paper | Where the default differs | To get the authors' version |
|---|---|---|---|
| `datestamp()` | Phillips, Shi & Yu (2015) | dates a series only if the overall test rejects, and has no minimum duration | `require_rejection = FALSE, min_duration = psy_ds(n)` |
| `datestamp(option = "svadf")` | Sarkar & Wells (2026) | a minimum duration of `log(n)` periods, where the paper has two months for the start and one for the end | not available. `min_duration` is one length for both |
| `radf_recovery()` | Phillips & Shi (2014/2019) | dates a series only if the reverse test rejects | not available |
| `rootstamp()` | Guo, Sun & Wang (2019) | no intercept, i.i.d. errors, and the whole episode for the part up to the peak | `rootstamp(y[start:peak])`. The rest is not available |
| `dating_hls()` | Harvey, Leybourne & Sollis (2017) | dates every series, where the authors first ask that the GSADF test rejects | run `radf(y, lag = 1)` with `radf_mc_cv(n, nrep = 10000, lag = 1)` first |
| `dating_hlw()` | Harvey, Leybourne & Whitehouse (2020) | no lag in the first step where the authors use one, wild bootstrap critical values, and the same minimum length for every regime | `cv` for other critical values. The rest is not available |
| `dating_knp()` | Kejriwal, Nguyen & Perron (2025) | trimming of 0.05, where the paper reports 0.10 and calls 0.05 very similar | `trim = 0.1` |
| `dating_pdc()` | Kurozumi & Skrobotov (2023) | least squares without weights and three regimes | `type = "wls", regimes = 4` |

## Monitoring

| Function | Paper | Where the default differs | To get the authors' version |
|---|---|---|---|
| `monitor()` | Phillips & Shi (2020) | the training window is half of the sample, and the null model comes from it | `radf_wb_ps_cv()` on the full series, with `datestamp()` |
| `monitor(boundary = "kurozumi")` | Kurozumi (2020) | training length | `r_star = 50`, 100 or 200 |
| `monitor(boundary = "fluc")` | Homm & Breitung (2012) | training length | `r_star = 0.2` |
| `monitor_cusum()` | Homm & Breitung (2012) | asymptotic constant 4.6, where their simulations use finite-sample ones | `boundary = "finite"` |
| `monitor_cusum(type = "kernel")` | Astill, Harvey, Leybourne, Taylor & Zu (2023) | fixed bandwidth, and a kernel that is positive at zero | not available |
| `monitor_lbi()` | Breitung & Diegel (2025) | training length | `r_star = 50` |
| `monitor_quantile()` | Wu, Shi & Wu (2025) | the median, and one asymptotic boundary for all dates | closest: `tau = quantile_test(y)$tau, boundary = "bootstrap", nrep = 199` |

## Where pyexuber differs

`monitor()` uses `boundary="kurozumi"` by default in pyexuber and the bootstrap in exuber. `rootstamp_episodes()` ends the sample one date earlier in pyexuber.
