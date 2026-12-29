---
title: "Real-time monitoring for bubbles"
blurb: "Sequential and real-time detection: training-vs-monitoring orchestration, CUSUM families, and closed-form boundaries."
order: 4
---
Monitoring asks a different question from the retrospective tests. Instead of testing a complete sample, it fixes a training window that is assumed to be free of bubbles and then checks each new observation as it arrives, so that the first alarm comes as soon as the series turns explosive. The methods differ in the detector they use and in how they control the false-alarm rate. There are two families. Family A is the recursive training-maximum detector of Phillips & Shi (2020), which reuses the BSADF sequence of `radf()`. Family B is the CUSUM family of Homm & Breitung (2012) and its relatives.

Status labels are the ones used in [volatility-robustness.md](/replication/volatility-robustness).

| Method | Paper | Notes |
|---|---|---|
| [Recursive monitoring, Family A: `monitor()`](#recursive-monitoring-monitor) | Phillips & Shi (2020) | |
| [CUSUM and CUSUMV: `monitor_cusum()`](#cusum-monitor_cusum) | Homm & Breitung (2012); Astill et al. (2023) | includes the finite-sample boundary of Homm & Breitung and their version for a drift |
| [FLUC statistic: `monitor(boundary = "fluc")`](#fluc-monitorboundary--fluc) | Homm & Breitung (2012) | |
| [Closed-form SADF and GSADF boundaries](#kurozumi-2020-2021-sadf-and-gsadf-boundaries) | Kurozumi (2020) | `monitor(boundary = "kurozumi", s0 = 0/0.4/0.8)` |
| [LBI test and sequential monitoring](#breitung--diegel-2025-lbi-test-and-sequential-extension) | Breitung & Diegel (2025) | `lbi_test()`, and `monitor_lbi()` with the `wCUSUM` and `mCUSUM` detectors |

All papers are listed in [references.md](/replication/references#monitoring).

## Sources

1. Homm, U. & Breitung, J. (2012). Testing for speculative bubbles in stock markets: a comparison of alternative methods. *Journal of Financial Econometrics*, 10(1), 198–231, `doi:10.1093/jjfinec/nbr009`.
2. Astill, S., Harvey, D. I., Leybourne, S. J., Taylor, A. M. R. & Zu, Y. (2023). CUSUM-Based Monitoring for Explosive Episodes in Financial Data in the Presence of Time-Varying Volatility. *Journal of Financial Econometrics*, 21(1), 187–227, `doi:10.1093/jjfinec/nbab009` ("AHLTZ"). The earlier companion, Astill, Harvey, Leybourne, Sollis & Taylor (2018), Real-Time Monitoring for Explosive Financial Bubbles, *JTSA*, 39, 863–891 ("AHLST"), compares each monitoring statistic with the maximum of the training sample and not with a CUSUM boundary.
3. Whitehouse, E. J., Harvey, D. I. & Leybourne, S. J. (2025). Real-time monitoring procedures for early detection of bubbles. *International Journal of Forecasting*, 41(3), 1260–1277, `doi:10.1016/j.ijforecast.2024.12.005`. Open access. It supplies the AHLST decision rule and false-positive-rate formula below.
4. Kurozumi, E. (2020). Asymptotic properties of bubble monitoring tests. *Econometric Reviews*, 39(5), 510–538, `doi:10.1080/07474938.2019.1697086`. It extends SADF and GSADF to a monitoring scheme, studies a CUSUM detector next to them and derives monitoring-period critical values under moderate-deviation and local-to-unity asymptotics. Kurozumi, E. (2021). Asymptotic Behavior of Delay Times of Bubble Monitoring Tests. *JTSA*, 42(3), 314–337, `doi:10.1111/jtsa.12569`, concerns the stochastic order of the detection delay.
6. Astill, S., Taylor, A. M. R. & Zu, Y. (2026). Covariate-augmented CUSUM bubble monitoring procedures. *Econometric Theory*, published online. https://doi.org/10.1017/S0266466626100383. Working paper: Essex Finance Centre Working Paper No. 94. Section 3 restates the CUSUM statistic and boundary of Homm & Breitung and the volatility-robust modification of Astill et al., with equation numbers and page references.
7. Breitung, J. & Diegel, M. (2025). Sequential Detector Statistics for Speculative Bubbles. *JTSA*, 46(5).

## The two families

**Family A** compares a training maximum with the monitoring statistic (AHLST, Whitehouse et al., Phillips & Shi). The sample is split into a training period $t = 1, \dots, T^*$, assumed free of bubbles, and a monitoring period $t = T^*+1, \dots, T$. A recursive statistic $A_{e,k}$ is computed over sub-samples of fixed length $k$ in both periods. The training maximum $A^*_{\max} = \max A_{e,k}$ becomes a fixed critical value, and monitoring rejects $H_0$ at the first $e$ with $A_{e,k} > A^*_{\max}$. AHLST prove a closed-form asymptotic false-positive rate (FPR) that depends only on the ratio of training to monitoring length (eq. 6 below). Phillips & Shi use a bootstrap in place of the closed form.

**Family B** uses CUSUM and Page-CUSUM detectors (Homm & Breitung, Astill et al., Kurozumi's CUSUM variant, Horváth & Trapani, Breitung & Diegel). A partial sum of standardised first differences $\Delta y_t$ is accumulated from the end of the training sample and compared with a boundary that grows with $t$, for example $c_t \sqrt t$. The boundary is chosen so that the cumulative false-alarm probability over the whole, possibly infinite, monitoring horizon stays below $\alpha$. This is a running standardised sum, not a recursive ADF regression. The volatility-robust variants replace the standardisation by a kernel spot-variance estimate, which resembles the kernel machinery of [SBZ](/replication/volatility-robustness#wls-test-and-union). Horváth & Trapani extend the idea to random-coefficient autoregressions (RCA) with weighted CUSUM and Page-CUSUM detectors that work for transitions in both directions between stationary and explosive regimes.

Kurozumi (2020) places SADF/GSADF-type (Family A) and CUSUM-type (Family B) monitoring in one asymptotic framework, derives monitoring-period critical values for both and studies the detection delay separately. CUSUM detects an early, short bubble faster, and ADF/BSADF-type detectors detect a middle-to-late bubble faster. A union of rejections that combines BSADF and CUSUM is possible, and is the monitoring counterpart of the [SBZ union statistic](/replication/volatility-robustness#wls-test-and-union).

## Recursive monitoring: `monitor()`

Status: done. `monitor(data, r_star = 0.5, minw, nboot, sig_lvl, lag, type, seed)` with `boundary = "bootstrap"` is in `exuber/R/monitor.R`.

Two facts make it a thin layer over existing code.

1. `radf_wb_ps_cv(..., tb = T*)` computes the training-window wild-bootstrap critical value that monitoring needs and broadcasts it as a constant boundary across the monitoring horizon.
2. The BSADF statistic of `radf()` at calendar time $t$ depends only on data up to $t$ and equals the last BSADF value of a fresh `radf(y[1:t])`. The whole monitoring path therefore comes from one full-sample `radf()` call, which is $O(T)$.

To avoid look-ahead, `monitor()` calls `radf_wb_ps_cv()` on `data[1:T*]` only. Inside `radf_wb_ps_cv()` the null-model fit (`adf_res()` in `radf_wb.R`) uses all the data it receives to estimate the bootstrap residuals and coefficients, and `tb` only truncates the simulated bootstrap sample. Passing the full series would let post-$T^*$, possibly explosive, data influence the training-window calibration.

### Settings: paper and exuber

| Setting | Authors | exuber default | To get the authors' version |
|---|---|---|---|
| Boundary | wild bootstrap (Phillips & Shi 2020, Section 2.2) | `"bootstrap"` in exuber, `"kurozumi"` in pyexuber | `boundary = "bootstrap"` |
| Regression | intercept, no trend | the same | default |
| Minimum window | $0.01 + 1.8/\sqrt T$ of the sample | the same (`psy_minw()`) | default |
| Lags | BIC with at most 6, chosen again in each sub-sample (Section 6.1) | 0, the same in every window | not available (`lag` sets one order for all windows) |
| Sample for the null model | the full sample (Step 1) | the training window | `radf_wb_ps_cv()` on the full series |
| Span over which the size is controlled | the minimum window plus $\tau_b$ observations, with $\tau_b$ = 24 months in the application | the length of the training window | `radf_wb_ps_cv(tb = ps_tb(n, "monthly", 2))` |
| Bootstrap replications | 999 (Step 4) | 500 | `nboot = 999` |
| First date monitored | the first after the minimum window (47 observations in the application) | the first after half of the sample | `radf()` and `datestamp()`, as below |
| Level | 5% | 5% | default |

The paper has no separate training window, so its procedure is closer to `radf()` with a bootstrap critical value than to `monitor()`. With monthly data the following calls reproduce it, apart from the choice of the lag in each sub-sample:

```r
stat <- radf(y)
cv <- radf_wb_ps_cv(y, nboot = 999, tb = ps_tb(length(y), "monthly", 2))
datestamp(stat, cv, require_rejection = FALSE)
```

To use lags, give the same order to `radf(lag = )` and `radf_wb_ps_cv(adflag = )`. With `type = "bic"` the criterion then chooses the order of the bootstrap null model only. pyexuber has no `ps_tb()`, and there `tb` is the minimum window plus 23. We fit the null model on the training window because a user who monitors in real time does not have the later observations, and a bubble among them would change the critical value. The price is that the boundary controls the size over a span as long as the training window. A longer monitoring period raises the false-alarm rate above 5%, as the validation below shows. The defaults of the two packages differ because the boundary of Kurozumi (2020) needs no simulation and gives the same answer in every run. Its settings are [below](#settings-of-kurozumi-2020).

**Validation.**

1. A basic run returns a well-formed object, with `T_star` and a `bsadf` row count of `n - minw`. An alarm always falls strictly after $T^*$ (checked over 10 seeds with a post-training bubble).
2. Under $H_0$ (no bubble, 40 replications, 75-observation monitoring horizon, 95% per-point threshold) the false-alarm rate is 10%. It exceeds the 5% per-point level because it is a cumulative probability over 75 sequential comparisons against a fixed boundary, and it grows with the horizon. The AHLST formula (eq. 6 below) documents the same property.
3. For a bubble that starts after $T^*$ (15 replications) the detection rate is 86.7%. The alarm delay, the alarm date minus the true origination date, is always positive: minimum 6, median 19 and maximum 33 observations.

Tests are in `test-monitor.R`. Replication script: [replication/monitoring/radf_monitor_validation.R](#script-radf_monitor_validation).

Not implemented for Family A: a closed-form or simulated false-alarm-versus-horizon boundary function (AHLST eq. 4–6), a union of rejections across families and date-stamping methods specific to a monitoring result.

## CUSUM: `monitor_cusum()`

Status: done, as `monitor_cusum(data, r_star, b_alpha, boundary, sig_lvl, type, h, kernel, drift)`.

The CUSUM procedure of Homm & Breitung (Section 3, eq. 26–30) is a standardised running sum of first differences compared with a closed-form asymptotic boundary derived from an inequality of Chu, Stinchcombe & White (1996). It needs no bootstrap and no simulation. For a training window ending at $T^*$ and a monitoring point $t > T^*$,

$$
S_t = \frac{y_t - y_{T^*}}{\hat\sigma_t}, \qquad \hat\sigma_t^2 = \frac{1}{t-1} \sum_{j=2}^{t} (\Delta y_j)^2,
$$

where the numerator telescopes the post-training first differences and $\hat\sigma_t^2$ is the recursive variance of all differences up to $t$. The boundary is

$$
c_t = \sqrt{b_\alpha + \log(t / T^*)}, \qquad \text{boundary}_t = c_t \sqrt t ,
$$

and the alarm is the first $t$ with $S_t > \text{boundary}_t$. The constant $b_\alpha = 4.6$ is the one-sided asymptotic calibration for a 5% level. Because $\hat\sigma_t$ uses only data up to the current monitoring point, there is no look-ahead.

Homm & Breitung propose two statistics. CUSUM is `monitor_cusum()`. FLUC is `monitor(..., boundary = "fluc")`, described below. The code is an internal `cusum_stat_path()` and the exported `monitor_cusum()`, which returns a `radf_cusum_obj`. It shares no code with `monitor()`, `radf()` or `exubercore`.

### Finite-sample boundary

`boundary = "finite"` replaces $b_\alpha = 4.6$ with the finite-sample constant of Homm & Breitung's Table 8 ("without drift estimation", which matches the raw-first-difference construction here). It is indexed by training length, significance level and the horizon ratio $k = N/T^*$. The values are transcribed from the table and no simulation is run. The option applies to both `type = "standard"` and `type = "kernel"`, because Corollary 1 of Astill et al. shows that the same boundary function serves both statistics.

### CUSUM with a drift

Status: done, as `monitor_cusum(..., drift = TRUE)` (2026-12-29).

Under a random walk with drift the first differences have a nonzero mean, so $y_t - y_{T^*}$ grows linearly and the standard statistic raises false alarms. Homm & Breitung (p. 212) replace each forecast error $\Delta y_j$ with its recursive residual

$$
w_j = \sqrt{\frac{j-1}{j}}\,\bigl(\Delta y_j - \hat\mu_{j-1}\bigr), \qquad \hat\mu_{j-1} = \frac{1}{j-1}\sum_{l=1}^{j-1} \Delta y_l ,
$$

the one-step forecast error of a regression of $\Delta y_t$ on a constant, scaled to unit variance. The statistic is $S_t = \sum_{j=T^*+1}^{t} w_j / \hat\sigma_t$ with $\hat\sigma_t^2 = (t-1)^{-1}\sum_{j=1}^{t} (\Delta y_j - \hat\mu_t)^2$, the variance of Section 4.4. The asymptotic results do not change, so the boundary and the constant $b_\alpha = 4.6$ stay the same. For finite samples the paper simulates separate constants, part ii of Table 8, and `boundary = "finite"` reads them when `drift = TRUE`. Here $j$ counts differences, so the first monitored residual is that of $y_{T^*+1} - y_{T^*}$, and $\hat\sigma_t^2$ is the sample variance of the differences up to $y_t$. Adding a linear trend to the series leaves $S_t$ unchanged (to $6 \times 10^{-15}$).

The option is available for `type = "standard"` only. Astill et al. (Remark 10) apply the same residuals to the numerator of CUSUMV and to its variance and cross-validation. This package does not implement that version.

Validation (`replication/monitoring/radf_cusum_drift_validation.R`):

1. A loop over the residuals reproduces the vectorized statistic to $10^{-10}$ (`test-cusum.R`), and three lookups match Table 8(ii) exactly.
2. Simulating the 5% constant from the statistic with 5000 random walks gives 1.21, 2.38, 2.30 and 1.47 for $(n, k) = (20, 2), (20, 5), (50, 4), (100, 2)$, against 1.34, 2.47, 2.37 and 1.45 in the table. The gap is largest at $n = 20$. The paper's training sample $\{y_0, \dots, y_n\}$ has one observation more than ours, which matters most there.
3. False alarms with $T^* = 50$ and $n = 200$ (1000 replications, nominal 5%). With `drift = TRUE` the rate is 5.3% with the finite constant and 1.0% with 4.6, whatever the drift, as Homm & Breitung report ("below 1%"). Without it the rate grows with the drift: 4.8%, 29.0% and 95.7% for drifts of 0, 0.1 and 0.3 with the finite constant.
4. Power, with a drift of 0.1 and an explosive root of 1.03 from $t = 121$. The alarm rate is 77.0% with `drift = TRUE` and 79.4% without, but without it 10.4% of all series raise the alarm before the bubble starts, against 2.2%. The median delay after the start is 37 periods with `drift = TRUE` and 23 without. Removing the drift costs speed, because the residuals also absorb part of the explosive growth into $\hat\mu$.

### CUSUMV: the volatility-robust variant

Status: done, as `monitor_cusum(..., type = "kernel")`.

Astill et al. (2023) allow for time-varying volatility, which can "heavily inflate the false positive rate (FPR) of the CUSUM-based procedure". Their eq. 6–7 standardise each first difference individually by a one-sided Nadaraya–Watson estimate of the spot variance before cumulating. One-sided means that it uses only past differences, as real-time monitoring requires:

$$
SV_t = \sum_{j=T^*+1}^{t} \frac{\Delta y_j}{\hat\sigma_{j,N}}, \qquad \hat\sigma^2_{j,N} = \sum_{s=0}^{N} w_s\, (\Delta y_{j-s})^2, \qquad w_s = \frac{K(s/N)}{\sum_{s=0}^{N} K(s/N)} .
$$

Corollary 1 shows that the same boundary $c_t \sqrt t$ still controls the asymptotic false-alarm rate under time-varying volatility.

Assumption 3 requires $K(0) = K(1) = 0$, "which implies that the current observation is left out when estimating the volatility" (Remark 4). The paper reports results for the truncated Gaussian kernel with its boundary values set to 0, so with bandwidth $N$ the weights fall on the lags $s = 1, \dots, N-1$. The bandwidth is chosen at each date $t$ by local cross-validation (eq. 9):

$$
N^{cv*}_t = rg\min_{N \in [1, H]}
rac{1}{H} \sum_{j=t-H+1}^{t} \left(\hat\sigma^2_{j,N} - \Delta y_j^2
ight)^2 .
$$

Because the kernel leaves $\Delta y_j$ out of $\hat\sigma^2_{j,N}$, this is a leave-one-out prediction error. The authors recommend $H = 20$, which "delivered a procedure with the best trade-off" between robustness of the false-alarm rate and power (Section 3).

`one_sided_kernel_spot_vol()` computes $\hat\sigma^2_{j,N}$ for one bandwidth with `stats::filter(..., sides = 1)`. `cusumv_spot_vol()` computes it for $N = 2, \dots, H$, takes the rolling mean of the squared prediction errors and keeps the estimate with the smallest criterion at each date (the smaller $N$ on a tie). $N = 1$ is left out because the kernel then gives no lag any weight. `cusum_stat_path_kernel()` divides each monitored $\Delta y_j$ by the estimate with the bandwidth chosen at $j$, so the statistic at $t$ uses only data up to $t$. The paper does not say whether the sum at $t$ should instead use $N^{cv*}_t$ for every term. We take the reading that keeps the statistic a running sum. The criterion needs $H$ estimates for every $N \le H$, so it is defined from $j = 2H$, and `monitor_cusum()` stops with an error unless the training window has at least $2H$ observations. The argument `h` is $H$.

Before 2026-12-29 the bandwidth was fixed at $N = 20$ and the weights started at $s = 0$, so the estimate included the current difference. On the design of the paper this version raised too few false alarms: 6.4% by the 22nd monitoring period without heteroskedasticity, where the paper reports 10%, and 2.1% after a fall in volatility. The cross-validated estimator gives 9.2% and 9.2% (see Validation below). Before the same date the variance was also set to 1 for the first $N$ differences, as in the paper, and these values entered the statistic when $T^* \le N$. The statistic then depended on the units of the data: of 300 random walks with $n = 40$ and standard deviation 50, 42% raised a false alarm, against 0% for the same series divided by 50.

### Settings: paper and exuber

| Setting | Authors | exuber default | To get the authors' version |
|---|---|---|---|
| Boundary constant at 5% | asymptotic $b_\alpha = 4.6$ (Homm & Breitung, Section 3). Their simulations use the finite-sample constants of Table 8 | `b_alpha = 4.6` | `boundary = "finite"` for the simulations |
| Drift under the null | none, or removed with recursive residuals, with the constants of Table 8, part ii | none | `drift = TRUE` |
| Variance | all first differences up to $t$ (eq. 26) | the same | default |
| Training length | 40 and 80 of 200 and 400 observations (Table 9) | half of the sample | `r_star = 0.2` |
| Level | 5% | 5% | default |
| CUSUMV: kernel | truncated Gaussian with $K(0) = K(1) = 0$ (AHLTZ, Remark 4) | the same | default |
| CUSUMV: bandwidth $N$ | local cross-validation at each date, with $H = 20$ (eq. 9) | the same, `h = 20` | default |
| CUSUMV: boundary | $b_\alpha = 4.6$ in theory, and $0.177$ (CUSUMV) or $0.147$ (CUSUM) in their simulations, calibrated to a false-alarm rate of 10% by the 22nd of 36 monitoring periods ($e = 241$) after 219 training periods | `b_alpha = 4.6` | `type = "kernel", b_alpha = 0.177`, for that design only |

We keep the asymptotic constant as the default because it holds for any training length and horizon, but it is a conservative bound. In the simulation below its false-alarm rate is 0%, against 9.0% for the finite-sample constant at a nominal 5%, and it detects 30.0% of the bubbles against 36.7%. Homm & Breitung warn that with an estimated drift the constant $4.6$ "can lead to an empirical size below 1%" (Section 4.4). A series with a drift needs their recursive residuals, `drift = TRUE`. Without them an upward trend in the data raises false alarms.

### Validation

1. **Formulas.** `cusum_stat_path()`, `one_sided_kernel_spot_vol()`, `cusumv_spot_vol()` and `cusum_stat_path_kernel()` match brute-force loop recomputations to floating-point precision, and the cross-validation picks the same bandwidth as the loop at every date.
2. **False alarms under a homoskedastic $H_0$** (pure random walk, 100 replications, 75-observation horizon). The asymptotic CUSUM rate is 0%, as expected of a conservative bound (eq. 28, via Chu et al.). `standard` and `kernel` agree, as in Remark 8 of AHLTZ.
3. **False alarms under a heteroskedastic $H_0$** (volatility jumping from 1 to 8 during the monitoring region, 60 replications). `standard` CUSUM rises to 8.3%, and `kernel` CUSUMV stays at 5.0%, which is the failure mode that AHLTZ describe.
4. **Power** under the post-training bubble DGP used for `monitor()` (30 replications): 30.0% for `standard` and 40.0% for `kernel`, with a median alarm delay of 27 observations for `standard`. This is well below the 86.7% detection rate and 19-observation median delay of `monitor()` on the same DGP. The DGP starts the bubble about 65% of the way into the sample, the middle-to-late regime in which Kurozumi (2020, 2021) finds CUSUM-type detectors lag ADF-type ones. It illustrates why a union of both families is recommended.
5. **Finite-sample boundary** at $T^* = 75$, $n = 150$ ($k = 2$, with $T^*$ snapped to the tabulated $n = 50$): the false-alarm rate is 9.0% under $H_0$, closer to the nominal 5% than the 0% of the asymptotic bound, and detection is 36.7% against 30.0%.
6. **The design of AHLTZ** (Section 3): $y_0 = 100$, 219 training and 36 monitoring periods, $b_lpha = 0.147$ for CUSUM and $0.177$ for CUSUMV, 2000 replications. The authors calibrated these constants to a 10% false-alarm rate by $e = 241$ without heteroskedasticity. Here the rates by $e = 241$ are 8.6% for CUSUM and 9.2% for CUSUMV. When the volatility rises smoothly from 1 to 2 around the start of monitoring (eq. 11, $a = 1$, $	heta = 0.25$), CUSUM rises to 32.2% and CUSUMV to 13.2%. The paper reports more than 33% and about 13%. When the volatility falls from 2 to 1 ($	heta = -0.25$), CUSUM drops to 0.4% and CUSUMV stays at 9.2%. The estimator used before 2026-12-29 (fixed $N = 20$, current difference included) gives 6.4%, 12.6% and 2.1% in the same three cases.
7. **Power on that design**, with $u_t = (1+\delta)u_{t-1} + e_t$ from $t = 220$ (1000 replications, alarm by $e = 255$): for $\delta = 0.002$ CUSUM detects 53.8%, CUSUMV 53.0% and the old estimator 49.0%. For $\delta = 0.004$ the rates are 87.0%, 85.7% and 84.3%. The cross-validated estimator detects bubbles about as often as the standard statistic and slightly more often than the old one.

Tests are in `test-cusum.R`. Replication scripts: [replication/monitoring/radf_cusum_validation.R](#script-radf_cusum_validation), [radf_cusum_finite_boundary_validation.R](#script-radf_cusum_finite_boundary_validation), [radf_cusumv_kernel_validation.R](#script-radf_cusumv_kernel_validation).

## FLUC: `monitor(boundary = "fluc")`

Status: done in exuber and pyexuber. exuber 2.0.0 on CRAN has an earlier rule that almost never raises an alarm. See the note at the end of this section.

Homm & Breitung's second statistic (eq. 27) is $Z_t = (\hat\rho_t - 1)/\hat\sigma_{\hat\rho_t} = \mathrm{DF}_{t/n}$, the ordinary expanding-window OLS ADF $t$-statistic on $\{y_0, \dots, y_t\}$. The regression has no intercept. The `badf` sequence of `radf()` includes one, which shifts its distribution to the left, so it cannot be used with the published constants. Without an intercept the statistic depends on the level of the series, and we therefore compute it on $y_t - y_0$, the transformation that the paper suggests for its recursive tests. The rejection rule (eq. 29/31) is $\mathrm{DF}_{t/n} > \kappa_t$ with $\kappa_t = \sqrt{b_{k,\alpha} + \log(t/n)}$. The constant $b_{k,\alpha}$ comes from simulation in the paper, and the paper publishes it (Table 7, part i, "without detrending", which assumes a random walk without drift). It is tabulated by training length $n \in \{20, 50, 100\}$, level $\alpha \in \{0.10, 0.05, 0.01\}$ and horizon ratio $k = N/n \in \{2, 3, 4, 5, 6, 8, 10\}$, where $N$ is the total sample including training.

`hb_fluc_table` is the $9 \times 7$ table and `hb_fluc_q(sig_lvl, n_train, k)` snaps `n_train` to the nearest of $\{20, 50, 100\}$ and $k$ to the nearest of $\{2, \dots, 10\}$, and requires `sig_lvl` to be one of the three tabulated values. It follows the pattern of `kurozumi_sadf_q()` and is the third `boundary` option of `monitor()`, next to `"bootstrap"` and `"kurozumi"`. The table covers training lengths only up to $n = 100$, so larger $T^*$ are snapped to the $n = 100$ row.

### Settings: paper and exuber

| Setting | Authors | exuber default | To get the authors' version |
|---|---|---|---|
| Regression | no intercept (eq. 27) | the same | default |
| Starting level | $y_t - y_0$, suggested for the recursive tests (Section 2.5) | the same | default |
| Lags | none in the statistic | 0 | default |
| Drift under the null | none (Table 7, part i), or a detrended and standardised statistic (part ii) | none | not available for the detrended version |
| Boundary | $\sqrt{b_{k,\alpha} + \log(t/n)}$ (eq. 29 and 31) | the same | default |
| Critical values | simulated, for training lengths of 20, 50 and 100 (Table 7) | the same table, with the nearest entry | default |
| Training length | 40 and 80 of 200 and 400 observations (Table 9) | half of the sample | `r_star = 0.2` |
| Level | 5% | 5% | default |

These settings need `boundary = "fluc"`, which is not the default of `monitor()`. The one departure is the use of the $n = 100$ row for longer training windows. The table below puts its cost at a false-alarm rate of 5.6% for a training window of 200.

**Validation (2026-12-28).** The table comes from pyexuber, and exuber computes the same statistic. The statistic matches R's `lm()` without an intercept to $10^{-8}$, with zero lags and with one lag. At the nominal 5% level, 10,000 random walks for each pair give these false-alarm rates:

| $T^*$ | $n$ | False alarms |
|---|---|---|
| 20 | 40 | 6.3% |
| 50 | 100 | 6.2% |
| 100 | 200 | 5.2% |
| 100 | 500 | 5.3% |
| 200 | 400 | 5.6% |

**exuber 2.0.0.** The CRAN release of 2026-12-18 compares `badf`, which has an intercept, with $b_{k,\alpha}$ itself. Its false-alarm rate is 0% (2,000 random walks, $T^* = 100$, $n = 200$). The detection rate of 56.7% that we recorded on 2026-08-10, against 80% for `"kurozumi"` and 90% for `"bootstrap"`, belongs to that rule and does not describe the FLUC detector of the paper. With the rule of the paper, the same script gives 5% false alarms (100 replications) and 83% detection (30 replications).

Tests extend `test-monitor.R`. Replication scripts: [radf_monitor_fluc_boundary_validation.R](#script-radf_monitor_fluc_boundary_validation) for exuber and [radf_monitor_fluc_boundary_validation.py](#script-radf_monitor_fluc_boundary_validation-py) for pyexuber.

## Kurozumi (2020, 2021): SADF and GSADF boundaries

Status: done, as `monitor(..., boundary = "kurozumi", s0 = ...)` for $\mathrm{SADF}$ ($s_0 = 0$) and $\mathrm{GSADF}_{s_0}$ ($s_0 = 0.4$ or $0.8$).

Kurozumi's $\mathrm{SADF}(k) := \mathrm{ADF}_1^{m+k}$ is the `badf` sequence of `radf()`, which was confirmed bit for bit against a from-scratch OLS ADF $t$-statistic at three check points (tolerance $10^{-8}$). His

$$
\mathrm{GSADF}_{s_0}(k) := \max_{1 \le k_1 \le \lfloor m s_0 \rfloor} \mathrm{ADF}_{k_1}^{m+k}
$$

differs from `radf()$bsadf`. In `bsadf` the range of the window start grows with the current point $t$ (from 1 to $t - \mathrm{minw}$). Here it is capped at a fixed fraction of the training length $m$ whatever $t$ is, so it needs only a bounded band of start points and no recursion. In both cases a published, table-based threshold replaces the wild-bootstrap boundary of `monitor()`.

### Boundary functions and Table 1

The boundary functions are

$$
\begin{aligned}
\mathrm{SADF}: &\quad g_0^{df}(k/m) = q_0^{df} \quad \text{(constant)},\\
\mathrm{GSADF}: &\quad g_{s_0}^{df}(k/m) = q_{s_0}^{df}\,\bigl(a_{s_0} + b_{s_0} \log(c_{s_0} + k/m)\bigr),\\
&\quad \{a, b, c\} = \{0.76, 0.02, 0.34\} \text{ for } s_0 = 0.4, \quad \{0.73, 0.03, 0.90\} \text{ for } s_0 = 0.8,\\
\mathrm{CS}: &\quad g_\gamma^{cs}(k/m) = q_\gamma^{cs}\,(1 + k/m)^{1-\gamma}\,(k/m)^{\gamma}.
\end{aligned}
$$

Table 1 gives the scaling constants $q$ by significance level $\beta$ and monitoring-horizon ratio $\bar s = \bar k / m$, where monitoring runs $\bar k$ observations past the training length $m$. It covers only $\bar s \in \{1, 3, 5\}$.

| $\bar s$ | $\beta$ | $q_0^{df}$ | $q_{0.4}^{df}$ | $q_{0.8}^{df}$ | $q_{0.25}^{cs}$ | $q_{0.45}^{cs}$ |
|---|---|---|---|---|---|---|
| 1 | 0.10 | 0.6946 | 1.3969 | 1.9369 | 1.5071 | 2.1300 |
| 1 | 0.05 | 1.0381 | 1.8081 | 2.3330 | 1.7646 | 2.3948 |
| 1 | 0.01 | 1.6474 | 2.5927 | 3.0941 | 2.2405 | 2.9265 |
| 3 | 0.10 | 1.0299 | 1.7088 | 2.1315 | 1.6772 | 2.1958 |
| 3 | 0.05 | 1.3330 | 2.0737 | 2.4944 | 1.9619 | 2.4638 |
| 3 | 0.01 | 1.8978 | 2.7677 | 3.2136 | 2.4955 | 3.0163 |
| 5 | 0.10 | 1.1308 | 1.7988 | 2.1794 | 1.7326 | 2.2057 |
| 5 | 0.05 | 1.4255 | 2.1480 | 2.5369 | 2.0182 | 2.4844 |
| 5 | 0.01 | 1.9735 | 2.8276 | 3.2616 | 2.5884 | 3.0476 |

$\mathrm{CS}(k)$ is the CUSUM statistic of Homm & Breitung written in Kurozumi's notation. The $q^{cs}$ columns are finite-sample simulated alternatives to the asymptotic $b_\alpha = 4.6$ of `monitor_cusum()` for $\gamma \in \{0.25, 0.45\}$. Kurozumi obtained them by simulation (50,000 replications, with Brownian motion approximated by normalised i.i.d. sums over increments of $1/1000$).

### SADF case ($s_0 = 0$)

`monitor()` has a `boundary = c("bootstrap", "kurozumi", "fluc")` argument. With `"kurozumi"`, `kurozumi_sadf_q(sig_lvl, s_bar)` looks up $q_0^{df}$, snapping $\bar s = (n - T^*)/T^*$ to the nearest of $\{1, 3, 5\}$ and requiring `sig_lvl` to be 90, 95 or 99. The value is compared with `radf()$badf` over the monitoring window. There is no bootstrap, and `nboot`, `type` and `seed` are ignored. `lag` sets the lag order of `badf`. The `stat` field of the returned list holds `bsadf` for `boundary = "bootstrap"` and `badf` for `boundary = "kurozumi"`.

**Validation.** The lookups match Table 1 exactly (6 values, `s_bar` snapping and the error for an invalid `sig_lvl`). With $n = 150$, $T^* = 75$, $\bar s = 1$ and 100 replications, the false-alarm rate is 4.0% against a nominal 5%, while the wild-bootstrap boundary gives 7.0%. Detection on a post-training bubble (30 replications) is 80% for `kurozumi` and 90% for `bootstrap`. The two boundaries calibrate different statistics (`badf` and `bsadf`). Alarms never fire before $T^*$ (10 of 10 replications). Replication script: [replication/monitoring/radf_monitor_kurozumi_boundary_validation.R](#script-radf_monitor_kurozumi_boundary_validation).

### GSADF case ($s_0 = 0.4, 0.8$)

Because $\lfloor m s_0 \rfloor$ is a small fixed cap, $\mathrm{GSADF}_{s_0}(k)$ needs $\mathrm{ADF}_{k_1}^{t}$ only for $k_1$ in a bounded band. Each is a with-intercept OLS ADF $t$-statistic on a fixed window, computed from cumulative-sum differences as in `hls_segment_ssr()`. `kurozumi_gsadf_stat()` in `exuber/R/monitor.R` computes the band with `outer()`-vectorised differences, with an intercept, unlike the no-intercept `gls_dfstat_grid()`. `s0 = 0.4` or `0.8` (the only values with tabulated $a$, $b$, $c$) switches from the flat SADF boundary to the $k$-varying $g_{s_0}^{df}$ above, with $q_{s_0}^{df}$ from the `q04_df` or `q08_df` column. The default `s0 = 0` reproduces the SADF behaviour exactly.

**Validation.** `kurozumi_gsadf_stat()` matches `radf()$badf` to machine precision at `k1_max = 1`, and matches a brute-force `lm()` search over the restricted start band (`|diff| < 1e-14`) at three monitoring points on a 150-observation series. The `q04_df` and `q08_df` lookups are exact, with the expected tie-breaking snap ($s_0 = 0.6$ goes to the lower value, $0.4$). Alarms never fire before $T^*$ (30 of 30 replications). Under $H_0$ (300 replications, $n = 150$, $T^* = 75$) the false-alarm rate is 4.3%, 5.3% and 4.3% for SADF, $\mathrm{GSADF}_{0.4}$ and $\mathrm{GSADF}_{0.8}$, against a nominal 5%. Detection on a post-training bubble (60 replications) is 70.0%, 73.3% and 66.7%. The modest edge of $s_0 = 0.4$ over SADF echoes Kurozumi's finding that GSADF works better than SADF in many cases. The weaker result for $s_0 = 0.8$ is specific to this DGP, since a wider start range dilutes power against some alternatives. Nine tests extend `test-monitor.R`. Replication script: [replication/monitoring/radf_monitor_gsadf_s0_validation.R](#script-radf_monitor_gsadf_s0_validation).

### Settings of Kurozumi (2020)

| Setting | Authors | exuber default | To get the authors' version |
|---|---|---|---|
| Boundary | constant for SADF, a function of the horizon for GSADF (Section 3) | wild bootstrap in exuber, this boundary in pyexuber | `boundary = "kurozumi"` |
| Regression | ADF with an intercept | the same | default |
| Range of window starts $s_0$ | 0, 0.4 and 0.8 | `s0 = 0` | `s0 = 0.4` or `s0 = 0.8` |
| Lags | none in the main case, and BIC with at most 4 at each date when the errors are serially correlated (Section 5) | 0 | not available for BIC at each date (`lag` sets one order, and only with `s0 = 0`) |
| Critical values | Table 1, 50,000 replications, for horizons of 1, 3 and 5 times the training length | the same table, with the nearest horizon | default |
| Training length | 50, 100 and 200 observations (Section 5) | half of the sample | `r_star = 50`, for example |
| Level | 5% in the simulations | 5% | default |

With `s0 = 0.4` or `0.8` the statistic is always computed without lags, and a value given to `lag` has no effect on it. Kurozumi's CUSUM detector, which removes the mean of the training sample and has its own boundary, is not available. `monitor_cusum()` follows Homm & Breitung.

### Kurozumi (2021)

Kurozumi (2021) studies the stochastic order of the detection delay for the same detector families. It supports the split cited above: early or short bubbles favour CUSUM, and middle or late bubbles favour ADF. `monitor_cusum()` and `monitor()` reproduce that split on the post-training bubble DGP. The paper adds dating and inference on top of detection and is not a new detector, so it is not implemented.

## Breitung & Diegel (2025): LBI test and sequential extension

Status: done. `lbi_test()` is the static test for a bubble window that spans the full sample, and `monitor_lbi()` is the sequential extension.

### Static LBI test

The paper proposes a locally best invariant (LBI) statistic. It is robust to heteroskedasticity by construction, through the invariance result of Cavaliere (2005), so it needs no wild bootstrap, and its limiting null distribution is standard normal. For a bubble that spans the whole sample ($y_0 = 0$), eq. 4 gives the telescoping identity

$$
2 \sum \Delta y_t\, y_{t-1} = y_T^2 - T \tilde\sigma^2, \qquad \tilde\sigma^2 = \frac1T \sum \Delta y_t^2,
$$

and substituting it into the numerator of the naive DF-type statistic gives eq. 5, $\mathrm{LBI}_T^2 = y_T^2/(\tilde\sigma^2 T)$. The statistic is the standardised sample endpoint:

$$
\mathrm{LBI}_T = \frac{y_T - y_1}{\tilde\sigma \sqrt{T-1}} .
$$

It is compared with a standard normal quantile (for example $1.645$ at 5%). The test is one-sided, because the paper targets positive bubbles only, on the grounds that negative bubbles are economically implausible for a risky asset. It needs no regression, no recursion, no table and no boundary function.

`lbi_test(data, sig_lvl = 95)` is in `exuber/R/lbi_test.R` and is tested in `exuber/tests/testthat/test-lbi.R`. The telescoping identity of eq. 4 holds exactly on a simulated random walk. In a Monte Carlo under $H_0$ (500 replications) the mean and standard deviation of the statistic are $0.023$ and $0.976$ (theory: 0 and 1), and the false-alarm rate at the 95% level is $0.050$. A Kolmogorov–Smirnov test against $N(0,1)$ gives $p = 0.849$. Detection under an explosive alternative (60 replications) is 100%, the same as a standard SADF test on the same DGP. Replication script: [replication/monitoring/radf_lbi_validation.R](#script-radf_lbi_validation).

### Sequential extension

The authors report that "the exponentially weighted CUSUM detector with a constant boundary function turns out to be most powerful" (Section 4.1, eq. 12 and 15, Table 1). This refers to the retrospective test. For real-time monitoring Section 4.2 replaces the constant boundary of the weighted version, as the settings below explain.

- **Statistic.** Normalise the index to the monitoring period, $r = j/T_m$ for $j = 1, \dots, T_m$, where $T_m$ is the monitoring horizon fixed in advance, and form the weighted partial sum
  $$\mathrm{LBI}_{[rT]} = \frac{1}{\tilde\sigma \sqrt{T_m}} \sum_{t=1}^{[r T_m]} w_t\, \Delta y_t \Rightarrow W(r),$$
  a standard Brownian motion under $H_0$. The Chu–Stinchcombe–White boundary of `monitor_cusum()` grows like $\sqrt t$. Normalising by the fixed $T_m$ lets a single constant boundary control the size uniformly over the monitoring window. The paper calls this variant `mCUSUM`. It is more powerful than the classical time-varying-boundary CUSUM of Brown et al. (1975), because under an explosive alternative the detector tends to be largest near the end of the window, which a boundary with shrinking relative tolerance penalises.
- **Weights.** Eq. 12 is $w_r^{\bar c} = \sqrt{2\bar c/T_m}\,/\sqrt{e^{2\bar c} - 1}\; e^{\bar c r}$, where $\bar c \ge 0$ up-weights later, more bubble-like observations. $\bar c = 0$ gives flat weights (`mCUSUM`), and $\bar c > 0$ gives `wCUSUM`. The authors suggest $\bar c \approx 2$ for the retrospective test.
- **Critical values.** Table 1 (page 7, 1,000,000 replications at $T = 10{,}000$) gives one-sided asymptotic critical values. The running maximum of a time-changed Brownian motion has the same distribution whatever the time change, $\sup_r W^*(\eta(r)) =_d \sup_r W(r)$, so one set of values covers every $\bar c$: $1.64$, $1.95$, $2.24$, $2.57$ and $2.80$ at the 10%, 5%, 2.5%, 1% and 0.5% levels.
- **Weighted boundary.** For real-time monitoring the authors use $\bar c = 2.1$ and the boundary $\gamma\, w_r$, proportional to the weights (Section 4.2). They publish $\gamma = 1.25$ for the 5% level. Divided by the weights, the detector is an Ornstein–Uhlenbeck process that starts at 0, and $\gamma$ is a quantile of its maximum over $[0, 1]$. We simulated it with 100,000 paths of 5,000 periods. The 5% value is 1.242, which agrees with the paper, and the values that we use at the 10%, 2.5%, 1% and 0.5% levels are 1.10, 1.37, 1.52 and 1.63. With 100 periods they are about 0.03 lower, so the test is slightly conservative there. Script: [lbi_weighted_boundary_critical_values.py](#script-lbi_weighted_boundary_critical_values-py).
- **Variance.** $\tilde\sigma^2$ is estimated from the training window only (Section 4.2). `lbi_test()` uses the full-sample $\tilde\sigma^2$ in the static case.

`monitor_lbi(data, r_star = 0.5, c_bar = 2.1, sig_lvl = 95, boundary = "weighted")` is in `exuber/R/lbi_test.R`, with tests in `test-lbi.R`.

### Settings: paper and exuber

| Setting | Authors | exuber default | To get the authors' version |
|---|---|---|---|
| `lbi_test()`: critical value | standard normal quantile | the same | default |
| `lbi_test()`: linear trend | none, or the mean of the differences removed (Section 3.3) | none | not available with a trend |
| Weights $\bar c$ in monitoring | 0 (`mCUSUM`), or 2.1 (`wCUSUM`, Section 4.2) | 2.1 | default for `wCUSUM`, `c_bar = 0` for `mCUSUM` |
| Boundary in monitoring | constant for `mCUSUM`, and $\gamma\, w_r$, proportional to the weights, for `wCUSUM` (Section 4.2) | $\gamma\, w_r$ | default for `wCUSUM`, `c_bar = 0` for `mCUSUM` |
| Critical value at 5% | 1.95 for the constant boundary (Table 1, 1,000,000 replications), and $\gamma = 1.25$ for `wCUSUM` (Section 4.2) | 1.25 | default for `wCUSUM`, `c_bar = 0` for `mCUSUM` |
| Variance in monitoring | training window (Section 4.2) | the same | default |
| Training length | 50, followed by 50 monitoring periods (Table 5) | half of the sample | `r_star = 50` |

The default is the `wCUSUM` rule of the authors for monitoring, and `monitor_lbi(y, r_star = 50)` also has their training length. Until 2026-12-28 the default was their `mCUSUM` rule. The value $\bar c = 2$ with the constant boundary (`c_bar = 2, boundary = "constant"`) is their `wCUSUM` for a retrospective test. In monitoring its small early weights delay the alarm, so the authors replace the constant boundary by one that is proportional to the weights, with $\bar c = 2.1$. We compared the three rules on 5,000 series for each start date ($n = 200$, $T^* = 100$, explosive root 1.03, 5% level):

| Rule | No bubble | Bubble from $t = 110$ | from 130 | from 150 | from 170 |
|---|---|---|---|---|---|
| **Share with an alarm by the end** | | | | | |
| $\bar c = 0$, constant boundary | 0.047 | 0.453 | 0.414 | 0.360 | 0.246 |
| $\bar c = 2$, constant boundary | 0.043 | 0.466 | 0.435 | 0.403 | 0.313 |
| $\bar c = 2.1$, weighted boundary (default) | 0.042 | 0.456 | 0.420 | 0.371 | 0.265 |
| **Share with an alarm in the first 20 periods of the bubble** | | | | | |
| $\bar c = 0$, constant boundary | | 0.045 | 0.087 | 0.118 | 0.135 |
| $\bar c = 2$, constant boundary | | 0.000 | 0.008 | 0.062 | 0.171 |
| $\bar c = 2.1$, weighted boundary (default) | | 0.099 | 0.131 | 0.136 | 0.148 |

With $\bar c = 2$ and the constant boundary the detector finds a few more bubbles by the end of the sample and raises the alarm much later unless the bubble starts late. The weighted boundary of the authors finds at least as many bubbles as flat weights in every column and raises the alarm earlier, with about the same share of false alarms, so it is the default. Script: [radf_lbi_weight_validation.R](#script-radf_lbi_weight_validation).

With a variance from the training window the detector is not robust to a later change in volatility. The authors note that in monitoring the variance cannot be estimated consistently under heteroskedasticity.

**Validation.**

- The sum of squares of the flat weight vector ($\bar c = 0$) equals 1 exactly, as in the discrete form of eq. 12. For $\bar c > 0$ it equals 1 up to the expected Riemann-sum error ($< 0.5\%$ at $T_m = 500$).
- The final-point statistic under `mCUSUM` matches a hand-computed telescoped value with the training-window $\tilde\sigma^2$ to machine precision.
- The table lookups match Table 1 exactly, with a clean error for an untabulated level, and alarms never fire before the end of the training window (50 of 50 replications).
- The false-alarm rate under $H_0$ (1000 replications, $n = 200$, $T^* = 100$) is 3.7% for `mCUSUM` and 4.0% for `wCUSUM`, against a nominal 5%.
- Detection on a post-training bubble (60 replications) is 41% for `mCUSUM` and 44% for `wCUSUM`, above the 31% of `monitor_cusum(type = "standard")` on the same DGP. This agrees with the paper's result that the detector with a constant boundary is more powerful than the classical CUSUM.

Replication script: [replication/monitoring/radf_lbi_monitor_validation.R](#script-radf_lbi_monitor_validation).

Not implemented: the Table 1 row for the classical time-varying-boundary CUSUM of Brown et al. (1975), which the paper uses as a comparison, and the DF-statistic monitoring variant of Section 4.2, which is a `badf`-based analogue with a different boundary and addresses the same problem as `monitor()`.

## Whitehouse, Harvey & Leybourne (2025): AHLST decision rule and FPR

The DGP is $y_t = \mu + u_t$, with $u_t = u_{t-1} + \varepsilon_t$ for $t \le \lfloor \tau T \rfloor$ and $u_t = (1+\delta) u_{t-1} + \varepsilon_t$ afterwards. The statistic (eq. 2) is

$$
A_{e,k} = \frac{B_{e,k}}{\sqrt{C_{e,k}}}, \qquad B_{e,k} = \sum_{t=e-k+1}^{e} (t - e + k)\,\Delta y_t, \qquad C_{e,k} = \sum_{t=e-k+1}^{e} \bigl\{(t - e + k)\,\Delta y_t\bigr\}^2 .
$$

The training-sample maximum $A^*_{\max} = \max_{e \in [k+1, T^*]} A_{e,k}$ is the critical value, and the rule "reject $H_0$ at time $e$ if $A_{e,k} > A^*_{\max}$" defines the $\mathrm{AMAX}(k)$ procedure. Under $H_0$, for a monitoring point $T'$ (eq. 4–5),

$$
\lim_{T \to \infty} P\Bigl(\max_{e \in [T^*+k, T']} A_{e,k} > \max_{e \in [k+1, T^*]} A_{e,k}\Bigr) = \tau = \lim \frac{T' - T^*}{T'} .
$$

The approximate FPR at $T'$ (eq. 6) is

$$
\alpha \approx \frac{T' - T^* - k + 1}{T' - 2k + 1},
$$

so monitoring can run until $T' \approx (T^* + k - 1 - \alpha(2k-1))/(1-\alpha)$ at a chosen FPR $\alpha$. In contrast to CUSUM-based approaches (Homm & Breitung, Astill et al., Horváth & Trapani), this gives an exact, usable FPR with no asymptotic boundary and no conservatism, but the FPR necessarily grows with the monitoring horizon, so it suits short-range monitoring. CUSUM-style methods can hold a fixed FPR (for example 0.05) over an arbitrarily long horizon, at the cost of lower power (a lower true positive rate).

Table 1 ($k = 10$, NIID and GARCH(1,1) errors) reports an empirical FPR for the baseline $\mathrm{AMAX}(k)$ of 0.006 (NIID) at $T' = 200$, rising monotonically to 0.147 at $T' = 230$. The two variance-standardised variants, $A^{AR,\max}(k)$ and $A^{T,\max}(k)$, run a little higher (0.015 and 0.013 at $T' = 200$), so they are less conservative, which is the design goal of Theorem 1 (the same asymptotic FPR with different finite-sample behaviour).

In the empirical application, $A^{AR,\max}(k)$ detects the bubble in the US house price-to-rent ratio that preceded the 2007/08 financial crisis as early as 1999:Q1, against 2000:Q1 for $\mathrm{AMAX}(k)$, an improvement of four quarters (Table 2).

