---
title: "Alternative paradigms"
blurb: "Non-ADF-family approaches, principally the quantile-based global test and its recursive monitoring extension."
order: 6
---
This file covers methods that address the same problem, detecting explosive or bubble dynamics, from outside the ADF/SADF/GSADF/BSADF recursive-regression family around which exuber is built.

| Method | Paper | Notes |
|---|---|---|
| [Quantile-based detection](#quantile-based-detection) | Wu, Shi & Wu (2025) | `quantile_test()`, and `monitor_quantile()` for `QPWY` and `QPSY`, with an asymptotic and a bootstrap boundary. The asymptotic one is oversized away from the median |

The quantile papers are from the *JTSA* 46(5) special issue. See [references.md](/replication/references).

## Quantile-based detection

Status: the global test is `quantile_test()`, and the recursive monitoring extensions `QPWY` and `QPSY` are `monitor_quantile()`, with the asymptotic boundary and the bootstrap boundary of the paper's Algorithm 1 (`boundary = "bootstrap"`).

### Sources

- Wu, R., Shi, S. & Wu, J. (2025). Quantile analysis for financial bubble detection and surveillance. *JTSA*, 46(5), 908–931. Shi is a coauthor of PSY, so this is a quantile-based test from inside the same lineage.

### Idea

Quantile-based detection characterises explosive behaviour through quantile regression (QR) at chosen points of the conditional distribution, in place of a recursive mean-regression ADF statistic.

The global test of Wu, Shi & Wu (eq. 18) is the QR analogue of the DF $t$-ratio:

$$
t_T(\tau) = \frac{\hat f(b_\tau)}{\sqrt{\tau(1-\tau)}}\, \bigl(Y_{-1}' P_Z Y_{-1}\bigr)^{1/2} \bigl(\hat\alpha(\tau) - 1\bigr).
$$

Here $\hat\alpha(\tau)$ is the quantile-regression estimator of $y_t$ on an intercept and $y_{t-1}$ at quantile $\tau$ (eq. 13). The term $Y_{-1}' P_Z Y_{-1}$ is the demeaned sum of squares of the lagged level ($P_Z$ is a demeaning projector and $Z$ a column of ones). The density $\hat f(b_\tau)$ is a kernel estimate of the density of the first-differenced series at its own $\tau$-th sample quantile (eq. 19, $\hat f(b_\tau) = (Th)^{-1} \sum_t K\bigl((\hat b_\tau - \hat u_t)/h\bigr)$ with $\hat u_t = y_t - y_{t-1}$). It studentises the QR coefficient, as the residual variance does for the OLS DF ratio. The paper's `QPWY` and `QPSY` statistics have the sup-scan structure of PWY and PSY, with this QR $t$-ratio computed in every window.

**Critical values** (eq. 22–23). The limiting null distribution of $t_T(\tau)$ is

$$
U(\tau) = \sqrt{1 - \delta(\tau)^2}\; z + \delta(\tau)\, Q, \qquad z \sim N(0,1),
$$

where $\delta(\tau)$ is a correlation estimated from the data, $\operatorname{cor}\bigl(\hat u_t,\ \tau - \mathbf 1\{\hat u_t < \hat b_\tau\}\bigr)$, between the innovation and its quantile-check score. $Q = (\int \bar W^2)^{-1/2} \int \bar W\, dW$ (eq. 23) is the standard demeaned Dickey–Fuller $t$-distribution. Simulating $Q$ by the random-walk-plus-OLS-$t$ construction of `radf_mc_cv()` gives values identical, bit for bit, to the `adf` field of `radf()` on the same series. The quantiles of $U(\tau)$ therefore need one fresh normal draw and a critical value that the package already simulates.

**Optimal quantile.** The paper's criterion (eq. 33) is $\tau^* = \arg\min_\tau \tau(1-\tau)/\hat f(b_\tau)^2$, a grid search over the same $\hat f(b_\tau)$.

### Implementation: global test

`quantile_test()` implements the global test of Section 3.1, a single static QR fit at one quantile with no recursion. `tau = "optimal"` (the default) runs the grid search of eq. 33 over `tau_grid` (default `seq(0.2, 0.8, by = 0.05)`, the practical range the paper recommends), and a fixed `tau` can be passed. Up to exuber 2.0.0 `quantreg::rq()` fit the regression and the rest was plain R. Since 2.1.0 the statistic is exubercore's (`quantile_stat_path()`, v0.7.0, the same code as `monitor_quantile()`), quantreg is only suggested for the tests, and the null draws of $Q$ come from `radf_mc()`.

**Validation.** The empirical size under a pure random-walk null is 4.0% for `tau = "optimal"` and 3.0% for fixed `tau = 0.5` (nominal 5%, 100 replications). Power under an explosive alternative is 100%, as for SADF on the same DGP. The selected $\tau$ lies inside the search grid across replications and does not collapse to a boundary. Replication script: [replication/alternative-paradigms/radf_quantile_validation.R](#script-radf_quantile_validation).

### Settings: paper and exuber, `quantile_test()`

| Setting | Authors | exuber default | To get the authors' version |
|---|---|---|---|
| Quantile | the $\tau$ that solves eq. 33 on the grid 0.2, 0.25, ..., 0.8 (Section 3.3), and also 0.1, 0.2, ..., 0.9 one at a time | `tau = "optimal"` on the same grid | default, or `tau = 0.1` and so on |
| Regression | intercept, no trend (eq. 13) | the same | default |
| Lags | none in the simulations. BIC with at most three lags in the application (Sections 3.4 and 5) | none | default for the simulations, not available for the application |
| Kernel for $\hat f(b_\tau)$ | Epanechnikov (Section 4) | Gaussian | not available |
| Bandwidth | $0.9\,T^{-1/5} \min\{\mathrm{sd}, \mathrm{IQR}/1.34\}$ (Section 4) | the same | default |
| Asymptotic critical values | 2,000 replications of 2,000 steps, tabulated by $\delta^2$ with interpolation (Table I) | simulated in each call for the estimated $\delta$ and the sample size of the data, 1,000 replications | `nrep = 2000` |
| Bootstrap critical values | Algorithm 1 with 199 replications in the simulations and 999 in the application. They are used for all power results and for the application | none | not available |
| Level | 5% | 5% | default |

The authors use asymptotic critical values for the upper panel of Table II and prefer the bootstrap. For this test the choice matters little in their own results. With $T = 100$ and the selected quantile, the size is between 0.027 and 0.056 with asymptotic values and between 0.047 and 0.062 with the bootstrap, over four error distributions. The effect of the kernel is measured [below](#implementation-bootstrap-boundary) for the monitoring statistic.

### Implementation: QPWY

$\mathrm{QPWY}_r(\tau) := t_T^{0,r}(\tau)$ is a single recursion. The window start is fixed at 1 and only the end $r$ grows, which is the `badf` shape of `radf()`, so it needs $O(T)$ QR fits. QR has no closed form in cumulative sums, so each window needs a genuine fit (Corollaries 1–2, pages 10–11).

Corollary 1 decomposes the limit of the windowed statistic as

$$
U'^{r_1, r_2}(\tau) = \sqrt{1 - \delta(\tau)^2}\; z + \delta(\tau)\, Q_{r_1, r_2},
$$

the same decomposition used for `quantile_test()`. Corollary 2 identifies $Q_{0,r}$ with the `badf` sequence of `radf()` under a simulated null path.

`monitor_quantile(data, tau = 0.5, minw, nrep, level, seed)` is in `exuber/R/monitor_quantile.R`. `qpwy_stat_path()` is the $O(T)$ loop of exact QR fits (exubercore's `quantile_stat_path()` since exuber 2.1.0, `quantreg::rq()` before) and repeats the per-window $t$-ratio of `quantile_test()` (eq. 18) over a growing window. The boundary is a single flat value, the quantile across replicates of each simulated path's own maximum, as in the `sadf_cv` of `radf_mc_cv()`. A pointwise marginal quantile at each $r$ would not control the first crossing: it gave a false-alarm rate of 50% against a nominal 5%.

The limit in Theorem 1 is $\int \tilde W\, dB_\psi / \sqrt{\int \tilde W^2}$, where $B_\psi$ is a Brownian motion with correlation $\delta$ to $W$. Writing $B_\psi = \delta W + \sqrt{1 - \delta^2}\, V$ with $V$ independent of $W$ gives

$$
\delta\, Q_{r_1, r_2} + \sqrt{1 - \delta^2}\, Z_{r_1, r_2}, \qquad Z = \frac{\int \tilde W\, dV}{\sqrt{\int \tilde W^2}} .
$$

For a single window $Z$ is exactly $N(0,1)$, which is all that `quantile_test()` needs. It varies across windows, however, and a monitoring boundary is a quantile of path suprema, so a single constant draw of $z$ understates it. At $n = 200$ (4000 replications, Gaussian innovations, $\tau = 0.5$) the single-$z$ 95% boundary and the correct one are:

| $\delta$ | single-$z$ boundary | correct boundary | true size of single-$z$ |
|---|---|---|---|
| 0.8 | 1.534 | 1.665 | 0.066 |
| 0.5 | 1.657 | 2.060 | 0.108 |
| 0.2 | 1.704 | 2.405 | 0.196 |

The distortion is largest where `QPWY` is meant to help, with heavy tails and non-central quantiles, because $\delta$ is small there. `quantile_boundary_sim()` simulates $Q$ and $Z$ jointly for every window from prefix sums of $(e_t, v_t)$, at $O(1)$ per window, takes each path's supremum for the data-estimated $\delta$ and matches a per-window brute force to $2 \times 10^{-15}$.

**Validation.** The false-alarm rate under $H_0$ at a nominal 5% ($n = 150$, 200 replications) is 0.035 for Gaussian innovations and 0.040 for $t_3$ at $\tau = 0.5$. For $t_3$ at $\tau = 0.2$, $0.8$ and $0.9$ it is 0.065, 0.090 and 0.135. The last is well above nominal, in line with the paper's advice to avoid extreme quantiles in small samples (its Table II reports 0.07 for the global test at $\tau = 0.9$ under $t_3$). Power on a post-training explosive DGP (60 replications) is 50.0%, against 55.0% for SADF on the same DGP. `QPWY` gives up a little power for robustness to non-Gaussian innovations, which is the paper's motivation. `test-qpwy.R` has 7 tests, including a check that the supremum-calibrated boundary stochastically dominates any single-column marginal quantile.

### Implementation: QPSY

$\mathrm{QPSY}_r(\tau, r_0) = \sup_{r_1} t^{r_1, r}(\tau)$ (eq. 26) needs $O(T^2)$ QR fits, about $T^2/2$ per series. The boundary needs none of them. The $\sup_{r_1} [\delta\, Q_{r_1, r} + \sqrt{1 - \delta^2}\, Z_{r_1, r}]$ of Corollary 2 comes from the same $Q$/$Z$ simulation as `QPWY`, run over the full $(r_1, r)$ grid instead of the $r_1 = 0$ row. Since exuber 2.1.0 both run in exubercore on `exuber.ncores` threads, the boundary in `quantile_boundary_mc()` (v0.6.0) and the statistic in `quantile_stat_path()` (v0.7.0), and pyexuber calls the same code. The fit on each window is an exact linear quantile regression with one regressor. Its solution passes through two data points, and the search rotates the line about one of them, then about the other, until the line stops moving. Each window starts from the solution of the previous one. When three or more points lie on the final line, which tied first differences cause, the search also tries a rotation about each of them and restarts from any that lowers the loss. The loss is convex and piecewise linear, so a line that none of these rotations improves is optimal. At $n = 400$ a call with `type = "qpsy"` took 34 s with the R code (`rq.fit(method = "br")` on every window) and takes 1.9 s on one thread and 0.33 s on 8 (medians). 500 replications of its boundary took 18 to 24 s and take 0.1 s.

`monitor_quantile(..., type = "qpsy")` uses windows $[r_1, r]$ with at least `minw` regression observations (the same first-window floor as `QPWY`) and the same flat, supremum-calibrated boundary.

**Validation.** `qpsy_stat_path()` matches a `quantreg::rq()` brute force over every window to $2 \times 10^{-15}$, and exubercore's golden fixtures, frozen from the R code of exuber 2.0.0 on five series and three quantiles, agree to $10^{-14}$. exubercore's tests also check the grid simulation against a per-window brute force (to $2 \times 10^{-15}$), and the `QPSY` suprema dominate those of `QPWY` on shared draws, as they must. At a nominal 5% ($n = 100$, 80 to 100 replications), Gaussian innovations give size 0.040 at $\tau = 0.5$ and 0.375 at $\tau = 0.9$. With $t_3$ innovations the size is 0.050 at $\tau = 0.5$, 0.237 at $\tau = 0.8$ and 0.470 at $\tau = 0.9$. For power ($n = 100$, explosive from $t = 71$, $\rho = 1.04$, Gaussian innovations, 60 replications), `QPWY` and `QPSY` both give 0.400 and SADF 0.483. The OLS test is ahead with Gaussian errors, as in Table V of the paper.

**Caveat.** The asymptotic boundary is exact and well sized at the median, and does not hold in the small early windows (about 20 observations) away from the median. A double supremum over thousands of such windows amplifies the finite-sample error, which the single supremum of `QPWY` mostly avoids. The paper uses bootstrap critical values for monitoring (Algorithm 1) and advises against extreme quantiles. With `tau` away from 0.5, `type = "qpsy"` and the asymptotic boundary emit a caveat as a message and as `attr(x, "caveat")`, and `?monitor_quantile` gives the numbers. The bootstrap boundary described next removes most of the distortion. pyexuber has `monitor_quantile(type="qpsy")` with a `UserWarning` for the caveat.

Tests are in `test-qpwy.R`. Replication script: [replication/alternative-paradigms/radf_qpwy_validation.R](#script-radf_qpwy_validation). The sizes are Monte Carlo estimates from 80 to 200 replications, good to about 2 or 3 points. The bootstrap boundary has its own script, [replication/alternative-paradigms/radf_qpwy_bootstrap_validation.R](#script-radf_qpwy_bootstrap_validation), and the kernel comparison is in [replication/alternative-paradigms/radf_qpwy_kernel_check.R](#script-radf_qpwy_kernel_check).

### Implementation: bootstrap boundary

`monitor_quantile(..., boundary = "bootstrap")` applies Algorithm 1 of Wu, Shi & Wu (page 916) to the whole monitoring path. Each replicate resamples the centred first differences $\tilde u_t = \Delta y_t - \overline{\Delta y}$ with replacement, cumulates them into a null random walk and recomputes the `QPWY` or `QPSY` path on it. The boundary is the $1-\alpha$ quantile of the path maxima over `nrep` replicates. It is a single flat value, constructed like the asymptotic boundary, but it follows the finite-sample distribution of the statistic and not its limit. `delta` plays no role in it.

The paper discards the first $b = 100$ draws of each resample. We leave this out. The statistic regresses on an intercept, so adding a constant to the series leaves every window statistic unchanged (the largest change in a `QPSY` path is $2 \times 10^{-14}$). With i.i.d. draws the last $T$ values of a $T + 100$ resample already have the law of a fresh draw of $T$.

The paper also recomputes the bootstrap critical value at every monitoring date, using the data up to that date (its Section 4.2). Our boundary is one value for the whole path, calibrated to the first crossing. It is computed from the whole series, including observations after a given monitoring date. The two designs answer different questions, so detection rates are comparable with Table V in pattern and not in level.

The cost is one full statistic path for each replicate. Since exuber 2.1.0 the paths and the replicates run in exubercore's `quantile_boundary_boot()` (v0.7.0) on `exuber.ncores` threads, and pyexuber calls the same code. In medians on 8 threads, 499 replicates of `QPWY` at $n = 100$ take 0.10 s (4.2 s with the R code on 8 workers) and 19 replicates of `QPSY` at $n = 100$ take 0.08 s (9.7 s). The size study below took about 23 hours with the R code on 13 workers and now takes under 3 minutes.

**Validation.** The statistic paths that each replicate evaluates match a `quantreg::rq()` brute force to $4 \times 10^{-15}$, and exubercore's tests rebuild a replicate from its own random-number stream and check that it is the largest statistic of its path. On about 111,000 windows of bootstrap resamples and of series rounded to one decimal or to integers, the C++ fit reached the minimum check loss of `rq.fit(method = "fn")` every time, to $3 \times 10^{-15}$ in relative terms. With tied values the solution can be non-unique, and the C++ fit then picked a different optimal slope from `rq.fit(method = "br")` in 0.1% to 0.9% of the windows of the rounded series. The bootstrap path maxima of the C++ code and of the R code of exuber 2.0.0 have the same distribution (Kolmogorov–Smirnov $p$ = 0.31 for `QPWY` at $\tau = 0.9$ and 0.83 for `QPSY` at $\tau = 0.8$, both with $t_3$ innovations, and 0.48 for `QPWY` at $\tau = 0.5$ with Gaussian innovations). The checks of 2026-12-21 found that exubercore v0.7.0 could stop at a line that is not optimal when three or more points lay on it. This happened in 9 of 57,000 resampled windows and changed no path maximum, and the exubercore commit that follows v0.7.0 fixes it. For the size study we drew series under $H_0$ and compared three boundaries on the same series: the asymptotic one, the bootstrap one, and the exact finite-sample boundary, which is the 95% quantile of the path maximum under the true data generating process (1000 paths for `QPWY`, 500 for `QPSY`). The sizes are at a nominal 5%.

| Type, $n$ | Innovations | $\tau$ | Size, asymptotic | Size, bootstrap | Size, exact | Boundary: asymptotic | bootstrap (sd) | exact |
|---|---|---|---|---|---|---|---|---|
| `QPWY`, 100 | Gaussian | 0.5 | 0.030 | 0.030 | 0.035 | 1.50 | 1.46 (0.11) | 1.46 |
| `QPWY`, 100 | $t_3$ | 0.5 | 0.025 | 0.055 | 0.030 | 1.66 | 1.58 (0.15) | 1.64 |
| `QPWY`, 100 | $t_3$ | 0.2 | 0.085 | 0.065 | 0.065 | 1.69 | 1.96 (0.22) | 1.84 |
| `QPWY`, 100 | $t_3$ | 0.8 | 0.080 | 0.050 | 0.050 | 1.72 | 1.96 (0.24) | 1.96 |
| `QPWY`, 100 | $t_3$ | 0.9 | 0.195 | 0.050 | 0.075 | 1.78 | 2.80 (0.60) | 2.50 |
| `QPWY`, 100 | Gaussian | 0.9 | 0.110 | 0.045 | 0.065 | 1.79 | 2.18 (0.25) | 2.09 |
| `QPSY`, 60 | Gaussian | 0.5 | 0.075 | 0.058 | 0.067 | 1.93 | 2.00 (0.17) | 2.03 |
| `QPSY`, 60 | $t_3$ | 0.8 | 0.192 | 0.058 | 0.033 | 2.18 | 3.83 (1.41) | 3.40 |
| `QPSY`, 60 | Gaussian | 0.9 | 0.267 | 0.025 | 0.042 | 2.27 | 3.84 (0.77) | 3.57 |
| `QPSY`, 60 | $t_3$ | 0.9 | 0.483 | 0.067 | 0.058 | 2.29 | 6.13 (2.76) | 6.16 |

`QPWY` uses 200 series and 199 bootstrap replicates, `QPSY` uses 120 series and 99 replicates, so the sizes are good to about 1.5 and 2 points. At the median all three boundaries agree. Away from the median the asymptotic boundary is too low, and the size reaches 0.20 for `QPWY` and 0.48 for `QPSY`. The mean bootstrap boundary is within 0.45 of the exact one in every row, and the bootstrap size lies between 0.025 and 0.067. The bootstrap boundary of a single series is noisiest for `QPSY` with $t_3$ innovations at $\tau = 0.9$ (sd 2.76, against a mean of 6.13), because 99 replicates of a heavy-tailed double supremum over windows of 14 to 60 observations estimate its 95% quantile poorly. A rerun of that row with 499 replicates, close to the default `nrep = 500`, on the same 120 series and 40 more ([radf_qpwy_bootstrap_b499_check.R](#script-radf_qpwy_bootstrap_b499_check)) gives a bootstrap size of 0.075 on the original 120 and 0.062 on all 160, against 0.058 and 0.044 for the exact boundary. 99 replicates give 0.067 and 0.056. The first run of this study (2026-12-03, on the R code of exuber 2.0.0 and other random draws) found 0.100 and 0.081 for this row with 99 replicates and 0.075 and 0.062 with 499. With about 2 points of Monte Carlo error in each estimate the two runs agree, and the gain from more replicates is within that error. The boundary varies a lot from series to series (sd 2.35 at 499 replicates), because it is conditional on each series' own residuals. In practice keep the default number of replicates or more, and with short samples and heavy tails we agree with the paper that extreme quantiles should be avoided.

**Detection.** We compared detection rates on the design of Table V of the paper: an end-of-sample bubble that starts at $0.8\,T$ with root $1 + T^{-0.6}$, at $n = 100$ with 200 series. A detection is a first alarm after the true origination, and the PWY and PSY monitors use the flat `sadf_cv` and `gsadf_cv` of `radf_mc_cv()`. `QPWY` uses the bootstrap boundary with 199 replicates and fixed quantiles, and not the data-selected $\tau^*$ of the paper.

| Innovations | | PWY | PSY | `QPWY`, $\tau = 0.5$ | `QPWY`, $\tau = 0.8$ |
|---|---|---|---|---|---|
| Gaussian | detected | 0.480 | 0.535 | 0.470 | 0.385 |
| Gaussian | alarm before origination | 0.060 | 0.060 | 0.055 | 0.075 |
| $t_3$ | detected | 0.505 | 0.535 | 0.540 | 0.400 |
| $t_3$ | alarm before origination | 0.030 | 0.070 | 0.025 | 0.040 |

The same comparison for `QPSY` and PSY is at $n = 60$ with 100 series and 49 bootstrap replicates for `QPSY` (99 for `QPWY`), a design chosen when the `QPSY` bootstrap still ran in R and took minutes per series.

| Innovations | | PWY | PSY | `QPWY`, $\tau = 0.5$ | `QPSY`, $\tau = 0.5$ | `QPWY`, $\tau = 0.8$ | `QPSY`, $\tau = 0.8$ |
|---|---|---|---|---|---|---|---|
| Gaussian | detected | 0.31 | 0.36 | 0.30 | 0.37 | 0.21 | 0.23 |
| Gaussian | alarm before origination | 0.07 | 0.05 | 0.04 | 0.05 | 0.07 | 0.06 |
| $t_3$ | detected | 0.36 | 0.47 | 0.40 | 0.37 | 0.25 | 0.23 |
| $t_3$ | alarm before origination | 0.03 | 0.02 | 0.02 | 0.04 | 0.04 | 0.04 |

The results agree with Table V in some respects and not in others. With Gaussian innovations at $n = 100$ the OLS monitor is ahead of its quantile counterpart (0.480 against 0.470 for PWY and `QPWY`, 0.643 against 0.603 in the paper). With $t_3$ innovations `QPWY` at $\tau = 0.5$ is level with PWY at both sample sizes (0.540 against 0.505, and 0.40 against 0.36). Those gaps are smaller than the Monte Carlo error, which is about 3.5 points for 200 series and 5 points for 100, so they show no advantage. `QPWY` at $\tau = 0.8$ is clearly weaker, so the choice of quantile matters. The paper finds that `QPSY` beats PSY under non-Gaussian innovations. We do not see that: with $t_3$ innovations `QPSY` at $\tau = 0.5$ detects in 37% of the series and PSY in 47%, a gap of about two standard errors, and at $\tau = 0.8$ `QPSY` is lower (0.23). We use fixed quantiles and the paper uses the data-selected $\tau^*$, and our boundary is flat while the paper's is recomputed at each date, so this is not a failed replication of Table V. It does mean that we cannot confirm the power advantage of the quantile monitors from our own runs.

**Kernel.** The paper estimates $\hat f(b_\tau)$ with an Epanechnikov kernel, and `quantile_check_density()` uses a Gaussian kernel with the same bandwidth $h = 0.9\, T^{-1/5} \min\{\mathrm{sd}, \mathrm{IQR}/1.34\}$. We compared the two on QPWY at $n = 100$ (60 series), with the R code of exuber 2.0.0, which the script carries so that the kernel can be swapped. The Epanechnikov kernel raises the median $\hat f$ by 4 to 13% and the mean path maximum by 5% (Gaussian innovations) to 15% ($t_3$, $\tau = 0.9$), and the path maxima of the two kernels have a correlation of at least 0.97. The bootstrap boundary rises by the same proportion, so the size does not visibly change: with $B = 49$ it is 0.050 against 0.067 for $t_3$ at $\tau = 0.9$, and 0.017 against 0.050 for Gaussian innovations at $\tau = 0.5$, which are differences of one or two series out of 60. The asymptotic boundary does not depend on the kernel, so with the paper's kernel it would be somewhat more oversized than the table shows.

### Settings: paper and exuber, `monitor_quantile()`

| Setting | Authors | exuber default | To get the authors' version |
|---|---|---|---|
| Statistic | `QPWY` and `QPSY` (eq. 25–26) | `QPWY` | `type = "qpsy"` for the second |
| Quantile | the selected $\tau^*$ of eq. 33 (Section 4.2), 0.55 in the application | 0.5 | `tau = quantile_test(y)$tau`, one series at a time |
| Minimum window | $0.01 + 1.8/\sqrt T$ of the sample in the simulations (Section 4), 24 monthly observations in the application (Section 5) | $0.01 + 1.8/\sqrt T$ of the sample | default, or `minw = 24` |
| Lags | none in the simulations, BIC at every date in the application | none | default for the simulations, not available for the application |
| Kernel and bandwidth | Epanechnikov, $0.9\,T^{-1/5} \min\{\mathrm{sd}, \mathrm{IQR}/1.34\}$ (Section 4) | Gaussian, the same bandwidth | not available for the kernel |
| Critical values | bootstrap, Algorithm 1 | asymptotic | `boundary = "bootstrap"` |
| Replications | 199 in the simulations, 999 in the application | 500 | `nrep = 199` or `nrep = 999` |
| Discarded draws | the first 100 of each resample | none | not available, and it has no effect on the statistic |
| Boundary | a critical value for each date, recomputed as data arrive (Section 4.2) | one flat value for the whole path | not available |
| Level | 5% at each date | 5% for the whole path | not available |

The closest call is `monitor_quantile(y, tau = quantile_test(y)$tau, boundary = "bootstrap", nrep = 199)`. It selects $\tau$ on the whole series. The paper does not state whether $\tau^*$ is selected again at each date.

We keep $\tau = 0.5$ because the asymptotic boundary is accurate there, and at the median it does as well as the bootstrap: both give a size of 0.030 for `QPWY` with Gaussian errors in the table above. Away from the median use the bootstrap. For $t_3$ errors and $\tau = 0.9$ it lowers the size of `QPWY` from 0.195 to 0.050. The flat boundary holds the probability of a false alarm over the whole path at 5%, whereas a 5% critical value at each date holds it only for that date. We have not measured the effect of selecting $\tau^*$ or of recomputing the critical value at each date.

