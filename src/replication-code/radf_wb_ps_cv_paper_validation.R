# Replication script for radf_wb_ps_cv(): the composite bootstrap of
# Phillips & Shi (2020), checked against the paper and against psymonitor
# =========================================================================
#
# Phillips & Shi (2020, Handbook of Statistics 42; Cowles DP 2152) propose a
# bootstrap for the PSY date-stamping sequence that is meant to handle two
# problems at once: unconditional heteroskedasticity, and the multiplicity of
# comparing a sequence of BSADF statistics with one critical value. Their
# Section 5 algorithm is:
#
#   Step 1. Fit the ADF regression under the null (no y_{t-1} term) on the
#           full sample and keep the residuals e_t.
#   Step 2. Build a bootstrap sample of length tau0 + b - 1 (minimum window
#           plus the number of periods over which size is controlled) from
#           dy*_t = sum_j phi_j dy*_{t-j} + e*_t, with initial values from
#           the data and e*_t = w_t e_l, where w_t is N(0,1) and e_l is drawn
#           with replacement from the residuals (eq. 19).
#   Step 3. Compute the PSY (BSADF) sequence on the bootstrap sample and its
#           maximum M*.
#   Steps 4-5. Repeat B = 999 times; the critical value is the 95% quantile
#           of M*.
#
# radf_wb_ps_cv(data, minw, nboot, adflag, type, tb) implements this, with
# tb = tau0 + b - 1. Its gsadf_cv is the quantile of M*, since the maximum
# of the BSADF sequence over a path is that path's GSADF. The authors' own R
# code is psymonitor::cvPSYwmboot().
#
# The script makes four checks.
#
# 1. Step 2 by hand. With a fixed seed, the bootstrap series equals eq. (19)
#    written out independently, for lag 0 and lag 2, with and without tb.
#    The residuals come from the whole sample in every case, and every
#    period, the last one included, is drawn.
# 2. Step 3 with lags. With adflag = 2 on data whose differences are an AR(1)
#    with coefficient 0.6, the critical values of radf_wb_ps_cv() match the
#    quantiles of lag-2 statistics on the same bootstrap design. The lag-0
#    quantiles of the same paths are printed for contrast.
#
#    Exuber 2.0.0 and earlier departed from the algorithm here (fixed in
#    2.1.0, 2026-12-19). The bootstrap statistics were computed without lags
#    whatever adflag was, which put the 95% critical value of this example at
#    5.49 against 3.21. The last bootstrap change was always zero. With tb,
#    the residuals came only from the first tb - 1 - adflag fitted residuals.
#    And type = "aic"/"bic" stopped with an error whenever the selected lag was
#    below adflag.
# 3. Size under a volatility shift, on the HLST (2016) design (T = 200,
#    minw = 20, lag 0, shift at mid-sample). Step 2 draws e_l at a random
#    date, so e*_t has the same variance at every t: the bootstrap shocks are
#    homoskedastic whatever the data look like. We compare the rejection
#    rate of the SADF test with radf_wb_ps_cv() critical values against the
#    HLST wild bootstrap radf_wb_cv(), which keeps every change at its own
#    date.
# 4. psymonitor. Its cvPSYwmboot() draws the multipliers with
#    matrix(rnorm(1), ...), a single N(0,1) value recycled for every period
#    and draw. Scaling a whole path by one constant leaves every ADF
#    t-statistic unchanged, so psymonitor's bootstrap is in effect an i.i.d.
#    residual bootstrap. We compare its 95% critical value with exuber's on
#    the paper's S&P 500 data (psymonitor::snp, price-dividend ratio =
#    1/dividend yield, January 1973 to July 2018, b = 24 months), and the
#    episodes each dates. The paper selects the lag by BIC (maximum 6) in
#    every window, which radf() cannot do, so we use lag 0 throughout and
#    print the published episodes for reference.
#
# Our results (R 4.6.1, Windows)
# ------------------------------
# The full output is in radf_wb_ps_cv_paper_validation.R.out.txt (run on
# 2026-12-19 against exuber 2.1.0, whose bootstrap loop runs in exubercore
# v0.4.0 C++).
#
# 1. The bootstrap series equals eq. (19) by hand exactly (difference 0) in
#    all four cases. The last change is nonzero, and with tb = 40 the residual
#    indices span the whole sample (3 to 119 of 119). This check runs the R
#    reference process radf_wb_dgp_ps(). Since 2.1.0 radf_wb_ps_cv() draws
#    its paths in C++ with its own random number generator, so the two give
#    different paths for the same seed. core-workflow/radf_sim_cpp_validation.R
#    checks that the C++ paths have the same distribution of statistics as
#    the R process (Kolmogorov-Smirnov tests, N = 2000).
# 2. With adflag = 2, radf_wb_ps_cv() gives 2.642 / 3.038 / 3.793 at 90 / 95 /
#    99%. Lag-2 statistics on separately drawn paths of the same design give
#    2.799 / 3.149 / 3.943, and lag-0 statistics give 4.988 / 5.702 / 6.775.
# 3. Rejection rates at 5% (500 replications, 199 bootstrap draws), by the
#    ratio of late to early volatility:
#
#      ratio   SADF ps   SADF hlst   GSADF ps   GSADF hlst
#      1/3      0.018     0.044       0.008      0.018
#      1        0.034     0.028       0.012      0.010
#      3        0.360     0.080       0.156      0.062
#      6        0.596     0.094       0.324      0.084
#
#    The HLST column is close to their Table 1 (0.034, 0.038, 0.065, 0.074;
#    the Monte Carlo standard error here is about 0.01). The Phillips-Shi
#    critical values hold size when volatility is constant or falls. When it
#    rises they reject far too often, because the bootstrap shocks are
#    homoskedastic. The help page of radf_wb_ps_cv() says so since 2.1.0;
#    before that it called the bootstrap asymptotically robust to
#    non-stationary volatility.
# 4. On the S&P 500 data the 95% critical value is 0.996 from psymonitor and
#    1.119 from exuber (90%: 0.652 and 0.740; 99%: 1.748 and 1.873).
#    With psymonitor's value, exuber's lag-0 BSADF finds every one of the
#    paper's nine episodes, with ends at most a month apart, except that
#    1996-11 to 1997-02 comes out as two episodes (1996-11 and 1997-01 to
#    1997-02). With exuber's higher value the short 1986, 1996-01 and 1996-05
#    episodes drop out, and the 1997-1998 episode starts a month later, in
#    1997-05. An earlier run with the R bootstrap loop gave 1.172 at 95% and
#    also lost the 2001 episode.
#
#    psymonitor::cvPSYwmboot() builds a one-worker cluster even with
#    useParallel = FALSE. If that worker fails to connect, the script stops
#    in section 4; run it again.
#
# Running it
# ----------
#   Rscript docs/replication/volatility-robustness/radf_wb_ps_cv_paper_validation.R
# from the exuber-project root. Needs psymonitor (CRAN). Uses 2 worker
# processes (each R worker needs about 300 MB) and took 6 minutes on
# 2026-12-19 (45 minutes with the R bootstrap loop of 2.0.0).
# Section 3 uses 500 replications, enough here because the gap it measures
# is large; the Monte Carlo standard error at a 5% rate is 0.01.

Sys.setenv(NOT_CRAN = "true")
options(exuber.parallel = FALSE, exuber.show_progress = FALSE)
devtools::load_all("exuber", quiet = TRUE)

# eq. (19) written out independently: residual indices over the whole
# sample, then multipliers, the same RNG order as exuber.
step2_by_hand <- function(y, adflag, tb = NULL) {
  fit <- exuber:::adf_res(y, adflag = adflag, type = "fixed")
  phi <- fit$beta[-1]
  eps <- fit$res
  dy <- diff(y)
  nr <- if (is.null(tb)) length(dy) else tb - 1
  idx <- sample(seq_along(eps), nr - adflag, replace = TRUE)
  w <- rnorm(nr - adflag)
  dyb <- numeric(nr)
  if (adflag > 0) dyb[1:adflag] <- dy[1:adflag]
  for (i in (adflag + 1):nr) {
    ar <- if (adflag > 0) sum(phi * dyb[i - (1:adflag)]) else 0
    dyb[i] <- ar + w[i - adflag] * eps[idx[i - adflag]]
  }
  list(y = cumsum(c(y[1], dyb)), idx = idx)
}

cat("=== 1. Step 2 (eq. 19) by hand ===\n")
set.seed(20)
y <- cumsum(rnorm(120))
for (adflag in c(0, 2)) {
  for (tb in list(NULL, 40)) {
    set.seed(5)
    yb <- exuber:::radf_wb_dgp_ps(y, adflag = adflag, tb = tb)
    set.seed(5)
    h <- step2_by_hand(y, adflag, tb)
    n <- length(yb)
    cat(sprintf(
      "adflag = %d, tb = %s: length %d, max |exuber - hand| = %.1e, last change %.4f, residual indices %d to %d of %d\n",
      adflag, format(tb %||% "none"), n, max(abs(yb - h$y)), yb[n] - yb[n - 1],
      min(h$idx), max(h$idx), length(y) - 1 - adflag
    ))
  }
}

cat("\n=== 2. Step 3: bootstrap statistics with adflag lags ===\n")
# Differences follow an AR(1) with coefficient 0.6, so lags matter.
set.seed(30)
e <- rnorm(201)
dy <- stats::filter(e, 0.6, method = "recursive")
y_ar <- cumsum(as.numeric(dy))
minw_ar <- psy_minw(length(y_ar))
B <- 500
set.seed(31)
paths <- replicate(B, exuber:::radf_wb_dgp_ps(y_ar, adflag = 2), simplify = FALSE)
g0 <- sapply(paths, function(p) radf(p, minw = minw_ar, lag = 0)$gsadf)
g2 <- sapply(paths, function(p) radf(p, minw = minw_ar, lag = 2)$gsadf)
cvx <- radf_wb_ps_cv(y_ar, minw = minw_ar, nboot = B, adflag = 2, seed = 32)$gsadf_cv[1, ]
qtab <- rbind(
  `radf_wb_ps_cv(adflag = 2)` = unname(cvx),
  `same paths, statistic with lag 0` = quantile(g0, c(0.9, 0.95, 0.99), names = FALSE),
  `same paths, statistic with lag 2` = quantile(g2, c(0.9, 0.95, 0.99), names = FALSE)
)
colnames(qtab) <- c("90%", "95%", "99%")
print(round(qtab, 3))
cat(sprintf(
  "GSADF of the data: lag 0 = %.3f, lag 2 = %.3f\n",
  radf(y_ar, minw = minw_ar, lag = 0)$gsadf, radf(y_ar, minw = minw_ar, lag = 2)$gsadf
))

cat("\n=== 3. Size under a mid-sample volatility shift (HLST design) ===\n")
one_rep <- function(i, ratio, seed0, n, minw, nboot) {
  set.seed(seed0 + i)
  sig <- ifelse(seq_len(n) / n > 0.5, ratio, 1)
  y <- cumsum(sig * rnorm(n))
  r <- radf(y, minw = minw, lag = 0)
  ps <- radf_wb_ps_distr(y, minw = minw, nboot = nboot, adflag = 0)
  hl <- radf_wb_distr(y, minw = minw, nboot = nboot)
  q <- function(x) quantile(x, 0.95, names = FALSE)
  c(
    sadf_ps = r$sadf > q(ps$sadf_distr),
    sadf_hlst = r$sadf > q(hl$sadf_distr),
    gsadf_ps = r$gsadf > q(ps$gsadf_distr),
    gsadf_hlst = r$gsadf > q(hl$gsadf_distr)
  )
}

ncores <- min(2, parallel::detectCores() - 1)
cl <- parallel::makeCluster(ncores)
invisible(parallel::clusterEvalQ(cl, {
  Sys.setenv(NOT_CRAN = "true")
  options(exuber.parallel = FALSE, exuber.show_progress = FALSE)
  pkgload::load_all("exuber", compile = FALSE, quiet = TRUE)
}))
reps <- 500
nboot <- 199
size <- NULL
ratios <- c(`1/3` = 1 / 3, `1` = 1, `3` = 3, `6` = 6)
for (k in seq_along(ratios)) {
  rej <- do.call(rbind, parallel::parLapplyLB(
    cl, seq_len(reps), one_rep,
    ratio = ratios[[k]], seed0 = 1e5 * k, n = 200, minw = 20, nboot = nboot
  ))
  size <- rbind(size, data.frame(ratio = names(ratios)[k], t(colMeans(rej))))
}
parallel::stopCluster(cl)
cat(sprintf("Rejection rates at the 5%% level, %d replications, %d bootstrap draws:\n", reps, nboot))
print(size, row.names = FALSE, digits = 3)
cat("HLST (2016, Table 1, tau = 0.5) report 0.034, 0.038, 0.065, 0.074 for their wild bootstrap SADF test.\n")

cat("\n=== 4. psymonitor::cvPSYwmboot() and the S&P 500 example ===\n")
cat("psymonitor multiplier line:\n")
cat(" ", grep("rnorm", deparse(psymonitor::cvPSYwmboot), value = TRUE), "\n")

snp <- get(data("snp", package = "psymonitor", envir = environment()))
pd <- 1 / snp$value
dates <- snp$date
obs <- length(pd)
minw <- psy_minw(obs) # 47 regression rows; psymonitor counts 48 observations
tb <- minw + 24 # 24 monitoring periods, as b = 24 in the paper
cat(sprintf("T = %d, minw = %d, tb = %d\n", obs, minw, tb))

old_rng <- RNGkind()
cv_psy <- psymonitor::cvPSYwmboot(
  pd,
  swindow0 = minw + 1, IC = 0, adflag = 0, Tb = tb, nboot = 999,
  useParallel = FALSE
)
RNGkind(old_rng[1], old_rng[2], old_rng[3]) # cvPSYwmboot switches to RNGversion("3.5.0")
cv_exu <- radf_wb_ps_cv(pd, minw = minw, nboot = 999, adflag = 0, tb = tb, seed = 101)
cvs <- rbind(psymonitor = as.numeric(cv_psy), exuber = unname(cv_exu$gsadf_cv[1, ]))
colnames(cvs) <- c("90%", "95%", "99%")
print(round(cvs, 3))

bsadf <- radf(pd, minw = minw, lag = 0)$bsadf
ends <- dates[(minw + 1):obs]
episodes <- function(flag) {
  r <- rle(flag)
  stop_at <- cumsum(r$lengths)
  start_at <- stop_at - r$lengths + 1
  keep <- r$values
  data.frame(start = ends[start_at[keep]], end = ends[stop_at[keep]])
}
cat("\nEpisodes with exuber's bsadf (lag 0) above exuber's 95% critical value:\n")
print(episodes(as.vector(bsadf > cv_exu$gsadf_cv[1, 2])), row.names = FALSE)
cat("\nEpisodes with exuber's bsadf (lag 0) above psymonitor's 95% critical value:\n")
print(episodes(as.vector(bsadf > cv_psy[2])), row.names = FALSE)
cat("\nPublished episodes (BIC lag selection, maximum 6, psymonitor critical value):\n")
cat("  1986-05..1986-06, 1987-07..1987-08, 1996-01, 1996-05, 1996-11..1997-02,\n")
cat("  1997-04..1998-07, 1998-09..2000-10, 2000-12..2001-01, 2008-10..2009-02\n")
