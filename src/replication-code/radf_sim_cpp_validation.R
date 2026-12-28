# Replication script: the C++ simulation loops against the R processes
# =====================================================================
#
# Since exuber 2.1.0, radf_mc_cv(), radf_wb_cv() and radf_wb_ps_cv() draw
# their series in exubercore's C++ loops (src/vendor/exubercore/src/sim.cpp)
# with exubercore's own random-number generator. The R processes they
# replace are still in the package: a Gaussian random walk for the Monte
# Carlo, radf_wb_dgp_hlst() for Harvey, Leybourne, Sollis & Taylor (2016),
# and radf_wb_dgp_ps() for Phillips & Shi (2020). The R processes are the
# ones checked against the papers by the other scripts in this folder, for
# example eq. (19) by hand in
# ../volatility-robustness/radf_wb_ps_cv_paper_validation.R.
#
# The two generators differ, so the draws cannot match one for one. The
# script checks instead that the two produce the same distribution. For each
# case it simulates N = 2000 statistics with the C++ loop (through the
# exported *_distr() function) and N = 2000 with the R process (paths built
# in R, then one radf() call on the matrix of paths), and compares the ADF,
# SADF and GSADF samples with a two-sample Kolmogorov-Smirnov test. With 39
# tests, a few p-values below 0.05 are expected by chance. A p-value below
# 0.001 would point to a real difference.
#
# Cases: the Monte Carlo at lag 0 and lag 2; the HLST bootstrap with
# normal, Rademacher and Hafner (2020) skewed multipliers; the Phillips-Shi
# bootstrap at lag 0 and lag 2, with tb, and with BIC lag selection.
#
# exubercore 0.6.0 moved four more loops to C++, and the second part of the
# script compares each with the R code it replaced, kept below as a
# reference: the SBZ wild bootstrap of radf_sbz_cv() and radf_sbz_union()
# (the WLS grid of Harvey, Leybourne & Zu 2019 built with outer() on the
# paths of radf_wb_dgp_hlst()), the common-bubble Monte Carlo of
# radf_common_cv() (prcomp() and radf() on a panel of random walks), the
# QPWY and QPSY boundary simulation of monitor_quantile() (prefix sums over
# every window) and the null draws of quantile_test() (an lm() t-ratio per
# random walk). The exact checks of the C++ side, every window fitted on the
# same draws, are in exubercore's tests/test_sim.cpp.
#
# Running it
# ----------
#   Rscript docs/replication/core-workflow/radf_sim_cpp_validation.R
# from the exuber-project root. Runs in one process in about two minutes.

Sys.setenv(NOT_CRAN = "true")
options(exuber.parallel = FALSE, exuber.show_progress = FALSE)
devtools::load_all("exuber", quiet = TRUE)

N <- 2000

# Statistics of radf() on a matrix of paths, one path per column.
r_stats <- function(paths, minw, lag = 0) {
  r <- radf(paths, minw = minw, lag = lag)
  list(adf = unname(r$adf), sadf = unname(r$sadf), gsadf = unname(r$gsadf))
}

cpp_stats <- function(d) {
  pick <- function(s) as.numeric(d[[paste0(s, "_distr")]] %||% d[[s]])
  list(adf = pick("adf"), sadf = pick("sadf"), gsadf = pick("gsadf"))
}

results <- NULL
compare <- function(case, cpp, r) {
  for (s in names(cpp)) {
    k <- suppressWarnings(stats::ks.test(cpp[[s]], r[[s]]))
    results <<- rbind(results, data.frame(
      case = case, stat = s,
      median_cpp = median(cpp[[s]]), median_r = median(r[[s]]),
      q95_cpp = unname(quantile(cpp[[s]], 0.95)), q95_r = unname(quantile(r[[s]], 0.95)),
      ks_D = unname(k$statistic), p = k$p.value
    ))
  }
}

# Monte Carlo: driftless Gaussian random walks.
n <- 100
minw <- psy_minw(n)
for (lag in c(0, 2)) {
  cpp <- cpp_stats(radf_mc_distr(n, minw = minw, nrep = N, lag = lag, seed = 11 + lag))
  set.seed(21 + lag)
  paths <- replicate(N, cumsum(rnorm(n)))
  compare(sprintf("mc, lag %d", lag), cpp, r_stats(paths, minw, lag))
}

# A random walk whose volatility triples half-way through, for the
# bootstraps (the design of HLST 2016).
set.seed(5)
e <- rnorm(n) * rep(c(1, 3), each = n / 2)
y_het <- cumsum(e)

for (d in c("normal", "rademacher", "skewed")) {
  rad <- d == "rademacher"
  skew <- d == "skewed"
  cpp <- cpp_stats(radf_wb_distr(y_het, minw = minw, nboot = N, dist_rad = rad, dist_skew = skew, seed = 31))
  set.seed(41)
  paths <- replicate(N, exuber:::radf_wb_dgp_hlst(y_het, dist_rad = rad, dist_skew = skew))
  compare(sprintf("wb hlst, %s", d), cpp, r_stats(paths, minw))
}

# Phillips-Shi: differences that follow an AR(1) with coefficient 0.6, so
# that the lags of the null model matter.
set.seed(6)
dy <- as.numeric(stats::filter(rnorm(n), 0.6, method = "recursive"))
y_ar <- cumsum(dy)
ps_cases <- list(
  list(name = "wb ps, lag 0", adflag = 0, type = "fixed", tb = NULL),
  list(name = "wb ps, lag 2", adflag = 2, type = "fixed", tb = NULL),
  list(name = "wb ps, lag 2, tb 60", adflag = 2, type = "fixed", tb = 60),
  list(name = "wb ps, bic, max lag 4", adflag = 4, type = "bic", tb = NULL)
)
for (k in seq_along(ps_cases)) {
  pc <- ps_cases[[k]]
  cpp <- cpp_stats(radf_wb_ps_distr(
    y_ar, minw = minw, nboot = N, adflag = pc$adflag, type = pc$type, tb = pc$tb, seed = 50 + k
  ))
  fit <- exuber:::adf_res(y_ar, adflag = pc$adflag, type = pc$type)
  set.seed(60 + k)
  paths <- replicate(N, exuber:::radf_wb_dgp_ps(y_ar, adflag = pc$adflag, tb = pc$tb, fit = fit))
  compare(pc$name, cpp, r_stats(paths, minw, pc$adflag))
}

# ---- exubercore 0.6.0 --------------------------------------------------

# SBZ: the WLS grid of the R code before 0.6.0, on the paths of the HLST
# bootstrap with normal multipliers, against radf_wb_wls(). Its extra row is
# the supDF of the same path, which the union test pairs with supBZ.
wls_grid_r <- function(y, sigma2, minw) {
  yc <- y - y[1]
  n1 <- length(yc) - 1L
  dy <- diff(yc)
  ylag <- yc[1:n1]
  w <- 1 / sigma2
  csxx <- c(0, cumsum(w * ylag^2))
  csxy <- c(0, cumsum(w * ylag * dy))
  b_idx <- minw:n1
  a_idx <- 1:n1
  sxx <- outer(csxx[b_idx + 1], csxx[a_idx], "-")
  sxy <- outer(csxy[b_idx + 1], csxy[a_idx], "-")
  valid <- outer(b_idx, a_idx, "-") + 1L >= minw
  sxx[!valid] <- NA_real_
  tstat <- sxy / sqrt(sxx)
  tstat[!(valid & is.finite(tstat))] <- -Inf
  badf <- tstat[, 1]
  bsadf <- apply(tstat, 1, max)
  c(adf = badf[length(badf)], sadf = max(badf[is.finite(badf)]), gsadf = max(bsadf))
}
sigma2 <- exuber:::kernel_spot_vol(y_het)$sigma2
total <- n - minw
boot <- exuber:::radf_wb_wls_cpp(y_het, sigma2, minw, N, TRUE, 71, 1L)
set.seed(72)
paths <- replicate(N, exuber:::radf_wb_dgp_hlst(y_het, dist_rad = FALSE))
r_wls <- apply(paths, 2, wls_grid_r, sigma2 = sigma2, minw = minw)
compare(
  "sbz bootstrap, supBZ",
  list(adf = boot[total + 1, ], sadf = boot[total + 2, ], gsadf = boot[total + 3, ]),
  list(adf = r_wls["adf", ], sadf = r_wls["sadf", ], gsadf = r_wls["gsadf", ])
)
compare("sbz bootstrap, supDF", list(sadf = boot[nrow(boot), ]), list(sadf = r_stats(paths, minw)$sadf))

# Common bubble: N = 5 independent random walks, prcomp() and radf().
cm <- exuber:::radf_common_mc_cpp(n, 5L, minw, N, 81, 1L)
set.seed(82)
r_cm <- replicate(N, {
  res <- radf_common(matrix(cumsum(rnorm(n * 5)), n, 5), minw = minw)
  c(adf = unname(res$adf), sadf = unname(res$sadf), gsadf = unname(res$gsadf))
})
compare(
  "common, N = 5",
  list(adf = cm[total + 1, ], sadf = cm[total + 2, ], gsadf = cm[total + 3, ]),
  list(adf = r_cm["adf", ], sadf = r_cm["sadf", ], gsadf = r_cm["gsadf", ])
)

# Quantile monitoring boundary: the prefix-sum simulation of the R code
# before 0.6.0, for QPWY and QPSY, with delta = 0.2 and 0.8.
boundary_r <- function(n, minw, nrep, delta, type) {
  np <- n - 1L
  hi <- minw:np
  lo <- if (type == "qpwy") 0L else 0:(np - minw)
  valid <- outer(lo, hi, function(l, h) h - l >= minw)
  mk <- function(v) c(0, cumsum(v))
  win <- function(cs) outer(lo, hi, function(l, h) cs[h + 1L] - cs[l + 1L])
  L <- outer(lo, hi, function(l, h) h - l)
  L[!valid] <- NA
  out <- matrix(NA_real_, nrep, length(delta))
  for (i in seq_len(nrep)) {
    e <- rnorm(np)
    v <- rnorm(np)
    x <- c(0, cumsum(e))[1:np]
    Sx <- win(mk(x))
    sxx <- win(mk(x^2)) - Sx^2 / L
    Q <- (win(mk(x * e)) - Sx * win(mk(e)) / L) / sqrt(sxx)
    Z <- (win(mk(x * v)) - Sx * win(mk(v)) / L) / sqrt(sxx)
    for (j in seq_along(delta)) out[i, j] <- max((delta[j] * Q + sqrt(1 - delta[j]^2) * Z)[valid])
  }
  out
}
for (type in c("qpwy", "qpsy")) {
  cpp_b <- exuber:::quantile_boundary_sim(n, minw, N, c(0.2, 0.8), type = type, seed = 91)
  set.seed(92)
  r_b <- boundary_r(n, minw, N, c(0.2, 0.8), type)
  compare(
    sprintf("boundary %s", type),
    list(`delta 0.2` = cpp_b[, 1], `delta 0.8` = cpp_b[, 2]),
    list(`delta 0.2` = r_b[, 1], `delta 0.8` = r_b[, 2])
  )
}

# quantile_test(): the null draws of Q, the full-sample ADF t-ratio.
set.seed(101)
q_cpp <- exuber:::quantile_test_(n, N)
set.seed(102)
q_r <- vapply(seq_len(N), function(i) exuber:::quantile_adf_tstat(cumsum(rnorm(n))), numeric(1))
compare("quantile_test Q", list(Q = q_cpp), list(Q = q_r))

num <- vapply(results, is.numeric, logical(1))
results[num] <- lapply(results[num], round, 3)
print(results, row.names = FALSE)
cat(sprintf(
  "\n%d tests: %d with p < 0.05, %d with p < 0.001. Smallest p = %.3f.\n",
  nrow(results), sum(results$p < 0.05), sum(results$p < 0.001), min(results$p)
))
