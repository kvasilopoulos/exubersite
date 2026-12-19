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
# SADF and GSADF samples with a two-sample Kolmogorov-Smirnov test. With 27
# tests, a few p-values below 0.05 are expected by chance. A p-value below
# 0.001 would point to a real difference.
#
# Cases: the Monte Carlo at lag 0 and lag 2; the HLST bootstrap with
# normal, Rademacher and Hafner (2020) skewed multipliers; the Phillips-Shi
# bootstrap at lag 0 and lag 2, with tb, and with BIC lag selection.
#
# Running it
# ----------
#   Rscript docs/replication/core-workflow/radf_sim_cpp_validation.R
# from the exuber-project root. Runs in one process in about a minute.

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
  for (s in c("adf", "sadf", "gsadf")) {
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

num <- vapply(results, is.numeric, logical(1))
results[num] <- lapply(results[num], round, 3)
print(results, row.names = FALSE)
cat(sprintf(
  "\n%d tests: %d with p < 0.05, %d with p < 0.001. Smallest p = %.3f.\n",
  nrow(results), sum(results$p < 0.05), sum(results$p < 0.001), min(results$p)
))
