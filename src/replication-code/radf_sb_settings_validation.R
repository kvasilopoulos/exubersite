# Which sieve order and which centering should radf_sb_cv() use?
# ===============================================================
# Pavlidis et al. (2016, Appendix B) fit a sieve with the lag order k of the
# test regression and do not center the resampled residuals. This script
# measures the size and power of the panel GSADF test for the four
# combinations of sieve order (k or k + 1) and centering (yes or no).
#
# Run from the root of exuber-project (exuber must be installed):
#   Rscript docs/replication/volatility-robustness/radf_sb_settings_validation.R [reps]
#
# Data: one series, n = 100, minw = 19, 99 bootstrap draws, test at 5% by the
# bootstrap p-value (1 + #{draws >= statistic}) / 100. Panels of 5 series are in
# radf_sb_dgp_variants.R. `ar` is the
# autoregressive coefficient of the differences and `lag` the lag of the test
# regression. In the power designs the root is 1.04 from t = 61 to t = 85.
# One worker per core, one thread each. The results are in
# docs/volatility-robustness.md.
reps <- as.integer(c(commandArgs(TRUE), 400)[1])
designs <- data.frame(
  drift = c(0, 0.2, 0, 0, 0, 0),
  ar = c(0, 0, 0.3, 0.3, 0, 0.3),
  lag = c(0, 0, 0, 1, 0, 1),
  bubble = c(FALSE, FALSE, FALSE, FALSE, TRUE, TRUE)
)
one_rep <- function(r, d) {
  n <- 100
  set.seed(1e5 + r)
  e <- d$drift + as.numeric(stats::filter(rnorm(n + 50), d$ar, "recursive"))[-(1:50)]
  y <- 20 + cumsum(e)
  if (d$bubble) for (t in 61:85) y[t] <- 1.04 * y[t - 1] + e[t]
  stat <- exuber::radf(y, minw = 19, lag = d$lag)$gsadf
  sapply(list(c(0, 0), c(0, 1), c(1, 0), c(1, 1)), function(v) {
    b <- exuber:::radf_sb_(y, 19, d$lag, 99, seed = r, extra_lag = v[1], center = v[2] == 1)
    (1 + sum(b$gsadf_panel >= stat)) / 100 <= 0.05
  })
}
cl <- parallel::makeCluster(max(1, parallel::detectCores() - 4))
invisible(parallel::clusterCall(cl, function(p) {
  .libPaths(p)
  options(exuber.show_progress = FALSE, exuber.ncores = 1)
}, .libPaths()))
t0 <- Sys.time()
res <- t(sapply(seq_len(nrow(designs)), function(i) {
  rowMeans(matrix(unlist(parallel::parLapplyLB(cl, seq_len(reps), one_rep, d = designs[i, ],
    chunk.size = 10)), 4))
}))
parallel::stopCluster(cl)
colnames(res) <- c("k (paper)", "k, centered", "k+1", "k+1, centered (exuber)")
print(cbind(designs, round(res, 3)), row.names = FALSE)
cat("reps:", reps, " MC s.e. of a 5% rate:", round(sqrt(.0475 / reps), 4), " minutes:",
    round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "\n")
