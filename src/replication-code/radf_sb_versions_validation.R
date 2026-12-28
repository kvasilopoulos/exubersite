# How often does the panel GSADF test reject without a bubble, for each
# published version of the sieve bootstrap?
# =====================================================================
# The three calls of radf_sb_cv() are the default of exuber, Appendix B of
# Pavlidis et al. (2016), and the version of Pedersen & Montes Schuette (2020)
# at a fixed lag. radf_sb_dgp_variants.R writes the bootstrap out in R and
# changes one choice at a time. This script calls the package.
#
# Run from the root of exuber-project (exuber must be installed):
#   Rscript docs/replication/volatility-robustness/radf_sb_versions_validation.R [reps]
#
# Data: panels of 5 independent Gaussian random walks, n = 100, with a drift of
# 0 or 0.2 per period. minw = 19, lag = 0, 199 bootstrap draws, test at 5%.
# One worker per core, one thread each.
reps <- as.integer(c(commandArgs(TRUE), 1000)[1])
one_rep <- function(r, drift) {
  set.seed(1e5 + r)
  y <- apply(matrix(drift + rnorm(500), 100), 2, cumsum)
  stat <- exuber::radf(y, minw = 19)$gsadf_panel
  reject <- function(...) {
    cv <- suppressMessages(exuber::radf_sb_cv(y, minw = 19, nboot = 199, seed = r, ...))
    stat > cv$gsadf_panel_cv[[2]]
  }
  c(
    "exuber" = reject(),
    "Pavlidis et al." = reject(extra_lag = 0, center = FALSE),
    "Pedersen & Montes Schuette" = reject(extra_lag = 0, center = FALSE, intercept = FALSE)
  )
}
cl <- parallel::makeCluster(max(1, parallel::detectCores() - 4))
invisible(parallel::clusterCall(cl, function(p) {
  .libPaths(p)
  options(exuber.ncores = 1)
}, .libPaths()))
res <- sapply(c("drift 0" = 0, "drift 0.2" = 0.2), function(d) {
  rowMeans(do.call(cbind, parallel::parLapplyLB(cl, seq_len(reps), one_rep, drift = d, chunk.size = 5)))
})
parallel::stopCluster(cl)
cat("Share of panels rejected at the 5% level, no bubble in the data\n")
print(round(res, 3))
cat("reps:", reps, " MC s.e. of a 5% rate:", round(sqrt(.0475 / reps), 4), "\n")
