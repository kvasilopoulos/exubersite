# Size of the panel sieve-bootstrap GSADF test, with and without the
# intercept of the sieve regression in the bootstrap process
# =========================================================================
#
# The question
# ------------
# radf_sb_cv() (Pavlidis et al. 2016) computes critical values for the panel
# GSADF statistic by a sieve bootstrap. For each series it fits
#
#   dy_t = c + phi_1 dy_{t-1} + ... + phi_p dy_{t-p} + e_t,
#
# resamples the centred residuals with one time index shared across series
# (to keep the cross-sectional dependence), rebuilds dy_t recursively and
# cumulates it into a level series with a unit root. Every exuber release up
# to 1.1.0 rebuilt dy_t with the estimated intercept c. Version 2.0.0 (CRAN,
# 2026-12-18) dropped c, on the argument that the null is a driftless unit
# root and that a drift in the data should not move the null distribution.
#
# Our view is that c has to stay. The null restricts only the autoregressive
# root. The drift is a nuisance parameter, like the short-run coefficients
# phi and the error distribution, and the bootstrap has to reproduce it. The
# statistic radf() reports is computed with an intercept and no trend, on
# data that carry their own drift (every finite sample has a realized drift
# (y_n - y_1)/n, even when the true drift is zero). A drift raises the
# BSADF sequence of the data, so the bootstrap paths have to carry the same
# drift for the two to be comparable. Without c the bootstrap paths trend
# less than the data, the critical values are too low and the test
# over-rejects. Averaging N series narrows the bootstrap distribution by about
# sqrt(N) but leaves that bias, so the distortion grows with N.
#
# Design
# ------
# Each replication draws nc independent random walks of length n = 100,
# cumsum(drift + rnorm(n)), so the null of a unit root holds. It computes the
# panel GSADF with radf() and its critical values with
# radf_sb_cv(nboot = 99), and records whether the statistic exceeds the 90%,
# 95% and 99% critical values. Rejection rates should be close to 10%, 5% and
# 1%. Both versions of the bootstrap run on the same seed, so they see
# identical panels and bootstrap draws, and differ only by c.
#
# The two versions are built from whichever exuber is installed (2.0.0
# leaves c out, 2.1.0 puts it back) by editing that one line of the internal
# radf_sb_() in the loaded namespace. Nothing else changes.
#
# Our results (1000 replications per cell, exuber 2.0.0, R 4.6.1, Windows)
# ------------------------------------------------------------------------
#   nc  drift   with c: 10%   5%    1%     without c: 10%   5%    1%
#    2   0.0          0.082 0.048 0.014              0.188 0.100 0.029
#    5   0.0          0.093 0.047 0.015              0.272 0.166 0.063
#   10   0.0          0.092 0.040 0.009              0.366 0.235 0.100
#    2   0.2          0.100 0.050 0.013              0.556 0.408 0.207
#    5   0.2          0.091 0.049 0.013              0.815 0.689 0.456
#   10   0.2          0.088 0.048 0.014              0.960 0.917 0.751
#
# With 1000 replications the Monte Carlo standard error of a 5% rejection
# rate is about 0.7 percentage points. With c the test is correctly sized in
# every cell, including the drifting ones. Without c it over-rejects in every
# cell, by a factor of 2 to 5 for driftless series.
#
# Running it
# ----------
#   install.packages("exuber")                  # 2.0.0 or later
#   Rscript radf_sb_intercept_size.R             # 1000 replications per cell
#   Rscript radf_sb_intercept_size.R 200         # quicker, SE about 1.5 points
#
# The 12 cells run in parallel, one per core. One replication takes about
# 0.7 s for 5 series, so with 12 free cores the full run takes about
# 30 minutes, and on 4 cores about 1.5 hours.
#
# Points we would value a second opinion on: whether keeping c is the right
# reading of the Pavlidis et al. (2016) bootstrap, and whether anything about
# the design (n, nboot, the drift of 0.2, the shared seed) could favour one
# version unfairly.

reps <- as.integer(commandArgs(TRUE)[1])
if (is.na(reps)) reps <- 1000L
stopifnot(utils::packageVersion("exuber") >= "2.0.0")

run_cell <- function(cell, reps) {
  suppressMessages(library(exuber))
  options(exuber.parallel = FALSE, exuber.show_progress = FALSE)
  ns <- asNamespace("exuber")
  src <- deparse(get("radf_sb_", ns))
  with_c <- "stats::filter(coefmat[j, 1] + dboot_res"
  without_c <- "stats::filter(dboot_res"
  i <- grep(with_c, src, fixed = TRUE)
  if (length(i) == 0) i <- grep(without_c, src, fixed = TRUE)
  stopifnot(length(i) == 1)
  src[i] <- sub(with_c, without_c, src[i], fixed = TRUE)
  if (cell$intercept) src[i] <- sub(without_c, with_c, src[i], fixed = TRUE)
  f <- eval(parse(text = src), envir = ns)
  environment(f) <- ns
  unlockBinding("radf_sb_", ns)
  assign("radf_sb_", f, envir = ns)
  lockBinding("radf_sb_", ns)

  set.seed(2026)
  n <- 100
  rej <- replicate(reps, {
    p <- replicate(cell$nc, cumsum(cell$drift + stats::rnorm(n)))
    cv <- suppressMessages(radf_sb_cv(p, nboot = 99, seed = sample.int(1e6, 1)))
    suppressMessages(radf(p))$gsadf_panel > cv$gsadf_panel_cv[c("90%", "95%", "99%")]
  })
  data.frame(
    nc = cell$nc, drift = cell$drift, intercept = cell$intercept,
    rej10 = mean(rej[1, ]), rej5 = mean(rej[2, ]), rej1 = mean(rej[3, ])
  )
}

cells <- expand.grid(nc = c(2, 5, 10), drift = c(0, 0.2), intercept = c(TRUE, FALSE))
cells <- split(cells, seq_len(nrow(cells)))
cl <- parallel::makeCluster(min(length(cells), max(1, parallel::detectCores() - 1)))
cat(sprintf("exuber %s, %d replications per cell, %d workers\n",
  utils::packageVersion("exuber"), reps, length(cl)))
res <- do.call(rbind, parallel::parLapply(cl, cells, run_cell, reps = reps))
parallel::stopCluster(cl)
res <- res[order(res$drift, res$nc, -res$intercept), ]
rownames(res) <- NULL
print(res, digits = 3)
