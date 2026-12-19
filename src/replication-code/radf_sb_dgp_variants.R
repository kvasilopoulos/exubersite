# Does the sieve bootstrap of the panel GSADF test need the intercept?
# ====================================================================
#
# How to run it
# -------------
# 1. Install exuber from CRAN once:  install.packages("exuber")
# 2. Open this file in RStudio and press "Source", or run from a terminal:
#      Rscript radf_sb_dgp_variants.R
#
# Nothing else is needed. It takes about 5 minutes on 4 cores. The table at
# the end shows, for each way of building the bootstrap, how often the test
# rejects when there is no bubble. A correct bootstrap gives about 0.05.
#
# What it does
# ------------
# It simulates panels with no bubble, so a correct test should reject the
# null about 5% of the time at the 5% level. For each simulated panel it
# computes the panel GSADF statistic of Pavlidis et al. (2016) and compares
# it with critical values from the sieve bootstrap, built in four ways:
#
#   A  intercept, each resample of residuals centered  (exuber 2.1.0)
#   B  intercept, residuals not centered               (Appendix B as written)
#   C  no intercept, each resample centered            (exuber 2.0.0)
#   D  no intercept, residuals not centered            (Pedersen & Schuette 2020)
#
# Appendix B (J. Real Estate Finance and Economics 53(4), p. 446) fits
# Delta y_t = a + sum_j psi_j Delta y_{t-j} + e_t to each series, resamples
# whole rows of the residual matrix, and rebuilds the differences as
# Delta y*_t = a_hat + sum_j psi_hat_j Delta y*_{t-j} + e*_t. The data are
# N independent Gaussian random walks of length T = 100, with a drift of 0
# or 0.2 per period. The sieve has one lagged difference and a constant, as
# radf_sb_cv() fits it with lag = 0. minw = 19 and 199 bootstrap draws.
#
# Why the intercept matters. radf() fits an intercept, so the null
# distribution of its statistic depends on the drift of the data. The null
# restricts only the autoregressive root and leaves the drift as a nuisance
# parameter, which the bootstrap has to reproduce. Palm, Smeekes & Urbain
# (2008, Section 3) note that a statistic is invariant to deterministic terms
# only when its regression includes them, and cite Paparoditis & Politis
# (2003), who keep the estimated drift in the bootstrap when it may be
# nonzero.
#
# Our results (2026-12-19, 400 replications, exuber 1.1.0 from CRAN; the
# development version 2.1.0 gives the same numbers)
# -------------------------------------------------
#                                    N = 5    N = 5        N = 1
#                                    drift 0  drift 0.2    drift 0
#   A  intercept, centered           0.043    0.040        0.050
#   B  intercept, not centered       0.013    0.025        0.028
#   C  no intercept, centered        0.135    0.703        0.102
#   D  no intercept, not centered    0.058    0.418        0.060
#
# The Monte Carlo standard error of a 5% rate is 0.011. Without the intercept
# (C and D) the test over-rejects badly once the data drift. With centering
# and no intercept (C), the resampled shocks of each path sum to zero, so
# every bootstrap path ends where it started. Those paths vary less than a
# random walk does, the critical values are too low, and the test
# over-rejects even without a drift. With the intercept and no centering (B),
# each bootstrap path carries the estimated drift a_hat plus the mean of its
# resampled residuals, which is fresh noise of the same size as the sampling
# error of a_hat. The bootstrap then overstates the uncertainty about the
# drift, its critical values are too high, and the test is conservative.
# Centering each resample (A) sets the drift of every bootstrap path to
# a_hat exactly, and only this variant holds 5% in all three designs.
#
# In the exuber-project repository, run it from the root; it then uses the
# development version of exuber in exuber/ instead of the installed one.

# ---- Settings ---------------------------------------------------------------
reps <- 400 # simulated panels per design; fewer makes the rates too noisy
cores <- max(1, min(4, parallel::detectCores() - 1))
n <- 100 # length of each series
minw <- 19 # minimum window of radf()
B <- 199 # bootstrap draws per panel
designs <- list(
  list(label = "N = 5, drift 0", N = 5, drift = 0),
  list(label = "N = 5, drift 0.2", N = 5, drift = 0.2),
  list(label = "N = 1, drift 0", N = 1, drift = 0)
)
variants <- c(
  A = "intercept, centered (2.1.0)",
  B = "intercept, not centered (Appendix B)",
  C = "no intercept, centered (2.0.0)",
  D = "no intercept, not centered (P&S)"
)

# ---- Load exuber --------------------------------------------------------------
load_exuber <- function() {
  if (file.exists("exuber/DESCRIPTION")) {
    suppressMessages(devtools::load_all("exuber", quiet = TRUE))
  } else if (requireNamespace("exuber", quietly = TRUE)) {
    library(exuber)
  } else {
    stop('exuber is not installed. Run install.packages("exuber") first.')
  }
  options(exuber.show_progress = FALSE)
}
load_exuber()

# ---- One simulated panel: reject or not, for each bootstrap variant -----------
one_rep <- function(r, N, drift) {
  set.seed(1e5 + r)
  y <- apply(matrix(drift + rnorm(n * N), n), 2, cumsum)
  # panel GSADF of each block of N columns: max over time of the mean BSADF
  pgsadf <- function(ymat, nser) {
    bs <- radf(ymat, minw = minw, lag = 0)$bsadf
    k <- ncol(bs) / nser
    sapply(seq_len(k), function(b) max(rowMeans(bs[, (b - 1) * nser + 1:nser, drop = FALSE])))
  }
  stat <- pgsadf(y, N)
  # the sieve of radf_sb_cv() at lag = 0: dy on one lagged dy and a constant
  fits <- lapply(1:N, function(j) {
    dy <- diff(y[, j])
    m <- embed(dy, 2)
    f <- lm(m[, 1] ~ m[, 2])
    list(a = coef(f)[1], phi = coef(f)[2], e = resid(f), init = m[1, 2], y1 = y[1, j])
  })
  nres <- length(fits[[1]]$e)
  # one row index draw per bootstrap sample, shared across series
  idx <- replicate(B, sample.int(nres, nres, replace = TRUE))
  sim <- function(intercept, center) {
    out <- matrix(0, n, B * N)
    for (b in 1:B) {
      for (j in 1:N) {
        f <- fits[[j]]
        e <- f$e[idx[, b]]
        if (center) e <- e - mean(e)
        a <- if (intercept) f$a else 0
        dyb <- c(f$init, stats::filter(a + e, f$phi, "rec", init = f$init))
        out[, (b - 1) * N + j] <- cumsum(c(f$y1, dyb))
      }
    }
    out
  }
  v <- list(A = c(TRUE, TRUE), B = c(TRUE, FALSE), C = c(FALSE, TRUE), D = c(FALSE, FALSE))
  sapply(v, function(o) {
    q <- quantile(pgsadf(sim(o[1], o[2]), N), 0.95, names = FALSE)
    as.numeric(stat > q)
  })
}

# ---- Run --------------------------------------------------------------------
cat("Running", reps, "replications per design on", cores, "cores.\n")
if (cores > 1) {
  cl <- parallel::makeCluster(cores)
  parallel::clusterExport(cl, c("n", "minw", "B", "one_rep", "load_exuber"))
  invisible(parallel::clusterEvalQ(cl, load_exuber()))
}
t0 <- Sys.time()
size <- sapply(designs, function(d) {
  cat("  ", d$label, "...\n")
  out <- if (cores > 1) {
    parallel::parLapply(cl, 1:reps, one_rep, N = d$N, drift = d$drift)
  } else {
    lapply(1:reps, one_rep, N = d$N, drift = d$drift)
  }
  rowMeans(do.call(cbind, out))
})
if (cores > 1) parallel::stopCluster(cl)
dimnames(size) <- list(variants, sapply(designs, `[[`, "label"))

# ---- Results ----------------------------------------------------------------
cat("\nShare of panels where the test rejects at the 5% level (no bubble in the data).\n")
cat("A correct bootstrap gives about 0.05 in every column.\n\n")
print(round(size, 3))
cat(
  "\nMonte Carlo standard error of a 5% rate:", round(sqrt(0.05 * 0.95 / reps), 3),
  "\nElapsed:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n"
)
