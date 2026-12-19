# Replication script for radf_sb_cv() and radf_sb_distr(), the sieve bootstrap
# for the panel GSADF test of Pavlidis, Yusupova, Paya, Peel, Martinez-Garcia,
# Mack & Grossman (2016), "Episodes of exuberance in housing markets: in search
# of the smoking gun", J. Real Estate Finance and Economics 53(4), 419-449.
# Local copy: docs/papers/volatility-robustness/
# pavlidis-et-al-2016-episodes-of-exuberance.pdf (the published version; the
# bootstrap is in its Appendix B, p. 446).
#
# The panel GSADF statistic is the supremum over time of the cross-sectional
# mean of the series' BSADF paths. Its null distribution depends on the
# short-run dynamics of each series and on how the shocks are correlated
# across series, so no single table of critical values fits every panel. The
# sieve bootstrap fits, for each series, an autoregression to the first
# differences with an intercept (the null restricts only the root, so the
# drift stays as a nuisance parameter), resamples whole rows of the residual
# matrix so that the cross-sectional correlation is kept, rebuilds the first
# differences recursively and cumulates them.
#
# A panel with one series is the univariate sieve bootstrap GSADF test, which
# is what Pedersen & Montes Schuette (2020) study for autocorrelated
# innovations. Their bootstrap differs in two details: it leaves the intercept
# out of the recursion and starts each path at zero after a burn-in.
#
# Sections:
#   1. An independent implementation of Appendix B against radf_sb_distr():
#      the two bootstrap distributions agree within Monte Carlo error.
#   2. Univariate size against Pedersen & Schuette (2020) Table 5.1, T = 100,
#      GSADF^B column (BIC lag choice, kmax = 8, 899 draws, r0 = 0.19).
#   3. Panel size and power, N = 5, T = 100: independent, cross-correlated,
#      drifting and autocorrelated random walks, and two bubbles out of five.
#
# Run from the exuber-project root:
#   Rscript docs/replication/volatility-robustness/radf_sb_validation.R [reps] [workers]
# reps defaults to 300 (Pedersen & Schuette use 2000 for the GSADF). One
# univariate replication with 899 draws takes about 8 s and one panel
# replication with 199 draws about 9 s. With 4 workers the default run takes
# about 2.5 hours, and each worker needs a few hundred MB of memory. Every replication sets its own seed, so the results do not
# depend on the number of workers.

args <- commandArgs(TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 300L
workers <- if (length(args) >= 2) as.integer(args[2]) else 4L

Sys.setenv(NOT_CRAN = "true")
options(exuber.parallel = FALSE, exuber.show_progress = FALSE)
devtools::load_all("exuber", quiet = TRUE)

cat("=== 1. Appendix B of Pavlidis et al. (2016), written out, against radf_sb_distr() ===\n")
# Step 1: for each series, OLS of dy_t on an intercept and k = lag + 1 lags of
#   dy_t (exuber fits one more lag than the ADF regression of radf() uses).
# Step 2-3: residual matrix; resample whole rows (one time index for all
#   series), then centre each series' draw (an exuber choice that Appendix B
#   does not state; OLS residuals have mean zero, so it only removes the
#   sampling mean of the draw).
# Step 4: dy*_t = a_i + sum_j phi_ij dy*_{t-j} + e*_t, started from the
#   observed first k differences, and y*_t = y_1 + cumsum(dy*).
# Step 5: panel GSADF of the bootstrap panel.
sb_appendix_b <- function(y, minw, lag, nboot) {
  y <- as.matrix(y)
  nc <- ncol(y)
  fits <- lapply(seq_len(nc), function(j) {
    m <- embed(diff(y[, j]), lag + 2)
    f <- lm(m[, 1] ~ m[, -1])
    list(coef = unname(coef(f)), res = unname(residuals(f)), init = m[1, -1])
  })
  res <- sapply(fits, `[[`, "res")
  vapply(seq_len(nboot), function(b) {
    idx <- sample(nrow(res), replace = TRUE)
    yb <- sapply(seq_len(nc), function(j) {
      e <- res[idx, j] - mean(res[idx, j])
      a <- fits[[j]]$coef[1]
      phi <- fits[[j]]$coef[-1]
      dy <- c(rev(fits[[j]]$init), numeric(length(e)))
      for (t in seq_along(e)) {
        dy[lag + 1 + t] <- a + sum(phi * dy[lag + t - seq_len(lag + 1) + 1]) + e[t]
      }
      cumsum(c(y[1, j], dy))
    })
    radf(yb, minw = minw, lag = lag)$gsadf_panel
  }, numeric(1))
}
set.seed(7)
yp <- sapply(1:3, function(i) cumsum(0.15 + arima.sim(list(ar = 0.4), 80)))
set.seed(8)
brute <- sb_appendix_b(yp, minw = 15, lag = 1, nboot = 2000)
pkg <- radf_sb_distr(yp, minw = 15, lag = 1, nboot = 2000, seed = 8)
cmp <- rbind(
  appendix_b = c(mean = mean(brute), quantile(brute, c(0.9, 0.95, 0.99))),
  radf_sb_distr = c(mean = mean(pkg), quantile(pkg, c(0.9, 0.95, 0.99)))
)
print(round(cmp, 3))
cat("Kolmogorov-Smirnov p-value, same distribution:", round(ks.test(brute, pkg)$p.value, 3), "\n\n")

# Monte Carlo design shared by sections 2 and 3. Each cell gets `reps`
# replications. A replication simulates the data, runs the bootstrap and
# returns whether the test rejects at the 5% level.
ps_sim <- function(n, model) {
  nu <- as.numeric(arima.sim(model, n, n.start = 100))
  cumsum(1 / n + nu) # y_t = d T^-eta + y_{t-1} + nu_t, d = eta = 1, y_0 = 0
}
panel_sim <- function(n, nc, rho = 0, drift = 0, ar = 0, bubbles = 0) {
  z <- matrix(rnorm(n * nc), n, nc)
  if (rho > 0) z <- sqrt(rho) * rnorm(n) + sqrt(1 - rho) * z # equicorrelated shocks
  if (ar > 0) z <- apply(z, 2, function(e) as.numeric(stats::filter(e, ar, "recursive")))
  y <- apply(drift + z, 2, cumsum)
  for (j in seq_len(bubbles)) y[, j] <- sim_psy1(n)
  y
}

cells <- list(
  list(sec = 2, label = "white noise", model = list(), paper = 0.05),
  list(sec = 2, label = "MA(1) 0.5", model = list(ma = 0.5), paper = 0.04),
  list(sec = 2, label = "MA(1) 0.8", model = list(ma = 0.8), paper = 0.05),
  list(sec = 2, label = "MA(3) 0.8,0.5,0.3", model = list(ma = c(0.8, 0.5, 0.3)), paper = 0.03),
  list(sec = 2, label = "AR(1) 0.5", model = list(ar = 0.5), paper = 0.05),
  list(sec = 2, label = "AR(1) 0.8", model = list(ar = 0.8), paper = 0.06),
  list(sec = 3, label = "independent", args = list(), lag = 0),
  list(sec = 3, label = "rho = 0.8", args = list(rho = 0.8), lag = 0),
  list(sec = 3, label = "drift 0.2", args = list(drift = 0.2), lag = 0),
  list(sec = 3, label = "AR(1) 0.5, lag 1", args = list(ar = 0.5), lag = 1),
  list(sec = 3, label = "2 of 5 bubbles", args = list(bubbles = 2), lag = 0)
)

one_rep <- function(job) {
  cell <- cells[[job[1]]]
  r <- job[2]
  set.seed(100000 * job[1] + r)
  if (cell$sec == 2) {
    y <- ps_sim(100, cell$model)
    d <- radf_sb_distr(y, minw = 19, type = "bic", max_lag = 8, nboot = 899, seed = r)
    stat <- radf(y, minw = 19, lag = attr(d, "lag"))$gsadf
  } else {
    y <- do.call(panel_sim, c(list(n = 100, nc = 5), cell$args))
    d <- radf_sb_distr(y, minw = psy_minw(100), lag = cell$lag, nboot = 199, seed = r)
    stat <- radf(y, minw = psy_minw(100), lag = cell$lag)$gsadf_panel
  }
  stat <- unname(stat)
  q <- quantile(as.numeric(d), c(0.9, 0.95, 0.99), names = FALSE)
  c(cell = job[1], rej10 = stat > q[1], rej5 = stat > q[2], rej1 = stat > q[3], lag = attr(d, "lag"))
}

jobs <- do.call(c, lapply(seq_along(cells), function(i) lapply(seq_len(reps), function(r) c(i, r))))
cat("Running", length(jobs), "replications on", workers, "workers\n")
root <- normalizePath("exuber")
cl <- parallel::makeCluster(workers)
parallel::clusterExport(cl, c("root", "cells", "ps_sim", "panel_sim"))
invisible(parallel::clusterEvalQ(cl, {
  Sys.setenv(NOT_CRAN = "true")
  options(exuber.parallel = FALSE, exuber.show_progress = FALSE)
  suppressMessages(pkgload::load_all(root, compile = FALSE, quiet = TRUE))
  NULL
}))
t0 <- Sys.time()
res <- parallel::parLapplyLB(cl, jobs, one_rep)
parallel::stopCluster(cl)
res <- as.data.frame(do.call(rbind, res))
cat("Elapsed:", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n\n")

agg <- aggregate(cbind(rej10, rej5, rej1, lag) ~ cell, data = res, FUN = mean)
agg$label <- vapply(cells[agg$cell], `[[`, "", "label")
agg$sec <- vapply(cells[agg$cell], `[[`, 0, "sec")
agg[, c("rej10", "rej5", "rej1")] <- round(agg[, c("rej10", "rej5", "rej1")], 3)
agg$lag <- round(agg$lag, 2)

cat("=== 2. Univariate sieve bootstrap GSADF, T = 100 (Pedersen & Schuette Table 5.1) ===\n")
cat("Innovations nu_t of y_t = 1/T + y_{t-1} + nu_t; lag = mean BIC lag.\n")
s2 <- agg[agg$sec == 2, ]
s2$paper5 <- vapply(cells[s2$cell], `[[`, 0, "paper")
print(s2[, c("label", "lag", "rej10", "rej5", "paper5", "rej1")], row.names = FALSE)
cat("\n=== 3. Panel GSADF, N = 5, T = 100, 199 draws ===\n")
cat("The last row is power: two series follow sim_psy1(100), three are random walks.\n")
print(agg[agg$sec == 3, c("label", "lag", "rej10", "rej5", "rej1")], row.names = FALSE)
cat("\nMonte Carlo standard error of a 5% rate with", reps, "replications:",
  round(sqrt(0.05 * 0.95 / reps), 4), "\n")
