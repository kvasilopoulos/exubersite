# Replication script for radf_wb_cv() and radf_wb_distr(), the wild bootstrap
# of Harvey, Leybourne, Sollis & Taylor (2016), "Tests for explosive financial
# bubbles in the presence of non-stationary volatility", J. Empirical Finance
# 38, 548-574 (HLST). Local copy: docs/papers/volatility-robustness/
# harvey-leybourne-sollis-taylor-2016-wild-bootstrap.pdf (accepted manuscript).
#
# The PWY test (the SADF statistic of Phillips, Wu & Yu 2011) is oversized
# when the volatility of the shocks rises during the sample: a volatility
# increase looks like explosive behaviour to a test calibrated on a
# homoskedastic random walk. HLST rebuild the series from its own first
# differences, each multiplied by an independent N(0, 1) draw. The bootstrap
# series keeps the pattern of the variance over time and imposes a unit root,
# and the bootstrap p-value of the SADF statistic then controls size.
#
# Sections:
#   1. Algorithm 1 of HLST against radf_wb_dgp_hlst(), exactly.
#   2. Monte Carlo size against the delta_1 = 0 rows of HLST Table 1
#      (single volatility shift, T = 200, tau_0 = 0.1, no lag augmentation,
#      N = 499 bootstrap draws, 5% level).
#   3. Monte Carlo power against four cells of the same table.
#
# Run from the exuber-project root:
#   Rscript docs/replication/volatility-robustness/radf_wb_validation.R [reps] [workers]
# reps defaults to 500 (HLST use 5000); the power cells get half as many. Each
# replication runs one full wild bootstrap with 499 draws, about 2.6 s at
# T = 200. With 4 workers the default run takes about 1.5 hours, and each
# worker needs a few hundred MB of memory. Results do not depend on the number of workers,
# because every replication sets its own seed.

args <- commandArgs(TRUE)
reps <- if (length(args) >= 1) as.integer(args[1]) else 500L
workers <- if (length(args) >= 2) as.integer(args[2]) else 4L

Sys.setenv(NOT_CRAN = "true")
options(exuber.parallel = FALSE, exuber.show_progress = FALSE)
devtools::load_all("exuber", quiet = TRUE)

cat("=== 1. Algorithm 1 of HLST (Step 1-2) against radf_wb_dgp_hlst() ===\n")
# Step 1: eps*_1 = 0, eps*_t = w_t * dy_t for t = 2..T with w_t iid N(0, 1).
# Step 2: y*_t = sum_{j <= t} eps*_j.
set.seed(1)
y <- cumsum(rnorm(50))
set.seed(2)
ystar <- radf_wb_dgp_hlst(y, dist_rad = FALSE)
set.seed(2)
manual <- cumsum(c(0, rnorm(49) * diff(y)))
cat("N(0,1) multipliers, max abs difference:", max(abs(ystar - manual)), "\n")
set.seed(3)
ystar_rad <- radf_wb_dgp_hlst(y, dist_rad = TRUE)
set.seed(3)
manual_rad <- cumsum(c(0, sample(c(-1, 1), 49, replace = TRUE) * diff(y)))
cat("Rademacher multipliers, max abs difference:", max(abs(ystar_rad - manual_rad)), "\n\n")

# DGP (1)-(2) of HLST with mu = 0, u_1 = eps_1 and delta_2 = 0 (no collapse):
# a unit root up to floor(0.4 T), an explosive root 1 + delta_1 up to
# floor(0.6 T), then a unit root again. eps_t = sigma_t z_t with the single
# volatility shift of Case A, sigma_t = 1 for t/T <= tau and ratio afterwards.
# A downward explosive path is multiplied by -1, as in HLST Section 6.2.
hlst_sim <- function(n, ratio, tau, delta1 = 0, tau1 = 0.4, tau2 = 0.6) {
  sig <- ifelse(seq_len(n) / n > tau, ratio, 1)
  e <- sig * rnorm(n)
  u <- numeric(n)
  u[1] <- e[1]
  t1 <- floor(tau1 * n)
  t2 <- floor(tau2 * n)
  for (t in 2:n) {
    rho <- if (t > t1 && t <= t2) 1 + delta1 else 1
    u[t] <- rho * u[t - 1] + e[t]
  }
  if (delta1 > 0 && u[t2] < u[t1]) u <- -u
  u
}

n <- 200
minw <- 20 # tau_0 = 0.1
nboot <- 499

# The PWY test uses Monte Carlo critical values for a homoskedastic random walk
# of the same length and minimum window.
pwy_cv <- radf_mc_cv(n, minw = minw, nrep = 5000, seed = 2016)$sadf_cv[["95%"]]
cat("PWY 5% critical value (radf_mc_cv, n = 200, minw = 20, 5000 reps):", round(pwy_cv, 4), "\n\n")

# HLST Table 1 (rendered from the PDF, page T.1): PWY and PWY* rejection rates.
paper <- data.frame(
  ratio = c(1 / 6, 1 / 3, 3, 6, 1 / 6, 1 / 3, 3, 6, 1 / 6, 1 / 3, 3, 6, 1, 1, 1, 3, 3),
  tau = c(rep(0.3, 4), rep(0.5, 4), rep(0.7, 4), 0.5, 0.5, 0.5, 0.5, 0.5),
  delta1 = c(rep(0, 13), 0.04, 0.06, 0.04, 0.06),
  pwy_paper = c(
    0.022, 0.022, 0.387, 0.616, 0.034, 0.034, 0.372, 0.615,
    0.040, 0.040, 0.299, 0.571, 0.050, 0.637, 0.857, 0.746, 0.876
  ),
  star_paper = c(
    0.035, 0.035, 0.064, 0.078, 0.034, 0.034, 0.065, 0.074,
    0.033, 0.033, 0.063, 0.079, 0.038, 0.621, 0.852, 0.456, 0.729
  )
)
# Power cells use half the replications of the size cells.
paper$reps <- ifelse(paper$delta1 == 0, reps, max(1L, reps %/% 2L))

one_rep <- function(job) {
  cell <- paper[job[1], ]
  r <- job[2]
  set.seed(100000 * job[1] + r)
  y <- hlst_sim(n, cell$ratio, cell$tau, cell$delta1)
  stat <- unname(radf(y, minw = minw, lag = 0)$sadf)
  d <- radf_wb_distr(y, minw = minw, nboot = nboot, seed = r)
  # Step 4: bootstrap p-value, reject when it is below the 5% level.
  c(cell = job[1], pwy = stat > pwy_cv, star = mean(d$sadf_distr > stat) < 0.05)
}

jobs <- do.call(c, lapply(seq_len(nrow(paper)), function(i) {
  lapply(seq_len(paper$reps[i]), function(r) c(i, r))
}))
cat("Running", length(jobs), "replications on", workers, "workers\n")
root <- normalizePath("exuber")
cl <- parallel::makeCluster(workers)
parallel::clusterExport(cl, c("root", "paper", "hlst_sim", "n", "minw", "nboot", "pwy_cv"))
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

agg <- aggregate(cbind(pwy, star) ~ cell, data = res, FUN = mean)
out <- cbind(paper[agg$cell, c("ratio", "tau", "delta1", "reps")],
  pwy = round(agg$pwy, 3), pwy_paper = paper$pwy_paper[agg$cell],
  star = round(agg$star, 3), star_paper = paper$star_paper[agg$cell]
)
out$ratio <- c("1/6", "1/3", "1", "3", "6")[match(round(out$ratio, 4), round(c(1 / 6, 1 / 3, 1, 3, 6), 4))]
rownames(out) <- NULL

cat("=== 2. Size: rejection rates at the 5% level, delta_1 = 0 (HLST Table 1) ===\n")
cat("ratio = sigma_1 / sigma_0, tau = break fraction of the volatility shift.\n")
cat("pwy = PWY with homoskedastic MC critical values, star = wild bootstrap PWY*.\n")
print(out[out$delta1 == 0, ], row.names = FALSE)
cat("\n=== 3. Power: delta_1 > 0, bubble over (0.4T, 0.6T], tau = 0.5 ===\n")
print(out[out$delta1 > 0, ], row.names = FALSE)
cat("\nMonte Carlo standard error of a 5% rate with", reps, "replications:",
  round(sqrt(0.05 * 0.95 / reps), 4), "\n")
