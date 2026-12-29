# Validation script for monitor_cusum(..., drift = TRUE), the CUSUM monitor
# of Homm & Breitung (2012) for a random walk with drift (recursive
# residuals, p. 212 and Section 4.4, constants of Table 8, part ii). See
# docs/monitoring.md, "CUSUM with a drift". Run from the exuber-project/
# root (or adjust the devtools::load_all() path below).

Sys.setenv(NOT_CRAN = "true")
devtools::load_all("exuber", quiet = TRUE)

cat("=== 1. Table lookup (Homm & Breitung Table 8(ii)) ===\n")
cat("sig_lvl=95, n=100, k=2 (expect 1.45):", exuber:::hb_cusum_finite_q(95, 100, 2, drift = TRUE), "\n")
cat("sig_lvl=99, n=50, k=10 (expect 5.62):", exuber:::hb_cusum_finite_q(99, 50, 10, drift = TRUE), "\n")
cat("sig_lvl=90, n=20, k=5 (expect 1.60):", exuber:::hb_cusum_finite_q(90, 20, 5, drift = TRUE), "\n")

cat("\n=== 2. Invariance: adding a linear trend leaves the statistic unchanged ===\n")
set.seed(3)
y <- cumsum(rnorm(120))
d <- max(abs(monitor_cusum(y, drift = TRUE)$S - monitor_cusum(y + 0.5 * seq_along(y), drift = TRUE)$S))
cat(sprintf("max |S(y) - S(y + 0.5 t)| = %.2e\n", d))

cat("\n=== 3. Reproduce Table 8(ii): simulated b_{k,0.05} from the statistic ===\n")
# An alarm at t means S_t > sqrt(b + log(t/T*)) sqrt(t), i.e. S_t^2 / t - log(t/T*) > b
# with S_t > 0. The critical b is the 95% quantile of the path maxima of that quantity.
sim_b <- function(T_star, k, nrep = 5000, seed = 1) {
  set.seed(seed)
  n <- k * T_star
  m <- vapply(seq_len(nrep), function(r) {
    y <- cumsum(c(0, rnorm(n - 1)))
    p <- exuber:::cusum_stat_path(y, T_star, 0, drift = TRUE)
    v <- ifelse(p$S > 0, p$S^2 / p$t - log(p$t / T_star), -Inf)
    max(v)
  }, numeric(1))
  unname(quantile(m, 0.95))
}
for (cfg in list(c(20, 2), c(20, 5), c(50, 4), c(100, 2))) {
  b <- sim_b(cfg[1], cfg[2])
  cat(sprintf(
    "n=%3d k=%2d: simulated %.2f, Table 8(ii) %.2f\n",
    cfg[1], cfg[2], b, exuber:::hb_cusum_finite_q(95, cfg[1], cfg[2], drift = TRUE)
  ))
}

cat("\n=== 4. False alarms under a random walk with drift (T* = 50, n = 200) ===\n")
run_null <- function(seed, drift, boundary, mu) {
  set.seed(seed)
  y <- cumsum(mu + rnorm(200))
  !is.na(monitor_cusum(y, r_star = 0.25, boundary = boundary, drift = drift)$alarm)
}
for (mu in c(0, 0.1, 0.3)) {
  for (dr in c(FALSE, TRUE)) {
    for (bd in c("asymptotic", "finite")) {
      cat(sprintf(
        "mu = %.1f, drift = %-5s, boundary = %-10s: %.3f\n", mu, dr, bd,
        mean(vapply(1:1000, run_null, logical(1), drift = dr, boundary = bd, mu = mu))
      ))
    }
  }
}

cat("\n=== 5. Power: explosive from t = 120 (rho = 1.03), drift 0.1, finite boundary ===\n")
run_alt <- function(seed, drift) {
  set.seed(seed)
  y <- cumsum(0.1 + rnorm(200))
  for (t in 121:200) y[t] <- 1.03 * y[t - 1] + rnorm(1)
  out <- monitor_cusum(y, r_star = 0.25, boundary = "finite", drift = drift)
  out$alarm
}
for (dr in c(FALSE, TRUE)) {
  a <- vapply(1:1000, run_alt, integer(1), drift = dr)
  cat(sprintf(
    "drift = %-5s: alarm rate %.3f, alarms before t = 121 %.3f, median delay %s\n",
    dr, mean(!is.na(a)), mean(a <= 120, na.rm = TRUE) * mean(!is.na(a)),
    median(a[!is.na(a) & a > 120]) - 120
  ))
}
