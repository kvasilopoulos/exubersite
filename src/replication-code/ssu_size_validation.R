# Size of ssu_test() at 5% and the starting level of the series.
# Kurozumi & Nishi (2025, Table II) start every series at y0 = 10 sqrt(300) and
# report 0.037 (T = 100) and 0.028 (T = 300) with normal errors. The regression
# of the squared differences on y_{t-1}^2 depends on the level. "demeaned"
# replaces the residuals of both regressions by demeaned differences, which
# imposes the null in the variances. 4000 series each. Run from the root:
#   Rscript docs/replication/volatility-robustness/ssu_size_validation.R
suppressMessages(devtools::load_all("exuber", quiet = TRUE))
demeaned <- function(ps, L) {
  S <- function(nm) ps[[nm]][L + 1]
  d <- S("d1"); d2 <- S("d1_2"); x2 <- S("x1_2")
  xx <- S("x1_4") - x2^2 / L
  se <- (d2 - d^2 / L) / (L - 1)
  sn <- (S("d1_4") - d2^2 / L) / (L - 1)
  psi <- (S("d1_3") - d * d2 / L) / (L - 1) / sqrt(se * sn)
  tstat <- (S("d1_2x1_2") - x2 * d2 / L) / sqrt(xx * sn)
  (tstat - psi * (S("d1x1_2") - x2 / L * d) / sqrt(se * xx)) / sqrt(1 - psi^2)
}
set.seed(1)
size <- function(n, y0) {
  hi <- psy_minw(n):(n - 1)
  rowMeans(replicate(4000, {
    ps <- ssu_prefix_sums(y0 + cumsum(rnorm(n)))
    c("ssu_test()" = max(ssu_stat_path(ps, hi)), demeaned = max(demeaned(ps, hi)))
  }) > ssu_q(95, "ssu"))
}
out <- expand.grid(n = c(100, 300), y0 = c(0, 10, 50, 10 * sqrt(300)))
print(cbind(round(out, 1), round(t(mapply(size, out$n, out$y0)), 3)))
