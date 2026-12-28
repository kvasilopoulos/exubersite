# Rerun of the one oversized cell of radf_qpwy_bootstrap_validation.R, section 3
# (QPSY, n = 60, t3, tau = 0.9), with B = 499 bootstrap replicates, about the
# default nrep = 500 of monitor_quantile(), instead of 99. The seeds are those of
# row k = 10 of that script, so the first 120 series and the exact boundary
# (500 oracle paths) are the same, and the B = 99 column reproduces its 0.100.
# See docs/alternative-paradigms.md, "Implementation: bootstrap boundary".
#
# Run from the exuber-project/ root. Since exuber 2.1.0 the statistic and the
# bootstrap run in exubercore (C++) on exuber.ncores threads, and the script
# takes a few minutes; with the R code it took 4.5 hours on 15 workers.
devtools::load_all("exuber", quiet = TRUE)
options(exuber.ncores = max(1L, parallel::detectCores() - 1L))
t3 <- function(n) rt(n, df = 3)
path_max <- function(y, tau, type) {
  n <- length(y); minw <- psy_minw(n); r_idx <- (minw + 1L):n
  max(exuber:::qpsy_stat_path(y, tau, r_idx, minw))
}
one_series <- function(i, n, tau, B, seed0) {
  set.seed(seed0 + i)
  y <- cumsum(t3(n)); minw <- psy_minw(n)
  dy <- diff(y)
  psi <- tau - as.numeric(dy < quantile(dy, tau, names = FALSE))
  delta <- max(min(cor(dy, psi), 1), -1)
  asym <- quantile(exuber:::quantile_boundary_sim(n, minw, 300, delta, type = "qpsy"), 0.95, names = FALSE)
  boot99 <- quantile(exuber:::quantile_boundary_boot(y, tau, minw, 99, type = "qpsy"), 0.95, names = FALSE)
  set.seed(seed0 + i); y <- cumsum(t3(n))
  boot <- quantile(exuber:::quantile_boundary_boot(y, tau, minw, B, type = "qpsy"), 0.95, names = FALSE)
  c(stat = path_max(y, tau, "qpsy"), asym = asym, boot99 = boot99, boot = boot)
}
one_oracle <- function(k, n, tau, seed0) { set.seed(seed0 + k); path_max(cumsum(t3(n)), tau, "qpsy") }
t0 <- Sys.time()
res <- do.call(rbind, lapply(seq_len(160), one_series, n = 60, tau = 0.9, B = 499, seed0 = 100000L))
orc <- unlist(lapply(seq_len(500), one_oracle, n = 60, tau = 0.9, seed0 = 1000000L))
exact <- quantile(orc, 0.95, names = FALSE)
for (m in c(120, 160)) cat(sprintf(
  "qpsy n=60 t3 tau=0.9 (%d reps): size asym %.3f, boot B=99 %.3f, boot B=499 %.3f, exact %.3f | boundary boot99 %.2f (sd %.2f), boot499 %.2f (sd %.2f), exact %.2f\n",
  m, mean(res[1:m, "stat"] > res[1:m, "asym"]), mean(res[1:m, "stat"] > res[1:m, "boot99"]),
  mean(res[1:m, "stat"] > res[1:m, "boot"]), mean(res[1:m, "stat"] > exact),
  mean(res[1:m, "boot99"]), sd(res[1:m, "boot99"]), mean(res[1:m, "boot"]), sd(res[1:m, "boot"]), exact))
cat(sprintf("[%.0f min]\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))
