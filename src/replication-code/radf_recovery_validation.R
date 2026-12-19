# Validation script for radf_recovery()/radf_recovery_cv() (Phillips &
# Shi 2014, "Financial Bubble Implosion and Reverse Regression").
#
# Checks that the reverse statistic has the null distribution of the forward
# one (an exact identity on each path), then measures the false-detection rate under a random walk and the bias
# of f_c and f_r on a collapse-then-recovery process, for the literal crossing
# rule of eq. 8-9 and for the two additions radf_recovery() makes: the gate on
# the reverse GSADF and the minimum duration L_T (min_duration). See
# docs/dating-and-root-inference.md, "Reverse-regression recovery dating".
# Run from the exuber-project/ root (or adjust the devtools::load_all() path
# below).

Sys.setenv(NOT_CRAN = "true")
options(exuber.parallel = FALSE, exuber.show_progress = FALSE)
devtools::load_all("exuber", quiet = TRUE)

n <- 100; minw <- 20; lvl_lab <- "95%"

cat("=== 1. Under H0 the reverse statistic has the forward null distribution ===\n")
cat("rev(cumsum(e)) is a constant plus the random walk with increments\n")
cat("-e[n:2], and the intercept removes the constant:\n\n")
set.seed(7)
gap <- 0
for (i in 1:50) {
  e <- rnorm(n)
  for (lag in 0:2) {
    a <- exuber:::rls_gsadf(exuber:::unroot(rev(cumsum(e)), lag), min_win = minw, lag = lag)
    b <- exuber:::rls_gsadf(exuber:::unroot(cumsum(c(0, -e[n:2])), lag), min_win = minw, lag = lag)
    gap <- max(gap, abs(a - b))
  }
}
cat("max |radf(reversed) - radf(random walk)|, 50 paths, lags 0-2:", format(gap, digits = 3), "\n\n")

cat("Monte Carlo on independent draws (20000 reps each): the reverse and\n")
cat("forward 95% bsadf boundaries differ by as much as two forward runs do.\n")
cat("At 5000 reps the standard error of such a difference is about 0.045,\n")
cat("so the gaps of up to 0.11 an earlier 5000-rep paired run found are noise.\n\n")
nrep_cv_check <- 20000
bsadf_cv95 <- function(reverse) {
  res <- vapply(seq_len(nrep_cv_check), function(i) {
    y <- cumsum(rnorm(n))
    if (reverse) y <- rev(y)
    exuber:::rls_gsadf(exuber:::unroot(y, lag = 0), min_win = minw, lag = 0)[1:(n - minw)]
  }, numeric(n - minw))
  apply(apply(res, 2, cummax), 1, quantile, probs = 0.95)
}
set.seed(7)
cv_rev <- bsadf_cv95(TRUE)
cv_fwd <- bsadf_cv95(FALSE)
cv_fwd2 <- bsadf_cv95(FALSE)
cat(sprintf("reverse vs forward:  mean |d| %.3f, max |d| %.3f\n",
            mean(abs(cv_rev - cv_fwd)), max(abs(cv_rev - cv_fwd))))
cat(sprintf("forward vs forward:  mean |d| %.3f, max |d| %.3f\n\n",
            mean(abs(cv_fwd2 - cv_fwd)), max(abs(cv_fwd2 - cv_fwd))))

cat("=== 2. radf_recovery_cv(), one estimate (nrep = 1000) reused below ===\n\n")
cv <- radf_recovery_cv(n = n, minw = minw, nrep = 1000, seed = 99)
cat("reverse GSADF critical value (95%):", cv$gsadf_cv[[lvl_lab]], "\n\n")

# The dating rule of radf_recovery() with a precomputed cv, so that many
# series can share one boundary. gate = FALSE and L = 0 is the literal rule.
detect_once <- function(y, cv, L = 0, gate = TRUE) {
  none <- c(detected = FALSE, censored = FALSE, f_c = NA, f_r = NA)
  fit <- radf(rev(y), minw = minw)
  if (gate && fit$gsadf[1] <= cv$gsadf_cv[lvl_lab]) return(none)
  exceed <- fit$bsadf[, 1] > cv$bsadf_cv[, lvl_lab]
  runs <- rle(exceed)
  ends <- cumsum(runs$lengths)
  first <- which(runs$values & runs$lengths >= max(L, 1))[1L]
  if (is.na(first)) return(none)
  g_e <- ends[first] - runs$lengths[first] + 1L
  g_c <- ends[first] + 1L
  censored <- g_c > length(exceed)
  f_r <- n + 1L - (g_e + minw)
  f_c <- if (censored) NA else n + 1L - min(g_c + minw, n)
  c(detected = TRUE, censored = censored, f_c = f_c, f_r = f_r)
}

# Collapse-then-recovery process: smooth mean-reverting collapse, since an
# abrupt level jump produces a spurious spike at the regime boundary.
sim_crisis <- function(seed) {
  set.seed(seed)
  n1 <- 40; n2 <- 25; n3 <- 35
  expansion <- 100 * 1.03^(1:n1) + cumsum(rnorm(n1, sd = 1))
  target <- expansion[n1] * 0.5
  collapse <- numeric(n2)
  collapse[1] <- expansion[n1] + rnorm(1, sd = 1)
  for (k in 2:n2) collapse[k] <- target + 0.9 * (collapse[k - 1] - target) + rnorm(1, sd = 1)
  recovery <- collapse[n2] + cumsum(rnorm(n3, sd = 1)) + (1:n3) * 0.5
  c(expansion, collapse, recovery)
}
true_collapse <- 40; true_recovery <- 65

set.seed(123)
h0 <- replicate(200, cumsum(rnorm(n)), simplify = FALSE)
alt <- lapply(1:40, sim_crisis)

cat("=== 3. False detection under a random walk (200 draws) and dating ===\n")
cat("=== accuracy on the collapse-then-recovery process (40 draws)     ===\n\n")
configs <- list(
  "literal rule (eq. 8-9)" = list(L = 0, gate = FALSE),
  "gate only (default)" = list(L = 0, gate = TRUE),
  "gate + min_duration = psy_ds(n)" = list(L = psy_ds(n), gate = TRUE)
)
rows <- lapply(configs, function(cfg) {
  fd <- mean(sapply(h0, function(y) detect_once(y, cv, cfg$L, cfg$gate)["detected"]))
  a <- t(sapply(alt, detect_once, cv = cv, L = cfg$L, gate = cfg$gate))
  ok <- a[, "detected"] == 1 & a[, "censored"] == 0
  data.frame(
    h0_false_detection = fd,
    alt_detected = mean(a[, "detected"]),
    uncensored = sum(ok),
    f_c_bias = mean(a[ok, "f_c"] - true_collapse),
    f_c_mae = mean(abs(a[ok, "f_c"] - true_collapse)),
    f_r_bias = mean(a[ok, "f_r"] - true_recovery),
    f_r_mae = mean(abs(a[ok, "f_r"] - true_recovery)),
    f_c_le_f_r = all(a[ok, "f_c"] <= a[ok, "f_r"])
  )
})
tab <- do.call(rbind, rows)
print(round(tab[, 1:7], 3))
cat("\nf_c <= f_r whenever both are identified and uncensored:", all(tab$f_c_le_f_r), "\n\n")

cat("=== 4. The 29% is the pointwise boundary, not the reversal ===\n")
cat("(forward bsadf against radf_mc_cv()'s bsadf_cv on the same 200 draws)\n\n")
fcv <- radf_mc_cv(n, minw = minw, nrep = 1000, seed = 99)
fwd_rate <- mean(sapply(h0, function(y) any(radf(y, minw = minw)$bsadf[, 1] > fcv$bsadf_cv[, lvl_lab])))
cat(sprintf("forward date-by-date crossing rate under H0: %.3f\n", fwd_rate))
