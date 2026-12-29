# Replication script for radf_kp(), radf_kp_cv() and radf_kp_union()
# (kernel-purge test, Harvey, Leybourne, Taylor & Zu 2024). See
# docs/volatility-robustness.md, "Kernel-purge test". Run from the root of
# exuber-project. About 2 minutes.
Sys.setenv(NOT_CRAN = "true")
devtools::load_all("exuber", quiet = TRUE)
p <- c(0.9, 0.95, 0.99)

cat("=== Critical-value replication vs Table I (T = 400, PSY_sigma) ===\n")
cat("Published: 1.712 / 1.935 / 2.296 (10%/5%/1%)\n\n")

set.seed(31415)
gsadf_kp <- replicate(800, radf_kp(cumsum(rnorm(400)))$gsadf)
own <- quantile(gsadf_kp, p)
cat("Independent run (n=400, nrep=800, seed=31415):", round(own, 3), "\n")
cat("Abs. difference from published:", round(abs(own - c(1.712, 1.935, 2.296)), 3), "\n\n")

cat("=== Consistency with radf_mc_cv() (Remark 3.2: T=Inf row should match\n")
cat("    the standard homoskedastic GSADF null) ===\n")
set.seed(2)
gsadf_kp_300 <- replicate(500, radf_kp(cumsum(rnorm(300)))$gsadf)
cv_mc_300 <- radf_mc_cv(300, nrep = 500, seed = 2)
cat("radf_kp() null quantiles (n=300):", round(quantile(gsadf_kp_300, p), 3), "\n")
cat("radf_mc_cv(300) quantiles:       ", round(cv_mc_300$gsadf_cv, 3), "\n\n")

cat("=== PSY*_sigma (intercept = FALSE): formula-exact check ===\n")
cat("Brute force: lm(dx ~ 0 + xlag) on every window of the raw purged series\n")
cat("with x_1 = 0, n = 80, minw = 10\n")
set.seed(5)
y <- cumsum(rnorm(80))
z <- c(0, kernel_purge(y))
tstat <- function(a, b) {
  xlag <- z[a:b]
  dx <- z[(a + 1):(b + 1)] - xlag
  unname(coef(summary(lm(dx ~ 0 + xlag)))[1, "t value"])
}
ends <- 10:(length(z) - 1)
brute_bsadf <- sapply(ends, function(b) max(sapply(1:(b - 9), tstat, b = b)))
brute_badf <- sapply(ends, function(b) tstat(1, b))
res0 <- radf_kp(y, minw = 10, intercept = FALSE)
cat("max |bsadf - brute|:", signif(max(abs(res0$bsadf[, 1] - brute_bsadf)), 3), "\n")
cat("max |badf - brute| :", signif(max(abs(res0$badf[, 1] - brute_badf)), 3), "\n\n")

cat("=== Kernel weights of the union Monte Carlo vs kernel_spot_vol() ===\n")
set.seed(3)
for (k in c("gaussian", "uniform")) {
  for (h in c(0.1 * 150^(-0.25), 0.002)) {
    y <- cumsum(rnorm(151))
    w <- kp_weights(150L, k, h)
    d <- max(abs(drop(w %*% diff(y)[-1]^2) - kernel_spot_vol(y, kernel = k, h = h)$sigma2))
    cat(sprintf("%-8s h = %.4f  max diff: %.1e\n", k, h, d))
  }
}
cat("\n")

cat("=== Finite-sample critical values vs Table I (minw = floor(0.1 T), 2000 reps) ===\n")
table1 <- list(
  `100` = rbind(c(1.629, 1.828, 2.392), c(3.637, 4.158, 5.553), c(3.950, 4.527, 6.129)),
  `200` = rbind(c(1.608, 1.789, 2.140), c(3.226, 3.595, 4.330), c(3.468, 3.804, 4.589)),
  `400` = rbind(c(1.712, 1.935, 2.296), c(3.167, 3.446, 4.007), c(3.361, 3.598, 4.145))
)
for (n in c(100, 200, 400)) {
  set.seed(n)
  u <- radf_kp_union(cumsum(rnorm(n)), minw = floor(0.1 * n), nrep = 2000, seed = 42)
  ours <- rbind(u$psy_cv, u$psy_star_cv, u$upsy_cv)
  out <- cbind(round(ours, 3), round(table1[[as.character(n)]], 3))
  dimnames(out) <- list(c("PSY", "PSY*", "UPSY"), c(paste("ours", p), paste("table", p)))
  cat("T =", n, "\n")
  print(out)
}
cat("\n")

cat("=== Union scaling at T = 200: finite-sample against asymptotic ratio ===\n")
# The Monte Carlo of radf_kp_union(), with the ratio of the finite-sample 5%
# critical values and with the asymptotic one of Table I (3.296 / 2.094).
set.seed(42)
w200 <- kp_weights(199L, "gaussian", 0.1 * 199^(-0.25))
e <- matrix(rnorm(199 * 2000), 199, 2000)
sims <- apply(apply(e / sqrt(w200 %*% e[-1, ]^2), 2, cumsum), 2, kp_gsadf, minw = 20)
q5 <- apply(sims, 1, quantile, 0.95)
for (r in c(finite = q5[2] / q5[1], asymptotic = 3.296 / 2.094)) {
  cat(sprintf("ratio %.3f: UPSY", r), round(quantile(pmax(r * sims[1, ], sims[2, ]), p), 3), "\n")
}
cat("Table I:            3.468 3.804 4.589\n\n")

cat("=== PSY*_sigma on random walks that are not purged, T = 100, 5000 reps ===\n")
cat("radf_kp_cv(100, minw = 10):", round(radf_kp_cv(100, minw = 10, nrep = 5000, intercept = FALSE, seed = 1)$gsadf_cv, 3), "\n")
cat("Table I (purged):           3.637 4.158 5.553\n\n")

# Null distribution at n = 200, minw = 20, from one purged Monte Carlo, then
# rejection rates at the 5% level on series that are purged the same way.
n <- 200
minw <- 20
u200 <- radf_kp_union(cumsum(rnorm(n)), minw = minw, nrep = 2000, seed = 1)
ratio <- attr(u200, "ratio")
cv5 <- c(u200$psy_cv[2], u200$psy_star_cv[2], u200$upsy_cv[2])
cat("=== PSY*_sigma critical values, n = 200, minw = 20: purged vs radf_kp_cv() ===\n")
cat("purged random walks (radf_kp_union):", round(u200$psy_star_cv, 3), "\n")
cat(
  "random walks (radf_kp_cv):          ",
  round(radf_kp_cv(n, minw = minw, intercept = FALSE, seed = 1)$gsadf_cv, 3),
  "\n\n"
)
reject <- function(gen, nsim = 1000, seed = 7) {
  set.seed(seed)
  r <- replicate(nsim, {
    g <- kp_gsadf(kernel_purge(gen()), minw)
    c(g, max(ratio * g[1], g[2])) > cv5
  })
  setNames(round(rowMeans(r), 3), c("PSY", "PSY*", "UPSY"))
}

# The volatility paths of the paper (Section 4): sigma_t = S(t / T, 1, s2,
# tau, 30), a logistic transition from 1 to s2 with midpoint tau.
logistic_rw <- function(s2, tau) {
  sig <- 1 + (s2 - 1) / (1 + exp(-30 * ((1:n) / n - tau)))
  function() cumsum(sig * rnorm(n))
}
cat("=== Size at the 5% level, random walks, n = 200, minw = 20, 1000 series ===\n")
cat("                                    PSY  PSY*  UPSY\n")
cat("constant volatility:              ", reject(function() cumsum(rnorm(n))), "\n")
for (tau in c(0.4, 0.8)) {
  for (s2 in c(1 / 6, 1 / 3, 3, 6)) {
    cat(sprintf("S(r, 1, %5.3f, %.1f, 30):          ", s2, tau), reject(logistic_rw(s2, tau)), "\n")
  }
}
cat("abrupt break, volatility triples: ", reject(function() cumsum(c(0, sim_vol_break(n - 1)))), "\n")
cat(
  "abrupt break, falls to a third:   ",
  reject(function() cumsum(c(0, sim_vol_break(n - 1, ratio = 1 / 3)))),
  "\n\n"
)

cat("=== Power at the 5% level, sim_psy1(n = 200), volatility triples at mid-sample ===\n")
for (cc in c(0.5, 1)) {
  cat(
    sprintf("c = %.1f, bubble 0.4n to 0.55n, collapse: ", cc),
    reject(function() sim_psy1(n, c = cc, e = sim_vol_break(n - 1))),
    "\n"
  )
  cat(
    sprintf("c = %.1f, bubble from 0.6n, no collapse:  ", cc),
    reject(function() sim_psy1(n, te = 0.6 * n, tf = n, c = cc, e = sim_vol_break(n - 1))),
    "\n"
  )
}
cat("\n")

cat("=== Full test-kp.R suite ===\n")
testthat::test_file(
  "exuber/tests/testthat/test-kp.R",
  reporter = "summary"
)
