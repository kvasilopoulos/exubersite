# Replication script for rootstamp() (root inference: the Guo, Sun & Wang (2019)
# normal-t interval and the Phillips-Magdalinos (2007) Cauchy interval).
# See docs/dating-and-root-inference.md, "Root inference". The script checks
# the Cauchy percentiles, the point estimate, the empirical coverage, the
# regression with an intercept against lm(), and the size under a drift
# (Table 1(a) of Guo, Sun & Wang).
Sys.setenv(NOT_CRAN = "true")
options(exuber.parallel = FALSE, exuber.show_progress = FALSE)
devtools::load_all("exuber", quiet = TRUE)

cat("=== 1. Cauchy percentiles (Skrobotov 2023 review's footnote 17) ===\n")
cat("Published: C_0.10=6.315, C_0.05=12.7, C_0.01=63.65674\n")
cat("qt(0.95, df=1) =", qt(0.95, df = 1), "\n")
cat("qt(0.975, df=1) =", qt(0.975, df = 1), "\n")
cat("qt(0.995, df=1) =", qt(0.995, df = 1), "\n\n")

cat("=== 2. Point estimate: super-consistency at rho=1.05, n=200 ===\n")
set.seed(8675309)
n <- 200
y <- numeric(n)
e <- rnorm(n)
for (t in 2:n) y[t] <- 1.05 * y[t - 1] + e[t]
ci <- rootstamp(y)
cat("rho_hat =", round(ci$rho, 4), "vs rho_true = 1.0500\n")
cat("95% CI:", round(ci$rho_ci, 6), "\n\n")

cat("=== 3. Coverage (rho=1.05, n=200, 800 reps, seed=24601) ===\n")
cat("Published: 94.6% coverage of nominal 95%\n")
set.seed(24601)
covered <- replicate(800, {
  y <- numeric(200)
  e <- rnorm(200)
  for (t in 2:200) y[t] <- 1.05 * y[t - 1] + e[t]
  ci <- rootstamp(y)
  ci$rho_ci[1] <= 1.05 && 1.05 <= ci$rho_ci[2]
})
cat("Own coverage:", mean(covered), "\n\n")

cat("=== 4. Cauchy-type CI (eq. 27, Phillips-Magdalinos 2007) formula-exact check ===\n")
set.seed(11)
y2 <- numeric(150)
e2 <- rnorm(150)
for (t in 2:150) y2[t] <- 1.04 * y2[t - 1] + e2[t]
ci_cauchy <- rootstamp(y2, type = "cauchy", sig_lvl = 95)
q <- qt(0.975, df = 1)
rho_hat <- ci_cauchy$rho
n2 <- ci_cauchy$n
half_width_formula <- q * (rho_hat^2 - 1) / rho_hat^n2
cat("rootstamp(type='cauchy') half-width:", ci_cauchy$rho_ci[2] - ci_cauchy$rho, "\n")
cat("eq. 27 formula half-width:          ", half_width_formula, "\n\n")

cat("=== 5. rootstamp.radf_obj() end-to-end vs calling rootstamp.default() directly ===\n")
set.seed(42)
normal_part <- cumsum(rnorm(90))
expl_part <- normal_part[90] * 1.04^(1:60) + cumsum(rnorm(60, sd = 0.5))
y3 <- c(normal_part, expl_part)
r <- radf(y3, minw = 20)
cv <- radf_mc_cv(length(y3), minw = 20, nrep = 500, seed = 1)
ds <- datestamp(r, cv = cv)
rc <- rootstamp(r, ds)
cat("rootstamp(r, ds) episodes found:", nrow(rc[[1]]), "\n")
print(rc)

cat("\n=== 6. intercept = TRUE against lm() ===\n")
set.seed(7)
y6 <- numeric(120)
for (t in 2:120) {
  y6[t] <- 0.5 + 1.03 * y6[t - 1] + rnorm(1)
}
fit6 <- rootstamp(y6, intercept = TRUE)
ols6 <- summary(lm(y6[-1] ~ y6[-120]))$coefficients
cat(
  "rho: rootstamp",
  format(fit6$rho, digits = 15),
  " lm",
  format(ols6[2, 1], digits = 15),
  "\n"
)
cat(
  "mu:  rootstamp",
  format(fit6$mu, digits = 15),
  " lm",
  format(ols6[1, 1], digits = 15),
  "\n"
)
cat(
  "se:  rootstamp",
  format(fit6$se, digits = 15),
  " lm",
  format(ols6[2, 2], digits = 15),
  "\n"
)
cat(
  "max abs difference:",
  max(abs(
    c(fit6$rho, fit6$mu, fit6$se) - c(ols6[2, 1], ols6[1, 1], ols6[2, 2])
  )),
  "\n\n"
)

cat("=== 7. Size under a drift (Guo, Sun & Wang 2019, Table 1(a)) ===\n")
cat(
  "DGP (4.1): y_t = mu + rho y_{t-1} + u_t, rho = 1 + 1/sqrt(T), T = 100, y_0 = mu,\n"
)
cat(
  "u_t ~ N(0, 1), two-sided 5% test of the true rho, 5000 replications, seed = 2019\n"
)
cat("mu:                              0     T^-1/4 T^-1/8 1\n")
cat("Published, no intercept (t_PM):  0.050 0.277 0.641 0.969\n")
cat("Published, intercept (t_MED):    0.056 0.055 0.055 0.055\n")
size_n <- 100
rho0 <- 1 + 1 / sqrt(size_n)
drifts <- c(0, size_n^-0.25, size_n^-0.125, 1)
set.seed(2019)
size <- sapply(drifts, function(mu) {
  rej <- replicate(5000, {
    y <- numeric(size_n + 1)
    y[1] <- mu
    u <- rnorm(size_n)
    for (t in 2:(size_n + 1)) {
      y[t] <- mu + rho0 * y[t - 1] + u[t - 1]
    }
    pm <- rootstamp(y)
    med <- rootstamp(y, intercept = TRUE)
    abs(c(pm$rho - rho0, med$rho - rho0) / c(pm$se, med$se)) > qnorm(0.975)
  })
  rowMeans(rej)
})
cat(
  "Own, intercept = FALSE:          ",
  formatC(size[1, ], format = "f", digits = 3),
  "\n"
)
cat(
  "Own, intercept = TRUE:           ",
  formatC(size[2, ], format = "f", digits = 3),
  "\n"
)

cat("\n=== Full test-rootstamp.R suite ===\n")
testthat::test_file(
  "exuber/tests/testthat/test-rootstamp.R",
  reporter = "summary"
)
