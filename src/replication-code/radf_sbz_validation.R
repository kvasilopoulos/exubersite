# Replication script for radf_sbz_union() (SBZ: WLS + kernel volatility,
# Harvey, Leybourne & Zu 2019). See docs/volatility-robustness.md,
# "SBZ (WLS + kernel volatility)". The script checks the empirical size under
# a pure random walk, where supDF, supBZ and U should reject at about the
# nominal rate at each level. U scales supBZ with the ratio of critical values
# at the level of the test, so it has its own p-value at each level.
Sys.setenv(NOT_CRAN = "true")
options(exuber.parallel = FALSE, exuber.show_progress = FALSE)
devtools::load_all("exuber", quiet = TRUE)

cat("=== Empirical size under H0 (pure random walk, no bubble) ===\n")
cat("Target: about the nominal level for each of supDF, supBZ and U\n\n")

set.seed(13579)
n <- 150
nrep <- 1000
nboot <- 199
lvl <- c("90%", "95%", "99%")
alpha <- c(0.10, 0.05, 0.01)

p_supDF <- p_supBZ <- numeric(nrep)
p_U <- ratio <- matrix(NA_real_, nrep, 3, dimnames = list(NULL, lvl))
for (i in seq_len(nrep)) {
  y <- cumsum(rnorm(n))
  res <- radf_sbz_union(y, minw = 20, nboot = nboot, seed = NULL)
  p_supDF[i] <- res$p_supDF
  p_supBZ[i] <- res$p_supBZ
  p_U[i, ] <- res$p_U[1, ]
  ratio[i, ] <- res$supDF_cv[1, ] / res$supBZ_cv[1, ]
}

size <- rbind(
  supDF = sapply(alpha, function(a) mean(p_supDF < a)),
  supBZ = sapply(alpha, function(a) mean(p_supBZ < a)),
  U = sapply(seq_along(alpha), function(k) mean(p_U[, k] < alpha[k]))
)
colnames(size) <- paste0(alpha * 100, "%")
cat(sprintf("n = %d, %d random walks, nboot = %d, minw = 20\n", n, nrep, nboot))
cat("Empirical rejection rate at each level:\n")
print(round(size, 3))
cat("\nMean ratio qDF/qBZ at each level (the scaling of supBZ in U):\n")
print(round(colMeans(ratio), 3))

cat("\n=== Full test-sbz.R suite ===\n")
testthat::test_file(
  "exuber/tests/testthat/test-sbz.R",
  reporter = "summary"
)
