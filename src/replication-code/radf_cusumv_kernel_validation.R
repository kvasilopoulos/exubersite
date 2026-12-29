Sys.setenv(NOT_CRAN = "true")
options(exuber.parallel = FALSE, exuber.show_progress = FALSE)
devtools::load_all("exuber", quiet = TRUE)

cat("=== 1. Formula check: one_sided_kernel_spot_vol() vs brute-force loop,",
    "K(0) = K(1) = 0 (AHLTZ Assumption 3) ===
")
set.seed(1)
n <- 60
dy <- rnorm(n)
N <- 10
res <- exuber:::one_sided_kernel_spot_vol(dy, N = N, kernel = "gaussian")
k <- dnorm((1:(N - 1)) / N)  # s = 1..N-1; s = 0 and s = N have weight 0
sigma2_brute <- rep(NA_real_, n)
for (j in (N + 1):n) sigma2_brute[j] <- sum(k * dy[j - 1:(N - 1)]^2) / sum(k)
cat("max abs diff (j > N):", max(abs(res - sigma2_brute), na.rm = TRUE), "
")
cat("NA for j <= N:", all(is.na(res[1:N])), "

")

cat("=== 2. Formula check: cross-validated bandwidth (eq. 9) and",
    "cusum_stat_path_kernel() vs brute-force loops ===
")
set.seed(1)
dyc <- rnorm(120) * rep(c(1, 3), each = 60)
H <- 8
cvres <- exuber:::cusumv_spot_vol(dyc, H, "gaussian")
s2 <- function(j, N) { k <- dnorm((1:(N - 1)) / N); sum(k * dyc[j - 1:(N - 1)]^2) / sum(k) }
N_brute <- sigma2_cv <- rep(NA_real_, length(dyc))
for (j in (2 * H):length(dyc)) {
  cv <- sapply(2:H, function(N) mean(sapply((j - H + 1):j, function(i) (s2(i, N) - dyc[i]^2)^2)))
  N_brute[j] <- (2:H)[which.min(cv)]
  sigma2_cv[j] <- s2(j, N_brute[j])
}
cat("max abs diff sigma2:", max(abs(cvres$sigma2 - sigma2_cv), na.rm = TRUE), "
")
cat("same bandwidth at every date:", identical(cvres$N[(2 * H):120], as.integer(N_brute[(2 * H):120])), "
")

set.seed(2)
n2 <- 100
T_star <- 50
y <- cumsum(rnorm(n2))
res2 <- exuber:::cusum_stat_path_kernel(y, T_star, 4.6, H = 20, kernel = "gaussian")
dy2 <- diff(y)
sigma2_dy <- exuber:::cusumv_spot_vol(dy2, 20, "gaussian")$sigma2
SV_brute <- numeric(n2 - T_star)
for (k in seq_len(n2 - T_star)) {
  t <- T_star + k
  js <- (T_star + 1):t  # Delta y_j for j = T_star+1..t -> dy index (j-1)
  SV_brute[k] <- sum(dy2[js - 1] / sqrt(sigma2_dy[js - 1]))
}
cat("max abs diff SV:", max(abs(res2$S - SV_brute)), "

")

cat("=== 3. Under HOMOSKEDASTIC H0: standard vs kernel CUSUM should have",
    "comparable (not necessarily identical) empirical false-alarm rates ===\n")
run_null_homo <- function(seed, type) {
  set.seed(seed)
  y <- cumsum(rnorm(150))
  out <- monitor_cusum(y, r_star = 0.5, b_alpha = 4.6, type = type)
  !is.na(out$alarm)
}
rate_std_homo <- mean(sapply(1:60, function(s) run_null_homo(s, "standard")))
rate_ker_homo <- mean(sapply(1:60, function(s) run_null_homo(s, "kernel")))
cat(sprintf("Standard CUSUM false-alarm rate (homoskedastic): %.3f\n", rate_std_homo))
cat(sprintf("Kernel CUSUMV false-alarm rate (homoskedastic):  %.3f\n\n", rate_ker_homo))

cat("=== 4. Under HETEROSKEDASTIC H0: standard CUSUM should become",
    "OVERSIZED, kernel CUSUMV should stay controlled -- this is the",
    "paper's whole selling point ===\n")
run_null_hetero <- function(seed, type) {
  set.seed(seed)
  n <- 150
  # sharp one-time volatility jump partway through the monitoring region
  vol <- c(rep(1, 90), rep(8, 60))
  y <- cumsum(rnorm(n) * vol)
  out <- monitor_cusum(y, r_star = 0.5, b_alpha = 4.6, type = type)
  !is.na(out$alarm)
}
rate_std_hetero <- mean(sapply(1:60, function(s) run_null_hetero(s, "standard")))
rate_ker_hetero <- mean(sapply(1:60, function(s) run_null_hetero(s, "kernel")))
cat(sprintf("Standard CUSUM false-alarm rate (heteroskedastic, vol jump 1->8): %.3f\n", rate_std_hetero))
cat(sprintf("Kernel CUSUMV false-alarm rate (heteroskedastic, vol jump 1->8):  %.3f\n\n", rate_ker_hetero))

cat("=== 5. Detection power under a genuine post-training bubble (homoskedastic) ===\n")
run_detect <- function(seed, type) {
  set.seed(seed)
  n1 <- 75; n2 <- 40
  normal_part <- cumsum(rnorm(n1))
  expl_part <- normal_part[n1] * 1.05^(1:n2) + cumsum(rnorm(n2, sd = 0.3))
  y <- c(normal_part, expl_part)
  out <- monitor_cusum(y, r_star = n1 / length(y), type = type)
  !is.na(out$alarm)
}
power_std <- mean(sapply(1:30, function(s) run_detect(s, "standard")))
power_ker <- mean(sapply(1:30, function(s) run_detect(s, "kernel")))
cat(sprintf("Detection rate, standard: %.3f\n", power_std))
cat(sprintf("Detection rate, kernel:   %.3f\n", power_ker))

cat("
=== 6. False alarms on the design of AHLTZ (Section 3): y_0 = 100,",
    "T = 219, monitoring t = 220..255, b_alpha = 0.147 (CUSUM) and 0.177 (CUSUMV),",
    "calibrated by AHLTZ to a 10% FPR at e = 241 under homoskedasticity.",
    "'fixed' is the estimator used before 2026-12-29: N = 20, K(0) > 0 ===
")
fixed_path <- function(y, T_star, b) {
  dy <- diff(y)
  w <- dnorm((0:20) / 20)
  s2 <- as.numeric(stats::filter(dy^2, w / sum(w), sides = 1))
  s2[is.na(s2)] <- 1
  n <- length(y)
  t <- (T_star + 1):n
  list(t = t, S = cumsum(dy[T_star:(n - 1)] / sqrt(s2[T_star:(n - 1)])),
       boundary = sqrt(b + log(t / T_star)) * sqrt(t))
}
# y[1] is y_0, so the paper's date t is y[t + 1] and its T = 219 is T_star = 220 here
sim_vol <- function(a, theta) {
  t <- 1:255
  sig <- 1 + a / (1 + exp(-theta * (t - 219)))  # eq. 11 with T_b = T
  c(100, 100 + cumsum(sig * rnorm(255)))
}
alarm_by <- function(p, e) any(p$S[p$t <= e + 1] > p$boundary[p$t <= e + 1])
three_paths <- function(y) list(
  cusum = exuber:::cusum_stat_path(y, 220, 0.147),
  cusumv = exuber:::cusum_stat_path_kernel(y, 220, 0.177, 20, "gaussian"),
  fixed = fixed_path(y, 220, 0.177)
)
fpr_case <- function(a, theta, nrep = 2000) {
  set.seed(123)
  r <- replicate(nrep, {
    ps <- three_paths(sim_vol(a, theta))
    c(sapply(ps, alarm_by, e = 241), sapply(ps, alarm_by, e = 255))
  })
  m <- matrix(rowMeans(r), 3, dimnames = list(c("CUSUM", "CUSUMV", "fixed N = 20"), c("e = 241", "e = 255")))
  round(m, 3)
}
cat("Homoskedastic (a = 0):
"); print(fpr_case(0, 0.25))
cat("Volatility rising from 1 to 2 around T (a = 1, theta = 0.25):
"); print(fpr_case(1, 0.25))
cat("Volatility falling from 2 to 1 around T (a = 1, theta = -0.25):
"); print(fpr_case(1, -0.25))

cat("
=== 7. Detection by e = 255, same design, explosive from t = 220:",
    "u_t = (1 + delta) u_{t-1} + e_t, 1,000 replications ===
")
power_case <- function(delta, nrep = 1000) {
  set.seed(321)
  r <- replicate(nrep, {
    u <- numeric(256)
    u[1] <- 100
    e <- rnorm(255)
    for (t in 2:256) u[t] <- (if (t > 220) 1 + delta else 1) * u[t - 1] + e[t - 1]
    sapply(three_paths(u), alarm_by, e = 255)
  })
  round(rowMeans(r), 3)
}
cat("delta = 0.002:
"); print(power_case(0.002))
cat("delta = 0.004:
"); print(power_case(0.004))
