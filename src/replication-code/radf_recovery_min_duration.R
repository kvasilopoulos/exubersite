# Should radf_recovery() ask for a minimum duration by default?
# =============================================================
# radf_recovery() dates the crisis (f_c) and the recovery (f_r) from the first
# run of exceedances of the reversed series. A short run caused by noise can be
# that first run. `min_duration` skips runs shorter than L periods. Phillips &
# Shi (2014) take L = delta * log(n) and say that it is not needed when the
# collapse is abrupt. This script compares L = 0 with
# L = 2, 3 and psy_ds(n), which is 5 at both sample sizes.
#
# Run from the root of exuber-project (exuber must be installed):
#   Rscript docs/replication/dating-and-root-inference/radf_recovery_min_duration.R [reps]
#
# Designs: a random walk, the process of Phillips & Shi (sim_ps1()) with a
# sudden, a disturbing and a smooth collapse, and the slow collapse of
# radf_recovery_validation.R. n = 100 and 200, 5% level, default minimum
# window. All rules see the same series and the same critical values.
#
#   dated     share of series with both dates
#   mae_fc    mean absolute error of f_c, over the series that the rule dates
#   mae_fr    the same for f_r
#   hit_fc    share of ALL series with f_c within 5% of n of the true date, so
#             a rule cannot gain by dating fewer series
suppressMessages(library(exuber))
reps <- as.integer(c(commandArgs(TRUE), 2000)[1])

slow_collapse <- function(n) {
  n1 <- 0.4 * n
  n2 <- 0.25 * n
  n3 <- n - n1 - n2
  up <- 100 * 1.03^(seq_len(n1) * 100 / n) + cumsum(rnorm(n1))
  target <- up[n1] / 2
  down <- numeric(n2)
  down[1] <- up[n1] + rnorm(1)
  for (k in 2:n2) down[k] <- target + 0.9 * (down[k - 1] - target) + rnorm(1)
  c(up, down, down[n2] + cumsum(rnorm(n3)) + seq_len(n3) * 0.5)
}
# sim_ps1(): the bubble ends at tf = 0.6n and the crisis lasts len * n periods,
# with the pairs of beta and len that its help page lists
ps <- function(beta, len) {
  list(
    sim = function(n) as.numeric(sim_ps1(n, tr = (0.6 + len) * n, beta = beta)),
    fc = function(n) 0.6 * n,
    fr = function(n) (0.6 + len) * n
  )
}
designs <- list(
  "random walk" = list(sim = function(n) cumsum(rnorm(n))),
  "sudden" = ps(0.1, 0.01),
  "disturbing" = ps(0.5, 0.1),
  "smooth" = ps(0.9, 0.2),
  "slow collapse" = list(sim = slow_collapse, fc = function(n) 0.4 * n, fr = function(n) 0.65 * n)
)

# the dating rule of radf_recovery(), on a matrix of series with one boundary
reverse_fit <- function(y) radf(y[nrow(y):1, ], minw = psy_minw(nrow(y)))
date_all <- function(fit, n, cv, L) {
  minw <- psy_minw(n)
  over <- fit$bsadf > cv$bsadf_cv[, "95%"]
  t(sapply(seq_len(ncol(over)), function(j) {
    r <- rle(over[, j])
    ends <- cumsum(r$lengths)
    first <- which(r$values & r$lengths >= max(L, 1))[1]
    if (fit$gsadf[j] <= cv$gsadf_cv[["95%"]] || is.na(first) || ends[first] == nrow(over)) {
      return(c(fc = NA, fr = NA))
    }
    c(fc = n + 1 - min(ends[first] + 1 + minw, n), fr = n + 1 - (ends[first] - r$lengths[first] + 1 + minw))
  }))
}

set.seed(1)
out <- NULL
for (n in c(100, 200)) {
  cv <- radf_recovery_cv(n, nrep = 5000, seed = 99)
  # the rule above must be the one of the package
  y <- sapply(1:20, function(i) slow_collapse(n))
  own <- suppressMessages(radf_recovery(y, nrep = 5000, seed = 99, min_duration = psy_ds(n)))
  stopifnot(all.equal(unname(own$f_c + 0), unname(date_all(reverse_fit(y), n, cv, psy_ds(n))[, "fc"])))
  for (d in names(designs)) {
    y <- sapply(seq_len(reps), function(i) designs[[d]]$sim(n))
    fit <- reverse_fit(y)
    for (L in c(0, 2, 3, psy_ds(n))) {
      e <- date_all(fit, n, cv, L)
      truth <- if (is.null(designs[[d]]$fc)) c(NA, NA) else c(designs[[d]]$fc(n), designs[[d]]$fr(n))
      out <- rbind(out, data.frame(
        n = n, design = d, L = L, dated = mean(!is.na(e[, "fc"])),
        mae_fc = mean(abs(e[, "fc"] - truth[1]), na.rm = TRUE),
        mae_fr = mean(abs(e[, "fr"] - truth[2]), na.rm = TRUE),
        bias_fc = mean(e[, "fc"] - truth[1], na.rm = TRUE),
        hit_fc = sum(abs(e[, "fc"] - truth[1]) <= 0.05 * n, na.rm = TRUE) / reps
      ))
    }
  }
}
num <- sapply(out, is.numeric)
out[num] <- lapply(out[num], round, 3)
print(out, row.names = FALSE)
cat("reps:", reps, "\n")
