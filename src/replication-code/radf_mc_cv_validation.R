# Replication script for radf_mc_cv(): Monte Carlo critical values of the
# SADF and GSADF tests (Phillips, Shi & Yu 2015a)
# =========================================================================
#
# radf_mc_cv(n, minw, nrep) simulates nrep Gaussian random walks of length n,
# computes radf() on each, and returns the 90%, 95% and 99% quantiles of the
# simulated adf, sadf and gsadf statistics (and of the badf and bsadf
# sequences point by point). A critical value for a supremum statistic is the
# quantile of the simulated path maxima.
#
# PSY (2015a) publish finite-sample critical values from the same design in
# two places, both from 2000 replications with lag 0.
#
#   Table 1: T = 100, 200, 400, 800, 1600, with the minimum window fraction
#            r0 = 0.01 + 1.8 / sqrt(T) (0.190, 0.137, 0.100, 0.074, 0.055).
#   Table 8: T = 1680 and a minimum window of 90 observations, the values
#            used for the S&P 500 application.
#
# We rerun both with radf_mc_cv(nrep = 2000), with minw = psy_minw(T), the
# same rule. Two small design differences remain. PSY's null includes an
# asymptotically negligible drift, y_t = T^(-1) + y_{t-1} + e_t (their d and
# eta set to one), and radf_mc_cv() simulates a driftless walk. PSY's footnote
# 9 notes that the finite-sample SADF distribution is almost invariant to
# this drift. PSY count the minimum window in observations, exuber in
# regression rows (one observation more).
#
# A quantile estimated from 2000 replications carries Monte Carlo error. We
# report its standard error, sqrt(p(1-p)/nrep) / f(q), with the density f at
# the quantile q estimated by a kernel density. The published values carry an
# error of the same size, so the difference between two independent runs has
# a standard error of about sqrt(2) times the one printed.
#
# Our results (2000 replications each, R 4.6.1, Windows, exuber 2.1.0 with
# the simulation loop in exubercore v0.4.0, run on 2026-12-19)
# ------------------------------------------------------
#                      SADF 90/95/99%        GSADF 90/95/99%
#   T = 100   paper    0.98  1.30  1.99      1.65  2.00  2.57
#             exuber   1.04  1.32  1.96      1.66  1.96  2.60
#   T = 200   paper    1.12  1.40  1.90      1.84  2.08  2.70
#             exuber   1.07  1.37  1.92      1.82  2.08  2.69
#   T = 400   paper    1.19  1.49  2.05      1.92  2.20  2.80
#             exuber   1.19  1.51  2.01      1.93  2.23  2.72
#   T = 800   paper    1.25  1.53  2.03      2.10  2.34  2.79
#             exuber   1.19  1.54  2.11      2.04  2.25  2.75
#   T = 1600  paper    1.28  1.57  2.22      2.19  2.41  2.87
#             exuber   1.30  1.65  2.15      2.20  2.42  2.77
#   T = 1680  paper    1.30  1.59  2.14      2.17  2.34  2.74   (Table 8)
#             exuber   1.32  1.62  2.13      2.21  2.42  2.91
#
# Measured in standard errors of the difference between two independent
# runs, the 36 differences have mean -0.01 and the largest is 2.48 (GSADF at
# 99%, T = 1680: 2.91 against 2.74). Three values in 36 lie beyond two
# standard errors (the other two are GSADF at 90% and 95%, T = 800), against
# 1.7 expected from Monte Carlo noise alone. Three or more happen in about
# one run in four. An earlier run with the R simulation loop had mean -0.21
# and one value beyond two standard errors. We read the table as
# reproduced.
#
# Running it
# ----------
#   Rscript docs/replication/core-workflow/radf_mc_cv_validation.R
# from the exuber-project root. Runs sequentially and takes about 15 minutes,
# most of it at T = 1600 and T = 1680.

Sys.setenv(NOT_CRAN = "true")
options(exuber.parallel = FALSE, exuber.show_progress = FALSE)
devtools::load_all("exuber", quiet = TRUE)

nrep <- 2000
pcnt <- c(0.90, 0.95, 0.99)

q_se <- function(x, p) {
  q <- quantile(x, p, names = FALSE)
  d <- density(x)
  f <- approx(d$x, d$y, xout = q)$y
  sqrt(p * (1 - p) / length(x)) / f
}

# radf_mc_cv() is the quantile of the radf_mc_distr() draws: with the same
# seed both simulate the same paths. Checked once here, so that the tables
# below need only one simulation per sample size.
cv_chk <- radf_mc_cv(100, nrep = 200, seed = 1)
distr_chk <- radf_mc_distr(100, nrep = 200, seed = 1)
cat(
  "radf_mc_cv() equals the quantiles of radf_mc_distr() (sadf, gsadf):",
  isTRUE(all.equal(unname(cv_chk$sadf_cv), unname(quantile(distr_chk$sadf_distr, pcnt)))),
  isTRUE(all.equal(unname(cv_chk$gsadf_cv), unname(quantile(distr_chk$gsadf_distr, pcnt)))),
  "\n"
)

compare <- function(label, n, minw, paper_sadf, paper_gsadf, seed) {
  distr <- radf_mc_distr(n, minw = minw, nrep = nrep, seed = seed)
  out <- rbind(
    data.frame(
      test = "SADF", level = pcnt, paper = paper_sadf,
      exuber = quantile(distr$sadf_distr, pcnt, names = FALSE),
      se = sapply(pcnt, q_se, x = distr$sadf_distr)
    ),
    data.frame(
      test = "GSADF", level = pcnt, paper = paper_gsadf,
      exuber = quantile(distr$gsadf_distr, pcnt, names = FALSE),
      se = sapply(pcnt, q_se, x = distr$gsadf_distr)
    )
  )
  out$diff <- out$exuber - out$paper
  out$z <- out$diff / (sqrt(2) * out$se)
  cat(sprintf("\n%s: T = %d, minw = %d\n", label, n, minw))
  print(format(out, digits = 3), row.names = FALSE)
  invisible(out)
}

cat("=== PSY (2015a) Table 1, finite-sample critical values ===\n")
table1 <- list(
  list(n = 100, sadf = c(0.98, 1.30, 1.99), gsadf = c(1.65, 2.00, 2.57)),
  list(n = 200, sadf = c(1.12, 1.40, 1.90), gsadf = c(1.84, 2.08, 2.70)),
  list(n = 400, sadf = c(1.19, 1.49, 2.05), gsadf = c(1.92, 2.20, 2.80)),
  list(n = 800, sadf = c(1.25, 1.53, 2.03), gsadf = c(2.10, 2.34, 2.79)),
  list(n = 1600, sadf = c(1.28, 1.57, 2.22), gsadf = c(2.19, 2.41, 2.87))
)
res <- list()
for (i in seq_along(table1)) {
  row <- table1[[i]]
  res[[i]] <- compare(
    "Table 1", row$n, psy_minw(row$n), row$sadf, row$gsadf,
    seed = 100 + i
  )
}

cat("\n=== PSY (2015a) Table 8, S&P 500 critical values ===\n")
res[[length(res) + 1]] <- compare(
  "Table 8", 1680, 90, c(1.30, 1.59, 2.14), c(2.17, 2.34, 2.74),
  seed = 1680
)

all_z <- unlist(lapply(res, `[[`, "z"))
cat(sprintf(
  "\nAcross all %d critical values: mean z = %.2f, max |z| = %.2f, share with |z| > 2 = %.2f\n",
  length(all_z), mean(all_z), max(abs(all_z)), mean(abs(all_z) > 2)
))
