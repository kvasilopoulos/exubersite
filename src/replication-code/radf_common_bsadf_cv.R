# The date-by-date critical values (bsadf_cv) of radf_common_cv().
#
# Phillips, Shi & Yu (2015, eq. 7-8) date a bubble where BSADF_r2 exceeds
# scv_r2, "the critical value of the sup ADF statistic based on [T r2]
# observations". For one replication that statistic is the running maximum of
# badf up to r2, which is how radf_mc_cv() builds bsadf_cv. Until 2026-12-29
# radf_common_cv() took the running maximum of bsadf instead, the GSADF of the
# first r2 observations, which is larger. This script measures the share of
# null panels that get dated under each definition.
#
# Null model: N independent random walks of n observations, the null of
# radf_common_cv(). The critical values come from nrep = 2000 replications of
# exubercore's radf_common_mc(), and the rates from 1000 further null panels.
# Columns: _any counts a panel with any date above the critical value, _ds one
# with a run of at least psy_ds(n) dates, and _gated one with a run of
# psy_ds(n) dates whose GSADF also rejects at 95%, which is what datestamp()
# with require_rejection = TRUE reports.
Sys.setenv(NOT_CRAN = "true")
devtools::load_all("exuber", quiet = TRUE)

pcnt <- c(0.9, 0.95, 0.99)
cv_from <- function(mat) {
  t(apply(apply(mat, 2, cummax), 1, quantile, probs = pcnt))
}

rate <- function(n, N, minw, nrep = 2000, npanel = 1000, seed = 20261229) {
  set.seed(seed)
  sims <- radf_common_mc_cpp(n, N, minw, nrep, sim_seed(), sim_threads())
  n_minw <- n - minw
  cv_badf <- cv_from(sims[seq_len(n_minw), , drop = FALSE])
  cv_bsadf <- cv_from(sims[n_minw + 3 + seq_len(n_minw), , drop = FALSE])
  gsadf_cv95 <- quantile(sims[n_minw + 3, ], 0.95)

  bsadf <- replicate(npanel, {
    panel <- replicate(N, cumsum(rnorm(n)))
    radf_common(panel, minw = minw)$bsadf[, 1]
  })
  ds <- psy_ds(n)
  dated <- function(col, cv, min_dur = 1, gate = FALSE) {
    mean(apply(bsadf, 2, function(b) {
      r <- rle(b > cv[, col])
      any(r$values & r$lengths >= min_dur) && (!gate || max(b) > gsadf_cv95)
    }))
  }
  data.frame(
    n = n,
    N = N,
    minw = minw,
    level = c("90%", "95%", "99%"),
    badf_any = sapply(1:3, dated, cv = cv_badf),
    bsadf_any = sapply(1:3, dated, cv = cv_bsadf),
    badf_ds = sapply(1:3, dated, cv = cv_badf, min_dur = ds),
    bsadf_ds = sapply(1:3, dated, cv = cv_bsadf, min_dur = ds),
    badf_gated = sapply(1:3, dated, cv = cv_badf, min_dur = ds, gate = TRUE),
    bsadf_gated = sapply(1:3, dated, cv = cv_bsadf, min_dur = ds, gate = TRUE),
    mean_gap_95 = mean(cv_bsadf[, 2] - cv_badf[, 2])
  )
}

cat("Share of null panels with a dated episode, cummax(badf) against cummax(bsadf)\n\n")
out <- rbind(
  rate(100, 5, 20),
  rate(100, 20, 20),
  rate(250, 5, psy_minw(250))
)
print(out, digits = 3, row.names = FALSE)
