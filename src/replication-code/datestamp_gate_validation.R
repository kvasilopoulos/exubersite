# How often does date-stamping find an episode in a series without a bubble?
# datestamp() dates a series only if its GSADF statistic rejects at the same
# level (the gate). Phillips, Shi & Yu (2015) date every crossing of the
# date-by-date BSADF critical values. n = 100, 5% level, 3000 random walks and
# 3000 series with a bubble (root 1.05 from t = 61 to 80, then a crash).
# Run from the root:
#   Rscript docs/replication/dating-and-root-inference/datestamp_gate_validation.R
suppressMessages(devtools::load_all("exuber", quiet = TRUE))
set.seed(1)
n <- 100
reps <- 3000
cv <- radf_mc_cv(n, nrep = 5000, seed = 2)
crit <- cv$bsadf_cv[, "95%"]
runs <- function(over, d) any(with(rle(over), lengths[values] >= d))
study <- function(y) {
  r <- radf(y)
  over <- r$bsadf > crit[seq_len(nrow(r$bsadf))]
  gate <- r$gsadf > cv$gsadf_cv[["95%"]]
  sapply(c("any length" = 1, "at least log(n)" = ceiling(log(n))), function(d) {
    hit <- apply(over, 2, runs, d = d)
    c("no gate (paper)" = mean(hit), "gate (exuber)" = mean(hit & gate))
  })
}
e <- matrix(rnorm(n * reps), n)
rw <- 20 + apply(e, 2, cumsum)
bub <- rw
for (t in 61:80) bub[t, ] <- 1.05 * bub[t - 1, ] + e[t, ]
bub[81:n, ] <- rep(bub[60, ], each = 20) + apply(e[81:n, ], 2, cumsum)
cat("Share of random walks dated:\n")
print(round(study(rw), 3))
cat("Share of bubble series dated:\n")
print(round(study(bub), 3))
