# Replication script for radf(): the recursive ADF statistics of Phillips, Wu
# & Yu (2011) and Phillips, Shi & Yu (2015a,b)
# =========================================================================
#
# radf() returns five statistics. adf is the ADF t-statistic on the full
# sample. badf is the forward recursive sequence (window start fixed at the
# first observation, end point moving forward) and sadf is its supremum
# (PWY 2011). bsadf is the backward sup ADF sequence (for each end point, the
# largest ADF statistic over every admissible window start) and gsadf is its
# supremum (PSY 2015a,b).
#
# The script makes three checks.
#
# 1. Formula check. Every statistic is recomputed by brute force with lm()
#    on a simulated series, for lag 0 and lag 2. exuber's minw counts
#    regression rows. Row t of the design regresses dy_t on a constant,
#    y_{t-1} and dy_{t-1}, ..., dy_{t-lag}, and a window is a run of at least
#    minw consecutive rows. With lags, a window that starts late borrows its
#    lagged differences from before its first row.
# 2. Cross-implementation check. With lag 0, the bsadf sequence equals
#    psymonitor::PSY(), the R code that Phillips & Shi (2020) published with
#    their chapter. psymonitor counts observations, so its swindow0 is
#    minw + 1. With lags the two packages differ by design: psymonitor drops
#    the first lag observations of every window and takes the lags from inside
#    it, so we compare only at lag 0.
# 3. Published numbers. Table 8 of PSY (2015a) reports SADF = 3.30 and
#    GSADF = 4.21 for the monthly S&P 500 price-dividend ratio, January 1871
#    to December 2010 (T = 1680, minimum window 90, lag 0), from the windows
#    1871M01-2000M07 and 1976M04-1999M06. We use the copy of these data
#    shipped as MultipleBubbles::sp_data (first 1680 observations).
#
# Our results (R 4.6.1, Windows)
# ------------------------------
#   Formula checks: every maximum absolute difference is below 1e-14.
#   psymonitor::PSY() against bsadf (lag 0): maximum difference 1e-15.
#   S&P 500: GSADF = 4.207 (paper 4.21), window 1976M02-1999M07 (paper
#   1976M04-1999M06). SADF = 3.443 (paper 3.30), window 1871M01-2000M08
#   (paper 1871M01-2000M07).
#
# GSADF matches the paper to the two decimals printed, and the windows agree
# to within two months. The SADF statistic is 0.14 higher than published.
# The SADF window starts in 1871 and the GSADF window in 1976, so the likely
# cause is a difference in the early part of the data between the vintage PSY
# used and the copy in MultipleBubbles. That copy has 1683 observations
# although its help page describes 1871M01-2010M12 (1680), and Shiller's
# long-run series have been revised since 2011. We have not been able to check
# this against the original file. The formula checks above show that the
# statistic itself is computed correctly.
#
# Running it
# ----------
#   Rscript docs/replication/core-workflow/radf_validation.R
# from the exuber-project root. Needs the psymonitor and MultipleBubbles
# packages (CRAN). Takes about a minute, most of it in psymonitor's R loops.

Sys.setenv(NOT_CRAN = "true")
options(exuber.parallel = FALSE, exuber.show_progress = FALSE)
devtools::load_all("exuber", quiet = TRUE)

# Brute-force recursive ADF on exuber's design ---------------------------------

design <- function(y, lag) {
  dy <- diff(y)
  t <- (lag + 2):length(y) # time index of each regression row
  X <- cbind(1, y[t - 1])
  if (lag > 0) {
    X <- cbind(X, sapply(1:lag, function(j) dy[t - 1 - j]))
  }
  list(dy = dy[t - 1], X = X)
}

tstat <- function(d, rows) {
  fit <- lm(d$dy[rows] ~ d$X[rows, ] - 1)
  summary(fit)$coefficients[2, 3]
}

brute_radf <- function(y, minw, lag) {
  d <- design(y, lag)
  nr <- length(d$dy)
  ends <- minw:nr
  badf <- sapply(ends, function(e) tstat(d, 1:e))
  bsadf <- sapply(ends, function(e) {
    max(sapply(1:(e - minw + 1), function(s) tstat(d, s:e)))
  })
  list(
    adf = tstat(d, 1:nr),
    badf = badf,
    sadf = max(badf),
    bsadf = bsadf,
    gsadf = max(bsadf)
  )
}

cat("=== 1. Formula check against brute-force lm() ===\n")
set.seed(2015)
y <- cumsum(rnorm(80))
for (lag in c(0, 2)) {
  r <- radf(y, minw = 20, lag = lag)
  b <- brute_radf(y, minw = 20, lag = lag)
  diffs <- c(
    adf = abs(r$adf - b$adf),
    badf = max(abs(r$badf - b$badf)),
    sadf = abs(r$sadf - b$sadf),
    bsadf = max(abs(r$bsadf - b$bsadf)),
    gsadf = abs(r$gsadf - b$gsadf)
  )
  cat(sprintf("lag = %d, max |radf - lm|:\n", lag))
  print(signif(diffs, 3))
}

cat("\n=== 2. bsadf against psymonitor::PSY() (lag 0) ===\n")
ps <- psymonitor::PSY(y, swindow0 = 21, IC = 0, adflag = 0)
r0 <- radf(y, minw = 20, lag = 0)
cat("lengths (radf, psymonitor):", length(r0$bsadf), length(ps), "\n")
cat("max |radf bsadf - PSY|:", signif(max(abs(r0$bsadf - ps)), 3), "\n")

cat("\n=== 3. PSY (2015a) Table 8: S&P 500 price-dividend ratio ===\n")
sp <- get(data("sp_data", package = "MultipleBubbles", envir = environment()))
sp <- sp[1:1680] # 1871M01-2010M12
minw <- psy_minw(1680)
ym <- function(i) sprintf("%dM%02d", 1871 + (i - 1) %/% 12, (i - 1) %% 12 + 1)
rs <- radf(sp, minw = minw, lag = 0)

# badf[k] uses observations 1..(minw + k), so its window ends at minw + k.
k_sadf <- which.max(rs$badf)
k_gsadf <- which.max(rs$bsadf)
end_g <- minw + k_gsadf
# start of the GSADF window: the r1 that attains bsadf at end_g
d <- design(sp, 0)
starts <- 1:(end_g - 1 - minw + 1)
tg <- sapply(starts, function(s) tstat(d, s:(end_g - 1)))
start_g <- starts[which.max(tg)] # row s regresses dy at obs s + 1 on y at obs s

cat("minimum window:", minw, "rows\n")
cat(sprintf(
  "SADF  = %.3f (paper 3.30), window %s-%s (paper 1871M01-2000M07)\n",
  rs$sadf, ym(1), ym(minw + k_sadf)
))
cat(sprintf(
  "GSADF = %.3f (paper 4.21), window %s-%s (paper 1976M04-1999M06)\n",
  rs$gsadf, ym(start_g), ym(end_g)
))
cat(sprintf(
  "GSADF brute-force recheck of that window: %.3f\n",
  max(tg)
))
