# False alarms, detection and delay of three LBI monitoring rules of Breitung &
# Diegel (2025), at the 5% level:
#   mCUSUM       flat weights, constant boundary 1.95 (monitor_lbi(c_bar = 0))
#   c = 2 const  weights with c = 2, constant boundary 1.95, which the authors
#                use for a retrospective test (monitor_lbi(c_bar = 2, boundary = "constant"))
#   wCUSUM mon.  weights with c = 2.1 and a boundary proportional to the
#                weights, 1.25 * exp(c (r - 1)) * sqrt(2 c / (1 - exp(-2 c))),
#                their rule for monitoring (Section 4.2), the default of monitor_lbi()
# n = 200, training window 100, 5000 series per design. Run from the root:
#   Rscript docs/replication/monitoring/radf_lbi_weight_validation.R
suppressMessages(devtools::load_all("exuber", quiet = TRUE))
set.seed(1)
reps <- 5000
e <- matrix(rnorm(200 * reps), 200)
path <- function(start, rho = 1.03) {
  y <- apply(e, 2, cumsum)
  if (is.finite(start)) for (t in start:200) y[t, ] <- rho * y[t - 1, ] + e[t, ]
  y
}
alarms <- function(y) {
  list(
    "mCUSUM" = monitor_lbi(y, r_star = 100, c_bar = 0)$alarm - 100,
    "c = 2 const" = monitor_lbi(y, r_star = 100, c_bar = 2, boundary = "constant")$alarm - 100,
    "wCUSUM mon." = monitor_lbi(y, r_star = 100)$alarm - 100
  )
}
starts <- c(none = Inf, t110 = 110, t130 = 130, t150 = 150, t170 = 170)
res <- lapply(starts, function(s) alarms(path(s)))
show <- function(title, f) {
  cat("\n", title, "\n", sep = "")
  print(round(mapply(function(a, s) sapply(a, f, s = s - 100), res, starts), 3))
}
show("Share with an alarm by t = 200 (none: false alarms)", function(a, s) mean(!is.na(a)))
res <- res[-1]
starts <- starts[-1]
show("Share with an alarm before the bubble starts", function(a, s) mean(!is.na(a) & a < s))
show("Share with an alarm in the first 20 periods of the bubble", function(a, s) mean(a %in% s:(s + 19)))
show("Median delay in periods, given an alarm in the bubble", function(a, s) median(a[which(a >= s)] - s))
