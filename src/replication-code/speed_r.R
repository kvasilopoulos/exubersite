# Timing of exuber::radf() in R, one round: the median time per call at each
# sample size, with minw = 30 and lag = 1. The series are the first n values of
# the random walk in speed-series.csv, which speed_py.py times as well.
# speed_plot.R takes the median over the rounds, checks that the two languages
# return the same statistics and draws the figure.
#
# Time the installed package, not devtools::load_all(). A development load
# compiles without the optimisation flags of a release build and would
# understate the speed of R.
#
# Run six rounds from the project root and alternate the language that goes
# first, so that other load on the machine affects both (in bash):
#   for i in 1 3 5; do
#     Rscript docs/replication/speed/speed_r.R $i
#     python docs/replication/speed/speed_py.py $i
#     python docs/replication/speed/speed_py.py $((i + 1))
#     Rscript docs/replication/speed/speed_r.R $((i + 1))
#   done
# Round 1 starts a new speed-r.csv and later rounds add to it.
suppressMessages({
  library(exuber)
  library(microbenchmark)
})
options(exuber.show_progress = FALSE, exuber.parallel = FALSE)

round <- as.integer(commandArgs(TRUE)[1])
stopifnot(!is.na(round))
minw <- 30L
lag <- 1L
sample_size <- c(seq(100L, 1000L, by = 50L), 1250L, 1500L, 2000L)
dir <- file.path("docs", "replication", "speed")
walk <- read.csv(file.path(dir, "speed-series.csv"))$y

res <- do.call(rbind, lapply(sample_size, function(n) {
  rw <- walk[seq_len(n)]
  r <- radf(rw, minw = minw, lag = lag) # warm-up call
  times <- max(5, min(150, round(5e6 / n^2))) # fewer calls where one is slow
  t_ms <- median(microbenchmark(
    radf(rw, minw = minw, lag = lag),
    times = times
  )$time) / 1e6
  data.frame(
    software = paste0("exuber ", packageVersion("exuber"), " (R)"),
    round = round,
    n = n,
    time_ms = t_ms,
    adf = sprintf("%.17g", r$adf),
    sadf = sprintf("%.17g", r$sadf),
    gsadf = sprintf("%.17g", r$gsadf)
  )
}))

out <- file.path(dir, "speed-r.csv")
write.table(res, out,
  sep = ",", quote = FALSE, row.names = FALSE,
  col.names = round == 1L, append = round != 1L
)
cat("round", round, "written:", out, "\n")
