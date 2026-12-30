# Writes src/own-data.json: the output and the chart of "Your own series" on
# the Detect guide, which tests real US house prices. Run both scripts; this
# one writes the file and the Python one adds its output:
#
#   R_LIBS=<library with the released exuber> Rscript scripts/own_data.R
#   uv run --no-project --with "pyexuber[pandas]==0.2.0" python scripts/own_data.py
#
# Both states of the site show the file (scripts/build.mjs), so it sits outside
# src/data and comes from the released packages.
#
# public/data/us-house-prices.csv is the FHFA all-transactions house price index
# (USSTHPI on FRED) over the quarterly mean of the consumer price index
# (CPIAUCSL), 1975 Q1 = 100, downloaded on 2026-12-30. Both are works of the US
# government in the public domain. The CPI for October 2025 was not published,
# so that quarter is the mean of two months.
suppressMessages(library(exuber))
options(width = 72, cli.width = 72, cli.unicode = TRUE)

prices <- read.csv("public/data/us-house-prices.csv")
prices$date <- as.Date(prices$date)
rsim <- suppressMessages(radf(prices, lag = 1))
cv <- suppressMessages(exuber:::retrieve_crit(rsim)) # what summary(rsim) uses by default
ds <- as.data.frame(datestamp(rsim, cv, min_duration = 4)[[1]])
s <- summary(rsim, cv)[[1]]
gsadf <- s[s$stat == "gsadf", ]
year <- function(d) as.integer(format(as.Date(d), "%Y"))
quarter <- function(d) paste(year(d), quarters(as.Date(d)))
at <- function(d) match(as.Date(d), prices$date)
decades <- seq(1980, 2020, 10)

out <- list(
  exuber = as.character(packageVersion("exuber")),
  first = quarter(prices$date[nrow(prices) - nrow(rsim$bsadf) + 1]),
  gsadf = list(tstat = round(gsadf$tstat, 2), cv99 = round(gsadf$`99`, 2)),
  y = prices$price,
  bsadf = round(as.numeric(rsim$bsadf[, 1]), 3),
  cv95 = round(as.numeric(cv$bsadf_cv[, 2]), 3),
  episodes = lapply(seq_len(nrow(ds)), function(i) list(
    start = at(ds$Start[i]), end = at(ds$End[i]),
    from = quarter(ds$Start[i]), peak = quarter(ds$Peak[i]), to = quarter(ds$End[i]),
    label = paste0(year(ds$Start[i]), "–", year(ds$End[i]))
  )),
  ticks = lapply(decades, function(y) list(at = at(paste0(y, "-01-01")), label = as.character(y))),
  printed = list(
    summary = paste(capture.output(print(summary(rsim, cv))), collapse = "\n"),
    datestamp = paste(capture.output(print(datestamp(rsim, cv, min_duration = 4))), collapse = "\n")
  )
)
con <- file("src/own-data.json", open = "wb", encoding = "UTF-8")
writeLines(enc2utf8(jsonlite::toJSON(out, auto_unbox = TRUE, digits = NA, pretty = TRUE)), con, useBytes = TRUE)
close(con)
