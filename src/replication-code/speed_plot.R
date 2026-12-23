# Figure comparing exuber::radf() in R and Python (pyexuber), from the two
# tables written by speed_r.R and speed_py.py. Both use minw = 30, lag = 1 and
# the same random walk. Each point is the median over the rounds. The script
# stops if the two languages return different statistics. The y axis is on a log
# scale. Run from the project root:
#   Rscript docs/replication/speed/speed_plot.R
suppressMessages({
  library(ggplot2)
})

dir <- file.path("docs", "replication", "speed")
r <- read.csv(file.path(dir, "speed-r.csv"))
py <- read.csv(file.path(dir, "speed-py.csv"))
stopifnot(
  identical(r[c("round", "n")], py[c("round", "n")]),
  identical(r[c("adf", "sadf", "gsadf")], py[c("adf", "sadf", "gsadf")])
)
rounds <- rbind(r, py)
tbl <- aggregate(time_ms ~ software + n, rounds, median)
# The two implementations in the colours of the exuber website (R in ink,
# Python in teal), each labelled at its right end instead of in a legend.
ends <- tbl[tbl$n == max(tbl$n), ]
# The lines end almost together, so one label goes above and one below.
ends$vjust <- ifelse(ends$time_ms == max(ends$time_ms), -0.4, 1.4)

p <- ggplot(tbl, aes(n, time_ms, colour = software)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.6) +
  geom_text(data = ends, aes(label = software, vjust = vjust), hjust = 0, nudge_x = 36, size = 3.8) +
  scale_colour_manual(values = c("#16181b", "#2f6468"), guide = "none") +
  scale_x_continuous(breaks = seq(0, 2000, 250), expand = expansion(mult = c(0.02, 0.3))) +
  scale_y_log10(labels = scales::label_comma()) +
  labs(x = "Sample size", y = "Milliseconds (log scale)") +
  theme_minimal(base_size = 13) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "#e8e5dd"),
    axis.text = element_text(colour = "#555a62"),
    axis.title = element_text(colour = "#555a62")
  )

out <- file.path(dir, "speed-r-vs-python.png")
ggsave(out, p, width = 8, height = 5.5, dpi = 120, bg = "white")
cat("written:", out, "\n")
cat("statistics identical in R and Python\n")
for (f in c("median", "min", "max")) {
  cat("\n", f, "over", max(rounds$round), "rounds, ms\n")
  print(tapply(rounds$time_ms, rounds[c("n", "software")], f), digits = 3)
}
