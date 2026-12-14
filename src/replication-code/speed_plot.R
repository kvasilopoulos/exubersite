# Figure comparing exuber::radf() in R and Python (pyexuber), from the two
# tables written by speed_r.R and speed_py.py. Both use minw = 30, lag = 1 and
# a random walk of length n. The y axis is on a log scale. Run from the
# project root:
#   Rscript docs/replication/speed/speed_plot.R
suppressMessages({
  library(ggplot2)
})

dir <- file.path("docs", "replication", "speed")
tbl <- rbind(
  read.csv(file.path(dir, "speed-r.csv")),
  read.csv(file.path(dir, "speed-py.csv"))
)
# The two implementations in the colours of the exuber website (R in ink,
# Python in teal), each labelled at its right end instead of in a legend.
ends <- tbl[tbl$n == max(tbl$n), ]

p <- ggplot(tbl, aes(n, time_ms, colour = software)) +
  geom_line(linewidth = 0.8) +
  geom_point(size = 1.6) +
  geom_text(data = ends, aes(label = software), hjust = 0, nudge_x = 18, size = 3.8) +
  scale_colour_manual(values = c("#16181b", "#2f6468"), guide = "none") +
  scale_x_continuous(breaks = seq(100, 1000, 100), expand = expansion(mult = c(0.02, 0.3))) +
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
print(reshape(tbl, idvar = "n", timevar = "software", direction = "wide"), digits = 4)
