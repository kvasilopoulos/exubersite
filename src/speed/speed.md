---
title: "Speed"
blurb: "How long radf() takes next to other software and in R and Python, and how the timings were made."
order: 8
---
This page reports how long `radf()` takes. The first comparison puts exuber next to the other software that computes the same recursive tests. The second compares the R and the Python implementation of exuber on identical settings. The last section describes how each number was measured.

## exuber against other software

The figure reproduces the comparison in Section 4 of Vasilopoulos, Pavlidis and Martinez-Garcia (2022, *Journal of Statistical Software*). It covers the R packages MultipleBubbles and psymonitor, EViews (`rtadf`), MATLAB (`PSY.m`) and Stata, together with exuber as it was benchmarked in the paper (0.4.1) and the current version. Each point is the median time of one run on a random walk of length `n`. The vertical axis is on a log scale.

![Elapsed time of radf() and of the alternative software, by sample size](/speed/benchmark-plot-1.png)

| Software | Time at n = 1000 | Timed for |
|---|---|---|
| exuber 2.0.0 | 0.036 s | this page, 2026 |
| exuber 0.4.1 | 0.77 s | the paper |
| MATLAB (`PSY.m`) | 10.7 s | the paper |
| Stata (`radf`) | 20.8 s | the paper |
| psymonitor | 59.2 s | the paper |
| MultipleBubbles | 102.4 s | the paper |
| EViews (`rtadf`) | 1,496 s (25 minutes) | the paper |

Among the rows timed for the paper, exuber 0.4.1 is about 14 times faster than the next program, the MATLAB code. exuber 2.0.0 was timed later, in 2026.

## R and Python

The R package and pyexuber call the same C++ core (exubercore v0.3.1), so the statistic costs about the same in either language. We timed the current releases, exuber 2.0.0 and pyexuber 0.2.0, on the same series with identical settings. The ADF, SADF and GSADF statistics of the two agree in every digit at all 22 sample sizes.

![Elapsed time of radf() in R and in Python, by sample size](/speed/speed-r-vs-python.png)

| n | exuber 2.0.0 (R), ms | pyexuber 0.2.0 (Python), ms |
|---|---|---|
| 100 | 0.5 | 0.3 |
| 200 | 1.2 | 1.2 |
| 300 | 2.4 | 2.7 |
| 400 | 4.4 | 5.3 |
| 500 | 6.4 | 8.2 |
| 600 | 9.2 | 11.7 |
| 700 | 12.8 | 17.6 |
| 800 | 18.8 | 21.7 |
| 900 | 22.6 | 27.1 |
| 1,000 | 31.0 | 33.0 |
| 1,250 | 50.6 | 51.5 |
| 1,500 | 71.1 | 76.6 |
| 2,000 | 134 | 139 |

The two are close at every size. Python is quicker at `n = 100`, where the overhead of the call is a larger share of the time, and the two are level around `n = 200`. From `n = 300` to `n = 1000` Python takes between 6% and 37% longer than R, and beyond that the gap is 8% or less. The difference that matters for users is outside `radf()`. The Monte Carlo and bootstrap critical values repeat the call many times, and there the setup of the loop and the number of parallel workers decide the time, whichever language you use.

## How the timings were made

### The task

Every program computes the GSADF test on one series. The test fits an ADF regression on every window of at least 30 observations, which at `n = 1000` makes about 470,000 regressions. The series is a random walk with standard normal steps, the regression has a constant and one lag of the differenced series (`lag = 1`), and the sample size runs from 100 to 1000 in steps of 100. Critical values are not part of any timing.

### The algorithms

The programs differ in how they fit the regressions. The other software solves a new least-squares problem for each window, so the cost of one regression grows with the length of its window. `radf()` updates the previous window's solution when one observation is added. The matrix inversion lemma gives the updated inverse from the old one with a few multiplications, and the cost of one regression no longer depends on the length of the window. Section 4.1 of the paper derives the update. `radf()` is also compiled C++, while MultipleBubbles and psymonitor are loops in R.

### The runs from the paper

All series except exuber 2.0.0 are the archived runs from the paper. Each program ran 100 times per sample size, and we report the median. The R packages were timed with `microbenchmark` on the same series. MATLAB, EViews and Stata were timed with their own timers, and each program drew its random walks from its own generator. This does not affect the comparison, because the number of regressions does not depend on the values of the series.

Two details concern MultipleBubbles. Its function has no argument for the minimum window, so the paper timed a copy with that one line changed. It also always chooses the lag by an information criterion. With a maximum of one lag it fits two regressions per window where psymonitor fits one, which accounts for part of the distance between the two.

### The run of exuber 2.0.0

The exuber 2.0.0 series was timed in December 2026 from the installed release. Each point is the median of five block medians. A block has 300 calls below `n = 400`, where a call takes a few milliseconds or less and a single block is noisy, and 40 calls from there on. [benchmark-comparison.R](https://github.com/kvasilopoulos/exuber/blob/main/tools/benchmark-comparison.R) in the exuber repository makes this run and joins it to the archived ones.

### The R and Python runs

This comparison was run in December 2026 on the installed releases, with `minw = 30`, `lag = 1` and parallel computation switched off in R. Both languages time the same random walk, of which a sample of size `n` takes the first `n` values. The 22 sample sizes run from 100 to 1000 in steps of 50, followed by 1250, 1500 and 2000.

A round times every sample size once in one language and records the median of 5 to 150 calls, with fewer calls where a call takes longer. We ran six rounds in each language and alternated the language that went first, so that other load on the machine affects both. Each point is the median of the six rounds. Single rounds vary more than the medians: at `n = 1000` they range from 25 to 44 ms in R and from 31 to 36 ms in Python.

Three scripts produce the figure and the table: [speed_r.R](#script-speed_r) times the R package, `speed_py.py` times pyexuber, and [speed_plot.R](#script-speed_plot) checks that the statistics are the same and draws the figure from the two tables they write.
