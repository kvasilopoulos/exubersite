---
title: "The core test and its critical values: replication"
blurb: "The recursive statistics of radf(), its Monte Carlo critical values, and the C++ simulation loops behind them."
order: 1
---
This page lists the checks behind `radf()` itself and behind the Monte Carlo critical values it is read against. A critical value is the threshold the statistic has to exceed before we call a series explosive. Every number below comes from a script at the bottom of the page, which you can run yourself. The papers are listed in the [bibliography](/replication/references).

## The recursive statistics

[radf_validation.R](#script-radf_validation) recomputes `adf`, `badf`, `sadf`, `bsadf` and `gsadf` by brute-force `lm()` regressions for lag 0 and lag 2. It also compares `bsadf` at lag 0 with `psymonitor::PSY()`, the code Phillips and Shi published. Both agree to 1e-14.

On the S&P 500 price-dividend ratio of Phillips, Shi and Yu (2015a, Table 8) the script gives GSADF = 4.207 against the published 4.21, and SADF = 3.443 against 3.30. Both bubble windows lie within two months of the published ones. The SADF window starts in 1871, so the gap most likely comes from the early part of this copy of the data.

## Monte Carlo critical values

[radf_mc_cv_validation.R](#script-radf_mc_cv_validation) reruns the finite-sample critical values of Phillips, Shi and Yu (2015a), Table 1 ($T = 100$ to $1600$) and Table 8 ($T = 1680$), with 2000 replications as in the paper. All 36 values agree within Monte Carlo error. The largest gap is 2.5 standard errors of the difference between two runs, and three of the 36 lie beyond two (run on 2026-12-19).

## The C++ simulation loops

Since exuber 2.1.0, `radf_mc_cv()`, `radf_wb_cv()` and `radf_wb_ps_cv()` draw their paths in exubercore's C++ loops, while the exact checks on the other pages test the R processes. [radf_sim_cpp_validation.R](#script-radf_sim_cpp_validation) compares the two with two-sample Kolmogorov-Smirnov tests on 2000 paths each for ADF, SADF and GSADF. It covers the Monte Carlo at lag 0 and lag 2, the wild bootstrap of Harvey et al. (2016) with each of its three multipliers on a series whose volatility triples, and the Phillips-Shi bootstrap at lag 0, at lag 2, with `tb` and with BIC lag choice. None of the 27 tests rejects at 5%, and the smallest p-value is 0.059.

## The intercept of the sieve bootstrap

[radf_sb_intercept_size.R](#script-radf_sb_intercept_size) measures the size of the panel GSADF test with sieve-bootstrap critical values, with and without the intercept of the sieve regression. Both versions run on the same seed, so they differ only by the intercept. This comparison led exuber 2.1.0 to restore the intercept. The [volatility replication page](/volatility/replication#sieve-bootstrap) gives the size of the four variants of the bootstrap.

## Tidy output

[tidy_validation.R](#script-tidy_validation) prints the statistics of a small two-series example together with the output of `tidy()` and `augment()`, so that the pyexuber port can be checked against it.
