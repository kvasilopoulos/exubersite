---
title: "Parity, which method is implemented where"
blurb: "Which method is implemented in exubercore, exuber and pyexuber, and which are deferred or out of scope, one row per method."
order: 9
---
The table has one row per method and one column per implementation. We
keep it by hand, so update the row whenever you ship or port something (see
README.md). Function names are the ones used in that
implementation. A `-` means the method is not implemented there and not
planned, `deferred` means it is planned but not done (the notes column gives
the reason), and `n/a` means the method is out of scope for that layer by
design, since exubercore ships the statistic only (see `exubercore/CLAUDE.md`
§ Scope).

Last reconciled: 2026-10-06 (the quantile-monitoring bootstrap boundary was
added on 2026-10-06, the SSU/GSSU/CUSUM and KNP rows were updated on
2026-09-29, and the plotting row was added on 2026-12-14), against `exuber/NAMESPACE` (2.0.0 prep),
`pyexuber/src/exuber/__init__.py` (0.1.0 prep, after the five `port/*`
branches were merged) and exubercore v0.3.1. The remaining pyexuber gaps are
marked `deferred` or `-` below. Each gap gives its reason in the Notes column.

## Core statistic and workflow

| Method | Family file | exubercore | exuber | pyexuber | Notes |
|---|---|---|---|---|---|
| Recursive ADF/SADF/GSADF/BSADF statistic (PSY 2015) | - (foundational) | `radf()` | `radf()` (Rcpp glue) | `radf()` (pybind11 glue) | both bindings pin the same exubercore tag |
| Minimum window `psy_minw()`, Δ-series `psy_ds()` | - | n/a | `psy_minw()`, `psy_ds()` | `psy_minw()`, `psy_ds()` | |
| Monte Carlo critical values | - | `radf_mc()` (sim.hpp, v0.4.0) | `radf_mc_cv()`, `radf_mc_distr()` | `radf_mc_cv()`, `radf_mc_distr()` | |
| Precomputed MC critical values (shared store) | - | n/a | default `cv` via `R/crit-bucket.R` | `radf_crit()` | both read `exubercrit`'s store, lag 0–4, n ≤ 4000 |
| Wild bootstrap (HLST 2016) | - | `radf_wb()` (sim.hpp, v0.4.0) | `radf_wb_cv()`, `radf_wb_distr()` | `radf_wb_cv()`, `radf_wb_distr()` | |
| Wild bootstrap, Phillips–Shi variant | - | `radf_wb_ps()` (sim.hpp, v0.4.0) | `radf_wb_ps_cv()`, `radf_wb_ps_distr()` (`radf_wb_cv2()` aliases) | `radf_wb_ps_cv()`, `radf_wb_ps_distr()` | |
| Sieve bootstrap | [volatility-robustness.md](/replication/volatility-robustness) | `radf_sb()` (sim.hpp, v0.4.0) | `radf_sb_cv()`, `radf_sb_distr()` (`type = "aic"/"bic"` lag selection) | `radf_sb_cv()`, `radf_sb_distr()` | the pyexuber port exposed an off-by-one error in R's bootstrap DGP for `lag > 0`: `initmat[j, lag:1]` was one element short, and the default `lag=0` of `type="fixed"` hid it. We fixed it upstream in `exuber/R/radf_sb.R` (`initmat[j, (lag + 1):1]`, NEWS.md 2.0.0), and both implementations now agree |
| Date-stamping | - | n/a | `datestamp()` (+ `option = "svadf"`) | `datestamp()` (+ `option="svadf"`) | Python has one documented simplification (see the `datestamp.py` docstring). R's old `sig_lvl` bug is fixed in 2.0.0 (see NEWS), so the two now agree |
| Bubble DGP simulators (original set) | [simulation-dgps.md](/replication/simulation-dgps) | n/a | `sim_psy1/2()`, `sim_ps1/2()`, `sim_blan()`, `sim_evans()`, `sim_div()` | same seven | |
| Bubble DGP simulators (2026-08 extensions) | [simulation-dgps.md](/replication/simulation-dgps) | n/a | `sim_psy1()`/`sim_blan()` optional axes; `sim_coexplosive()`, `sim_common()`, `sim_falsebubble()`, `sim_fi()`, `sim_mar()`, `sim_msbubble()`, `sim_tree()`, `sim_vol_*()`, `sim_innov()` | same, in `exuber.sim` (extra R attributes via `return_*` flags; multi-series DGPs return 2-D arrays) | R's `sim_dgp1/2()` are defunct aliases of `sim_psy1/2()`, not ported |
| Tidy accessors (`summary`/`tidy`/`augment`/`diagnostics`) | - | n/a | yes | `tidy()`, `augment()`, `tidy_join()`, `augment_join()`, `summary()`, `diagnostics()` | no `index`/`data` columns in pyexuber's augment tables (`RadfResult` keeps neither) |
| Plotting (`autoplot()`) | - | n/a | an `autoplot()` method for every result class. For `radf()`: `display = "statistic"/"series"/"both"`, `shade()` with red rises and blue falls and the colored statistic inside each episode (`col`, `col_negative`), `shade_exceedance()` and `labs`. For `datestamp()`: `style = "range"/"bar"/"heatmap"/"original"` and `labs`. `theme_exuber()` and `scale_exuber_manual()` | `autoplot()` (`display`, `shade="bands"/"exceedance"/None`, `highlight`, `col`, `col_negative`, `labs`) and `autoplot_datestamp()` (`style`), with matplotlib | ported 2026-12-14 for the `radf()` and `datestamp()` plots, with the same colors and defaults. Three differences remain. `RadfResult` keeps no series, so the direction of an episode, `display="series"` and `"both"` and a date axis need `data=`, and without it every episode is drawn as a rise. pyexuber's `datestamp()` has no panel case, so the plots date a panel from its statistic and critical value themselves. Those episodes match R's. The `autoplot()` methods of the other result classes and the theme and scale helpers are not ported (matplotlib styles cover the last two) |

## Volatility-robust tests

| Method | Family file | exubercore | exuber | pyexuber | Notes |
|---|---|---|---|---|---|
| STADF/GSTADF, time-transformed | [volatility-robustness.md](/replication/volatility-robustness) | `radf_gls()`, `radf_gls_mc(transform = 0)` (v0.5.0) | `radf_tt()`, `radf_tt_cv()` | `radf_tt()`, `radf_tt_cv()` | |
| Kernel-purge heteroskedasticity test | [volatility-robustness.md](/replication/volatility-robustness) | n/a | `radf_kp()` | `radf_kp()` | |
| SBZ (WLS + kernel volatility), union | [volatility-robustness.md](/replication/volatility-robustness) | n/a | `radf_sbz()`, `radf_sbz_cv()`, `radf_sbz_union()` | `radf_sbz()`, `radf_sbz_cv()`, `radf_sbz_union()` | |
| Hafner skew-corrected wild bootstrap | [volatility-robustness.md](/replication/volatility-robustness) | `radf_wb(dist = 2)` (sim.hpp, v0.4.0) | `radf_wb_cv(dist_skew = TRUE)` | `radf_wb_cv(dist_skew=True)` | |
| Sign-based sGSADF, + demeaned/level-shift variant | [volatility-robustness.md](/replication/volatility-robustness) | `radf_gls()`, `radf_gls_mc(transform = 1, 2)` (v0.5.0) | `radf_sign()`, `radf_sign_cv()`, `radf_sign_dm()`, `radf_sign_dm_cv()` | `radf_sign()`, `radf_sign_cv()`, `radf_sign_dm()`, `radf_sign_dm_cv()` | |
| Stochastic explosive-coefficient SSU/GSSU + UR/GUR union | [volatility-robustness.md](/replication/volatility-robustness) | n/a | `ssu_test(type = "gssu", union = TRUE)` | `ssu_test(type="gssu", union=True)` | Table I critical values throughout. In Python the `radf()` side of the union needs `_core` |
| CUSUM-type tests (CS/GCS/CSSQ/GCSSQ) | [volatility-robustness.md](/replication/volatility-robustness) | n/a | `cusum_test()` | `cusum_test()` | not re-exported from `exuber/__init__.py`, which is also true of the other Python ports in this section |
| SV-ADF asymmetric-threshold dating | [volatility-robustness.md](/replication/volatility-robustness) | n/a | `datestamp(option = "svadf")` | `datestamp(option="svadf")` | |

## Dating and root inference

| Method | Family file | exubercore | exuber | pyexuber | Notes |
|---|---|---|---|---|---|
| Explosive-root CI (normal-t, Cauchy), per-episode | [dating-and-root-inference.md](/replication/dating-and-root-inference) | n/a | `rootstamp()` | `rootstamp()`, `rootstamp_episodes()` | |
| PDC/KS sequential dating, + WLS variant | [dating-and-root-inference.md](/replication/dating-and-root-inference) | n/a | `dating_pdc()` | `dating_pdc()` | |
| HLS SSR/BIC dating | [dating-and-root-inference.md](/replication/dating-and-root-inference) | n/a | `dating_hls()` | `dating_hls()` | |
| HLW multi-bubble dating, with run-joining | [dating-and-root-inference.md](/replication/dating-and-root-inference) | n/a | `dating_hlw(join = )` | `dating_hlw(join=)` | |
| KNP bias-corrected dating, + multi-bubble DP | [dating-and-root-inference.md](/replication/dating-and-root-inference) | n/a | `dating_knp(breaks = )` | `dating_knp(breaks=)` | number of breaks taken as given, as in the paper |
| Reverse-regression recovery dating | [dating-and-root-inference.md](/replication/dating-and-root-inference) | `radf_mc()` (the reverse null is the forward one) | `radf_recovery()`, `radf_recovery_cv()` | `radf_recovery()`, `radf_recovery_cv()` | same in both: reverse-GSADF gate and `min_duration` (2026-12-03). The `f_c` bias of the literal rule, `min_duration = 0`, is documented in the family file |

## Monitoring

| Method | Family file | exubercore | exuber | pyexuber | Notes |
|---|---|---|---|---|---|
| Training/monitoring split, Family A; PS bootstrap, Kurozumi + FLUC boundaries | [monitoring.md](/replication/monitoring) | n/a | `monitor()` (`boundary = "kurozumi"/"fluc"`) | `monitor()` (`boundary="bootstrap"/"kurozumi"/"fluc"`; default `"kurozumi"`, R defaults to `"bootstrap"`) | |
| CUSUM / CUSUMV, finite-sample boundary | [monitoring.md](/replication/monitoring) | n/a | `monitor_cusum()` | `monitor_cusum()` | |
| LBI static test + sequential mCUSUM/wCUSUM | [monitoring.md](/replication/monitoring) | n/a | `lbi_test()`, `monitor_lbi()` | `lbi_test()`, `monitor_lbi()` | |
| Quantile global test + QPWY/QPSY monitoring | [alternative-paradigms.md](/replication/alternative-paradigms) | n/a | `quantile_test()`, `monitor_quantile(type = "qpwy"/"qpsy", boundary = "asymptotic"/"bootstrap")` | `quantile_test()`, `monitor_quantile(type=, boundary=)` (from-scratch IRLS QR solver, no new dependency) | Both have the asymptotic boundary and the bootstrap boundary of the paper's Algorithm 1. The asymptotic boundary is oversized away from the median (QPSY badly), and the bootstrap boundary removes most of that. In Python the bootstrap with QPSY is slow, because the IRLS solver is slower than `quantreg` |

## Multivariate

| Method | Family file | exubercore | exuber | pyexuber | Notes |
|---|---|---|---|---|---|
| Common bubble (PCA + PSY) | [multivariate.md](/replication/multivariate) | n/a | `radf_common()`, `radf_common_cv()` | `radf_common()`, `radf_common_cv()` | |
| Co-bubble test | [multivariate.md](/replication/multivariate) | n/a | `cobubble_test()` | `cobubble_test()` | |
| Contagion regression (min-viable subset) | [multivariate.md](/replication/multivariate) | n/a | `contagion_reg()` | `contagion_reg()` | |
