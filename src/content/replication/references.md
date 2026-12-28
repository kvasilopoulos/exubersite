---
title: "References, full bibliography"
blurb: "Full bibliography behind the replication record, organised by methodological family."
order: 11
---
This file lists every paper the project has touched, organized to match the
family files (`volatility-robustness.md`, `dating-and-root-inference.md` and
so on, see `README.md`). Those files hold the per-item detail, the formulas
and the exact-number verification, and this file is the index.

The "Status" column says what exuber does with each paper:

- **Implemented**: the method is in exuber, under the function named.
- **Simulation DGP**: exuber uses the paper's data-generating process in a simulator, not its test.
- **Evaluated, not implemented**: we read the paper and decided against adding it, for now.
- **Background** and **Guidance**: theory, reviews and applied advice that no single function implements.
- **Out of scope**: the paper answers a different question from the one exuber tests.


## Foundational (pre-existing in exuber)

| Citation | Status |
|---|---|
| Phillips, P.C.B., Wu, Y. & Yu, J. (2011). "Explosive Behavior in the 1990s Nasdaq: When Did Exuberance Escalate Asset Values?" *International Economic Review*, 52(1), 201-226. Working paper: Cowles Foundation DP 1699. | Implemented: `radf()` (`sadf`, `badf`) |
| Phillips, P.C.B., Shi, S. & Yu, J. (2015a). "Testing for Multiple Bubbles: Historical Episodes of Exuberance and Collapse in the S&P 500." *International Economic Review*, 56(4), 1043-1078. | Implemented: `radf()` (`gsadf`) |
| Phillips, P.C.B., Shi, S. & Yu, J. (2015b). "Testing for Multiple Bubbles: Limit Theory of Real-Time Detectors." *International Economic Review*, 56(4), 1079-1134. Working paper: Cowles Foundation DP 1915. | Implemented: `radf()` (`bsadf`), `datestamp()` |
| Pavlidis, E., Yusupova, A., Paya, I., Peel, D., Martínez-García, E., Mack, A. & Grossman, V. (2016). "Episodes of Exuberance in Housing Markets: In Search of the Smoking Gun." *J. Real Estate Finance and Economics*, 53(4), 419-449. `doi:10.1007/s11146-015-9531-2` | Implemented: `radf_sb_cv()`, `radf_sb_distr()` (panel sieve bootstrap) |

## Volatility robustness

| Citation | Status |
|---|---|
| Harvey, D.I., Leybourne, S.J. & Zu, Y. (2020). "Sign-based unit root tests for explosive financial bubbles in the presence of deterministically time-varying volatility." *Econometric Theory*, 36(1), 122-169. `doi:10.1017/S0266466619000057` | Implemented: `radf_sign()`, and `radf_sign_dm()` for level shifts |
| Kurozumi, E., Skrobotov, A. & Tsarev, A. (2024). "Time-Transformed Test for Bubbles under Non-stationary Volatility." *J. Financial Econometrics*. `doi:10.1093/jjfinec/nbae026` | Implemented: `radf_tt()` |
| Harvey, D.I., Leybourne, S.J. & Zu, Y. (2019). "Testing explosive bubbles with time-varying volatility." *Econometric Reviews*, 38(10), 1131-1151. | Implemented: `radf_sbz()` |
| Harvey, D.I., Leybourne, S.J., Taylor, A.M.R. & Zu, Y. (2024/2025). "A new heteroskedasticity-robust test for explosive bubbles." *JTSA*, 46(5), 846-866. `doi:10.1111/jtsa.12784` | Implemented: `radf_kp()` (with-intercept variant) |
| Hafner, C.M. (2020). "Testing for Bubbles in Cryptocurrencies with Time-Varying Volatility." *J. Financial Econometrics*, 18(2), 233-249. | Implemented: `radf_wb_cv(..., dist_skew = TRUE)` |
| Pedersen, T.Q. & Montes Schütte, E.C. (2020). "Testing for Explosive Bubbles in the Presence of Autocorrelated Innovations." *J. Empirical Finance*, 58, 207-225. | Implemented: `radf_sb_cv()` |
| Harvey, D.I., Leybourne, S.J., Sollis, R. & Taylor, A.M.R. (2016). "Tests for explosive financial bubbles in the presence of non-stationary volatility." *J. Empirical Finance*, 38(B), 548-574. `doi:10.1016/j.jempfin.2015.09.002` | Implemented: `radf_wb_cv()`, `radf_wb_distr()` |
| Phillips, P.C.B. & Shi, S. (2020). "Real time monitoring of asset markets: Bubbles and crises." In *Handbook of Statistics*, Vol. 42, 61-80. `doi:10.1016/bs.host.2018.12.002` | Implemented: `radf_wb_ps_cv()`, `radf_wb_ps_distr()` |
| Palm, F.C., Smeekes, S. & Urbain, J.-P. (2008). "Bootstrap Unit-Root Tests: Comparison and Extensions." *J. Time Series Analysis*, 29(2), 371-401. `doi:10.1111/j.1467-9892.2007.00565.x` | Background: sieve bootstrap design (residual- vs difference-based, deterministics) |
| Caravello, T.E., Psaradakis, Z. & Sola, M. (2023). "Rational bubbles: Too many to be true?" *J. Economic Dynamics and Control*, 151, 104666. `doi:10.1016/j.jedc.2023.104666` | Background: a drift that does not vanish makes the PSY critical values over-reject, and a bootstrap that keeps the estimated drift (their eq. 15) is consistent with and without a drift; supports the intercept in `radf_sb_cv()` |
| Chang, Y. & Park, J.Y. (2003). "A Sieve Bootstrap for the Test of a Unit Root." *J. Time Series Analysis*, 24(4), 379-400. `doi:10.1111/1467-9892.00312` | Background: the sieve bootstrap for unit root tests |
| Kurozumi, E. & Nishi, M. (2025). "Testing for a bubble with a stochastically varying explosive coefficient." *JTSA*, 46(5), 945-965. | Implemented: `ssu_test()`, `cusum_test()` |
| Sarkar, A. & Wells, M.T. (2026). "Is There an AI Bubble? Robust Date-Stamping for Periods of Exuberance." *Frontiers of Mathematical Finance* 10, 1–42. doi:10.3934/fmf.2026005. Preprint arXiv:2604.12062. Theory: Sarkar & Wells, "Double Local-to-Unity," arXiv:2512.06823. | Implemented, experimental: `datestamp(option = "svadf")` |
| Monschang, V. & Wilfling, B. (2021). "Sup-ADF-style bubble-detection methods under test." *Empirical Economics*, 61, 145-172. `doi:10.1007/s00181-020-01859-7` | Simulation DGP: `sim_vol_garch()` (TGARCH with leverage) and `sim_blan(type = "rotermann_wilfling")`, see [simulation-dgps.md](/replication/simulation-dgps#12-tgarch11-with-leverage-effect) |

## Dating and root inference

| Citation | Status |
|---|---|
| Harvey, D.I., Leybourne, S.J. & Sollis, R. (2017). "Improving the accuracy of asset price bubble start and end date estimators." *J. Empirical Finance*, 40, 121-138. `doi:10.1016/j.jempfin.2016.11.001` | Implemented: `dating_hls()` |
| Harvey, D.I., Leybourne, S.J. & Whitehouse, E.J. (2020). "Date-stamping multiple bubble regimes." *J. Empirical Finance*, 58, 226-246. `doi:10.1016/j.jempfin.2020.06.004` | Implemented: `dating_hlw()` |
| Pang, T., Du, L. & Chong, T.T.L. (2021). "Estimating multiple breaks in nonstationary autoregressive models." *J. Econometrics*, 221(1), 277-311. | Implemented: `dating_pdc()` |
| Kurozumi, E. & Skrobotov, A. (2023). "On the asymptotic behavior of bubble date estimators." *JTSA*, 44(4), 359-373. | Implemented: `dating_pdc()` |
| Kurozumi, E. & Skrobotov, A. (2023). "Improving the accuracy of bubble date estimators under time-varying volatility." arXiv:2306.02977 (v2, October 2026). | Implemented: `dating_pdc(type = "wls")` |
| Kejriwal, M., Nguyen, L. & Perron, P. (2025). "An Improved Procedure for Retrospectively Dating the Emergence and Collapse of Bubbles." *JTSA*, 46(5). `doi:10.1111/jtsa.12810` | Implemented: `dating_knp()` |
| Kurozumi, E. & Skrobotov, A. (2025). "Confidence Sets for the Emergence, Collapse, and Recovery Dates of a Bubble." arXiv:2511.16172 | Evaluated, not implemented |
| Phillips, P. C. B., & Magdalinos, T. (2007). "Limit theory for moderate deviations from a unit root." *J. Econometrics*, 136(1), 115-130. Working paper: Cowles Foundation DP 1471 (July 2004). | Implemented: `rootstamp()` (Cauchy interval, Theorem 4.3) |
| Guo, G., Sun, Y. & Wang, S. (2019). "Testing for moderate explosiveness." *The Econometrics Journal*, 22(3), 279-303. | Implemented: `rootstamp()` (normal-t interval) |
| Phillips, P.C.B., Magdalinos, T. & Giraitis, L. (2010). "Smoothing local-to-moderate unit root theory." *J. Econometrics*, 158(2), 274-279. Working paper: Cowles Foundation DP 1659. | Background theory |
| Phillips, P.C.B. & Shi, S. (2014). "Financial Bubble Implosion." Working paper: Cowles Foundation DP 1967. Published as "Financial Bubble Implosion and Reverse Regression," *Econometric Theory*. | Implemented: `radf_recovery()` |

## Monitoring

| Citation | Status |
|---|---|
| Homm, U. & Breitung, J. (2012). "Testing for speculative bubbles in stock markets: a comparison of alternative methods." *J. Financial Econometrics*, 10(1), 198-231. `doi:10.1093/jjfinec/nbr009` | Implemented: `monitor_cusum()`, `monitor(boundary = "fluc")` |
| Astill, S., Harvey, D.I., Leybourne, S.J., Taylor, A.M.R. & Zu, Y. (2021/2023). "CUSUM-Based Monitoring for Explosive Episodes in Financial Data in the Presence of Time-Varying Volatility." *J. Financial Econometrics*, 21(1), 187-227. `doi:10.1093/jjfinec/nbab009` | Implemented: `monitor_cusum()` (CUSUMV) |
| Astill, S., Harvey, D.I., Leybourne, S.J., Sollis, R. & Taylor, A.M.R. (2018). "Real-Time Monitoring for Explosive Financial Bubbles." *JTSA*, 39, 863-891. | Implemented: `monitor()` |
| Whitehouse, E.J., Harvey, D.I. & Leybourne, S.J. (2025). "Real-time monitoring procedures for early detection of bubbles." *Intl J. Forecasting*, 41(3), 1260-1277. `doi:10.1016/j.ijforecast.2024.12.005` | Implemented: `monitor()` (decision rule and false-alarm rate) |
| Kurozumi, E. (2020). "Asymptotic properties of bubble monitoring tests." *Econometric Reviews*, 39(5), 510-538. `doi:10.1080/07474938.2019.1697086` | Implemented: `monitor(boundary = "kurozumi")` |
| Kurozumi, E. (2021). "Asymptotic Behavior of Delay Times of Bubble Monitoring Tests." *JTSA*, 42(3), 314-337. `doi:10.1111/jtsa.12569` | Evaluated, not implemented |
| Horváth, L. & Trapani, L. (2026). "Real-time monitoring with RCA models." *Econometric Theory*, 42, 514-547. Working paper arXiv:2312.11710. | Evaluated, not implemented |
| Astill, S., Taylor, A.M.R. & Zu, Y. (2026). "Covariate-augmented CUSUM bubble monitoring procedures." *Econometric Theory*, published online. doi:10.1017/S0266466626100383. Working paper: Essex Finance Centre WP 94. | Evaluated, not implemented. Its restatement of the CUSUM boundary is used by `monitor_cusum()` |
| Breitung, J. & Diegel, M. (2025). "Sequential Detector Statistics for Speculative Bubbles." *JTSA*, 46(5). | Implemented: `lbi_test()`, `monitor_lbi()` |

## Multivariate

| Citation | Status |
|---|---|
| Chen, Y., Phillips, P.C.B. & Shi, S. (2020/2023). "Common Bubble Detection in Large Dimensional Financial Systems." *J. Financial Econometrics*, 21(4), 989-1063. Working paper: Cowles Foundation DP 2251. | Implemented: `radf_common()` |
| Evripidou, A.C., Harvey, D.I., Leybourne, S.J. & Sollis, R. (2022). "Testing for Co-explosive Behaviour in Financial Time Series." *OBES*, 84(3), 624-650. `doi:10.1111/obes.12487` | Implemented: `cobubble_test()` |
| Phillips, P.C.B. & Yu, J. (2011). "Dating the Timeline of Financial Bubbles During the Subprime Crisis." *Quantitative Economics*, 2(3), 455-491. `doi:10.3982/QE82` | Evaluated, no new code needed |
| Greenaway-McGrevy, R. & Phillips, P.C.B. (2015/2016). "Hot Property in New Zealand: Empirical Evidence of Housing Bubbles in the Metropolitan Centres." *NZ Economic Papers*, 50(1), 88-113. Working paper: Cowles Foundation DP 2004. | Implemented: `contagion_reg()` |

## Open research directions

| Citation | Status |
|---|---|
| Skrobotov, A. (2023). "Testing for explosive bubbles: a review." *Dependence Modeling*, 11(1), 1-26. | Background: the review this project started from |

## Alternative paradigms

| Citation | Status |
|---|---|
| Wu, R., Shi, S. & Wu, J. (2025). "Quantile analysis for financial bubble detection and surveillance." *JTSA*, 46(5), 908-931. | Implemented: `quantile_test()`, `monitor_quantile()` |
| Blasques, F., Koopman, S.J., Mingoli, G. & Telg, S. (2025). "A Novel Test for the Presence of Local Explosive Dynamics." *JTSA*, 46(5), 966-980. `doi:10.1111/jtsa.70001` | Simulation DGP: `sim_mar()` |
| Gourieroux, C. & Jasiak, J. (2025). "A Stochastic Tree for Bubble Asset Modelling and Pricing." *JTSA*, 46(5), 932-944. | Simulation DGP: `sim_tree()` (the pricing model is out of scope) |
| Chan, J.C.C. & Santi, C. (2021). "Speculative Bubbles in Present-Value Models: A Bayesian Markov-Switching State Space Approach." *J. Economic Dynamics and Control*, 127, 104101. | Simulation DGP: `sim_msbubble()`, see [simulation-dgps.md](/replication/simulation-dgps#14-markov-switching-present-value-bubble) |
| Chen, H., Chen, L., Huang, D., Li, Y. & Zhang, Z. (2026). "Technology Fundamentals and False Bubble Detection: Evidence from Dot-Com and AI Episodes." arXiv:2604.25826. | Simulation DGP: `sim_falsebubble()`, see [simulation-dgps.md](/replication/simulation-dgps#15-deterministic-technology-adoption-false-bubble-null) |

## Practitioner guidance

| Citation | Status |
|---|---|
| Phillips, P.C.B., Shi, S. & Yu, J. (2014). "Specification Sensitivity in Right-Tailed Unit Root Testing for Explosive Behaviour." *OBES*, 76(3), 315-333. | Guidance |
| Phillips, P.C.B. & Shi, S. (2019). "Detecting Financial Collapse and Ballooning Sovereign Risk." *OBES*, 81(6), 1336-1361. Working paper: Cowles Foundation DP 2110. | Implemented: `radf_recovery()` |
| Basele, R.B., Phillips, P.C.B. & Shi, S. (2025). "Speculative Bubbles in the Recent AI Boom: Nasdaq and the Magnificent Seven." *JTSA*, 46(5). | Guidance: a worked example |

## Context / meta

- Harvey, D.I. & Leybourne, S.J. (2025). Guest editors' introduction, *JTSA* special issue "Recent Developments in Time-Series Methods for Detecting Bubbles and Crashes," 46(5). `doi:10.1111/jtsa.70003`. The issue collects most of the recent work this project draws on.
- Hu, Y. et al. (2023). "A review of Phillips-type right-tailed unit root bubble detection tests." *J. Economic Surveys*, 37(1), 141-158. This is a second review alongside Skrobotov (2023). It is not used as a source in this project.
