---
title: "Multivariate bubble tests"
blurb: "Test whether two series bubble together, and whether a bubble in one spills into another."
group: "Beyond PSY"
order: 6
family: "multivariate"
---
<div class="lang-tabs">

``` r
library(exuber)
```

``` python
import exuber
from exuber.sim import sim_coexplosive, sim_psy1, sim_psy2
```

</div>

## Two different questions about two series

Both functions look at a pair of series that each contain, or might contain, an explosive episode. They ask different questions.

- `cobubble_test()` (Evripidou, Harvey, Leybourne & Sollis 2022) is a formal hypothesis test of whether the explosive episodes of `y` and `x` are the same episode, that is, whether `y_t - alpha - beta * x_{t-i}` is stationary for some lag or lead `i`. It is a KPSS-type test whose null hypothesis is co-explosivity (a stationary residual). Rejecting the null therefore means that the bubbles in the two series do not come from the same underlying process.
- `contagion_reg()` (Greenaway-McGrevy & Phillips 2016) does no formal inference. It estimates a time-varying contagion coefficient `delta_2(r)` with a Nadaraya-Watson kernel regression. At each point `r` in the sample, the coefficient measures how strongly the fixed-window AR(1) coefficient of a "peripheral" series `y` moves with the coefficient of a "core" series.

Neither function returns the `radf_obj` class (see [the results and tidying page](/guide/results)).

## `cobubble_test()`: are these the same bubble?

`sim_coexplosive()` implements the data generating process of Evripidou et al.: `y` is a linear function of an explosive `x` plus noise. The pair is co-explosive, so a correct test should not reject:

<div class="lang-tabs">

``` r
xy <- sim_coexplosive(n = 100, seed = 123)
res <- cobubble_test(xy$y, xy$x, nboot = 199, seed = 1)
res
#> 
#> ── cobubble_test (lag = 0, nboot = 199) ────────────────────────────────────────
#> 
#> S = 0.2364, cv(95%) = 0.4048, p-value = 0.1508
#> Co-explosivity not rejected at the 5% level.
```

``` python
xy = sim_coexplosive(n=100, seed=123)  # columns [x, y]
x, y = xy[:, 0], xy[:, 1]
res = exuber.cobubble_test(y, x, nboot=199, seed=1)
res
#> CobubbleTestResult(S=0.04328509509981658, lag=0, cv=0.16868900371791903, p_value=0.8592964824120602, reject=False, sig_lvl=95, nboot=199)
```

</div>

``` r
autoplot(res)
```

![plot of chunk cobubble-plot](/guide-figs/co-explosivity-cobubble-plot-1.svg)

For contrast, `sim_data$psy1` and `sim_data$psy2` are simulated independently, so by construction they share no bubble process:

<div class="lang-tabs">

``` r
cobubble_test(sim_data$psy1, sim_data$psy2, nboot = 199, seed = 1)
#> 
#> ── cobubble_test (lag = -2, nboot = 199) ───────────────────────────────────────
#> 
#> S = 1.533, cv(95%) = 0.2998, p-value = 0
#> Co-explosivity rejected at the 5% level.
```

``` python
psy1, psy2 = sim_psy1(100, seed=1), sim_psy2(100, seed=2)  # pyexuber has no sim_data; simulate the pair
exuber.cobubble_test(psy1, psy2, nboot=199, seed=1)
#> CobubbleTestResult(S=1.63141506533262, lag=-1, cv=0.2886661266581067, p_value=0.0, reject=True, sig_lvl=95, nboot=199)
```

</div>

``` r
autoplot(cobubble_test(sim_data$psy1, sim_data$psy2, nboot = 199, seed = 1))
```

![plot of chunk cobubble-indep-plot](/guide-figs/co-explosivity-cobubble-indep-plot-1.svg)

Here `S` clearly exceeds its wild-bootstrap critical value, which is robust to heteroskedasticity, and co-explosivity is rejected, as it should be.

## `contagion_reg()`: how strongly do they co-move, and when?

For the co-explosive pair, the AR(1) coefficient of `y` follows that of `x` almost one for one throughout the sample:

<div class="lang-tabs">

``` r
cr <- contagion_reg(xy$y, xy$x, d = 0)
cr
#> 
#> ── contagion_reg (n = 100, S = 33, d = 0, h = 0.6567) ──────────────────────────
#> 
#> delta_2(r) range: [0.948, 0.965]
```

``` python
cr = exuber.contagion_reg(y, x, d=0)
print(f"n = {cr.n}, S = {cr.S}, d = {cr.d}, h = {cr.h:.4f}")
print(f"delta_2(r) range: [{cr.delta2.min():.3f}, {cr.delta2.max():.3f}]")
#> n = 100, S = 33, d = 0, h = 0.2839
#> delta_2(r) range: [0.774, 0.847]
```

</div>

`cr$delta2` holds the whole estimated path over `cr$r_grid`, while `print()` shows only its range. `autoplot()` draws the path together with the rolling AR(1) coefficients it is built from. The dotted line at 1 marks a unit root in the top panel and one-for-one transmission in the bottom panel:

``` r
autoplot(cr)
```

![plot of chunk contagion-plot](/guide-figs/co-explosivity-contagion-plot-1.svg)

For contrast, the two independent `sim_data` series give a coefficient path that stays far below one:

<div class="lang-tabs">

``` r
cr_null <- contagion_reg(sim_data$psy1, sim_data$psy2, d = 0)
range(cr_null$delta2)
#> [1] 0.1628972 0.1823787
range(cr$delta2)
#> [1] 0.9476613 0.9652861
```

``` python
cr_null = exuber.contagion_reg(psy1, psy2, d=0)
print(f"[{cr_null.delta2.min():.3f}, {cr_null.delta2.max():.3f}]")
print(f"[{cr.delta2.min():.3f}, {cr.delta2.max():.3f}]")
#> [-0.050, 0.305]
#> [0.774, 0.847]
```

</div>

``` r
autoplot(cr_null)
```

![plot of chunk contagion-null-plot](/guide-figs/co-explosivity-contagion-null-plot-1.svg)

## Which to reach for

- If you want a yes or no answer, with a critical value, to the question of whether two series share the same explosive episode, use `cobubble_test()`.
- If you want to see how the comovement between the AR coefficients of two series changes over the sample, for example to watch contagion build up before a joint collapse, and you do not need a formal test, use `contagion_reg()`.
