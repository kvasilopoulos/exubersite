"""Which ADF statistic do the SV-ADF thresholds of Sarkar & Wells (2026) fit?

The paper sets its origination threshold log(n)/10 for the coefficient
statistic n * (rho_hat - 1) (Remark 4.4 and Table 6). exuber's
datestamp(option="svadf") compares the t-statistic with it. This script gives,
on random walks with constant volatility, the upper quantiles of both
statistics at the last observation and how often each passes the threshold.
Needs only numpy, and takes a few seconds.

    python docs/replication/volatility-robustness/svadf_statistic_validation.py
"""

import numpy as np

REPS = 20_000

rng = np.random.default_rng(1)
print("n     90% coef  90% t  threshold  P(coef > thr)  P(t > thr)")
for n in (100, 500):
    e = rng.standard_normal((REPS, n))
    y = np.cumsum(e, axis=1)
    x, d = y[:, :-1], e[:, 1:]
    xc = x - x.mean(axis=1, keepdims=True)
    dc = d - d.mean(axis=1, keepdims=True)
    sxx = (xc**2).sum(axis=1)
    b = (xc * dc).sum(axis=1) / sxx
    s2 = ((dc - b[:, None] * xc) ** 2).sum(axis=1) / (n - 3)
    coef, t, thr = (n - 1) * b, b / np.sqrt(s2 / sxx), np.log(n) / 10
    print(f"{n:<5} {np.quantile(coef, 0.9):8.2f} {np.quantile(t, 0.9):6.2f} {thr:10.2f}"
          f" {np.mean(coef > thr):14.3f} {np.mean(t > thr):11.3f}")
