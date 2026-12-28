"""SV-ADF dating (Sarkar & Wells 2026) with the t-statistic, which exuber used
first, and with the coefficient statistic tau * (rho_hat - 1), for which the
paper sets its thresholds.

Each series is dated once: origination at the first run above log(tau)/10 and
collapse at the first run below log(tau)/2 that starts log(n) periods or more
after the origination (eq. 12 and 13). "dated" is the share of series with an
episode. "in bubble" is the share whose origination falls between the true
start and the true end. The date errors are the medians of estimate minus truth
over those series, with a collapse that is never found counted at the end of
the sample. "early" is the share dated before the true start.

Needs only numpy, and takes under a minute.

    python docs/replication/volatility-robustness/svadf_dating_validation.py
"""

import numpy as np

REPS = 4000


def volatility(rng, n, stochastic):
    """1, or the persistent log-variance of the paper's setting (AR root .98)."""
    if not stochastic:
        return np.ones((REPS, n))
    h = np.zeros((REPS, n))
    eta = 0.2 * rng.standard_normal((REPS, n))
    for t in range(1, n):
        h[:, t] = 0.98 * h[:, t - 1] + eta[:, t]
    return np.exp(h / 2)


def simulate(rng, n, base, rho, start, end, crash, stochastic):
    e = rng.standard_normal((REPS, n)) * volatility(rng, n, stochastic)
    y = np.empty((REPS, n))
    y[:, 0] = base + e[:, 0]
    for t in range(1, n):
        prev = y[:, t - 1]
        if start <= t < end:
            prev = rho * prev
        elif t == end and crash:
            prev = y[:, start - 1]
        y[:, t] = prev + e[:, t]
    return y


def paths(y, minw):
    """Coefficient and t-statistic of every window [1, t], t = minw + 1, ..., n."""
    n = y.shape[1]
    y = y - y[:, :1]
    x, d = y[:, :-1], np.diff(y, axis=1)
    m = np.arange(1, n)
    sx, sd = np.cumsum(x, 1), np.cumsum(d, 1)
    sxx = np.cumsum(x * x, 1) - sx**2 / m
    sxd = np.cumsum(x * d, 1) - sx * sd / m
    sdd = np.cumsum(d * d, 1) - sd**2 / m
    keep = slice(minw - 1, None)
    m, sxx, sxd, sdd = m[keep], sxx[:, keep], sxd[:, keep], sdd[:, keep]
    b = sxd / sxx
    t = b / np.sqrt((sdd - b * sxd) / (m - 2) / sxx)
    return m, m * b, t


def first_run(flag, length):
    """Column of the first run of `length` True values in each row, -1 if none."""
    length = max(length, 1)
    c = np.cumsum(np.pad(flag, ((0, 0), (1, 0))), axis=1)
    full = c[:, length:] - c[:, :-length] == length
    return np.where(full.any(1), full.argmax(1), -1)


def date(stat, tau, n, duration):
    start = first_run(stat > np.log(tau) / 10, duration)
    col = np.arange(stat.shape[1])
    allowed = col >= start[:, None] + np.log(n)
    end = first_run((stat < np.log(tau) / 2) & allowed, duration)
    return start, np.where(end < 0, stat.shape[1], end)


def main():
    designs = [("random walk", None)]
    # The level at the start sets how strong the bubble is: a root of 1.02 at
    # a level of 20 adds 0.4 innovation standard deviations a period.
    for crash in (True, False):
        for base, rho in ((20, 1.02), (20, 1.05), (100, 1.05)):
            designs.append((f"{rho} at {base}{', crash' if crash else ''}", (base, rho, crash)))
    print(f"{'n':<4} {'volatility':<10} {'design':<20} {'min':>3} {'stat':<5}"
          f"{'dated':>7}{'in bubble':>11}{'early':>7}{'start err':>11}{'end err':>9}")
    for n in (100, 300):
        minw = int(np.floor(n * (0.01 + 1.8 / np.sqrt(n))))
        s, f = int(0.5 * n), int(0.5 * n) + 20
        for stochastic in (False, True):
            for name, bubble in designs:
                rng = np.random.default_rng(1)
                base, rho, crash = bubble or (0, 1.0, False)
                y = simulate(rng, n, base, rho, s, f, crash, stochastic)
                tau, coef, t = paths(y, minw)
                for duration in (0, round(np.log(n))):  # psy_ds(n)
                    for label, stat in (("t", t), ("coef", coef)):
                        a, b = date(stat, tau, n, duration)
                        hit = a >= 0
                        obs_a, obs_b = a + minw, b + minw
                        row = (f"{n:<4} {'stochastic' if stochastic else 'constant':<10} {name:<20}"
                               f" {duration:>3} {label:<5}{hit.mean():7.3f}")
                        if bubble:
                            good = hit & (obs_a >= s) & (obs_a < f)
                            row += (f"{good.mean():11.3f}{(hit & (obs_a < s)).mean():7.3f}"
                                    f"{np.median(obs_a[good] - s):11.0f}"
                                    f"{np.median(obs_b[good] - f):9.0f}")
                        print(row)


if __name__ == "__main__":
    main()
