"""Validation of pyexuber's monitor(..., boundary="fluc") (Homm & Breitung
2012's FLUC detector): the table lookup, the statistic and boundary of a
basic run, and the false-alarm rate.

Run standalone: uv run --project pyexuber python
docs/replication/monitoring/radf_monitor_fluc_boundary_validation.py

Reference values: Homm & Breitung (2012) Table 7(i), and, for the statistic,
the t-statistic of R's lm() without an intercept on the same series:
    z <- y - y[1]; d <- diff(z)
    summary(lm(d[1:(t - 1)] ~ z[1:(t - 1)] + 0))$coef[1, 3]   # t = 76..80
The boundary is sqrt(b + log(t / T*)), their eq. 31.
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "pyexuber" / "src"))

from exuber.monitor import _hb_fluc_q, monitor  # noqa: E402

from radf_monitor_kurozumi_boundary_validation import Y42  # noqa: E402


def main() -> None:
    print("=== 1. Table lookup sanity checks (Table 7(i)) ===")
    checks = [
        (95, 40, 2, 4.19),  # n_train snaps to 50
        (95, 100, 2, 4.50),
        (90, 20, 10, 4.12),
        (99, 100, 2, 7.76),
    ]
    for sig_lvl, n_train, k, expected in checks:
        q = _hb_fluc_q(sig_lvl, n_train, k)
        print(f"sig_lvl={sig_lvl}, n_train={n_train}, k={k} (expect {expected}): {q}")
        assert q == expected

    print("\n=== 2. Basic run, boundary='fluc' -- statistic against R's lm() ===")
    mon = monitor(Y42, r_star=0.5, minw=15, boundary="fluc", sig_lvl=95)
    assert mon.t_star == 40
    np.testing.assert_allclose(
        mon.boundary, np.sqrt(4.19 + np.log(np.arange(41, 81) / 40)), atol=1e-12
    )
    expected_stat_tail = np.array(
        [-1.57156753677, -1.54635994394, -1.51979623109, -1.5917575676, -1.64468926915]
    )
    np.testing.assert_allclose(mon.stat[-5:, 0], expected_stat_tail, atol=1e-8)
    print(f"T_star={mon.t_star}, boundary={mon.boundary[[0, -1]]}, stat[-5:]={mon.stat[-5:, 0]}")
    assert np.isnan(mon.alarm[0])

    print("\n=== 3. False alarms on random walks, nominal 5% ===")
    rng = np.random.default_rng(1)
    for t_star, n in ((20, 40), (50, 100), (100, 200), (100, 500), (200, 400)):
        y = np.cumsum(rng.normal(size=(n, 5000)), axis=0)
        rate = np.mean(~np.isnan(monitor(y, r_star=t_star, minw=15, boundary="fluc").alarm))
        print(f"T*={t_star}, n={n}: {rate:.1%}")
        assert 0.03 < rate < 0.07

    print("\nAll checks passed.")


if __name__ == "__main__":
    main()
