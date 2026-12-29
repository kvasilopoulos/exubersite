"""Python cross-check of exuber's monitor_cusum(..., type = "kernel")
(Astill, Harvey, Leybourne, Taylor & Zu (2023)'s volatility-robust
"CUSUMV" variant), mirroring radf_cusumv_kernel_validation.R's
formula-exact and basic-run checks.

Run standalone: uv run --project pyexuber python
docs/replication/monitoring/radf_cusumv_kernel_validation.py

Reference values: stat tail from the same R run cited in
radf_cusum_validation.py, with `type="kernel", h=20,
kernel="gaussian"` substituted.
"""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[3] / "pyexuber" / "src"))

from exuber.monitor_cusum import _cusumv_spot_vol, _one_sided_kernel_spot_vol, monitor_cusum  # noqa: E402

from radf_monitor_kurozumi_boundary_validation import Y42  # noqa: E402


def main() -> None:
    print("=== 1. Kernel spot-variance: K(0) = K(1) = 0 and causal ===")
    rng = np.random.default_rng(0)
    dy = rng.normal(size=50)
    sigma2 = _one_sided_kernel_spot_vol(dy, 10)
    k = np.exp(-((np.arange(1, 10) / 10) ** 2) / 2)
    brute = [np.sum(k * dy[j - np.arange(1, 10)] ** 2) / k.sum() for j in range(10, 50)]
    np.testing.assert_allclose(sigma2[10:], brute, rtol=1e-12)
    print("matches a loop over lags 1..N-1 (the current difference has no weight): OK")

    dy2 = dy.copy()
    dy2[30] += 100.0
    sigma2_2 = _one_sided_kernel_spot_vol(dy2, 10)
    np.testing.assert_allclose(sigma2[:31], sigma2_2[:31])
    print("perturbing dy[30] leaves the estimates up to and including j = 30 unchanged: OK")

    _, bw = _cusumv_spot_vol(dy, 8, "gaussian")
    print(f"cross-validated bandwidths (h = 8) from j = 15: {bw[15:25].astype(int)}")

    print("\n=== 2. Basic run, type='kernel' -- cross-check vs R ===")
    res = monitor_cusum(Y42, r_star=0.5, type="kernel", h=20, kernel="gaussian")
    expected_tail = np.array(
        [3.6106940066, 4.5703399658, 5.1419655824, 4.0068639811, 2.5483222401]
    )
    np.testing.assert_allclose(res.stat[-5:, 0], expected_tail, atol=1e-8)
    print(f"S[-5:]={res.stat[-5:, 0]}")
    assert np.isnan(res.alarm[0])

    print("\n=== 3. Corollary 1: standard and kernel share the same boundary formula ===")
    res_std = monitor_cusum(Y42, r_star=0.5)
    np.testing.assert_allclose(res.boundary, res_std.boundary)
    print("boundary paths identical for type='standard' and type='kernel': OK")

    print("\nAll checks passed.")


if __name__ == "__main__":
    main()
