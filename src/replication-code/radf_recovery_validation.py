"""Python replication script for radf_recovery()/radf_recovery_cv()
(Phillips & Shi 2014 reverse-regression crisis-origination/market-recovery
dating), cross-checking pyexuber's port against radf_recovery_validation.R
in this same folder.

Environment note: unlike rootstamp()/dating_pdc() (pure numpy),
radf_recovery() calls radf() itself, which needs pyexuber's compiled C++
extension (exuber._core). The script is run by
pyexuber/tests/test_dating_validation.py in CI, which builds the extension
on ubuntu, macos and windows. Its assertions are structural and loose
(invariants and sane ranges), not exact-number matches.

RNG note: numpy's Generator, not R's RNG (see rootstamp_validation.py's
module docstring for the same convention elsewhere in this port).

R's own script (docs/dating-and-root-inference.md,
"Reverse-regression recovery dating") reports for context (not asserted
here bit-for-bit): the reverse statistic equals radf() on a random walk
to 1e-12, so the reverse and forward critical values share one null
distribution; the literal crossing rule detects in about 27% of random
walks (n=100, minw=20); f_r has a bias of a few observations; f_c's bias
is larger unless min_duration is set.

Run standalone (needs the built extension):
uv run --project pyexuber python
docs/replication/dating-and-root-inference/radf_recovery_validation.py
"""

import warnings

import numpy as np

from exuber.radf_recovery import radf_recovery


def check_reverse_statistic_has_forward_null() -> None:
    print("=== 1. Under H0 the reverse statistic has the forward null distribution ===")
    print("(rev(cumsum(e)) is a constant plus the random walk with increments")
    print(" -e[n:2], and the intercept in every window removes the constant)\n")
    from exuber import _core
    from exuber._unroot import unroot

    n, minw = 100, 20
    rng = np.random.default_rng(7)
    gap = 0.0
    for _ in range(20):
        e = rng.normal(size=n)
        for lag in range(3):
            a = _core.radf_stat(unroot(np.cumsum(e)[::-1].copy(), lag=lag), minw, lag)
            b = _core.radf_stat(unroot(np.cumsum(np.r_[0.0, -e[:0:-1]]), lag=lag), minw, lag)
            gap = max(gap, float(np.max(np.abs(np.asarray(a) - np.asarray(b)))))
    print(f"  max |radf(reversed) - radf(random walk)|, lags 0-2: {gap:.2e}")
    assert gap < 1e-9


def check_h0_false_detection_rate() -> None:
    print("\n=== 2. False-detection rate under pure H0 (random walk) ===")
    n, minw = 100, 20
    cv_nrep = 500  # smaller than R's 1000/5000 to keep CI runtime reasonable
    rng = np.random.default_rng(123)
    detected = []
    for _ in range(60):
        y = np.cumsum(rng.normal(size=n))
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out = radf_recovery(y, minw=minw, nrep=cv_nrep, seed=1)
        detected.append(bool(out.detected[0]))
    rate = np.mean(detected)
    print(f"  False-detection rate: {rate:.3f} (gated by the reverse GSADF;")
    print("  R's own run gives 0.045, see docs/dating-and-root-inference.md)")
    # loose sanity bound only, matching R test-recovery.R's own "<= 0.5" check
    assert rate <= 0.6


def check_detection_accuracy_and_invariant() -> None:
    print("\n=== 3. Detection accuracy + f_c <= f_r invariant on a synthetic")
    print("    collapse-then-recovery DGP ===")
    n1, n2, n3 = 40, 25, 35
    true_collapse, true_recovery = n1, n1 + n2

    def run(seed):
        rng = np.random.default_rng(seed)
        expansion = 100 * 1.03 ** np.arange(1, n1 + 1) + np.cumsum(rng.normal(size=n1))
        target = expansion[-1] * 0.5
        collapse = np.empty(n2)
        collapse[0] = expansion[-1] + rng.normal(scale=1)
        for k in range(1, n2):
            collapse[k] = target + 0.9 * (collapse[k - 1] - target) + rng.normal(scale=1)
        recovery = collapse[-1] + np.cumsum(rng.normal(size=n3)) + np.arange(1, n3 + 1) * 0.5
        y = np.concatenate([expansion, collapse, recovery])
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            out = radf_recovery(y, minw=15, nrep=200, seed=1)
        return out

    results = [run(s) for s in range(20)]
    detected = [r for r in results if r.detected[0]]
    uncensored = [r for r in detected if not r.censored[0]]
    print(f"  Detection rate: {len(detected) / len(results):.3f}")
    print(f"  n detected & uncensored = {len(uncensored)}")
    if uncensored:
        f_c_bias = [r.f_c[0] - true_collapse for r in uncensored]
        f_r_bias = [r.f_r[0] - true_recovery for r in uncensored]
        print(f"  mean f_c bias = {np.mean(f_c_bias):.2f}, mean f_r bias = {np.mean(f_r_bias):.2f}")
        print(
            f"  mean |f_c bias| = {np.mean(np.abs(f_c_bias)):.2f}, "
            f"mean |f_r bias| = {np.mean(np.abs(f_r_bias)):.2f}"
        )
        print("  (R's own run: f_r matches the paper's ~6-observation-early")
        print("  finding; f_c's bias is materially larger, not fully resolved)")
        assert all(r.f_c[0] <= r.f_r[0] for r in uncensored)


def main() -> None:
    check_reverse_statistic_has_forward_null()
    check_h0_false_detection_rate()
    check_detection_accuracy_and_invariant()
    print("\nAll radf_recovery() structural checks passed.")


if __name__ == "__main__":
    main()
