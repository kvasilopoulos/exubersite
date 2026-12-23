"""Timing of exuber.radf() in Python, one round: the median time per call at
each sample size, with minw=30 and lag=1.

The series, the sample sizes and the number of calls are those of speed_r.R,
whose header shows how to alternate the rounds of the two languages. Run it from
the project root with a pyexuber build that includes the compiled core
(``pip install pyexuber``)::

    python docs/replication/speed/speed_py.py <round>

Round 1 starts a new speed-py.csv and later rounds add to it.
"""

from __future__ import annotations

import csv
import statistics
import sys
import time
from importlib.metadata import version
from pathlib import Path

import numpy as np

import exuber

MINW = 30
LAG = 1
SAMPLE_SIZE = [*range(100, 1001, 50), 1250, 1500, 2000]
DIR = Path("docs/replication/speed")


def time_radf(y: np.ndarray) -> tuple[float, list[str]]:
    """Median time of ``radf(y)`` in milliseconds, and its three statistics."""
    r = exuber.radf(y, minw=MINW, lag=LAG)  # warm-up call
    calls = max(5, min(150, round(5e6 / len(y) ** 2)))  # fewer where one is slow
    runs = []
    for _ in range(calls):
        t0 = time.perf_counter_ns()
        exuber.radf(y, minw=MINW, lag=LAG)
        runs.append((time.perf_counter_ns() - t0) / 1e6)
    stats = [f"{np.ravel(s)[0]:.17g}" for s in (r.adf, r.sadf, r.gsadf)]
    return statistics.median(runs), stats


def main() -> None:
    """Time one round and write it to speed-py.csv."""
    rnd = int(sys.argv[1])
    walk = np.loadtxt(DIR / "speed-series.csv", skiprows=1)
    software = f"pyexuber {version('pyexuber')} (Python)"
    rows = []
    for n in SAMPLE_SIZE:
        t_ms, stats = time_radf(walk[:n])
        rows.append((software, rnd, n, t_ms, *stats))

    out = DIR / "speed-py.csv"
    with out.open("w" if rnd == 1 else "a", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        if rnd == 1:
            w.writerow(["software", "round", "n", "time_ms", "adf", "sadf", "gsadf"])
        w.writerows(rows)
    print("round", rnd, "written:", out)


if __name__ == "__main__":
    main()
