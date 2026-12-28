"""Critical values of the monitoring rule of Breitung & Diegel (2025, Section
4.2): an alarm when the weighted CUSUM exceeds gamma * w_r, with the weights
of their eq. 12 and c = 2.1. They publish gamma = 1.25 for the 5% level.

Divided by the weights, the detector is the Ornstein-Uhlenbeck process
Z_k = exp(-c / T) (Z_{k-1} + e_k / sqrt(T)) up to the factor exp(c / T), so gamma is
a quantile of its maximum over the monitoring period. T is the number of
monitoring periods. 200,000 paths for T = 100, 100,000 for the others.
Needs only numpy, and takes about a minute.
"""

import numpy as np

C = 2.1
LEVELS = [90, 95, 97.5, 99, 99.5]

print("T      " + "".join(f"{lev:>8}%" for lev in LEVELS))
for periods, reps in ((100, 200_000), (1000, 100_000), (5000, 100_000)):
    rng = np.random.default_rng(1)
    z = np.zeros(reps, dtype=np.float32)
    top = np.full(reps, -np.inf, dtype=np.float32)
    decay = np.float32(np.exp(-C / periods))
    scale = np.float32(1 / np.sqrt(periods))
    for _ in range(periods):
        z = decay * z + scale * rng.standard_normal(reps, dtype=np.float32)
        np.maximum(top, z, out=top)
    print(f"{periods:<7}" + "".join(f"{q:9.3f}" for q in np.percentile(top, LEVELS)))
