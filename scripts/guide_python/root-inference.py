# %% load
import exuber
from exuber.sim import sim_psy1

# %% dgp
y = sim_psy1(n=100, te=60, tf=100, c=0.04, alpha=0, sigma=1, seed=2026)

# %% detect
r = exuber.radf(y, minw=20)
cv = exuber.radf_mc_cv(len(y), minw=20, nrep=300, seed=4)
ds = exuber.datestamp(r, cv=cv, min_duration=3)
print(exuber.summary(r, cv))
ds

# %% root
ep = ds["series1"][0]  # start and end are 0-based positions
span = y[ep.start : ep.end + 1]
for kind in ["normal", "cauchy"]:  # normal-t interval, fixed-root Cauchy interval
    est = exuber.rootstamp(span, type=kind)
    print(f"{kind:<7} rho = {est.rho:.4f}, 95% CI [{est.rho_ci[0]:.4f}, {est.rho_ci[1]:.4f}]")

# %% rootstamp-radf-obj
for ep in exuber.rootstamp_episodes(y, ds)["series1"]:
    print(f"{ep.start}-{ep.end}: rho = {ep.rho:.4f} [{ep.rho_lower:.4f}, {ep.rho_upper:.4f}], "
          f"doubling time {ep.doubling_time:.1f}")
