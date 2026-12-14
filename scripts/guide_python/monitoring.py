# %% load
import exuber
from exuber.sim import sim_psy1

# %% dgp
y = sim_psy1(n=200, te=150, tf=200, c=0.04, alpha=0, seed=7)

# %% monitors
lbi = exuber.monitor_lbi(y, r_star=100)
cusum = exuber.monitor_cusum(y, r_star=0.5)
qpwy = exuber.monitor_quantile(y, tau=0.5, nrep=200, seed=1)
boot = exuber.monitor(y, r_star=0.5, boundary="bootstrap", nboot=200, seed=1)
kuro = exuber.monitor(y, r_star=0.5, boundary="kurozumi")

# first alarm date of each monitor (nan: no alarm)
{"lbi": lbi.alarm, "cusum": cusum.alarm, "quantile": qpwy.alarm,
 "bootstrap": boot.alarm, "kurozumi": kuro.alarm}

# %% static-siblings
print(exuber.lbi_test(y))
exuber.quantile_test(y, tau=0.5, seed=1)
