# %% load
import exuber
import numpy as np
from exuber.sim import sim_innov, sim_psy1
from exuber.ssu_test import ssu_test

# %% lbi
y = sim_psy1(n=60, te=1, tf=60, c=0.03, alpha=0, seed=1)  # fixed rho = 1.03 throughout
exuber.lbi_test(y)

# %% stochastic-dgp
rng = np.random.default_rng(2002)  # numpy's draws differ from R's; seed 2002 gives a draw like R's
y = sim_psy1(n=150, te=75, tf=150, c=3, alpha=1, seed=2002,
             coef_noise=rng.standard_normal(149), coef_a=4)

# %% ssu-vs-lbi
ssu = ssu_test(y, sig_lvl=95)
print(f"SSU: stat = {ssu.sadf[0]:.2f}, crit = {ssu.crit}, detected = {ssu.detected[0]}")
exuber.lbi_test(y)

# %% quantile-test
y_t3 = sim_psy1(n=100, seed=1, e=sim_innov(99, dist="t", df=3, seed=1))
exuber.quantile_test(y_t3, nrep=100, seed=1)
