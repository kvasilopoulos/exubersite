# %% load
import exuber
from exuber.radf_tt import radf_tt, radf_tt_cv
from exuber.sim import sim_psy1, sim_vol_break

# %% radf-tt
y = sim_psy1(n=200, seed=1, e=sim_vol_break(199, seed=1))
res = radf_tt(y)
exuber.tidy(res)

# %% radf-tt-cv
cv = radf_tt_cv(n=300, minw=30, nrep=1000, seed=1)
cv.gsadf_cv

# %% radf-tt-datestamp
res = radf_tt(y, minw=20)
cv = radf_tt_cv(n=200, minw=20, seed=1)
print(exuber.summary(res, cv))
exuber.datestamp(res, cv)
