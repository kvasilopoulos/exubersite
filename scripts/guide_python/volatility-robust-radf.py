# %% load
import exuber
from exuber.radf_kp import radf_kp
from exuber.radf_sbz import radf_sbz, radf_sbz_cv, radf_sbz_union
from exuber.radf_sign import radf_sign, radf_sign_cv
from exuber.sim import sim_psy1, sim_vol_break

# %% dgp
y = sim_psy1(n=200, seed=1, e=sim_vol_break(199, seed=2))  # seed 1 drifts below zero before the bubble

# %% sign
res = radf_sign(y, minw=20)
cv = radf_sign_cv(n=200, minw=20, seed=1)
print(exuber.summary(res, cv))
exuber.datestamp(res, cv)

# %% kp
res_kp = radf_kp(y, minw=20)
cv_kp = exuber.radf_mc_cv(n=res_kp.n, minw=20, seed=1)
print(exuber.summary(res_kp, cv_kp))
exuber.datestamp(res_kp, cv_kp)

# %% sbz
res_sbz = radf_sbz(y, minw=20)
cv_sbz = radf_sbz_cv(y, minw=20, nboot=200, seed=1)
exuber.summary(res_sbz, cv_sbz)

# %% sbz-strong
y_strong = sim_psy1(n=200, te=120, tf=200, c=0.03, alpha=0, seed=1, e=sim_vol_break(199, seed=2))  # seed 1 drifts below zero before the bubble
res_sbz2 = radf_sbz(y_strong, minw=20)
cv_sbz2 = radf_sbz_cv(y_strong, minw=20, nboot=200, seed=1)
print(exuber.summary(res_sbz2, cv_sbz2))
exuber.datestamp(res_sbz2, cv_sbz2)

# %% sbz-union
radf_sbz_union(y, nboot=200, seed=1)
