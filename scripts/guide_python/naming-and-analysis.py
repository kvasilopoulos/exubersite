# %% load
import exuber
from exuber.radf_kp import radf_kp
from exuber.radf_sbz import radf_sbz, radf_sbz_cv
from exuber.radf_sign import radf_sign, radf_sign_cv
from exuber.radf_tt import radf_tt, radf_tt_cv
from exuber.sim import sim_psy1, sim_vol_break
from exuber.ssu_test import ssu_test

# %% vol-dgp
y = sim_psy1(n=200, seed=1, e=sim_vol_break(199, seed=2))  # seed 1 drifts below zero before the bubble

# %% kp-full
res = radf_kp(y, minw=20)
cv = exuber.radf_mc_cv(n=res.n, minw=20, seed=1)

print(exuber.summary(res, cv))
print(exuber.datestamp(res, cv))
exuber.tidy(res)

# %% tt-full
res = radf_tt(y, minw=20)
cv = radf_tt_cv(n=200, minw=20, seed=1)

print(exuber.summary(res, cv))
print(exuber.datestamp(res, cv))
exuber.tidy(res)

# %% sign-full
res = radf_sign(y, minw=20)
cv = radf_sign_cv(n=200, minw=20, seed=1)

print(exuber.summary(res, cv))
print(exuber.datestamp(res, cv))
exuber.tidy(res)

# %% sbz-full
res = radf_sbz(y, minw=20)
cv = radf_sbz_cv(y, minw=20, nboot=200, seed=1)

print(exuber.summary(res, cv))
exuber.tidy(res)

# %% sbz-full-reject
y_strong = sim_psy1(n=200, te=120, tf=200, c=0.03, alpha=0, seed=1, e=sim_vol_break(199, seed=2))  # seed 1 drifts below zero before the bubble

res2 = radf_sbz(y_strong, minw=20)
cv2 = radf_sbz_cv(y_strong, minw=20, nboot=100, seed=1)
exuber.datestamp(res2, cv2)

# %% standalone
psy1 = sim_psy1(100, seed=1)  # pyexuber has no sim_data; simulate the series
print(exuber.dating_hls(psy1, trim=0.05))

ssu = ssu_test(psy1, sig_lvl=95)
print(f"SSU: stat = {ssu.sadf[0]:.2f}, crit = {ssu.crit}, detected = {ssu.detected[0]}")
