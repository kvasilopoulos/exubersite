# %% load
import exuber
from exuber.sim import sim_coexplosive, sim_psy1, sim_psy2

# %% cobubble
xy = sim_coexplosive(n=100, seed=123)  # columns [x, y]
x, y = xy[:, 0], xy[:, 1]
res = exuber.cobubble_test(y, x, nboot=199, seed=1)
res

# %% cobubble-indep
psy1, psy2 = sim_psy1(100, seed=1), sim_psy2(100, seed=2)  # pyexuber has no sim_data; simulate the pair
exuber.cobubble_test(psy1, psy2, nboot=199, seed=1)

# %% contagion
cr = exuber.contagion_reg(y, x, d=0)
print(f"n = {cr.n}, S = {cr.S}, d = {cr.d}, h = {cr.h:.4f}")
print(f"delta_2(r) range: [{cr.delta2.min():.3f}, {cr.delta2.max():.3f}]")

# %% contagion-null
cr_null = exuber.contagion_reg(psy1, psy2, d=0)
print(f"[{cr_null.delta2.min():.3f}, {cr_null.delta2.max():.3f}]")
print(f"[{cr.delta2.min():.3f}, {cr.delta2.max():.3f}]")
