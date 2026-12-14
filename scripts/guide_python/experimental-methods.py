# %% load
import exuber
import pandas as pd
from exuber.sim import sim_blan, sim_div, sim_evans, sim_psy1, sim_psy2

# %% svadf
# pyexuber has no sim_data; build the same five series
sim_data = pd.DataFrame({
    "psy1": sim_psy1(100, seed=1), "psy2": sim_psy2(100, seed=2), "evans": sim_evans(100, seed=3),
    "div": sim_div(100, seed=4), "blan": sim_blan(100, seed=5),
})
res = exuber.radf(sim_data, lag=0)
exuber.datestamp(res, option="svadf", min_duration=exuber.psy_ds(len(sim_data)))
