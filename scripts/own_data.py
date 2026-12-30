"""Adds the Python output of "Your own series" to src/own-data.json.

Run after scripts/own_data.R, which writes the file and documents the data.
"""

import json
from pathlib import Path

import exuber
import pandas as pd

prices = pd.read_csv("public/data/us-house-prices.csv", parse_dates=["date"])
rsim = exuber.radf(prices["price"], lag=1)
cv = exuber.radf_crit(len(prices), lag=1)
lines = [
    f"{prices['date'][e.start]:%Y-%m-%d} {prices['date'][e.end]:%Y-%m-%d}"
    for e in exuber.datestamp(rsim, cv, min_duration=4)["series1"]
]

path = Path("src/own-data.json")
out = json.loads(path.read_text(encoding="utf8"))
starts = [line.split()[0] for line in lines]
if [f"{s[:4]} Q{(int(s[5:7]) + 2) // 3}" for s in starts] != [e["from"] for e in out["episodes"]]:
    raise SystemExit(f"Python and R date different episodes: {lines}")
out["printed"]["python"] = "\n".join(lines)
path.write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n", encoding="utf8", newline="\n")
