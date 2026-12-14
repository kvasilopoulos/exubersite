"""Run one Python companion of a vignette and print its cells as JSON.

scripts/sync_guide.py calls this inside a throwaway environment that has the
released pyexuber installed. A companion file is split into cells by lines
`# %% <label>`, where the label is that of the R chunk the cell mirrors.
Cells run top to bottom in one namespace, as knitr runs a vignette. A cell's
printed output, and the value of its last line when that is an expression,
are appended after the code as `#> ` lines, as knitr does with
comment = "#>". summary() and datestamp() results print in the layout of
exuber's R print methods (see r_style()).

    python -I scripts/run_guide_python.py scripts/guide_python/<vignette>.py
"""

import ast
import contextlib
import dataclasses
import functools
import inspect
import io
import json
import re
import sys
from pathlib import Path

import exuber
import numpy as np
import pandas as pd

np.set_printoptions(precision=4, suppress=True, linewidth=80)
pd.set_option("display.width", 80)
pd.set_option("display.precision", 4)


def rule(left: str, right: str = "") -> str:
    """An 80-character header line in the style of cli::rule(), as R prints it."""
    fill = "─" * max(72 - len(left) - len(right), 3)
    return f"── {left} {fill} {right} ──" if right else f"── {left} {'─' * (76 - len(left))}"


def r_num(values, digits: int = 4) -> list[str]:
    """A numeric column as R's print.data.frame formats it: the fewest decimals
    that show every value to `digits` significant digits."""
    # ponytail: no scientific notation; add it when a printed value needs one
    shown = [f"{v:.{digits}g}" for v in values]
    dec = max(len(s.partition(".")[2]) for s in shown)
    return [f"{v:.{dec}f}" for v in values]


def r_table(cols: dict[str, list[str]]) -> str:
    """Formatted columns laid out as R prints a data.frame with row.names = FALSE
    and print.gap = 2: every column right-aligned under its name."""
    widths = [max(len(k), *map(len, v)) for k, v in cols.items()]
    rows = [list(cols), *zip(*cols.values())]
    return "\n".join("".join("  " + c.rjust(w) for c, w in zip(row, widths)) for row in rows)


def lbi_test_repr(x) -> str:
    """exuber's print.lbi_test_obj(): a header line, then one row per series."""
    names = x.series_names or [f"series{i + 1}" for i in range(len(x.stat))]
    table = r_table({
        "series": names,
        "stat": r_num(x.stat),
        "crit": r_num([x.crit] * len(names)),
        "detected": ["TRUE" if d else "FALSE" for d in x.detected],
    })
    return "\n".join(["", rule(f"lbi_test (n = {x.n}, sig_lvl = {x.sig_lvl:g}%)"), "", table])


class RPrint(dict):
    """A summary() or datestamp() result that prints like exuber's R print method."""

    def __init__(self, data: dict, header: str, table) -> None:
        super().__init__(data)
        self.header, self.table = header, table

    def __repr__(self) -> str:
        if not self:
            return ""  # as in R, no episodes print nothing
        lines = ["", self.header, ""]
        for name, value in self.items():
            lines += [f"{name} :", self.table(value).to_string(), ""]
        return "\n".join(lines).rstrip("\n")


def r_style(exuber) -> None:
    """Make exuber.summary() and exuber.datestamp() print in the R layout.

    pyexuber 0.1.0 returns plain dicts of DataFrames and Episode lists. The
    wrappers return the same dict, so indexing still works, and only change
    how it prints: R's header line, then one table per series with rows
    numbered from 1. Positions stay 0-based.
    """
    def wrap(fn, header, table):
        sig = inspect.signature(fn)

        @functools.wraps(fn)
        def inner(*args, **kwargs):
            bound = sig.bind(*args, **kwargs)
            bound.apply_defaults()
            return RPrint(fn(*args, **kwargs), header(**bound.arguments), table)

        return inner

    def numbered(df):
        return df.set_axis(range(1, len(df) + 1))

    def summary_header(result, cv, **_):
        n = "nboot" if "Bootstrap" in cv.method else "nrep"
        return rule(f"Summary (minw = {result.minw}, lag = {result.lag})", f"{cv.method} ({n} = {cv.iter})")

    def episodes(eps):
        df = pd.DataFrame([dataclasses.asdict(e) for e in eps]).astype({"end": "Int64"})
        return numbered(df.rename(columns=str.title))

    exuber.summary = wrap(exuber.summary, summary_header, numbered)
    exuber.datestamp = wrap(
        exuber.datestamp,
        lambda cv, min_duration, **_: rule(f"Datestamp (min_duration = {min_duration})", cv.method if cv else ""),
        episodes,
    )
    # lbi_test() still returns its LbiTestResult; only the printout changes.
    from exuber.lbi_test import LbiTestResult

    LbiTestResult.__repr__ = lbi_test_repr


def cells(text: str) -> list[tuple[str, str]]:
    """Split a companion file into (label, code) pairs at `# %% label` lines."""
    parts = re.split(r"^# %% *(\S+) *\n", text, flags=re.M)
    assert not parts[0].strip(), "code before the first `# %% label` line"
    return [(parts[i], parts[i + 1].strip("\n")) for i in range(1, len(parts), 2)]


def run(code: str, env: dict) -> str:
    """Execute one cell, returning everything it printed plus its final value."""
    tree = ast.parse(code)
    last = tree.body.pop() if tree.body and isinstance(tree.body[-1], ast.Expr) else None
    out = io.StringIO()
    with contextlib.redirect_stdout(out):
        exec(compile(tree, "<cell>", "exec"), env)
        if last is not None:
            value = eval(compile(ast.Expression(last.value), "<cell>", "eval"), env)
            if value is not None:
                print(repr(value) if not isinstance(value, str) else value)
    return out.getvalue().rstrip("\n")


def main() -> None:
    r_style(exuber)
    env: dict = {"__name__": "__guide__"}
    result = {}
    for label, code in cells(Path(sys.argv[1]).read_text(encoding="utf-8")):
        out = run(code, env)
        shown = "\n".join("#> " + line if line else "#>" for line in out.split("\n")) if out else ""
        result[label] = code + ("\n" + shown if shown else "")
    json.dump(result, sys.stdout)


if __name__ == "__main__":
    main()
