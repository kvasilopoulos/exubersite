"""Run one Python companion of a vignette and print its cells as JSON.

scripts/sync_guide.py calls this inside a throwaway environment that has the
released pyexuber installed. A companion file is split into cells by lines
`# %% <label>`, where the label is that of the R chunk the cell mirrors.
Cells run top to bottom in one namespace, as knitr runs a vignette. A cell's
printed output, and the value of its last line when that is an expression,
are appended after the code as `#> ` lines, as knitr does with
comment = "#>". From pyexuber 0.2.0 on, results print in the layout of
exuber's R print methods by themselves.

    python -I scripts/run_guide_python.py scripts/guide_python/<vignette>.py
"""

import ast
import contextlib
import io
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

np.set_printoptions(precision=4, suppress=True, linewidth=80)
pd.set_option("display.width", 80)
pd.set_option("display.precision", 4)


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
    env: dict = {"__name__": "__guide__"}
    result = {}
    for label, code in cells(Path(sys.argv[1]).read_text(encoding="utf-8")):
        out = run(code, env)
        shown = "\n".join("#> " + line if line else "#>" for line in out.split("\n")) if out else ""
        result[label] = code + ("\n" + shown if shown else "")
    json.dump(result, sys.stdout)


if __name__ == "__main__":
    main()
