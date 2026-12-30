"""Writes src/python-signatures.json: the arguments of every Python function
that the reference index lists, read from the released pyexuber.

    uv run --no-project --with "pyexuber[plot]==0.2.0" python scripts/python_signatures.py

Run it again after a pyexuber release. The file sits outside src/data because
both states of the site show it (scripts/build.mjs).
"""

import importlib
import inspect
import json
import pkgutil
import re
from pathlib import Path

import exuber

modules = [exuber] + [
    importlib.import_module(f"exuber.{m.name}")
    for m in pkgutil.iter_modules(exuber.__path__)
    if not m.name.startswith("_")
]


def find(name: str):
    """The function called `name`, in the package or in one of its submodules."""
    for module in modules:
        f = getattr(module, name, None)
        if inspect.isfunction(f):
            return f
    return None


def signature(f) -> str:
    """The parameters with their defaults, without the type hints."""
    sig = inspect.signature(f)
    bare = [p.replace(annotation=inspect.Parameter.empty) for p in sig.parameters.values()]
    text = str(sig.replace(parameters=bare, return_annotation=inspect.Signature.empty))
    return re.sub(r"https?://[^']+", "...", text)


index = json.loads(Path("src/data/reference-extra.json").read_text(encoding="utf8"))
names = [n.strip() for g in index["python"]["groups"] for e in g["entries"] for n in e["name"].split(",")]
out = {n: signature(f) for n in names if (f := find(n))}
print("not in this release:", [n for n in names if n not in out])
Path("src/python-signatures.json").write_text(json.dumps(out, indent=1) + "\n", encoding="utf8", newline="\n")
