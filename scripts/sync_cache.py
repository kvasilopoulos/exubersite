"""Content hashes that let the syncs skip work whose inputs have not changed.

A step is redone when its key changes. The key of every step includes
pkg_hash(), the hash of the exuber sources, so any change to the package
reruns everything that depends on it. The keys are stored in
website/.cache/<section>.json, which is git-ignored and safe to delete:
without it the next sync redoes every step.
"""
import hashlib
import json
from pathlib import Path

WEB = Path(__file__).resolve().parent.parent
PKG = WEB.parent / "exuber"
CACHE = WEB / ".cache"

# What an installed exuber is built from. Build products (src/*.o, *.dll) and
# the docs are left out: the examples and vignettes add their own text to
# their keys.
_SOURCES = ("R", "src", "inst", "data")
_SKIP = {".o", ".dll", ".so", ".a"}


def pkg_hash() -> str:
    """Hash of the exuber sources that an install or a knit depends on."""
    h = hashlib.sha256()
    files = [PKG / "DESCRIPTION", PKG / "NAMESPACE"]
    for d in _SOURCES:
        files += sorted(p for p in (PKG / d).rglob("*") if p.is_file() and p.suffix not in _SKIP)
    for p in files:
        if p.exists():
            h.update(p.relative_to(PKG).as_posix().encode())
            h.update(p.read_bytes())
    return h.hexdigest()


def digest(*parts: str) -> str:
    """One key from any number of strings."""
    return hashlib.sha256("\0".join(parts).encode()).hexdigest()


def load(section: str) -> dict[str, str]:
    """The stored digests of one section, such as "examples" or "guide"."""
    f = CACHE / f"{section}.json"
    return json.loads(f.read_text(encoding="utf-8")) if f.exists() else {}


def save(section: str, digests: dict[str, str]) -> None:
    """Store the digests of one section. Each section has its own file, so the
    guide and the examples can run at the same time without overwriting each
    other."""
    CACHE.mkdir(exist_ok=True)
    (CACHE / f"{section}.json").write_text(json.dumps(digests, indent=1), encoding="utf-8")
