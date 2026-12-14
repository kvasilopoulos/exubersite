"""Run every site sync in order, so one command rebuilds all generated content.

1. sync_content.py: curated docs, replication code, speed figures and the
   reference index (src/data/reference.json).
2. Install the working-tree exuber into website/.rlib. The guide knits its
   vignettes against that library, so it always matches the source.
3. sync_guide.py: guide pages and figures from exuber/vignettes.
4. sync_examples.py: reference example output and figures (skip with
   --skip-examples, since it is slow).
5. home_chart.R: the home page chart data.

Steps 2 to 5 skip what has not changed since the last run (sync_cache.py).
Delete website/.cache to force a full run.

Rscript is found on PATH. Set RSCRIPT to override it, for example on a
machine where the bash wrapper hides the real executable.

    python scripts/sync_all.py [--skip-examples]
"""
import os
import shutil
import subprocess
import sys
from pathlib import Path

import sync_cache

WEB = Path(__file__).resolve().parent.parent
PKG = WEB.parent / "exuber"
RLIB = WEB / ".rlib"


def rscript() -> str:
    """Path of Rscript, from RSCRIPT or PATH."""
    return os.environ.get("RSCRIPT") or shutil.which("Rscript") or "Rscript"


def r_home_bin(rs: str) -> Path:
    """The R bin directory, asked from Rscript itself."""
    out = subprocess.run(
        [rs, "-e", 'cat(R.home("bin"))'], check=True, capture_output=True, encoding="utf-8"
    ).stdout
    return Path(out.strip())


def run(cmd: list[str], **kwargs) -> None:
    """Run one step, stopping the whole sync if it fails."""
    print("+", " ".join(cmd), flush=True)
    # R's CMD wrapper opens an interactive cmd prompt when stdin is open, so
    # give every step a closed stdin. Without it the install waits forever.
    subprocess.run(cmd, check=True, cwd=WEB, stdin=subprocess.DEVNULL, **kwargs)


def main() -> None:
    rs = rscript()
    env = {**os.environ, "RSCRIPT": rs, "R_LIBS": str(RLIB)}
    skip_examples = "--skip-examples" in sys.argv

    run([sys.executable, "scripts/sync_content.py"])

    RLIB.mkdir(exist_ok=True)
    # Reinstall only when the package sources changed since the last install.
    stamp = RLIB / "exuber.hash"
    pkg = sync_cache.pkg_hash()
    if (RLIB / "exuber").is_dir() and stamp.exists() and stamp.read_text() == pkg:
        print("install: exuber sources unchanged, keeping the installed copy", flush=True)
    else:
        rcmd = r_home_bin(rs) / ("Rcmd.exe" if os.name == "nt" else "R")
        # Rcmd.exe takes INSTALL directly. A "CMD" word makes it open a cmd prompt.
        # The sync needs neither help pages nor byte code, and make compiles
        # the C++ files side by side. Object files left in exuber/src from an
        # earlier build are reused when their sources have not changed.
        jobs = str(max(1, (os.cpu_count() or 2) - 2))
        run(
            [str(rcmd), "INSTALL", "--no-test-load", "--no-docs", "--no-byte-compile",
             "--no-multiarch", f"--library={RLIB}", str(PKG)],
            env={**os.environ, "MAKEFLAGS": f"-j{jobs}"},
        )
        if not (RLIB / "exuber").is_dir():
            raise SystemExit(f"install did not produce {RLIB / 'exuber'}; stopping before the guide")
        stamp.write_text(pkg)

    # One after the other: each already runs in parallel inside, and running
    # both at once only made them compete for the cores (322 s against about
    # 220 s on 16 cores, 2026-12-14).
    run([sys.executable, "scripts/sync_guide.py"], env=env)
    if not skip_examples:
        run([sys.executable, "scripts/sync_examples.py"], env=env)
    home = sync_cache.digest(pkg, (WEB / "scripts" / "home_chart.R").read_text(encoding="utf-8"))
    if sync_cache.load("home").get("chart") == home and (WEB / "src/data/home-chart.json").exists():
        print("home    : unchanged", flush=True)
    else:
        run([rs, "scripts/home_chart.R"], env=env)
        sync_cache.save("home", {"chart": home})
    print("sync_all: done", flush=True)


if __name__ == "__main__":
    main()
