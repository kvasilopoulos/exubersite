"""Run every site sync in order, so one command rebuilds all generated content.

1. sync_content.py: curated docs, replication code, speed figures and the
   reference index (src/data/reference.json).
2. Install the working-tree exuber into website/.rlib. The guide knits its
   vignettes against that library, so it always matches the source.
3. sync_guide.py: guide pages and figures from exuber/vignettes.
4. sync_examples.py: reference example output and figures (skip with
   --skip-examples, since it is slow).
5. home_chart.R: the home page chart data.

Rscript is found on PATH. Set RSCRIPT to override it, for example on a
machine where the bash wrapper hides the real executable.

    python scripts/sync_all.py [--skip-examples]
"""
import os
import shutil
import subprocess
import sys
from pathlib import Path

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
    rcmd = r_home_bin(rs) / ("Rcmd.exe" if os.name == "nt" else "R")
    # Rcmd.exe takes INSTALL directly. A "CMD" word makes it open a cmd prompt.
    run([str(rcmd), "INSTALL", "--no-test-load", f"--library={RLIB}", str(PKG)])
    if not (RLIB / "exuber").is_dir():
        raise SystemExit(f"install did not produce {RLIB / 'exuber'}; stopping before the guide")

    run([sys.executable, "scripts/sync_guide.py"], env=env)
    if not skip_examples:
        run([sys.executable, "scripts/sync_examples.py"], env=env)
    run([rs, "scripts/home_chart.R"], env=env)
    print("sync_all: done", flush=True)


if __name__ == "__main__":
    main()
