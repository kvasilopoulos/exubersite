"""Build the user-guide pages from the exuber vignettes.

The vignettes are the single source. Each guide page is one or more vignettes,
knitted with real output, stripped of their YAML header, and written to
src/content/guide/<slug>.md with figures in public/guide-figs/. Requires R with
exuber and knitr installed (set R_LIBS if exuber lives in a private library).

An R chunk gets a Python twin when scripts/guide_python/<vignette>.py has a
cell labelled like the chunk (`# %% <label>`). The cells run against the
released pyexuber (PYEXUBER below) in a throwaway uv environment, so their
output is real too, and the pair is shown as R / Python tabs
(src/components/LangTabs.astro). Chunks without a twin stay R only.

The vignettes are knitted in parallel. A vignette whose text, Python
companion and package sources are unchanged since the last run is not knitted
again: its output and figures come from website/.cache/guide (see
sync_cache.py).

    python scripts/sync_guide.py
"""
import inspect
import json
import shutil
import os
import re
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import sync_cache

WEB = Path(__file__).resolve().parent.parent
VIGNETTES = WEB.parent / "exuber" / "vignettes"
OUT = WEB / "src" / "content" / "guide"
FIGS = WEB / "public" / "guide-figs"
PYTHON = WEB / "scripts" / "guide_python"
# The release readers install with `pip install pyexuber`; bump after a release.
PYEXUBER = "pyexuber==0.2.0"

# slug, title, blurb, group, order, replication family (or None), vignettes
PAGES = [
    ("results", "Results and tidying", "How a test result flows through summary(), diagnostics(), datestamp() and tidy(), which functions plug into that pipeline, and what the function names mean.", "Guide", 4, None, ["naming-and-analysis"]),
    ("plotting", "Plotting", "Every result object has an autoplot() method that returns an ordinary ggplot. Change its appearance, or build your own plot from the tidied output.", "Guide", 5, None, ["plotting"]),
    ("volatility-robustness", "Volatility-robustness tests", "What to do when the variance of your series changes over time and the standard critical values over-reject.", "Beyond PSY", 1, "volatility-robustness", ["volatility-robust-radf", "radf-tt"]),
    # The Date family opens on a hand-written datestamp() page (src/pages/date/);
    # these three follow it as separate guide pages.
    ("dating-methods", "Other dating estimators", "Four estimators that fit a regime model to the series and need no critical value. Use them to date a bubble you already believe is there.", "Beyond PSY", 2, "dating-and-root-inference", ["dating-methods"]),
    ("root-inference", "Root inference", "Estimate how fast a dated bubble grows: the autoregressive root of the episode, its confidence interval and the implied doubling time.", "Beyond PSY", 3, "dating-and-root-inference", ["root-inference"]),
    ("experimental", "Experimental dating methods", "Two dating methods whose theory is not yet settled: radf_recovery() and datestamp(option = 'svadf').", "Beyond PSY", 4, "dating-and-root-inference", ["experimental-methods"]),
    ("monitoring", "Real-time monitoring for bubbles", "Watch new observations arrive and raise an alarm the first time a boundary is crossed.", "Beyond PSY", 5, "monitoring", ["monitoring"]),
    ("multivariate", "Multivariate bubble tests", "Test whether two series bubble together, and whether a bubble in one spills into another.", "Beyond PSY", 6, "multivariate", ["co-explosivity"]),
    ("alternatives", "Alternative paradigms", "Tests built on different ideas from the recursive ADF: locally best invariant, stochastic-coefficient and quantile tests.", "Beyond PSY", 7, "alternative-paradigms", ["alternative-tests"]),
    ("simulation", "Simulating bubbles", "Generate bubble data to study size, power and detection delay.", "Beyond PSY", 8, "simulation-dgps", ["simulation"]),
]

SLUG_OF = {v: p[0] for p in PAGES for v in p[6]}
SLUG_OF["exuber"] = None  # the getting-started page


def knit(vignette: str, tmp: Path) -> str:
    md = tmp / f"{vignette}.md"
    script = (
        "library(knitr);"
        f"opts_chunk$set(fig.path='{tmp.as_posix()}/figs/{vignette}-',dev='svg',fig.width=7,fig.height=3.6);"
        # Mark each chunk with its label, so pair_python() can find its twin.
        "opts_chunk$set(guide_label=TRUE);"
        "knit_hooks$set(guide_label=function(before,options) if (before) paste0('\\n<!--chunk:',options$label,'-->\\n'));"
        f"knit('{(VIGNETTES / (vignette + '.Rmd')).as_posix()}',output='{md.as_posix()}',quiet=TRUE)"
    )
    subprocess.run([os.environ.get("RSCRIPT", "Rscript"), "-e", script], check=True, cwd=tmp)
    return md.read_text(encoding="utf-8")


def run_python(vignette: str) -> dict[str, str]:
    """Run the vignette's Python companion, if any: {chunk label: code + output}."""
    src = PYTHON / f"{vignette}.py"
    if not src.exists():
        return {}
    cmd = ["uv", "run", "--no-project", "--python", "3.11", "--with", PYEXUBER, "--with", "pandas",
           "python", "-I", str(WEB / "scripts" / "run_guide_python.py"), str(src)]
    out = subprocess.run(cmd, check=True, capture_output=True, encoding="utf-8").stdout
    return json.loads(out)


def pair_python(body: str, py: dict[str, str], vignette: str) -> str:
    """Put each labelled R chunk that has a Python twin into an R / Python tab pair."""
    used = set()

    def pair(mo):
        label, r = mo.group(1), mo.group(2)
        if label not in py:
            return r
        used.add(label)
        return f'<div class="lang-tabs">\n\n{r}\n\n``` python\n{py[label]}\n```\n\n</div>'

    body = re.sub(r"<!--chunk:([\w-]+)-->\s*(``` r\n.*?\n```)(?=\n|$)", pair, body, flags=re.S)
    unused = set(py) - used
    assert not unused, f"{vignette}: Python cells with no matching R chunk: {sorted(unused)}"
    return re.sub(r"\n?<!--chunk:[\w-]+-->\n?", "\n", body)


def clean(text: str, vignette: str, py: dict[str, str]) -> tuple[str, str]:
    m = re.match(r"---\n(.*?)\n---\n", text, re.S)
    title = re.search(r'title:\s*"(.*?)"', m.group(1)).group(1) if m else vignette
    body = text[m.end():] if m else text
    body = pair_python(body, py, vignette)
    body = re.sub(r"\n{3,}", "\n\n", body).strip()
    # vignette("x") -> link to the matching guide page
    def link(mo):
        slug = SLUG_OF.get(mo.group(1))
        if slug:
            text = f"the {PAGE_TITLE[slug].lower()} page"
            # Start a sentence with a capital: after a full stop, a newline or a bullet.
            if re.search(r"(^|[.!?]\s+|\n\n|\n- )$", mo.string[: mo.start()]):
                text = text[0].upper() + text[1:]
            return f"[{text}](/guide/{slug})"
        return "[Getting started](/guide)" if mo.group(1) == "exuber" else mo.group(0)
    body = re.sub(r"`?vignette\(\"([\w-]+)\"\)`?", link, body)
    body = re.sub(r"!\[([^\]]*)\]\(.*?figs/([^)]+)\)", r"![\1](/guide-figs/\2)", body)
    return title, body


PAGE_TITLE = {p[0]: p[1] for p in PAGES}
CACHED = sync_cache.CACHE / "guide"


def knitted(v: str, tmp: Path, pkg: str, stored: dict[str, str]) -> tuple[str, dict[str, str], str]:
    """The knitted markdown and Python output of one vignette, and its digest.

    Its figures end up in tmp/figs, from the cache when the digest is unchanged.
    """
    companion = PYTHON / f"{v}.py"
    d = sync_cache.digest(
        pkg,
        (VIGNETTES / f"{v}.Rmd").read_text(encoding="utf-8"),
        companion.read_text(encoding="utf-8") if companion.exists() else "",
        PYEXUBER,
        inspect.getsource(knit),
        (WEB / "scripts" / "run_guide_python.py").read_text(encoding="utf-8"),
    )
    md, py, figs = CACHED / f"{v}.md", CACHED / f"{v}.json", CACHED / "figs"
    if stored.get(v) == d and md.exists() and py.exists():
        for f in figs.glob(f"{v}-*"):
            shutil.copy(f, tmp / "figs" / f.name)
        return md.read_text(encoding="utf-8"), json.loads(py.read_text(encoding="utf-8")), d
    text, out = knit(v, tmp), run_python(v)
    # knitr keeps going after an error (error = TRUE), so a chunk that calls a
    # missing function still writes "#> Error". Stop here, before the cache
    # keeps it, rather than publish it.
    if re.search(r"^#> Error", text, re.M):
        raise SystemExit(f"{v}: an R chunk failed. Is the dev exuber in R_LIBS?")
    figs.mkdir(parents=True, exist_ok=True)
    for f in figs.glob(f"{v}-*"):
        f.unlink()
    for f in (tmp / "figs").glob(f"{v}-*"):
        shutil.copy(f, figs / f.name)
    md.write_text(text, encoding="utf-8")
    py.write_text(json.dumps(out), encoding="utf-8")
    return text, out, d


def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    FIGS.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as t:
        tmp = Path(t)
        (tmp / "figs").mkdir()
        pkg, stored = sync_cache.pkg_hash(), sync_cache.load("guide")
        names = [v for p in PAGES for v in p[6]]
        # ponytail: parallel knits share exubercrit's disk cache of critical
        # values. Fine once it holds every (n, lag) the vignettes use; run
        # with max_workers=1 if a fresh machine shows a corrupt cache file.
        with ThreadPoolExecutor(max_workers=max(1, min(8, (os.cpu_count() or 2) - 2))) as pool:
            done = dict(zip(names, pool.map(lambda v: knitted(v, tmp, pkg, stored), names)))
        for slug, title, blurb, group, order, family, vigs in PAGES:
            parts = []
            for v in vigs:
                vt, body = clean(done[v][0], v, done[v][1])
                if len(vigs) > 1:
                    body = re.sub(r"^(#{2,5}) ", lambda m: "#" * (len(m.group(1)) + 1) + " ", body, flags=re.M)
                    body = f"## {vt}\n\n{body}"
                parts.append(body)
            front = (
                f'---\ntitle: "{title}"\nblurb: "{blurb}"\ngroup: "{group}"\n'
                f'order: {order}\nfamily: "{family or ""}"\n---\n'
            )
            (OUT / f"{slug}.md").write_text(front + "\n\n".join(parts) + "\n", encoding="utf-8")
            print(f"guide   : {slug} <- {', '.join(vigs)}")
        made = {f.name for f in (tmp / "figs").glob("*")}
        # Figures are named <vignette>-<label>-<n>.svg. Drop the ones this run
        # did not make, so a renamed or removed chunk leaves no stale file.
        for old in FIGS.glob("*"):
            ours = [v for v in SLUG_OF if v != "exuber"]
            if old.name not in made and any(old.name.startswith(f"{v}-") for v in ours):
                old.unlink()
        for f in (tmp / "figs").glob("*"):
            if f.suffix in (".svg", ".png"):
                (FIGS / f.name).write_bytes(f.read_bytes())
    sync_cache.save("guide", {v: done[v][2] for v in names})


if __name__ == "__main__":
    sys.exit(main())
