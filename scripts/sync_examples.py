"""Run every /reference example and keep its printed output and plots.

The code comes from src/data/reference.json (so run sync_content.py first).
Each topic is knitted with output interleaved after the code the way pkgdown
shows it. Results go to src/data/reference-output.json and figures to
public/reference-figs/.

The topics run in WORKERS parallel R sessions that take them from one queue,
slowest first, and each session loads exuber once: the copy installed in R_LIBS when there is one (sync_all.py installs the
working tree there), otherwise the working tree through pkgload::load_all. A
topic whose example code and package sources are unchanged since the last run
keeps its output (see sync_cache.py). Name topics to rerun only those.

    python scripts/sync_examples.py [topic ...]
"""
import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import sync_cache

WEB = Path(__file__).resolve().parent.parent
PKG = WEB.parent / "exuber"
DATA = WEB / "src" / "data"
FIGS = WEB / "public" / "reference-figs"
RSCRIPT = os.environ.get("RSCRIPT", "Rscript")  # Windows: path to Rscript.exe
WORKERS = max(1, min(8, (os.cpu_count() or 2) - 2))

# Every session reads the same job list and claims the next free topic with
# dir.create(), which only one process can win, so a slow topic never holds up
# a batch behind it. Each topic is knitted in its own environment, so objects
# from one example do not leak into the next, and starts with exuber's
# once-per-session notices reset, so it prints them as a fresh session would.
# Its run time goes to <topic>.secs, to order the next run.
R = """
args <- commandArgs(TRUE)
libs <- strsplit(Sys.getenv("R_LIBS"), .Platform$path.sep)[[1]]
if (nzchar(system.file(package = "exuber", lib.loc = libs))) {
  suppressMessages(library(exuber, lib.loc = libs))
} else {
  suppressMessages(pkgload::load_all('%s', quiet = TRUE))
}
library(knitr)
pkgenv <- get(".pkgenv", envir = asNamespace("exuber"))
for (job in readLines(args[1])) {
  job <- strsplit(job, "\\t")[[1]]
  if (!dir.create(paste0(job[1], ".lock"), showWarnings = FALSE)) next
  t0 <- Sys.time()
  # message_once() notices print once per session; show them for every topic
  assign("shown", list(), envir = pkgenv)
  knitr::opts_chunk$set(comment = '#>', collapse = TRUE, error = TRUE, dev = 'svg',
                        fig.width = 7, fig.height = 3.6, fig.path = paste0(job[2], '/'))
  tryCatch(
    knitr::knit(job[1], output = sub('[.]Rmd$', '.md', job[1]), quiet = TRUE,
                envir = list2env(list(), parent = globalenv())),
    error = function(e) message(job[1], ": ", conditionMessage(e))
  )
  grDevices::graphics.off()
  writeLines(format(as.numeric(Sys.time() - t0, units = "secs")), sub('[.]Rmd$', '.secs', job[1]))
}
""" % PKG.as_posix()


def blocks(md: str, topic: str) -> list[dict]:
    """Split knitr markdown into code (with #> output) and image blocks."""
    out = []
    for part in re.split(r"(!\[[^\]]*\]\([^)]*\))", md):
        img = re.match(r"!\[[^\]]*\]\(.*?([^/)]+)\)", part)
        if img:
            out.append({"img": f"/reference-figs/{topic}/{img.group(1)}"})
            continue
        code = "\n".join(re.findall(r"``` ?r?\n(.*?)\n```", part, re.S)).strip()
        if code:
            out.append({"code": code})
    return out


def main() -> None:
    topics = json.loads((DATA / "reference.json").read_text(encoding="utf-8"))["topics"]
    named = sys.argv[1:]
    want = named or [t for t, d in topics.items() if d.get("examples")]
    path = DATA / "reference-output.json"
    old = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}
    pkg = sync_cache.pkg_hash()
    keys = {t: sync_cache.digest(pkg, R, topics[t]["examples"]) for t in want}
    stored = sync_cache.load("examples")
    secs = sync_cache.load("examples-secs")
    todo = [t for t in want if named or stored.get(t) != keys[t] or t not in old]
    # the slowest topics of the last run first, so none starts near the end
    todo.sort(key=lambda t: -float(secs.get(t, 1e9)))
    result = {t: old[t] for t in want if t not in todo}
    print(f"examples: {len(todo)} to run, {len(result)} unchanged")

    with tempfile.TemporaryDirectory() as t:
        tmp = Path(t)
        (tmp / "run.R").write_text(R, encoding="utf-8")
        lines = []
        for topic in todo:
            rmd = tmp / f"{topic}.Rmd"
            rmd.write_text("```{r}\n" + topics[topic]["examples"] + "\n```\n", encoding="utf-8")
            figdir = tmp / "figs" / topic
            figdir.mkdir(parents=True, exist_ok=True)
            lines.append(f"{rmd.as_posix()}\t{figdir.as_posix()}")
        (tmp / "jobs.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
        procs = [
            subprocess.Popen(
                [RSCRIPT, str(tmp / "run.R"), str(tmp / "jobs.txt")],
                cwd=tmp, stdout=subprocess.DEVNULL, stderr=subprocess.PIPE, text=True,
            )
            for _ in range(min(WORKERS, len(todo)))
        ]
        errors = "".join(p.communicate()[1] for p in procs)
        for topic in todo:
            f = tmp / f"{topic}.secs"
            if f.exists():
                secs[topic] = f.read_text().strip()

        for topic in todo:
            md = tmp / f"{topic}.md"
            if not md.exists():
                print(f"examples: {topic} FAILED")
                keys.pop(topic)
                continue
            result[topic] = blocks(md.read_text(encoding="utf-8"), topic)
            dest = FIGS / topic
            dest.mkdir(parents=True, exist_ok=True)
            for f in dest.glob("*.svg"):
                f.unlink()
            for f in (tmp / "figs" / topic).glob("*.svg"):
                (dest / f.name).write_bytes(f.read_bytes())
            print(f"examples: {topic} ({sum('img' in b for b in result[topic])} figures)")
        if len(result) < len(want):
            print(errors[-2000:])

    out = {**old, **result} if named else result
    path.write_text(json.dumps(out, indent=1), encoding="utf-8")
    sync_cache.save("examples", {**stored, **keys} if named else keys)
    sync_cache.save("examples-secs", secs)


if __name__ == "__main__":
    sys.exit(main())
