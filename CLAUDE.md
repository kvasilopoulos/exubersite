# website

An Astro and Tailwind v4 site with the methodology, the calculation-suite
docs, the replication record and a generated reference index. It is deployed
at [exuber.kvasilopoulos.com](https://exuber.kvasilopoulos.com/).

## Commands

```sh
npm run dev           # local dev server
npm run build         # both states (release at /, main at /dev), then the link check
npm run preview       # serve the build locally
npm run check:links   # scripts/check-links.mjs
npm run sync          # scripts/sync_content.py, see below
```

## Site structure: families in two menus

The site is organised by family, and the header groups the families into two
menus. Methods holds the families that answer a question about the data:
Detect, Date and Monitor (the core path), Volatility and Alternatives (when
assumptions fail) and Panel (beyond one series). Workflow holds the families
that apply to every method: Critical values, Results, Plotting and Simulate.
Each family is one page with up to four tabs at `/<family>` (Guide),
Methodology, `/<family>/functions` and `/<family>/replication`; a family
without a replication note or a methodology page has no such tab. Family URLs
are flat (`/plotting`, not `/workflow/plotting`), so moving a family between
menus never changes a URL.

`src/families.ts` is the only place that says which guide page, replication
note, pkgdown groups (or `pick`, a name pattern across all groups, as for the
`autoplot()` methods), menu section and related families belong to a family.
The header, the footer, the home page, `/start`, the 404 page, `llms.txt`, the
search index and the routes under `src/pages/[family]/` all read it. A new
family is one entry there; a new menu group is one entry in its `sections`.
Detect, Date and Critical values have hand-written guide pages
(`src/pages/detect/`, `src/pages/date/`, `src/pages/critical-values/`), marked
by a first guide entry without an `id`; the other families open on a knitted
vignette. A family can have further guide pages, each knitted from one
vignette and served at its `href` by `src/pages/[family]/[page].astro`: Date
continues with `/date/estimators`, `/date/root-inference` and
`/date/experimental`. `/start` (Get started)
holds installation and the question-to-family map. `/reference` and
`/replication` (the overview and the bibliography) keep their own docs layout,
as does `/speed`, the timings of `radf()` and how they were made (in the
Workflow menu through `src/nav.ts`). The home page
repeats its `n = 1000` table, so change `timings` in `src/pages/index.astro`
together with `docs/speed.md`.

`src/layouts/FamilyLayout.astro` is the secondary navigation: the menu and
section above the title, tabs that stick under the header, one right rail with
the page headings, the main functions and the related families (no left rail:
the header menus already list every family), a collapsible "On this page" on small screens, and a
pager that walks the guide pages and then the families in `families` order.

The old `/guide/*` and `/replication/<family>` URLs redirect to the family
tabs, and `/detect/critical-values` and `/detect/pipeline` (the Detect guide
pages before 2026-12) redirect to `/critical-values` and `/results`. The map is `src/redirects.mjs`, which `astro.config.mjs` turns into
redirect pages and `src/rehype-links.mjs` applies to links inside the
generated markdown, so the vendored content can keep its old links. Add an
entry there whenever a route moves.

The home page chart is real exuber output: `scripts/home_chart.R` writes
`src/data/home-chart.json` and `src/components/HomeChart.astro` draws it at
build time. The Detect and Date guides run the same example and show the same
chart, plus the console output of `summary()` and `datestamp()` that the
script saves, so the R code in `src/data/suite.ts` must stay the code the
script runs. The versions in its table come from `src/data/versions.json`,
which `npm run sync` writes from exuber's `DESCRIPTION` (`2.0.0.9000`
between releases), pyexuber's git tags (the version setuptools-scm builds,
such as `0.2.1.dev22`) and the exubercore commit both pin (`0.7.0+1`, one
commit past `v0.7.0`); the release build writes the released ones
from `RELEASE` instead. Re-run the script after a change to `radf()`, `radf_mc_cv()`,
`datestamp()` or `sim_psy1()`, with `R_LIBS` pointing at a library that has
the development exuber, as for the guide sync below.

"Your own series" on `/detect` uses `public/data/us-house-prices.csv`: the
FHFA all-transactions index (FRED `USSTHPI`) divided by the quarterly mean of
the consumer price index (FRED `CPIAUCSL`), 1975 Q1 = 100, downloaded
2026-12-30. `scripts/own_data.R` writes `src/own-data.json` from it, and
`scripts/own_data.py` adds what the Python tab prints. Both run against the
released packages, because the page is the same in both states. Re-run the R
script first if the file or a release changes, then read the page's prose
again: it quotes the GSADF statistic.

Python draws different random numbers from R for the same seed. The Python
tabs in `src/data/suite.ts` use seed 6, because the series of seed 7 has no
significant bubble and `exuber.autoplot()` then stops with an error.

## Guide pages: generated from the vignettes

`src/content/guide/*.md` and `public/guide-figs/` are generated by
`scripts/sync_guide.py`, which knits the `exuber/vignettes/*.Rmd` files with
real output. The vignettes are the source, so edit them and re-run
`R_LIBS=<lib with exuber> python scripts/sync_guide.py`. The library must hold
the development exuber: an older release in the default library may lack
functions the vignettes call, and their chunks then knit as errors. The page list, titles
and the vignette-to-page mapping live in the `PAGES` table at the top of the
script. Each page links to its replication note through the `family` field.
The guide is the entry point for users. Replication and reference are
extensions for readers who want to check the work or look up a function.

An R chunk gets a Python tab when `scripts/guide_python/<vignette>.py` has a
cell `# %% <chunk label>`. The sync runs each companion with
`scripts/run_guide_python.py` against the released pyexuber (`PYEXUBER` in
`sync_guide.py`, in a throwaway `uv run --with` environment), so the Python
output is real too, and it fails on a cell whose label matches no chunk. Leave
a chunk R only when Python cannot run it: `exuber_functions()` (no Python
twin), ggplot code, and for now every plot. pyexuber 0.2.0 has `autoplot()`
for a `radf()` result with its critical values and `autoplot_datestamp()` for
the dated episodes (the `[plot]` extra), but `run_guide_python.py` captures
printed text only. A Python plot tab needs that script to save each
matplotlib figure next to the knitr figures and `PYEXUBER` to name
`pyexuber[plot]`. The plots of the other result classes (tests, dating
estimators, monitors, multivariate methods) have no Python twin.
R's bundled `sim_data` and unseeded `rnorm()` draws are no reason to skip a
chunk: simulate the series in the companion with `exuber.sim` or numpy, and
pick a seed whose output tells the story the vignette's prose tells.
Python seeds numpy, so the same seed gives a different series from R. Seed
every random call in a companion, including `e = sim_vol_break(..., seed=)`,
which R covers through `sim_psy1(seed =)` and Python does not. Bump
`PYEXUBER` after a pyexuber release and re-sync.
From pyexuber 0.2.0 on, results print in the layout of exuber's R print
methods (header line, one table per series), so `run_guide_python.py` prints
them as they are. The values and the 0-based positions are unchanged.

The syncs skip work whose inputs have not changed. `scripts/sync_cache.py`
hashes the exuber sources (`R/`, `src/`, `inst/`, `data/`, `DESCRIPTION`,
`NAMESPACE`). `sync_all.py` reinstalls exuber into `.rlib` only when that hash
changes (without help pages or byte code, compiling in parallel), and reruns
`home_chart.R` only when the hash or the script changes. `sync_guide.py` knits
only the vignettes whose text, Python companion, `run_guide_python.py` or
package hash changed, up to
eight at a time, and takes the rest from `.cache/guide`. `sync_examples.py`
reruns only the topics whose example code or package hash changed, in up to
eight R sessions that each load exuber once and take topics from one queue,
slowest first by the last run's times. The guide and the examples run one
after the other, because each is already parallel inside.
`.cache/` is git-ignored. Delete it to force a full run, for example after an
upgrade of R or of a package the vignettes use, which the hash does not see.

The reader's language choice is site-wide: `src/lang.ts` stores it, and both
`CodeTabs.astro` (Detect) and `LangTabs.astro` (the guide pairs) follow it, so
picking Python anywhere switches every page. On Windows, `subprocess` cannot
see the Bash `Rscript` wrapper, so pass
`RSCRIPT="$(Rscript -e 'cat(file.path(R.home("bin"), "Rscript.exe"))')"`.

`src/figure-alt.mjs` holds the alternative text of every guide figure, and
`src/rehype-links.mjs` adds it when the page is built. A guide figure without
an entry fails the build, so add one line there for each new plot.

## Content sync: generated files, do not hand-edit

Some sections of the site have no source content in this repo. Their content is
vendored from the project root, which sits outside this git repo and outside
the Cloudflare build (Workers Builds only checks out this repo, `website/`):

- The curated subset of `docs/*.md` (the `PAGES` list at the top of
  `scripts/sync_content.py`) goes to `src/content/replication/*.md`. Every
  `docs/replication/**/*.R` goes to `src/replication-code/*.R`. `docs/speed.md`
  goes to `src/speed/speed.md`, outside the content of the two states.
- The "What's actually implemented" table in `docs/README.md` goes to
  `src/data/replication-table.json`, the flat per-method index on
  `/replication`. Its `Family` column must be a published page slug.
- `docs/parity.md` is one of those pages, but `/replication/parity` does not
  render it as markdown: `src/parity.ts` parses its tables (one row per method,
  six columns) and `src/pages/replication/parity.astro` draws one row per
  method, so keep the six-column table format in the source. The home page
  counts the implemented methods per section from the same parser.
- `exuber/_pkgdown.yml` and every `exuber/man/*.Rd` go to
  `src/data/reference.json` through a hand-written Rd parser (not
  `tools::parse_Rd()`). The file holds the full usage, arguments, value,
  examples and seealso, so `/reference/<topic>` renders on this site and does
  not link out to pkgdown. Pages import it through `src/reference.ts`, which
  replaces the `docs/<x>.md` paths in its text with words a reader can use.
- `src/python-signatures.json` holds the arguments of the pyexuber functions
  listed on `/reference`. `scripts/python_signatures.py` writes it from the
  released pyexuber (its header has the command). Re-run it after a pyexuber
  release.
- `exuber/NEWS.md` and the `CHANGELOG.md` of pyexuber and exubercore go to
  `src/content/changelog/changelog.md`, the page `/changelog` (linked from the
  footer), newest first. A version has the date of the commit its git tag
  points at (the tag itself can be younger), so a new version heading needs its
  tag before the sync runs. A development version has the date of the last
  commit to its changelog.
  The release content of exuber 2.0.0 has no changelog, so the page exists on
  `/dev` only until the next `release/exuber-*` tag.

The sync drops anything in `docs/*.md` marked `<!-- site:omit -->`: a block
between `<!-- site:omit -->` and `<!-- /site:omit -->` lines, or a single line
(a table row) ending with the marker. Use it for methods that were evaluated
and not implemented, out-of-scope papers and backlog lists, which stay in
`docs/` and do not belong on the site (convention in `docs/README.md`).

Edit the source, which is `docs/*.md` or the roxygen comments in
`exuber/R/*.R`. Never edit `src/content/replication/*.md` or
`src/data/reference.json` directly. After a source change, re-run
`npm run sync` (it needs PyYAML: `pip install pyyaml`), then
`npm run build`, which ends with the link check. The source lives outside this repo, so
this is a manual step and not part of CI. Nothing updates the vendored copy
automatically.

## Two states: release at /, development at /dev

The site is served in two states from one build, and both use the code of
`main`, so they share one design. They differ in content only. `/` shows the
content generated for the current CRAN and PyPI versions, taken from the tag
named by `RELEASE` in `scripts/build.mjs` (now `release/exuber-2.0.0`, commit
b08e346 of 2026-12-18, for exuber 2.0.0 and pyexuber 0.2.0). `/dev/` shows
the content of `main`. Content is what the syncs generate, listed in `CONTENT`
in that script: `src/content/`, `src/data/*.json`, `src/replication-code/`,
`public/guide-figs/` and `public/reference-figs/`. The speed note and its
figures (`src/speed/`, `public/speed/`) name the versions they timed and come
from `main` in both states.
Hand-written pages and `src/data/suite.ts` come from `main` in both states;
the versions in the home page's table are content (`versions.json`).

`scripts/build.mjs` builds `main`, then a copy of `main` with the tag's
content in place of its own, and moves the `main` build under `/dev/` by
rewriting every root-relative URL in its pages, scripts, styles and data, so
the source keeps plain `/detect` links and `npm run dev` still serves `main`
at `/`. It adds a Release | Dev toggle to the header of every page (right of
Search, and in the Menu panel on a phone), which opens the same page in the
other state (or that state's home page when the page exists in only one),
marks the dev pages `noindex` and leaves them out of the sitemap. Code on
`main` must therefore build against the release content too: a family whose
replication note is missing from it loses its Replication tab
(`src/families.ts`), and the same care applies to any new code that expects a
content file.

It also puts a line under the header of every development page that says how to
install the code from GitHub and links to the released version of the page.
`public/_headers` tells Cloudflare to cache the hashed `/_astro/` files for a
year, in both states.

At a CRAN or PyPI release, once `main` documents it: tag that commit
`release/exuber-<version>`, set `RELEASE` (the tag and the released versions) in
`scripts/build.mjs`, push the tag, then push `main`.

## Deploy mechanism

Cloudflare Workers Builds builds (`npm run build`) and deploys (`npx wrangler deploy`, serving `dist/`, see `wrangler.jsonc`) on every push to `main`. There is no separate deploy step and no staging gate, so pushing to
`main` ships to production immediately. The build ends with the link check,
so a broken internal link fails the build and the live site stays as it was. Confirm before pushing, and prefer a
branch and pull request if the change needs review first.

## Analytics

`src/components/Analytics.astro`, included by `Base.astro`, holds the Google
Analytics tag (`G-E7MXGFPF60`, property "exuber.kvasilopoulos.com" in the
"kvasilopoulo" Analytics account). It loads nothing from Google until the
reader accepts in the consent box, and never on another hostname, so local
builds are not counted. "Cookie settings" in the footer reopens the box.
Pages of the development state show up under `/dev/`.

## Search and answer engines

`src/seo.ts` holds what a search result shows when the visible title is too
short for one: a title and description per path, the schema.org data
(breadcrumbs and `TechArticle` on inner pages, `SoftwareSourceCode` on the
home page) and the JSS citation that `/start#cite` and `llms.txt` print. A new
page needs an entry there if its own title does not stand alone. Reference
pages build theirs from the Rd title and description. `llms.txt` is the map
for language models and `llms-full.txt` holds the guides as one file.
`scripts/build.mjs` writes `src/redirects.mjs` to `dist/_redirects`, so old
URLs answer with a 301 on Cloudflare. `public/og.png` (1200 by 630) is the
image of shared links. Search Console has the property
`https://exuber.kvasilopoulos.com/`, verified by the meta tag in `Base.astro`.

## Writing style (all user-facing text)

Applies to READMEs, vignettes, the website, `docs/`, NEWS/CHANGELOG,
roxygen and docstrings, and any prose a reader sees. Code comments and
CLAUDE.md files follow it too.

**Voice.** An applied economist writing for colleagues who also want
ordinary readers to be able to run the test. Precise, sober, a little
plain-spoken. Define a term at first use (what "explosive" means, what a
critical value is for) and give the idea in words before the formula.

**Rewrite, do not substitute.** Swapping an em dash for a comma, colon or
hyphen keeps the machine-written rhythm and is not acceptable. If a
sentence needed a dash, it was carrying two thoughts: split it into two
sentences, or fold the aside into the grammar (a relative clause, a
parenthesis only for a true aside, or a separate sentence). No U+2014 and
no spaced hyphen standing in for one. En dashes stay for numeric ranges
and joint names (Phillips–Shi–Yu).

**Patterns to remove at the sentence level.**
- Fragments stacked for effect, and "X, not Y" or "not just X, but Y"
  framings. State the claim directly.
- Triplets used for rhythm, and sentences that announce what they are about
  to say ("Importantly,", "It is worth noting that", "In essence").
- Telegraphic notes (dropped articles, arrows, semicolon chains, "confirmed,
  zero new code"). Write full sentences with a subject and a verb.
- Status-report voice: "genuinely", "confirmed", "now done", "picked
  clean", "the most topical candidate". Say what is true and give the date
  if it matters.
- Marketing and filler words: seamlessly, robust (unless a statistical
  sense is stated), leverage, delve, comprehensive, powerful, crucial,
  landscape, journey, "under the hood", "a rich set of".
- Hedge stacks, and bold used as emphasis inside running prose.
- Self-reference to the writing process ("this resolves the question this
  file flagged", "an earlier pass"). Keep history in dated notes, not in
  the body of explanations.

**Do keep.** Formulas, numbers, citations, function names and every fact.
This is a change of language, not of content. Vary sentence length. Prefer
"we" or the imperative to the passive, and say what a function does and
when to use it before how it works.

<!-- knowledge:start -->
## Knowledge wiki
This repo's wiki lives in `./wiki` (committed with the code; overview: `wiki/website.md`). It is linked into the
shared vault at `./knowledge` (-> C:\Users\User\knowledge), where `knowledge/CLAUDE.md` holds the rules (frontmatter, wikilinks, INGEST/QUERY/LINT).
- Open work: skill `task`, board `knowledge/tasks/website/BOARD.md`. No other task or todo list. Work for another repo: `python knowledge/scripts/tasks.py add --repo <name> --group Triage "..."`.
- Write the wiki to the repo wiki standard: `knowledge/REPO-WIKI.md` (layout, page types, frontmatter, links). Scaffold pages with `python knowledge/scripts/new_page.py website architecture|decision|runbook|integration|concept "<Title>"`.
- Update the wiki page that describes a behaviour in the same change that alters it; then run `python knowledge/scripts/reindex.py` and `python knowledge/scripts/lint.py`.
- Find things with `python knowledge/scripts/search.py "<terms>"` before browsing `knowledge/wiki/INDEX.md`. Never edit `knowledge/raw/`.
<!-- knowledge:end -->
