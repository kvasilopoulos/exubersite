# Changelog

## 2026-12

### Added

- The site has two versions. The main address documents the released packages, and `/dev` documents the development code. A switch in the header moves between them.
- Every method family has one page with tabs for the guide, the functions and the replication record. Detect and Volatility also have a methodology tab.
- Guide examples show R and Python side by side with real output, and the site remembers the language you choose.
- The Date guide starts with `datestamp()`. Other estimators, root inference and experimental methods have their own pages.
- A page compares the default settings with those of each paper, with the measured gain of every setting we recommend and a link to its script. It is in the development version of the site for now.
- A changelog lists the versions of exuber, pyexuber and exubercore on one page, by date, and can show one package at a time. It is in the development version of the site for now.
- Search covers the full text of the site, works from the keyboard and jumps to the match.
- The parity table shows which methods each package has, and every replication script is published with its output.
- The speed comparison has its own page, which explains how the timings were made.
- The site has a page for missing addresses, a sitemap, `llms.txt`, a share image and a citation for the package.
- Visitor statistics are collected only after you accept them. "Cookie settings" in the footer changes the choice.

### Changed

- The site has a new design and a home page built around a real `radf()` result.
- Text runs over the full width of its column on every page, as code and tables do.
- The header groups the pages into a Methods menu and a Workflow menu.
- The install instructions use CRAN for exuber 2.0.0 and PyPI for pyexuber 0.2.0.
- Old addresses redirect permanently to the new pages.

### Fixed

- Pages no longer scroll sideways on wide screens, and the install commands fit on a phone.
- Links go straight to the page without an extra redirect.
- Code colours have enough contrast to read.

## 2026-11

### Changed

- The site moved from Netlify to Cloudflare.

## 2026-10

### Added

- The guide covers the methods beyond the basic test: volatility, dating, monitoring, multivariate and alternative tests, and simulation.
- Reference pages show the printed output and plots of each example.
- A speed page compares `radf()` with other software.
- Guide pages have previous and next links.
- The install guide covers pyexuber, which is now on PyPI.

### Changed

- The text was rewritten in plainer language.
- Formulas in the replication notes are typeset.

### Fixed

- Pages no longer scroll sideways on phones.

## 2026-09

### Added

- The critical values page describes the shared store, which covers lags 0 to 4 and up to 4,000 observations.
- The guide covers every source of critical values.

## 2026-08

### Added

- First version of the site, with the methodology, the settings and the critical values.
- A function reference, a replication section and search.
