---
title: website
type: project
status: active
created: 2026-12-03
updated: 2026-12-30
sources: []
tags: [project, tool]
verified_commit: 74e5e0f14220c49db4886535a2b0fc77119a08fb
files: [package.json, astro.config.mjs, wrangler.jsonc, scripts, src]
---
# website

Public site of the exuber project, at [exuber.kvasilopoulos.com](https://exuber.kvasilopoulos.com/): guides, function reference and replication record for the R and Python packages. The GitHub repo is `kvasilopoulos/exubersite`.

## Stack
Astro with Tailwind, built to static files and served by a Cloudflare Worker.

## Run and test
`npm run dev` for a local server. `npm run build` builds the site and then checks every internal link. `npm run sync:all` regenerates the content that comes from the other repos.

## Layout
- `src/families.ts` decides which guide, functions and replication note belong to each family page
- `src/content/`, `src/replication-code/`, `public/guide-figs/`, `public/reference-figs/` mostly generated files. The sources are the vignettes and help pages of `exuber` and the `docs/` folder of the umbrella repo, so edit those and sync again
- `public/data/` the house price series that the Detect page tests, with its source and scripts described in `CLAUDE.md`
- `src/figure-alt.mjs` the alternative text of the guide figures. A figure without one fails the build
- `scripts/` the syncs, the build and the link check

## Deploy
Every push to `main` goes live, with no staging step. A broken internal link fails the build and leaves the live site as it was. `/` shows the released version named in `scripts/build.mjs`, and `/dev` shows `main`.

Related: [[projects/exuber/exuber]] and [[projects/pyexuber/pyexuber]] are the packages it documents; [[projects/exuber-project/exuber-project]] is the umbrella repo. [[conventions]].
