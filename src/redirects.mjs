// Old paths to new ones. The guide and replication sections were folded into
// the method families (see src/families.ts), so every old URL maps to a tab of
// a family page. astro.config.mjs turns this into redirect pages, and
// rehype-links.mjs rewrites the same paths inside the generated markdown, which
// is vendored from docs/ and the vignettes and still links to the old routes.
export const redirects = {
  "/guide": "/start",
  "/guide/methodology": "/detect/methodology",
  "/guide/critical-values": "/critical-values",
  "/guide/settings": "/critical-values",
  "/guide/pipeline": "/results",
  "/guide/results": "/results",
  "/guide/plotting": "/plotting",
  "/guide/dating": "/date",
  // Not old URLs: sync_guide.py links a vignette to /guide/<page id>, and these
  // map the Date guide's later pages (split out 2026-12) to their routes.
  "/guide/dating-methods": "/date/estimators",
  "/guide/root-inference": "/date/root-inference",
  "/guide/experimental": "/date/experimental",
  "/guide/volatility-robustness": "/volatility",
  "/guide/monitoring": "/monitor",
  "/guide/multivariate": "/panel",
  "/guide/alternatives": "/alternatives",
  "/guide/simulation": "/simulate",
  "/replication/speed": "/speed",
  // The timings were the Replication tab of Detect until 2026-12.
  "/detect/replication": "/speed",
  "/replication/dating-and-root-inference": "/date/replication",
  "/replication/volatility-robustness": "/volatility/replication",
  "/replication/monitoring": "/monitor/replication",
  "/replication/multivariate": "/panel/replication",
  "/replication/alternative-paradigms": "/alternatives/replication",
  "/replication/simulation-dgps": "/simulate/replication",
  // Critical values and the results pipeline were Detect guide pages until
  // 2026-12, when they moved to the Workflow section.
  "/detect/critical-values": "/critical-values",
  "/detect/pipeline": "/results",
  // Older moves, kept so that bookmarks from before 2026 still land.
  "/methodology": "/detect/methodology",
  "/settings": "/critical-values",
  "/suite": "/#suite",
};

/** Map an internal href to its current path, keeping any #fragment. */
export function currentHref(href) {
  const m = /^(\/[^#?]*?)\/?([?#].*)?$/.exec(href);
  if (!m) return href;
  const to = redirects[m[1]];
  return to ? to + (m[2] ?? "") : href;
}
