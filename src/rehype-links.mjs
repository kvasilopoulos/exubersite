// Fixes up rendered markdown, whose sources (docs/ and the vignettes) are
// vendored and must not be hand-edited: old internal links go to their current
// paths, a link whose text is a file name in docs/ gets a readable one, and
// guide figures get their alt text.
import { currentHref } from "./redirects.mjs";
import { figureAlt } from "./figure-alt.mjs";

const noteName = {
  "alternative-paradigms.md": "note on the alternative tests",
  "core-workflow.md": "note on the core workflow",
  "dating-and-root-inference.md": "note on dating and root inference",
  "monitoring.md": "note on monitoring",
  "multivariate.md": "note on the multivariate tests",
  "references.md": "bibliography",
  "simulation-dgps.md": "note on the simulators",
  "volatility-robustness.md": "note on the volatility-robust tests",
};

export default function rehypeLinks() {
  const walk = (node) => {
    if (node.type === "element" && node.tagName === "a" && typeof node.properties?.href === "string") {
      node.properties.href = currentHref(node.properties.href);
      const only = node.children?.length === 1 ? node.children[0] : null;
      const text = only?.type === "text" ? only : only?.children?.[0]; // plain, or in <code>
      if (text && noteName[text.value]) node.children = [{ type: "text", value: noteName[text.value] }];
    }
    if (node.type === "element" && node.tagName === "img" && /^\/guide-figs\//.test(node.properties?.src ?? "")) {
      const file = node.properties.src.replace(/^.*\//, "");
      if (!figureAlt[file]) throw new Error(`${file} has no alt text: describe it in src/figure-alt.mjs`);
      node.properties.alt = figureAlt[file];
    }
    node.children?.forEach(walk);
  };
  return walk;
}
