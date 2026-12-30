// llms.txt: a plain-text map of the site for language-model crawlers, built
// from src/families.ts so it follows the site without a second list to edit.
import { menuGroups } from "../families";
import { hasChangelog } from "../nav";
import { suite, examples } from "../data/suite";
import { SITE as site, paper } from "../seo";

export function GET() {
  const lines = [
    "# exuber",
    "",
    "> Recursive right-tailed unit root tests (ADF, SADF, GSADF, BSADF; Phillips, Shi and Yu 2015) for detecting explosive dynamics and bubbles in time series, in R, Python and C++. The methods are checked against their source papers.",
    "",
    "A series is explosive when it grows faster than a random walk would allow, which is the signature of a bubble. SADF takes the largest right-tailed ADF statistic over windows that start at the first observation, GSADF lets the start of the window vary too, and BSADF gives one statistic per date, which dates the episodes.",
    "",
    "## Packages",
    "",
    ...suite.map((s) => `- [${s.name}](${s.href}): ${s.lang}. ${s.description}`),
    "",
    "## Example",
    "",
    ...examples.filter((e) => e.label !== "C++").flatMap((e) => ["```" + e.lang, e.code, "```", ""]),
    ...(["Methods", "Workflow"] as const).flatMap((menu) => [
      `## ${menu}`,
      "",
      ...menuGroups(menu).flatMap((g) => g.families).map((f) => `- [${f.label}](${site}/${f.slug}): ${f.question} ${f.blurb}`),
      "",
    ]),
    "## Reference",
    "",
    `- [Get started](${site}/start): install exuber in R, Python or C++, and find the page that answers your question.`,
    `- [Function reference](${site}/reference): every exported function with usage, arguments and examples.`,
    `- [Speed](${site}/speed): how long radf() takes next to other software and in R and Python, and how the timings were made.`,
    ...(hasChangelog ? [`- [Changelog](${site}/changelog): what changed in each version of exuber, pyexuber and exubercore.`] : []),
    `- [Replication record](${site}/replication): the source paper's numbers, ours, and the script behind each.`,
    `- [Full text](${site}/llms-full.txt): the guides as one markdown file.`,
    "",
    "## Citation",
    "",
    paper.text,
    "",
  ];
  return new Response(lines.join("\n"), { headers: { "Content-Type": "text/plain; charset=utf-8" } });
}
