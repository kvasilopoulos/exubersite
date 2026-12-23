// llms.txt: a plain-text map of the site for language-model crawlers, built
// from src/families.ts so it follows the site without a second list to edit.
import { menuGroups } from "../families";
import { suite } from "../data/suite";

const site = "https://exuber.kvasilopoulos.com";

export function GET() {
  const lines = [
    "# exuber",
    "",
    "> Recursive right-tailed unit root tests (ADF, SADF, GSADF, BSADF; Phillips, Shi and Yu 2015) for detecting explosive dynamics and bubbles in time series, in R, Python and C++. Each method is replicated against its source paper.",
    "",
    "## Packages",
    "",
    ...suite.map((s) => `- [${s.name}](${s.href}): ${s.lang}. ${s.description}`),
    "",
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
    `- [Replication record](${site}/replication): the source paper's numbers, ours, and the script behind each.`,
    "",
  ];
  return new Response(lines.join("\n"), { headers: { "Content-Type": "text/plain; charset=utf-8" } });
}
