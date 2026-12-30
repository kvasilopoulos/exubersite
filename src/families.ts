// The site is organised by family. A method family answers one question about
// the data (Detect, Date, Monitor, ...); a workflow family covers something
// that applies to every method (critical values, results, plots, simulation).
// Each family page has up to four tabs: Guide (how to run the methods),
// Methodology, Functions (the reference entries) and Replication (the
// validation note). This file is the only place that says which guide page,
// replication note and pkgdown groups belong to a family, and which menu
// group it sits in; the header, the home page and the family routes all read it.
import reference from "./reference";

export type Tab = "guide" | "methodology" | "functions" | "replication";

/** The menu groups, in order. The first three make up Methods; the last is Workflow. */
export const sections = [
  { id: "core", menu: "Methods", label: "The core path" },
  { id: "assumptions", menu: "Methods", label: "When assumptions fail" },
  { id: "multi", menu: "Methods", label: "Beyond one series" },
  { id: "workflow", menu: "Workflow", label: "For every method" },
] as const;
export type SectionId = (typeof sections)[number]["id"];

export interface Family {
  slug: string;
  label: string;
  section: SectionId;
  question: string;
  blurb: string;
  /** Guide pages in reading order. The first one is the family's landing page;
   *  a page with an id is knitted from a vignette, one without is hand-written. */
  guide: { href: string; label: string; id?: string }[];
  /** Page of a Methodology tab, for a family whose theory needs more than the guide. */
  methodology?: string;
  /** Id of the note in src/content/methodology, when the tab is generated rather than hand-written. */
  methodologyNote?: string;
  /** Id of the note in src/content/replication, when the family has one. */
  replication?: string;
  /** pkgdown groups, or one subtitle of a group, whose functions belong here. */
  groups: { title: string; subtitle?: string }[];
  /** Entries picked by name from every group, for a family that cuts across them. */
  pick?: { title: string; desc: string; name: RegExp };
  /** Slugs of the families a reader of this one is likely to need next. */
  related: string[];
}

export const families: Family[] = [
  {
    slug: "detect",
    label: "Detect",
    section: "core",
    question: "Is there a bubble at all?",
    blurb: "Test a series for a bubble with radf(), and read the result against its critical values.",
    guide: [{ href: "/detect", label: "Running the test" }],
    methodology: "/detect/methodology",
    groups: [
      { title: "Recursive Augmented Dickey-Fuller", subtitle: "radf()" },
      { title: "Analysis", subtitle: "diagnostics()" },
    ],
    related: ["critical-values", "results", "date"],
  },
  {
    slug: "date",
    label: "Date",
    section: "core",
    question: "When did it start, and when did it end?",
    blurb: "Date a bubble you already believe is there, and estimate how fast it grows.",
    guide: [
      { href: "/date", label: "Date with datestamp()" },
      { href: "/date/estimators", label: "Other estimators", id: "dating-methods" },
      { href: "/date/root-inference", label: "Root inference", id: "root-inference" },
      { href: "/date/experimental", label: "Experimental methods", id: "experimental" },
    ],
    replication: "dating-and-root-inference",
    groups: [
      { title: "Analysis", subtitle: "datestamp()" },
      { title: "Analysis", subtitle: "rootstamp()" },
      { title: "Dating procedures" },
    ],
    related: ["detect", "monitor", "plotting"],
  },
  {
    slug: "monitor",
    label: "Monitor",
    section: "core",
    question: "Is it happening right now?",
    blurb: "Watch new observations arrive and raise an alarm the first time a boundary is crossed.",
    guide: [{ href: "/monitor", label: "Real-time monitoring", id: "monitoring" }],
    replication: "monitoring",
    groups: [{ title: "Real-time monitoring" }],
    related: ["detect", "alternatives", "critical-values"],
  },
  {
    slug: "volatility",
    label: "Volatility",
    section: "assumptions",
    question: "Is it a bubble, or only volatility?",
    blurb: "What to do when the variance of your series changes over time and the standard critical values over-reject.",
    guide: [{ href: "/volatility", label: "Volatility-robustness tests", id: "volatility-robustness" }],
    methodology: "/volatility/methodology",
    methodologyNote: "volatility-robustness",
    replication: "volatility-robustness",
    groups: [
      { title: "Heteroskedasticity-robust (time-transformed)" },
      { title: "Volatility-robust (other routes)" },
    ],
    related: ["critical-values", "alternatives", "simulate"],
  },
  {
    slug: "alternatives",
    label: "Alternatives",
    section: "assumptions",
    question: "What if the bubble is weak, or its growth keeps changing?",
    blurb: "Tests that do not rely on the recursive ADF regressions of radf(): the locally best invariant test, a test for a growth rate that varies, and quantile tests for heavy-tailed data.",
    guide: [{ href: "/alternatives", label: "Alternative paradigms", id: "alternatives" }],
    replication: "alternative-paradigms",
    groups: [
      { title: "Real-time monitoring", subtitle: "monitor_lbi()" },
      { title: "Real-time monitoring", subtitle: "monitor_quantile()" },
      { title: "Volatility-robust (other routes)", subtitle: "ssu_test()" },
    ],
    related: ["monitor", "volatility"],
  },
  {
    slug: "panel",
    label: "Panel",
    section: "multi",
    question: "Is it one market, or many?",
    blurb: "Test many series at once for a common bubble, or take two series and ask whether they bubble together and whether a bubble in one spills into the other.",
    guide: [{ href: "/panel", label: "Multivariate bubble tests", id: "multivariate" }],
    replication: "multivariate",
    groups: [{ title: "Multivariate / panel bubble tests" }],
    related: ["detect", "critical-values"],
  },
  {
    slug: "critical-values",
    label: "Critical values",
    section: "workflow",
    question: "Which threshold should the statistic beat?",
    blurb: "The two settings of radf(), and the precomputed, Monte Carlo and bootstrap critical values a statistic is read against.",
    guide: [{ href: "/critical-values", label: "Settings and critical values" }],
    replication: "core-workflow",
    groups: [
      { title: "Recursive Augmented Dickey-Fuller", subtitle: "Critical values" },
      { title: "Helpers" },
    ],
    related: ["detect", "volatility", "simulate"],
  },
  {
    slug: "results",
    label: "Results",
    section: "workflow",
    question: "How do I read and reshape the output?",
    blurb: "How a result flows through summary(), diagnostics(), datestamp() and tidy(), and which functions plug into that pipeline.",
    guide: [{ href: "/results", label: "Results and tidying", id: "results" }],
    groups: [
      { title: "Analysis", subtitle: "diagnostics()" },
      { title: "Recursive Augmented Dickey-Fuller", subtitle: "Joining statistics and critical values" },
    ],
    related: ["plotting", "detect", "date"],
  },
  {
    slug: "plotting",
    label: "Plotting",
    section: "workflow",
    question: "How do I show the result?",
    blurb: "Every result object has an autoplot() method that returns an ordinary ggplot, ready for themes, scales and extra layers. In Python, exuber.autoplot() and exuber.autoplot_datestamp() draw the radf() and datestamp() plots with matplotlib.",
    guide: [{ href: "/plotting", label: "Plotting", id: "plotting" }],
    groups: [],
    pick: {
      title: "autoplot() methods",
      desc: "One method for each result class. Each returns a ggplot object.",
      name: /^(autoplot\.|scale_exuber_manual$)/,
    },
    related: ["results", "date"],
  },
  {
    slug: "simulate",
    label: "Simulate",
    section: "workflow",
    question: "What would a bubble look like?",
    blurb: "Generate bubble data to study size, power and detection delay.",
    guide: [{ href: "/simulate", label: "Simulating bubbles", id: "simulation" }],
    replication: "simulation-dgps",
    groups: [{ title: "Simulation" }],
    related: ["critical-values", "volatility"],
  },
];

// The release build (scripts/build.mjs) pairs this code with older content, so
// a family keeps its Replication tab only when its note is in the content.
const notes = new Set(Object.keys(import.meta.glob("./content/replication/*.md")).map((p) => p.replace(/^.*\/|\.md$/g, "")));
for (const f of families) if (f.replication && !notes.has(f.replication)) delete f.replication;

export const bySlug = (slug: string) => families.find((f) => f.slug === slug)!;

export const sectionOf = (f: Family) => sections.find((s) => s.id === f.section)!;

/** The families of one menu ("Methods" or "Workflow"), grouped by section. */
export const menuGroups = (menu: "Methods" | "Workflow") =>
  sections
    .filter((s) => s.menu === menu)
    .map((s) => ({ ...s, families: families.filter((f) => f.section === s.id) }));

/** The family whose Replication tab shows this note, if any. */
export const familyOfReplication = (id: string | null | undefined) =>
  id ? families.find((f) => f.replication === id) : undefined;

type Entry = { name: string; topic: string; title: string };
type Section = { subtitle: string | null; desc: string; entries: Entry[] };

/** The family's reference entries, section by section, in pkgdown order. */
export function familySections(f: Family): { title: string; desc: string; entries: Entry[] }[] {
  const grouped = f.groups.flatMap(({ title, subtitle }) => {
    const group = reference.r.find((g) => g.title === title);
    if (!group) throw new Error(`families.ts: no pkgdown group "${title}"`);
    const sections = (group.sections as Section[]).filter((s) => !subtitle || s.subtitle === subtitle);
    if (subtitle && sections.length === 0) throw new Error(`families.ts: no subtitle "${subtitle}" in "${title}"`);
    return sections.map((s) => ({
      title: s.subtitle ?? group.title,
      desc: s.desc || (subtitle ? "" : group.desc),
      entries: s.entries,
    }));
  });
  if (!f.pick) return grouped;
  const picked = reference.r.flatMap((g) => (g.sections as Section[]).flatMap((s) => s.entries)).filter((e) => f.pick!.name.test(e.name));
  return [...grouped, { title: f.pick.title, desc: f.pick.desc, entries: picked }];
}

/** Exported functions only (no S3 methods such as tidy.radf_obj), for the short list in the rail. */
export const mainFunctions = (f: Family) =>
  familySections(f)
    .flatMap((s) => s.entries)
    .filter((e) => !e.name.includes("."));

/** Where a replication note lives: its family's Replication tab, or /replication/<id>. */
export const noteHref = (id: string) => {
  const f = familyOfReplication(id);
  return f ? `/${f.slug}/replication` : `/replication/${id}`;
};
