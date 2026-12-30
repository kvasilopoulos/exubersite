// What search and answer engines read beside the visible page: titles that say
// more than the menu label, plain-text descriptions, and schema.org data.
import { suite } from "./data/suite";

export const SITE = "https://exuber.kvasilopoulos.com";

/** Per-path title and description. A path without an entry keeps the ones its page passes to the layout. */
export const seo: Record<string, { title: string; description?: string }> = {
  "/": { title: "exuber: SADF and GSADF bubble tests in R and Python" },
  "/start": { title: "Install exuber and run a bubble test in R or Python" },
  "/detect": {
    title: "Detect bubbles with the SADF and GSADF tests",
    description: "Run the ADF, SADF and GSADF tests for a bubble in a time series with radf(), in R or Python, compare them with their critical values, and read the result.",
  },
  "/detect/methodology": {
    title: "How the ADF, SADF, GSADF and BSADF tests work",
    description: "The recursive right-tailed unit root tests of Phillips, Wu and Yu (2011) and Phillips, Shi and Yu (2015): the regression, the windows and the formula of each statistic.",
  },
  "/detect/functions": { title: "Functions for the SADF and GSADF tests" },
  "/date": { title: "Date-stamp bubbles with the BSADF sequence" },
  "/date/estimators": { title: "Estimate when a bubble starts and ends" },
  "/date/root-inference": { title: "Explosive root: confidence interval and doubling time" },
  "/date/experimental": { title: "Experimental methods for dating bubbles" },
  "/date/functions": {
    title: "Functions for dating bubbles",
    description: "Reference entries for datestamp(), rootstamp() and the regime estimators that date a bubble and measure how fast it grows.",
  },
  "/date/replication": { title: "Bubble dating methods: replication record" },
  "/monitor": {
    title: "Real-time bubble monitoring in R and Python",
    description: "Monitor a time series for a bubble as new observations arrive, with CUSUM and recursive ADF detectors that raise an alarm when a boundary is crossed.",
  },
  "/monitor/functions": {
    title: "Functions for real-time bubble monitoring",
    description: "Reference entries for the functions that watch a series as it arrives and raise an alarm the first time a boundary is crossed.",
  },
  "/monitor/replication": { title: "Real-time bubble monitoring: replication record" },
  "/volatility": {
    title: "Bubble tests robust to changing volatility",
    description: "When the variance of a series changes over time, the standard GSADF critical values reject too often. These tests and bootstraps are built for that case.",
  },
  "/volatility/methodology": { title: "How volatility-robust bubble tests work" },
  "/volatility/functions": {
    title: "Functions for volatility-robust bubble tests",
    description: "Reference entries for the time-transformed, sign-based, kernel and bootstrap tests for bubbles under changing volatility.",
  },
  "/volatility/replication": { title: "Volatility-robust bubble tests: replication record" },
  "/alternatives": { title: "Bubble tests beyond the recursive ADF" },
  "/alternatives/functions": {
    title: "Functions for alternative bubble tests",
    description: "Reference entries for the locally best invariant, stochastic-coefficient and quantile tests for explosive behaviour.",
  },
  "/alternatives/replication": { title: "Alternative bubble tests: replication record" },
  "/panel": {
    title: "Test for common bubbles and bubble contagion",
    description: "Test whether two series share a bubble, and whether a bubble in one market spills into another, with worked examples in R and Python.",
  },
  "/panel/functions": {
    title: "Functions for common bubbles and contagion",
    description: "Reference entries for the panel, co-bubble and contagion tests, which look for bubbles across several series.",
  },
  "/panel/replication": { title: "Common bubbles and contagion: replication record" },
  "/critical-values": {
    title: "Critical values for the SADF and GSADF tests",
    description: "Where the critical values of the SADF and GSADF tests come from: precomputed tables, Monte Carlo simulation and the wild bootstrap, and when to use each.",
  },
  "/critical-values/functions": { title: "Functions for SADF and GSADF critical values" },
  "/critical-values/replication": { title: "SADF and GSADF critical values: replication record" },
  "/results": { title: "Read and tidy the results of a bubble test" },
  "/results/functions": { title: "Functions for summarising bubble test results" },
  "/plotting": { title: "Plot bubble tests with ggplot2" },
  "/plotting/functions": {
    title: "Functions for plotting bubble tests",
    description: "Reference entries for the autoplot() methods, one for each result class, which return an ordinary ggplot.",
  },
  "/simulate": {
    title: "Simulate bubbles in R and Python",
    description: "Simulate time series with one or more bubbles, periodically collapsing bubbles or changing volatility, to study the size and power of a bubble test.",
  },
  "/simulate/functions": {
    title: "Functions for simulating bubbles",
    description: "Reference entries for the sim_*() functions, which generate time series with explosive episodes.",
  },
  "/simulate/replication": { title: "Simulated bubble processes: replication record" },
  "/speed": { title: "How fast is the GSADF test? R, Python, MATLAB and Stata" },
  "/changelog": { title: "Changelog of exuber, pyexuber and exubercore" },
  "/reference": {
    title: "Function reference for R, Python and C++",
    description: "Every documented function of exuber (R), pyexuber (Python) and exubercore (C++), grouped by task, with usage, arguments and examples.",
  },
  "/replication": {
    title: "Replication of the bubble testing literature",
    description: "What exuber reproduces from each source paper on testing for bubbles, with the paper's numbers, ours, the script behind them and where the result falls short.",
  },
  "/replication/parity": { title: "Bubble tests available in R, Python and C++" },
  "/replication/settings": {
    title: "Bubble test settings: paper defaults and recommendations",
    description: "Where the defaults of exuber differ from the papers on testing for bubbles, how much each recommended setting improves the test, and the scripts that show it.",
  },
  "/replication/references": { title: "Bibliography on testing for bubbles" },
};

/** Cut at a word so that search results show the whole sentence or a clean ellipsis. */
export function clip(s: string, max = 160): string {
  const t = s.replace(/\s+/g, " ").trim();
  return t.length <= max ? t : t.slice(0, max - 1).replace(/[\s,;:(]+\S*$/, "") + "…";
}

/** Plain text of parsed Rd nodes (src/data/reference.json). */
export function rdText(n: any): string {
  if (Array.isArray(n)) return n.map(rdText).join("");
  if (!n || typeof n !== "object") return "";
  return n.v ?? n.tex ?? rdText(n.c ?? n.items ?? n.body ?? []);
}

const person = (name: string) => ({ "@type": "Person", name });
export const authors = ["Kostas Vasilopoulos", "Efthymios Pavlidis", "Enrique Martínez-García"].map(person);

/** The JSS article, as in exuber's inst/CITATION. */
export const paper = {
  title: "exuber: Recursive Right-Tailed Unit Root Testing with R",
  journal: "Journal of Statistical Software",
  doi: "10.18637/jss.v103.i10",
  text: "Vasilopoulos, K., Pavlidis, E., and Martínez-García, E. (2022). exuber: Recursive Right-Tailed Unit Root Testing with R. Journal of Statistical Software, 103(10), 1–26. https://doi.org/10.18637/jss.v103.i10",
  bibtex: `@Article{exuber,
  title   = {{exuber}: Recursive Right-Tailed Unit Root Testing with {R}},
  author  = {Kostas Vasilopoulos and Efthymios Pavlidis and Enrique Mart{\\'i}nez-Garc{\\'i}a},
  journal = {Journal of Statistical Software},
  year    = {2022},
  volume  = {103},
  number  = {10},
  pages   = {1--26},
  doi     = {10.18637/jss.v103.i10},
}`,
};
const article = {
  "@type": "ScholarlyArticle",
  name: paper.title,
  author: authors,
  datePublished: "2022",
  isPartOf: { "@type": "Periodical", name: paper.journal },
  sameAs: `https://doi.org/${paper.doi}`,
};

export const homeGraph = [
  { "@type": "WebSite", name: "exuber", url: `${SITE}/` },
  ...suite
    .filter((s) => s.status !== "core")
    .map((s) => ({
      "@type": "SoftwareSourceCode",
      name: s.name,
      description: s.description,
      programmingLanguage: s.lang.split(",")[0],
      codeRepository: s.href,
      sameAs: s.name === "exuber" ? "https://cran.r-project.org/package=exuber" : "https://pypi.org/project/pyexuber/",
      version: s.version,
      license: "https://www.gnu.org/licenses/gpl-3.0.html",
      author: authors,
      citation: article,
    })),
];

/** Breadcrumb trail and article data of an inner page. Crumbs are [label, path], the page itself last. */
export const pageGraph = (title: string, description: string, crumbs: [string, string][]) => [
  {
    "@type": "BreadcrumbList",
    itemListElement: [["exuber", "/"] as [string, string], ...crumbs].map(([name, path], i) => ({
      "@type": "ListItem",
      position: i + 1,
      name,
      item: SITE + path,
    })),
  },
  {
    "@type": "TechArticle",
    headline: title,
    description,
    url: SITE + crumbs[crumbs.length - 1][1],
    inLanguage: "en",
    author: authors,
    isPartOf: { "@type": "WebSite", name: "exuber", url: `${SITE}/` },
  },
];
