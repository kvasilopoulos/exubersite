// Build-time search index, fetched by components/Search.astro on first open.
// One entry per page section: t = title, d = description, x = prose,
// e = code and examples, s = context label, u = link, and for a family page
// q = its question. The client ranks a hit in t above q, q above d, d above x,
// and x above e, and a typed question that shares most words with q goes first.
import { getCollection, render } from "astro:content";
import { families, familyOfReplication } from "../families";
import { hasChangelog } from "../nav";
import reference from "../reference";

type Entry = { t: string; d: string; x: string; e: string; s: string; u: string; q?: string };

// Flatten the Rd node tree in reference.json to plain text.
const flat = (n: any): string =>
  n == null ? "" : typeof n === "string" ? n : Array.isArray(n) ? n.map(flat).join(" ") : flat(n.v ?? n.c ?? n.items ?? n.paragraphs ?? n.desc);

const squash = (s: string) => s.replace(/\s+/g, " ").trim();

// Split markdown into sections at h2/h3 (outside code fences), keeping prose
// and fenced code apart. Section 0 is the text before the first heading. The
// heading title comes from the source, because the rendered text of a heading
// with KaTeX repeats the formula three times (MathML, TeX annotation, HTML).
function sections(body: string) {
  const out = [{ h: "", prose: [] as string[], code: [] as string[] }];
  let fence = false;
  for (const line of body.split("\n")) {
    if (/^\s*(```|~~~)/.test(line)) { fence = !fence; continue; }
    if (!fence && /^#{2,3} /.test(line)) {
      out.push({ h: line.replace(/^#+ /, "").replace(/[$`*]/g, "").trim(), prose: [], code: [] });
      continue;
    }
    const cur = out[out.length - 1];
    (fence ? cur.code : cur.prose).push(line);
  }
  return out.map((s) => ({
    h: s.h,
    // Inline and display math ($...$) is dropped: as raw TeX it matches nothing a
    // reader types and shows as noise in the snippet. Underscores go only at a
    // word edge (emphasis), so radf_wb_cv stays one word.
    x: squash(s.prose.join(" ").replace(/\$\$?[^$]*\$\$?/g, " ").replace(/<[^>]+>|[`*#|>\[\]]|(?<!\w)_|_(?!\w)|\(\/?[^)\s]*\)/g, " ")),
    e: squash(s.code.join(" ")),
  }));
}

async function markdownEntries(page: any, base: string, label: string): Promise<Entry[]> {
  const { headings } = await render(page);
  const hs = headings.filter((h) => h.depth >= 2 && h.depth <= 3);
  const secs = sections(page.body ?? "");
  if (page.id === "parity") secs[0].x = ""; // for maintainers, and not on the page (parity.ts)
  const aligned = secs.length === hs.length + 1;
  const { x, e } = secs[0];
  const out: Entry[] = [{ t: page.data.title, d: page.data.blurb ?? "", x, e, s: label, u: base }];
  hs.forEach((h, i) => {
    const sec = aligned ? secs[i + 1] : { h: h.text, x: "", e: "" };
    out.push({ t: sec.h, d: "", x: sec.x, e: sec.e, s: page.data.title, u: `${base}#${h.slug}` });
  });
  return out;
}

// The hand-written pages, read from their source: one entry per <section id>
// (or h2/h3 with an id), with the markup and the {expressions} taken out. The
// code samples sit in the frontmatter and go with the page's first section.
const sources = import.meta.glob<string>(["./start.astro", "./detect/*.astro", "./date/index.astro", "./critical-values/index.astro"], { query: "?raw", import: "default", eager: true });

function astroEntries(file: string, base: string, label: string): Entry[] {
  const [, front, body] = sources[file].replace(/\r/g, "").split(/^---$/m);
  const code = squash([...front.matchAll(/code: `([^`]*)`/g)].map((m) => m[1]).join(" "));
  const text = (s: string) =>
    squash(s.replace(/<(style|script)[\s\S]*?<\/\1>/g, " ").replace(/\{[^{}]*\}/g, " ").replace(/\{[^{}]*\}/g, " ").replace(/<[^>]*>/g, " ").replace(/&amp;/g, "&").replace(/[{}]/g, " ")).replace(/ ([.,;:)])/g, "$1");
  return body
    .split(/(?=<section[^>]* id="|<h[23][^>]* id=")/)
    .slice(1)
    .map((part, i) => {
      const heading = /<h[23][^>]*>([\s\S]*?)<\/h[23]>/.exec(part);
      return { t: heading ? text(heading[1]) : "", d: "", x: text(part.replace(heading?.[0] ?? "", "")), e: i ? "" : code, s: label, u: `${base}#${/ id="([^"]+)"/.exec(part)![1]}` };
    })
    .filter((e) => e.t);
}

export async function GET() {
  const index: Entry[] = [
    { t: "Get started", d: "Install exuber in R, Python or C++, run your first test, and find the page that answers your question.", x: "", e: "", s: "Guide", u: "/start" },
    ...astroEntries("./start.astro", "/start", "Get started"),
    ...astroEntries("./detect/index.astro", "/detect", "Detect guide"),
    ...astroEntries("./detect/methodology.astro", "/detect/methodology", "Detect methodology"),
    ...astroEntries("./date/index.astro", "/date", "Date guide"),
    ...astroEntries("./critical-values/index.astro", "/critical-values", "Critical values guide"),
    ...families.map((f) => ({ t: f.label, q: f.question, d: f.blurb, x: "", e: "", s: f.section === "workflow" ? "Workflow" : "Method", u: `/${f.slug}` })),
  ];

  for (const f of families)
    for (const g of f.guide)
      if (!g.id) index.push({ t: g.label, d: "", x: "", e: "", s: f.label, u: g.href });

  for (const f of families) if (f.methodology && !f.methodologyNote) index.push({ t: "Methodology", d: "", x: "", e: "", s: f.label, u: f.methodology });

  for (const page of await getCollection("guide")) {
    const fam = families.find((f) => f.guide.some((g) => g.id === page.id));
    const href = fam?.guide.find((g) => g.id === page.id)?.href ?? `/guide/${page.id}`;
    index.push(...(await markdownEntries(page, href, fam ? `${fam.label} guide` : "Guide")));
  }

  for (const page of await getCollection("methodology")) {
    const fam = families.find((f) => f.methodologyNote === page.id);
    index.push(...(await markdownEntries(page, fam!.methodology!, `${fam!.label} methodology`)));
  }

  for (const page of await getCollection("replication")) {
    const fam = familyOfReplication(page.id);
    const base = fam ? `/${fam.slug}/replication` : `/replication/${page.id}`;
    index.push(...(await markdownEntries(page, base, "Replication")));
  }

  for (const page of await getCollection("speed")) index.push(...(await markdownEntries(page, "/speed", "Speed")));
  if (hasChangelog) for (const page of await getCollection("changelog")) index.push(...(await markdownEntries(page, "/changelog", "Changelog")));

  // Only the topics the reference index lists. The rest are internal helpers
  // (parse_crit_bin, crit_cache_dir, ...) and deprecated aliases.
  const listed = new Set(reference.r.flatMap((g) => g.sections.flatMap((s) => s.entries.map((e) => e.topic))));
  for (const [topic, doc] of Object.entries(reference.topics as Record<string, any>)) {
    if (!listed.has(topic)) continue;
    index.push({
      t: topic,
      d: squash(`${doc.title} ${flat(doc.description)}`),
      x: squash([doc.usage, flat(doc.arguments), flat(doc.value), flat(doc.details), flat(doc.sections)].join(" ")),
      e: squash(doc.examples ?? ""),
      s: doc.title,
      u: `/reference/${topic}`,
    });
  }

  return new Response(JSON.stringify(index), { headers: { "Content-Type": "application/json" } });
}
