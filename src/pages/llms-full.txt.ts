// llms-full.txt: the guides, the methodology note and the timings as one markdown file, for a
// language model that reads a single document. llms.txt is the short map.
import { getCollection } from "astro:content";
import { families } from "../families";
import { SITE } from "../seo";

export async function GET() {
  const guide = await getCollection("guide");
  const notes = [...(await getCollection("methodology")), ...(await getCollection("speed"))];
  const url: Record<string, string> = {};
  for (const f of families) {
    for (const g of f.guide) if (g.id) url[g.id] = g.href;
  }
  const part = (title: string, path: string, blurb: string, body = "") =>
    `# ${title}\n\nSource: ${SITE}${path}\n\n${blurb}\n\n${body
      .replace(/<\/?div[^>]*>\n?/g, "")
      .replace(/<img[^>]*>\n?/g, "")
      .replace(/\]\(\//g, `](${SITE}/`)
      .trim()}\n`;
  const parts = [
    ...guide.sort((a, b) => a.data.order - b.data.order).map((p) => part(p.data.title, url[p.id] ?? "/start", p.data.blurb, p.body)),
    ...notes.map((p) => part(p.data.title, p.collection === "speed" ? "/speed" : `/${families.find((f) => f.methodologyNote === p.id)?.slug}/methodology`, p.data.blurb, p.body)),
  ];
  return new Response(parts.join("\n---\n\n"), { headers: { "Content-Type": "text/plain; charset=utf-8" } });
}
