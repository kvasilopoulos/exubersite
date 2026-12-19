// The parity note (docs/parity.md, vendored to src/content/replication/parity.md)
// parsed into sections and rows. Its tables have six columns:
// Method | Family file | exubercore | exuber | pyexuber | Notes.
// Used by /replication/parity and the summary on the home page.
import { getEntry } from "astro:content";
import { noteHref } from "./families";

export type Impl = "exubercore" | "exuber" | "pyexuber";
export const impls: Impl[] = ["exubercore", "exuber", "pyexuber"];

export type ParityRow = { method: string; family: string | null; cells: Record<Impl, string>; notes: string };
export type ParitySection = { name: string; id: string; rows: ParityRow[] };

/** "-", "n/a" or "deferred ..." mean the method is not implemented there. */
export const status = (cell: string) =>
  cell === "n/a" ? "n/a" : cell === "-" || cell === "" ? "none" : cell.startsWith("deferred") ? "deferred" : "done";

export async function loadParity(): Promise<{ intro: string[]; sections: ParitySection[] }> {
  const body = (await getEntry("replication", "parity"))?.body ?? "";
  const [head, ...secs] = body.split(/^## /m);
  const intro = head.replace(/\r/g, "").split(/\n\s*\n/).map((p) => p.replace(/\s*\n\s*/g, " ").trim()).filter(Boolean);
  const sections = secs.map((sec) => {
    const name = sec.split("\n")[0].trim();
    const rows = sec
      .split("\n")
      .map((l) => l.trim())
      .filter((l) => l.startsWith("| ") && !l.startsWith("| Method"))
      .map((l) => {
        const c = l.slice(1, -1).split(" | ").map((x) => x.trim());
        const fam = c[1].match(/\(([\w-]+)\.md\)/);
        return { method: c[0], family: fam ? fam[1] : null, cells: { exubercore: c[2], exuber: c[3], pyexuber: c[4] }, notes: c[5] ?? "" };
      });
    return { name, id: name.toLowerCase().replace(/[^a-z0-9]+/g, "-").replace(/^-|-$/g, ""), rows };
  });
  return { intro, sections };
}

const esc = (s: string) => s.replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;");

/** Inline markdown of a cell (code spans and links to other notes) as HTML. */
export const inline = (s: string) =>
  esc(s)
    .replace(/`([^`]+)`/g, "<code>$1</code>")
    .replace(/\[([^\]]+)\]\(([\w-]+)\.md(#[\w-]+)?\)/g, (_, t, id, h) => `<a href="${noteHref(id)}${h ?? ""}">${t}</a>`);
