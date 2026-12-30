// The header: Get started, two menus built from the family sections in
// src/families.ts (Methods and Workflow), the replication record, and then the
// reference. Active state is derived from the pathname.
import { families, menuGroups } from "./families";

type Item = { slug: string; label: string; question: string };
// Speed is a single page and no family, so it joins the Workflow menu here.
const speed: Item = { slug: "speed", label: "Speed", question: "How long does the test take?" };

export const menus = (["Methods", "Workflow"] as const).map((label) => ({
  label,
  groups: menuGroups(label).map((g) => ({ ...g, families: [...g.families, ...(g.id === "workflow" ? [speed] : [])] as Item[] })),
}));

export const primary = [
  { href: "/start", label: "Get started" },
  { href: "/replication", label: "Replication" },
];

/** Every family as a flat link list, for the footer and the 404 page. */
export const links = families.map((f) => ({ href: `/${f.slug}`, label: f.label }));

export const utility = [{ href: "/reference", label: "Reference" }];

/** The changelog is content, and the release content may not have it yet. */
export const hasChangelog = Object.keys(import.meta.glob("./content/changelog/*.md")).length > 0;

export const repo = "https://github.com/kvasilopoulos/exuber";

export const isActive = (pathname: string, href: string) => {
  const p = pathname.replace(/\/$/, "") || "/";
  return p === href || p.startsWith(href + "/");
};
