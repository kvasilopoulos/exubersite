import { getCollection } from "astro:content";
import type { SidebarSection } from "./layouts/DocsLayout.astro";
import reference from "./reference";
import { familyOfReplication } from "./families";

export async function replicationSection(): Promise<SidebarSection> {
  const pages = (await getCollection("replication")).sort((a, b) => a.data.order - b.data.order);
  return {
    title: "Replication",
    items: [
      { href: "/replication", label: "Overview" },
      ...pages.map((p) => {
        const f = familyOfReplication(p.id);
        return { href: f ? `/${f.slug}/replication` : `/replication/${p.id}`, label: p.data.title };
      }),
    ],
  };
}

export function referenceSection(): SidebarSection {
  return {
    title: "Reference",
    items: [
      { href: "/reference", label: "Index" },
      ...reference.r.map((g) => ({
        href: `/reference#${slugify(g.title)}`,
        label: g.title,
      })),
      { href: "/reference#python", label: "Python (pyexuber)" },
      { href: "/reference#cpp", label: "C++ (exubercore)" },
    ],
  };
}

export function slugify(s: string): string {
  return s
    .toLowerCase()
    .replace(/[^a-z0-9]+/g, "-")
    .replace(/^-|-$/g, "");
}
