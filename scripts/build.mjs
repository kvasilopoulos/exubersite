// Builds the two states of the site into dist/, both from the code of the
// working tree (main), so they share one design:
//   /      the release: the content generated for the current CRAN and PyPI
//          versions, taken from the tag RELEASE.ref
//   /dev/  the development version: the working tree as it is, with its
//          root-relative URLs rewritten under /dev/
// Content means what the syncs generate (CONTENT below): guide, replication
// and methodology pages, the function reference, replication scripts and their
// figures. The speed page (src/speed, public/speed and its scripts) names the
// versions it timed and is the same in both states. A toggle in the header of every page switches between the states.
// At a CRAN or PyPI release, tag the website commit whose content documents it
// and update RELEASE.
//
//   npm run build   (Cloudflare Workers Builds runs the same command)
import { execFileSync } from "node:child_process";
import fs from "node:fs";
import path from "node:path";
import { redirects } from "../src/redirects.mjs";

// The released versions, shown in the home page's table on /. Both packages
// shipped with exubercore 0.3.1.
const RELEASE = { ref: "release/exuber-2.0.0", versions: { exuber: "2.0.0", pyexuber: "0.2.0", exubercore: "0.3.1" } };
RELEASE.label = `exuber ${RELEASE.versions.exuber} and pyexuber ${RELEASE.versions.pyexuber}`;
const SITE = "https://exuber.kvasilopoulos.com";
const CONTENT = ["src/content", "src/data/*.json", "src/replication-code", "public/guide-figs", "public/reference-figs"];

const root = process.cwd();
const work = path.join(root, ".build");
const dist = path.join(root, "dist");
const astro = path.join(root, "node_modules", "astro", "astro.js");
const run = (cmd, args, opts = {}) => execFileSync(cmd, args, { stdio: "inherit", ...opts });
// Astro caches content in node_modules/.astro, which both builds share.
const build = (outDir, cwd = root) => {
  fs.rmSync(path.join(root, "node_modules", ".astro"), { recursive: true, force: true });
  run(process.execPath, [astro, "build", "--outDir", outDir], { cwd });
};
const git = (...args) => execFileSync("git", args, { encoding: "utf8" }).trim();

fs.rmSync(work, { recursive: true, force: true });
fs.rmSync(dist, { recursive: true, force: true });
fs.mkdirSync(work);

// 1. The development site, as the working tree builds it.
const dev = path.join(work, "dev");
build(dev);

// 2. The release: the working tree's tracked files with the tag's content in
// place of its own. A shallow CI clone may lack the tag.
try {
  git("rev-parse", "--verify", "-q", `${RELEASE.ref}^{commit}`);
} catch {
  run("git", ["fetch", "--depth=1", "origin", "tag", RELEASE.ref]);
}
const src = path.join(work, "release");
const content = (f) =>
  !f.startsWith("src/replication-code/speed_") &&
  CONTENT.some((c) => (c.endsWith("/*.json") ? path.posix.dirname(f) === path.posix.dirname(c) && f.endsWith(".json") : f.startsWith(c + "/")));
for (const f of git("ls-files", "-z").split("\0")) {
  if (!f || content(f) || !fs.existsSync(f)) continue;
  fs.mkdirSync(path.join(src, path.dirname(f)), { recursive: true });
  fs.copyFileSync(f, path.join(src, f));
}
const tagged = git("ls-tree", "-r", "-z", "--name-only", RELEASE.ref).split("\0").filter((f) => f && content(f));
execFileSync("tar", ["-x", "-f", "-"], { cwd: src, input: execFileSync("git", ["archive", RELEASE.ref, "--", ...tagged], { maxBuffer: 1 << 30 }) });
fs.writeFileSync(path.join(src, "src/data/versions.json"), JSON.stringify(RELEASE.versions, null, 2) + "\n");
fs.symlinkSync(path.join(root, "node_modules"), path.join(src, "node_modules"), "junction");
build(dist, src);

// 3. Move the development site under /dev/. Every root-relative URL that
// names a top-level entry of its build gets the prefix, in pages, scripts,
// styles and data alike; the absolute site URL too.
const tops = fs.readdirSync(dev).map((n) => n.replace(/[.*+?^${}()|[\]\\]/g, "\\$&"));
const rel = new RegExp(`(["'(=\\s])/(${tops.join("|")})(?=[/"'#?)\\s]|$)`, "g");
const rewrite = (s) =>
  s
    .replaceAll(`${SITE}/`, `${SITE}/dev/`)
    .replace(rel, "$1/dev/$2")
    .replace(/(href|action)="\/"/g, '$1="/dev/"');
const text = /\.(html|js|css|json|txt|webmanifest)$/;
const copy = (from, to) => {
  fs.mkdirSync(to, { recursive: true });
  for (const e of fs.readdirSync(from, { withFileTypes: true })) {
    const a = path.join(from, e.name);
    const b = path.join(to, e.name);
    if (e.isDirectory()) copy(a, b);
    else if (/^sitemap.*\.xml$|^robots\.txt$|^_headers$/.test(e.name)) continue;
    else if (text.test(e.name)) fs.writeFileSync(b, rewrite(fs.readFileSync(a, "utf8")));
    else fs.copyFileSync(a, b);
  }
};
copy(dev, path.join(dist, "dev"));

// 4. A Release | Dev toggle in the header of every page (desktop: right of
// Search; phone: in the Menu panel), and noindex on the development
// pages. It links to the same page in the other state, or to that state's home
// page when the page exists in only one of them.
const states = {
  release: { dir: dist, base: "", label: "Release", title: RELEASE.label },
  dev: { dir: path.join(dist, "dev"), base: "/dev", label: "Dev", title: "Development version, for the code on GitHub" },
};
const toggle = (which, rel) => {
  const route = rel.replace(/(^|\/)index\.html$/, "").replace(/\.html$/, "");
  const href = (s) => (rel !== "404.html" && fs.existsSync(path.join(s.dir, rel)) ? `${s.base}/${route}` : `${s.base}/`).replace(/(.)\/$/, "$1");
  const seg = (k) => {
    const on = k === which;
    return `<a href="${href(states[k])}" title="${states[k].title}"${on ? ' aria-current="page"' : ""} style="display:flex;align-items:center;padding:0 14px;text-decoration:none;${on ? "background:#efede7;color:#16181b;font-weight:600" : "color:#555a62"}">${states[k].label}</a>`;
  };
  return `<span role="group" aria-label="Documentation version" style="display:inline-flex;height:34px;border:1px solid #d9d6cd;border-radius:6px;overflow:hidden;font-size:14px;line-height:20px">${seg("release")}${seg("dev")}</span>`;
};
// Under the header of every development page: what a reader who followed a link
// here needs before copying code from it.
const banner = (rel) => {
  const release = fs.existsSync(path.join(dist, rel)) && rel !== "404.html" ? `/${rel.replace(/(^|\/)index\.html$/, "")}`.replace(/(.)\/$/, "$1") : "/";
  return `<div role="note" style="border-bottom:1px solid #d9d6cd;background:#efede7;color:#16181b;font-size:15px;line-height:1.5"><p class="mx-auto max-w-6xl px-6" style="padding-top:10px;padding-bottom:10px">Development version. Some of this code is not on CRAN or PyPI yet. Install it from GitHub with <code class="font-mono" style="font-size:13px;overflow-wrap:anywhere">remotes::install_github("kvasilopoulos/exuber")</code> or <code class="font-mono" style="font-size:13px;overflow-wrap:anywhere">pip install git+https://github.com/kvasilopoulos/pyexuber</code>, or <a href="${release}" style="text-decoration:underline">read the page for the released version</a>.</p></div>`;
};
const github = '<a href="https://github.com/kvasilopoulos/exuber"';
const inject = (which) => {
  const { dir } = states[which];
  for (const e of fs.readdirSync(dir, { withFileTypes: true, recursive: true })) {
    if (!e.isFile() || !e.name.endsWith(".html")) continue;
    const p = path.join(e.parentPath, e.name);
    const rel = path.relative(dir, p).split(path.sep).join("/");
    if (which === "release" && rel.startsWith("dev/")) continue;
    let html = fs.readFileSync(p, "utf8");
    if (!html.includes("<header")) continue; // redirect stubs
    if (which === "dev") html = html.replace("<head>", '<head><meta name="robots" content="noindex">');
    const t = toggle(which, rel);
    html = html
      // The GitHub links live in the footer; the released header still has them.
      .replace(new RegExp(`${github} aria-label="exuber on GitHub"[\\s\\S]*?</a>`), "")
      .replace(new RegExp(`${github} class="block[^>]*>GitHub</a>`), "")
      .replace('<details data-menu class="relative lg:hidden">', (m) => `<span class="hidden sm:block">${t}</span> ${m}`)
      .replace(/<a href="(?:\/dev)?\/reference" class="block[^>]*>Reference<\/a>/, (m) => `${m}<div class="px-4 py-1.5">${t}</div>`);
    if (which === "dev") html = html.replace("</header>", (m) => m + banner(rel));
    if (html.split('aria-label="Documentation version"').length !== 3) throw new Error(`toggle not placed twice: ${p}`);
    fs.writeFileSync(p, html);
  }
};
inject("release");
inject("dev");

fs.rmSync(work, { recursive: true, force: true });

// 5. Permanent redirects for the old URLs, which Cloudflare follows ahead of
// Astro's redirect pages (a 200 with a meta refresh; they still serve
// `npm run preview`).
fs.writeFileSync(
  path.join(dist, "_redirects"),
  ["", "/dev"].flatMap((base) => Object.entries(redirects).map(([from, to]) => `${base}${from} ${base}${to} 301\n`)).join(""),
);

// 6. Every internal link of both states resolves.
run(process.execPath, [path.join(root, "scripts", "check-links.mjs")]);
