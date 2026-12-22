// Builds the two states of the site into dist/:
//   /      the released site: this repo at the tag RELEASE.ref, built as it was
//   /dev/  the development site: the working tree (main), with its
//          root-relative URLs rewritten under /dev/
// A bar at the top of every page says which state the reader is on and links
// to the other. At a CRAN or PyPI release, tag the website commit that
// documents it and update RELEASE.
//
//   npm run build   (Cloudflare Workers Builds runs the same command)
import { execFileSync } from "node:child_process";
import fs from "node:fs";
import path from "node:path";

const RELEASE = { ref: "release/exuber-2.0.0", label: "exuber 2.0.0 and pyexuber 0.2.0" };
const SITE = "https://exuber.kvasilopoulos.com";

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

// 2. The released site, from the tag. A shallow CI clone may lack it.
try {
  git("rev-parse", "--verify", "-q", `${RELEASE.ref}^{commit}`);
} catch {
  run("git", ["fetch", "--depth=1", "origin", "tag", RELEASE.ref]);
}
const src = path.join(work, "release");
fs.mkdirSync(src);
execFileSync("tar", ["-x", "-f", "-"], { cwd: src, input: execFileSync("git", ["archive", RELEASE.ref], { maxBuffer: 1 << 30 }) });
// ponytail: shares node_modules with main; give the release its own `npm ci` once its package-lock differs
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
    else if (/^sitemap.*\.xml$|^robots\.txt$/.test(e.name)) continue;
    else if (text.test(e.name)) fs.writeFileSync(b, rewrite(fs.readFileSync(a, "utf8")));
    else fs.copyFileSync(a, b);
  }
};
copy(dev, path.join(dist, "dev"));

// 4. The bar that names the state, and noindex on the development pages.
const bar = (msg, href, link) =>
  `<div style="background:#efede7;border-bottom:1px solid #d9d6cd;color:#16181b;font:14px/1.4 'Schibsted Grotesk',system-ui,sans-serif;padding:6px 16px;text-align:center">${msg} <a href="${href}" style="color:#2f6468;text-decoration:underline">${link}</a></div>`;
const bars = {
  release: bar(`Documentation for ${RELEASE.label}.`, "/dev/", "Development version"),
  dev: bar("Development version, for the code on GitHub.", "/", `Released version (${RELEASE.label})`),
};
const inject = (dir, which) => {
  for (const e of fs.readdirSync(dir, { withFileTypes: true, recursive: true })) {
    if (!e.isFile() || !e.name.endsWith(".html")) continue;
    const p = path.join(e.parentPath, e.name);
    if (which === "release" && path.relative(dist, p).startsWith(`dev${path.sep}`)) continue;
    let html = fs.readFileSync(p, "utf8");
    if (!html.includes("<body")) continue; // redirect stubs
    if (which === "dev") html = html.replace("<head>", '<head><meta name="robots" content="noindex">');
    // After the skip link, so it stays the first stop for the keyboard.
    fs.writeFileSync(p, html.replace(/<body[^>]*>(\s*<a[^>]*href="#main"[^>]*>[^<]*<\/a>)?/, (m) => m + bars[which]));
  }
};
inject(dist, "release");
inject(path.join(dist, "dev"), "dev");

fs.rmSync(work, { recursive: true, force: true });

// 5. Every internal link of both states resolves.
run(process.execPath, [path.join(root, "scripts", "check-links.mjs")]);
