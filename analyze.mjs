#!/usr/bin/env node
// Pull every artifact of a pf-box-v2 run, parse the CSVs, and print one table.
// usage: GH_TOKEN=... node analyze.mjs [runId]
import { execFileSync } from "node:child_process";
import fs from "node:fs";
import path from "node:path";

const TOK = process.env.GH_TOKEN || fs.readFileSync("/root/.ghtok", "utf8").trim();
const REPO = "Yun13-ui/phasefield";
const H = { Authorization: "Bearer " + TOK, "User-Agent": "dsh", Accept: "application/vnd.github+json" };
const OUT = "/tmp/pfart";

const runId = process.argv[2] || (await latestRun());

async function jget(p) {
  for (let i = 0; i < 8; i++) {
    const r = await fetch("https://api.github.com" + p, { headers: H });
    if (r.status === 200) return r.json();
    await new Promise((s) => setTimeout(s, 5000));
  }
  throw new Error("gave up on " + p);
}

async function latestRun() {
  const j = await jget(`/repos/${REPO}/actions/runs?per_page=10`);
  const r = j.workflow_runs.find((x) => x.name === "pf-box-v2");
  return String(r.id);
}

// R from volume fraction in an N^3 box
const Rof = (vf, N) => Math.cbrt((3 * vf * N ** 3) / (4 * Math.PI));

function parseCsv(txt) {
  const [head, ...rows] = txt.trim().split("\n");
  const cols = head.split(",");
  return rows.map((r) => {
    const v = r.split(",");
    const o = {};
    cols.forEach((c, i) => (o[c.trim()] = v[i] === undefined ? "" : Number(v[i])));
    return o;
  });
}

function walk(dir, acc = []) {
  for (const e of fs.readdirSync(dir, { withFileTypes: true })) {
    const p = path.join(dir, e.name);
    if (e.isDirectory()) walk(p, acc);
    else if (e.name.endsWith(".csv")) acc.push(p);
  }
  return acc;
}

const arts = await jget(`/repos/${REPO}/actions/runs/${runId}/artifacts`);
console.log("run", runId, "artifacts", arts.artifacts.length);
fs.rmSync(OUT, { recursive: true, force: true });
fs.mkdirSync(OUT, { recursive: true });

for (const a of arts.artifacts) {
  const r = await fetch(a.archive_download_url, { headers: H });
  if (r.status !== 200) { console.log("skip", a.name, r.status); continue; }
  const buf = Buffer.from(await r.arrayBuffer());
  const zip = path.join(OUT, a.name + ".zip");
  fs.writeFileSync(zip, buf);
  try {
    execFileSync("unzip", ["-oq", zip, "-d", path.join(OUT, a.name)]);
  } catch {
    console.log("no unzip for", a.name);
  }
}

const files = walk(OUT);

// ---- main run CSVs (one row per 'every' ticks) ----
console.log("\n## growth traces");
const summary = [];
for (const f of files.filter((x) => !x.includes("_parts"))) {
  const rows = parseCsv(fs.readFileSync(f, "utf8"));
  if (!rows.length || rows[0].tick === undefined) continue;
  // the main CSV has no N column: recover it from the tag (v2_N128_r8 / ce_N128_40)
  const m = path.basename(f).match(/_N(\d+)/);
  const N = m ? Number(m[1]) : null;
  const last = rows[rows.length - 1];
  const tag = path.basename(f, ".csv");
  summary.push({ tag, rows, last, N });
}
summary.sort((a, b) => a.tag.localeCompare(b.tag));
for (const s of summary) {
  const pts = s.rows
    .map((r) => {
      const N = s.N || 0;
      const R = N ? Rof(r.vf, N).toFixed(1) : "?";
      return `t=${r.tick}  R=${R} cif=${(r.cif ?? 0).toFixed(3)} comp=${r.ncomp ?? "?"}`;
    })
    .join("\n     ");
  console.log(`\n[${s.tag}]  N=${s.N ?? "?"}\n     ${pts}`);
}

// ---- fragmentation detail ----
console.log("\n## parts (last snapshot per file)");
for (const f of files.filter((x) => x.includes("_parts"))) {
  const rows = parseCsv(fs.readFileSync(f, "utf8"));
  if (!rows.length) continue;
  const key = (r) => r.tick ?? r.step ?? 0;
  const lastTick = Math.max(...rows.map(key));
  const at = rows.filter((r) => key(r) === lastTick);
  console.log(
    `${path.basename(f)} @tick ${lastTick}: ` +
      at.map((r) => `r=${(r.rg ?? r.R ?? 0).toFixed(2)} cells=${r.cells ?? "?"}`).join("  |  ")
  );
}
