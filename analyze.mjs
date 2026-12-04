#!/usr/bin/env node
// Pull every artifact of a pf-box run, unzip in pure node (this container has no
// unzip, no curl), parse the CSVs and print one table.
//   node analyze.mjs            -> latest run of the first workflow in WORKFLOWS
//   node analyze.mjs <runId>    -> that run
import fs from "node:fs";
import path from "node:path";
import zlib from "node:zlib";

const TOK = process.env.GH_TOKEN || fs.readFileSync("/root/.ghtok", "utf8").trim();
const REPO = "Yun13-ui/phasefield";
const H = { Authorization: "Bearer " + TOK, "User-Agent": "dsh", Accept: "application/vnd.github+json" };
const WORKFLOWS = ["pf-box-v3", "pf-box-v2"];
const OUT = "/tmp/pfart";

async function jget(p) {
  for (let i = 0; i < 8; i++) {
    const r = await fetch("https://api.github.com" + p, { headers: H });
    if (r.status === 200) return r.json();
    if (r.status === 404) throw new Error("404 " + p);
    await new Promise((s) => setTimeout(s, 5000));
  }
  throw new Error("gave up on " + p);
}

async function latestRun() {
  const j = await jget("/repos/" + REPO + "/actions/runs?per_page=20");
  for (const name of WORKFLOWS) {
    const r = j.workflow_runs.find((x) => x.name === name);
    if (r) return { id: String(r.id), name };
  }
  throw new Error("no run found for " + WORKFLOWS.join(", "));
}

// --- minimal zip extractor (central directory walk + inflateRaw) ---
function unzip(buf) {
  const out = {};
  let eocd = -1;
  for (let i = buf.length - 22; i >= 0; i--) if (buf.readUInt32LE(i) === 0x06054b50) { eocd = i; break; }
  if (eocd < 0) throw new Error("not a zip");
  const n = buf.readUInt16LE(eocd + 10);
  let off = buf.readUInt32LE(eocd + 16);
  for (let k = 0; k < n; k++) {
    if (buf.readUInt32LE(off) !== 0x02014b50) break;
    const method = buf.readUInt16LE(off + 10);
    const csize = buf.readUInt32LE(off + 20);
    const nlen = buf.readUInt16LE(off + 28);
    const elen = buf.readUInt16LE(off + 30);
    const clen = buf.readUInt16LE(off + 32);
    const lho = buf.readUInt32LE(off + 42);
    const fn = buf.toString("utf8", off + 46, off + 46 + nlen);
    const lnlen = buf.readUInt16LE(lho + 26);
    const lelen = buf.readUInt16LE(lho + 28);
    const start = lho + 30 + lnlen + lelen;
    const raw = buf.subarray(start, start + csize);
    out[fn] = method === 0 ? Buffer.from(raw) : zlib.inflateRawSync(raw);
    off += 46 + nlen + elen + clen;
  }
  return out;
}

const Rof = (cells) => Math.cbrt((3 * cells) / (4 * Math.PI));

function parseCsv(txt) {
  const ls = txt.trim().split("\n");
  const cols = ls[0].split(",").map((c) => c.trim());
  return ls.slice(1).map((r) => {
    const v = r.split(",");
    const o = {};
    cols.forEach((c, i) => (o[c] = v[i] === undefined || v[i] === "" ? null : Number(v[i])));
    return o;
  });
}

// tag -> parameters.  v3_N192_lam16_r8 / v3_kap4_r10 / v3_c0_0.53_r8 / v2_N128_r8
function paramsOf(tag) {
  const o = { tag };
  let m;
  if ((m = tag.match(/N(\d+)/))) o.N = Number(m[1]);
  if ((m = tag.match(/_r(\d+)/))) o.seedR = Number(m[1]);
  if ((m = tag.match(/lam(\d+)/))) o.lam = Number(m[1]);
  if ((m = tag.match(/kap(\d+)/))) o.kappa = Number(m[1]);
  if ((m = tag.match(/c0_(\d+(?:\.\d+)?)/))) o.c0 = Number(m[1]);
  if ((m = tag.match(/ce_N128_(\d+)/))) o.cevery = Number(m[1]);
  return o;
}

const runArg = process.argv[2];
const run = runArg ? { id: runArg, name: "?" } : await latestRun();
const arts = await jget("/repos/" + REPO + "/actions/runs/" + run.id + "/artifacts");
console.log("run " + run.id + " (" + run.name + ") artifacts " + arts.artifacts.length);

fs.rmSync(OUT, { recursive: true, force: true });
fs.mkdirSync(OUT, { recursive: true });

const csvs = {};
for (const a of arts.artifacts) {
  if (a.expired) { console.log("expired", a.name); continue; }
  const r = await fetch(a.archive_download_url, { headers: H });
  if (r.status !== 200) { console.log("skip", a.name, r.status); continue; }
  const files = unzip(Buffer.from(await r.arrayBuffer()));
  for (const [fn, data] of Object.entries(files)) {
    if (!fn.endsWith(".csv")) continue;
    const base = path.basename(fn).replace(/\.csv$/, "");
    csvs[base] = parseCsv(data.toString("utf8"));
  }
}

const tags = Object.keys(csvs).filter((k) => !k.endsWith("_parts")).sort();

console.log("");
console.log("## final state");
console.log("| tag | N | seed | extra | cells | R | rg | rg/R | cif | ncomp |");
console.log("|---|---|---|---|---|---|---|---|---|---|");
const finals = [];
for (const tag of tags) {
  const rows = csvs[tag];
  if (!rows.length) continue;
  const p = paramsOf(tag);
  const parts = csvs[tag + "_parts"];
  let cells = null, rg = null;
  if (parts && parts.length) {
    const lt = Math.max(...parts.map((r) => r.tick));
    const at = parts.filter((r) => r.tick === lt);
    cells = at.reduce((s, r) => s + (r.cells || 0), 0);
    rg = at[0].rg;
  }
  const last = rows[rows.length - 1];
  if (cells == null) cells = (p.N || 0) ? last.vf * p.N ** 3 : null;
  const R = cells ? Rof(cells) : null;
  const extra = [p.lam && "lam=" + p.lam, p.kappa && "kap=" + p.kappa, p.c0 && "c0=" + p.c0, p.cevery && "ce=" + p.cevery]
    .filter(Boolean).join(" ");
  console.log("| " + tag + " | " + (p.N ?? "?") + " | " + (p.seedR ?? "?") + " | " + (extra || "-") + " | " +
    (cells ? Math.round(cells) : "?") + " | " + (R ? R.toFixed(2) : "?") + " | " + (rg ? rg.toFixed(2) : "?") + " | " +
    (R && rg ? (rg / R).toFixed(4) : "?") + " | " + (last.cif != null ? last.cif.toFixed(5) : "?") + " | " +
    (last.ncomp ?? "?") + " |");
  finals.push({ tag, p, cells, R, rg });
}

console.log("");
console.log("## traces (R from cells per tick)");
for (const f of finals) {
  const parts = csvs[f.tag + "_parts"];
  if (!parts || !parts.length) continue;
  const ticks = [...new Set(parts.map((r) => r.tick))].sort((a, b) => a - b);
  const pts = ticks.map((t) => {
    const at = parts.filter((r) => r.tick === t);
    const c = at.reduce((s, r) => s + (r.cells || 0), 0);
    return "t" + t + ":R" + Rof(c).toFixed(1);
  });
  console.log("[" + f.tag + "] " + pts.join("  "));
}
