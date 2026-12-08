#!/usr/bin/env node
// Push this project to a new GitHub repo using only the REST API.
// No git binary needed. Requires a PAT with repo + workflow scope.
//
//   GH_TOKEN=ghp_xxx node push-gh.mjs [repo-name]
//
import { readFileSync, readdirSync, statSync } from "node:fs";
import { join, relative } from "node:path";

const TOKEN = process.env.GH_TOKEN;
if (!TOKEN) { console.error("set GH_TOKEN"); process.exit(1); }
const REPO = process.argv[2] || "phasefield";
const OWNER_HINT = process.env.GH_OWNER || "";

const API = "https://api.github.com";
const H = {
  Authorization: "Bearer " + TOKEN,
  Accept: "application/vnd.github+json",
  "X-GitHub-Api-Version": "2022-11-28",
  "User-Agent": "pf-push",
  "Content-Type": "application/json",
};

async function api(path, init = {}) {
  const r = await fetch(API + path, { ...init, headers: { ...H, ...(init.headers || {}) } });
  const txt = await r.text();
  let j = null;
  try { j = txt ? JSON.parse(txt) : null; } catch { j = { raw: txt }; }
  if (!r.ok) {
    const msg = (j && (j.message || j.raw)) || txt;
    const err = new Error(`${r.status} ${init.method || "GET"} ${path}: ${msg}`);
    err.status = r.status; err.body = j;
    throw err;
  }
  return j;
}

const SKIP = new Set([".git", "out", "node_modules", "pf", "frames.json", "pdata.json", "runs", ".dsh-recall", ".gitignore"]);

function walk(dir, base = dir, acc = []) {
  for (const name of readdirSync(dir)) {
    if (SKIP.has(name)) continue;
    const p = join(dir, name);
    const st = statSync(p);
    if (st.isDirectory()) walk(p, base, acc);
    else acc.push(relative(base, p));
  }
  return acc;
}

const who = await api("/user");
const owner = OWNER_HINT || who.login;
console.log("authenticated as", who.login);

// 1. create repo (idempotent-ish)
let repoInfo = null;
try {
  repoInfo = await api(`/repos/${owner}/${REPO}`);
  console.log("repo already exists:", repoInfo.html_url);
} catch (e) {
  if (e.status !== 404) throw e;
  repoInfo = await api("/user/repos", {
    method: "POST",
    body: JSON.stringify({
      name: REPO,
      description: "phase-field vesicle + silicon pond ALife: finite-size membranes and speciation without a fitness function",
      private: false,
      has_issues: true,
      has_wiki: false,
      auto_init: false,
    }),
  });
  console.log("created:", repoInfo.html_url);
}

// 2. upload every file as a blob
const files = walk(process.cwd());
console.log("files:", files.length);
const tree = [];
for (const f of files) {
  const content = readFileSync(f);
  const blob = await api(`/repos/${owner}/${REPO}/git/blobs`, {
    method: "POST",
    body: JSON.stringify({ content: content.toString("base64"), encoding: "base64" }),
  });
  tree.push({ path: f.split("\\").join("/"), mode: "100644", type: "blob", sha: blob.sha });
  console.log("  blob", f, content.length + "B");
}

// 3. tree -> commit -> ref
const newTree = await api(`/repos/${owner}/${REPO}/git/trees`, {
  method: "POST",
  body: JSON.stringify({ tree }),
});

let parent = null, base = null;
try {
  const ref = await api(`/repos/${owner}/${REPO}/git/ref/heads/main`);
  base = ref.object.sha;
  const c = await api(`/repos/${owner}/${REPO}/git/commits/${base}`);
  parent = c.sha;
} catch (e) { if (e.status !== 404 && e.status !== 409) throw e; }

const commit = await api(`/repos/${owner}/${REPO}/git/commits`, {
  method: "POST",
  body: JSON.stringify({
    message: process.env.GH_MSG || "phase-field S0: Allen-Cahn vesicle + nutrient field",
    tree: newTree.sha,
    parents: parent ? [parent] : [],
  }),
});

if (parent) {
  await api(`/repos/${owner}/${REPO}/git/refs/heads/main`, {
    method: "PATCH",
    body: JSON.stringify({ sha: commit.sha, force: true }),
  });
} else {
  await api(`/repos/${owner}/${REPO}/git/refs`, {
    method: "POST",
    body: JSON.stringify({ ref: "refs/heads/main", sha: commit.sha }),
  });
}

console.log("");
console.log("done.");
console.log("  repo:    " + repoInfo.html_url);
console.log("  actions: " + repoInfo.html_url + "/actions");
console.log("  commit:  " + commit.sha.slice(0, 10));