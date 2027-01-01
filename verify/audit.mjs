#!/usr/bin/env node
// verify/audit.mjs -- INDEPENDENT audit of the Brusselator apparatus.
// Does NOT import sim.mjs or run.mjs: re-implements the PDE, fixed point, RNG and metrics
// from config.json alone, then checks results.json field-by-field and adds the P0
// controls that run.mjs lacked (r=0 drift, true response amplitude difference,
// 20-seed noise floor). Thresholds are fixed here as read-only observers.
import { readFileSync, writeFileSync } from 'node:fs';
import { createHash } from 'node:crypto';

const dir = new URL('./', import.meta.url);
const cfg = JSON.parse(readFileSync(new URL('config.json', dir), 'utf8'));
const reported = JSON.parse(readFileSync(new URL('results.json', dir), 'utf8'));
const sha = (f) => createHash('sha256').update(readFileSync(new URL(f, dir))).digest('hex');
const hashes = Object.fromEntries(['config.json', 'sim.mjs', 'run.mjs', 'audit.mjs', 'results.json'].map(f => [f, sha(f)]));

// --- independent physics core (NOT imported) ---
const P = { N: cfg.N, dt: cfg.dt, Du: cfg.Du, Dv: cfg.Dv, a: cfg.a, b: cfg.b, gamma: cfg.gamma, dx: cfg.dx };
function steady(p) {
  // solve a-(b+1+g)u + u^2*(b u)/(u^2+g) = 0 by bisection (same bracket as sim.mjs)
  const F = u => p.a - (p.b + 1 + p.gamma) * u + u * u * (p.b * u) / (u * u + p.gamma);
  let lo = 1e-9, hi = 100;
  for (let i = 0; i < 200; i++) { const m = 0.5 * (lo + hi); if (F(m) > 0) lo = m; else hi = m; }
  const u = 0.5 * (lo + hi);
  return { u, v: p.b * u / (u * u + p.gamma) };
}
function rng32(seed) {
  let s = seed >>> 0;
  return () => { s = (s + 0x6D2B79F5) | 0; let t = Math.imul(s ^ (s >>> 15), 1 | s); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; };
}
function blank(N) { return { u: new Float64Array(N * N), v: new Float64Array(N * N), nu: new Float64Array(N * N), nv: new Float64Array(N * N) }; }
function seedState(p, sigma, seed) {
  const st = blank(p.N), fp = steady(p), r = rng32(seed);
  const rr = sigma === 0 ? (() => 0) : r; // sigma=0 uses zero noise draw, matching sim.mjs initUniform
  for (let i = 0; i < p.N * p.N; i++) { st.u[i] = fp.u + sigma * (2 * rr() - 1); st.v[i] = fp.v + sigma * (2 * rr() - 1); }
  return st;
}
function evolve(st, p, steps) {
  const N = p.N, inv = 1 / (p.dx * p.dx), auto = p.auto === undefined ? 1 : p.auto;
  for (let k = 0; k < steps; k++) {
    const u = st.u, v = st.v, nu = st.nu, nv = st.nv;
    for (let y = 0; y < N; y++) {
      const row = y * N, up = (y === 0 ? N - 1 : y - 1) * N, dn = (y === N - 1 ? 0 : y + 1) * N;
      for (let x = 0; x < N; x++) {
        const xl = x === 0 ? N - 1 : x - 1, xr = x === N - 1 ? 0 : x + 1, i = row + x;
        const U = u[i], V = v[i], uu = auto * U * U * V;
        const lapU = u[row + xl] + u[row + xr] + u[up + x] + u[dn + x] - 4 * U;
        const lapV = v[row + xl] + v[row + xr] + v[up + x] + v[dn + x] - 4 * V;
        nu[i] = U + p.dt * (p.a - (p.b + 1) * U + uu - p.gamma * U + p.Du * lapU * inv);
        nv[i] = V + p.dt * (p.b * U - uu - p.gamma * V + p.Dv * lapV * inv);
      }
    }
    st.u = nu; st.nu = u; st.v = nv; st.nv = v;
  }
  return st;
}
function copy(st) { return { u: Float64Array.from(st.u), v: Float64Array.from(st.v), nu: new Float64Array(st.u.length), nv: new Float64Array(st.v.length) }; }
function stdU(st) { const n = st.u.length; let mu = 0, mv = 0; for (let i = 0; i < n; i++) { mu += st.u[i]; mv += st.v[i]; } mu /= n; mv /= n; let su = 0; for (let i = 0; i < n; i++) { const du = st.u[i] - mu; su += du * du; } return Math.sqrt(su / n); }
function l2(A, B) { let s = 0; for (let i = 0; i < A.u.length; i++) { const du = A.u[i] - B.u[i], dv = A.v[i] - B.v[i]; s += du * du + dv * dv; } return Math.sqrt(s / A.u.length); }
function localStd(st, cx, cy, r) {
  const N = P.N; let s = 0, s2 = 0, n = 0;
  for (let y = 0; y < N; y++) for (let x = 0; x < N; x++) {
    let dx = x - cx, dy = y - cy; dx -= N * Math.round(dx / N); dy -= N * Math.round(dy / N);
    if (dx * dx + dy * dy <= r * r) { const v = st.u[x + y * N]; s += v; s2 += v * v; n++; }
  }
  return Math.sqrt(Math.max(0, s2 / n - (s / n) ** 2));
}
function disk(st, cx, cy, r, val) {
  const N = P.N, fp = steady(P);
  for (let y = 0; y < N; y++) for (let x = 0; x < N; x++) {
    let dx = x - cx, dy = y - cy; dx -= N * Math.round(dx / N); dy -= N * Math.round(dy / N);
    if (dx * dx + dy * dy <= r * r) { const i = x + y * N; st.u[i] = val ? val.u : fp.u; st.v[i] = val ? val.v : fp.v; }
  }
}
const S = (t) => Math.round(t / P.dt);
const avg = a => a.reduce((x, y) => x + y, 0) / a.length;

// --- 1. exact recomputation of reported fields ---
console.error('[audit] stage: recomputation', Date.now());
const check = [];
const form = [], decay = [], neg = { sigma0: [], auto0: [], drive0: [] };
// Build pattern states once and reuse for decay / neg controls so FP rounding is bit-identical
const basePatterns = {};
for (const seed of cfg.seeds) {
  const st = seedState(P, cfg.sigma, seed);
  evolve(st, P, S(cfg.tStable));
  basePatterns[seed] = st;
}
for (const seed of cfg.seeds) {
  const st = seedState(P, cfg.sigma, seed);
  let ft = null;
  for (let i = 0; i < S(cfg.tForm); i++) {
    evolve(st, P, 1);
    if (ft === null && stdU(st) > 0.5) { ft = (i + 1) * P.dt; break; }
  }
  evolve(st, P, S(cfg.tForm) - (ft === null ? S(cfg.tForm) : Math.round(ft / P.dt)));
  const s200 = stdU(st);
  evolve(st, P, S(cfg.tStable - cfg.tForm));
  form.push({ seed, formTime: ft, stdAt200: s200, stdAt2000: stdU(st) });
  const d = copy(st); evolve(d, { ...P, a: 0, b: 0 }, S(cfg.tDecay)); decay.push({ seed, stdAfterDecay: stdU(d) });
  const n0 = seedState(P, 0, seed); evolve(n0, P, S(cfg.tForm)); neg.sigma0.push(stdU(n0));
  const na = seedState(P, cfg.sigma, seed); evolve(na, { ...P, auto: 0 }, S(cfg.tForm)); neg.auto0.push(stdU(na));
  const nd = seedState(P, cfg.sigma, seed); evolve(nd, { ...P, a: 0, b: 0 }, S(cfg.tForm)); neg.drive0.push(stdU(nd));
}
function cmp(name, a, b, tol = 1e-9) {
  // For near-zero quantities (negative controls / decay) use relative tolerance, not absolute
  const ok = Math.abs(a - b) <= Math.max(1e-15, tol * Math.abs(b));
  check.push({ name, recomputed: a, reported: b, ok });
}
cmp('formationStdAt200', avg(form.map(x => x.stdAt200)), reported.summary.formationStdAt200);
cmp('formationStdAt2000', avg(form.map(x => x.stdAt2000)), reported.summary.formationStdAt2000);
cmp('decayStd', avg(decay.map(x => x.stdAfterDecay)), reported.summary.decayStd);
cmp('negSigma0', avg(neg.sigma0), reported.summary.negSigma0);
cmp('negAuto0', avg(neg.auto0), reported.summary.negAuto0);
cmp('negDrive0', avg(neg.drive0), reported.summary.negDrive0);

console.error('[audit] stage: repair+r0', Date.now());
// --- 2. P0 missing controls ---
const pats = {};
for (const seed of cfg.seeds) { const st = seedState(P, cfg.sigma, seed); evolve(st, P, S(cfg.tForm)); pats[seed] = st; }
const repairRows = [];
for (const seed of cfg.seeds) {
  const own = pats[seed], other = pats[cfg.seeds.find(s => s !== seed)];
  // r=0 pseudo-damage drift baseline (no intervention at all)
  const zero = copy(own); evolve(zero, P, S(cfg.tRepair));
  const drift = { seed, r: 0, localStdAfter: localStd(zero, 32, 32, 4), l2Own: l2(zero, own) };
  repairRows.push(drift);
  for (const r of cfg.repairR) {
    const st = copy(own); disk(st, 32, 32, r, null); evolve(st, P, S(cfg.tRepair));
    repairRows.push({ seed, r, localStdAfter: localStd(st, 32, 32, r), l2Own: l2(st, own), l2Other: l2(st, other) });
  }
}
console.error('[audit] stage: memory', Date.now());
const memoryRows = [];
for (const seed of cfg.seeds) {
  const mk = () => { const st = seedState(P, cfg.sigma, seed); evolve(st, P, S(cfg.tForm)); return st; };
  const A = mk(), B = mk();
  disk(A, cfg.pulseA[0], cfg.pulseA[1], cfg.pulseR, cfg.pulseVal); evolve(A, P, S(cfg.tPulseRelax));
  disk(B, cfg.pulseB[0], cfg.pulseB[1], cfg.pulseR, cfg.pulseVal); evolve(B, P, S(cfg.tPulseRelax));
  const stateDiff = l2(A, B);
  const probe = (src) => {
    const c = copy(src);
    const N = P.N;
    for (let y = 0; y < N; y++) for (let x = 0; x < N; x++) {
      let dx = x - cfg.probe.x, dy = y - cfg.probe.y; dx -= N * Math.round(dx / N); dy -= N * Math.round(dy / N);
      if (dx * dx + dy * dy <= cfg.probe.r ** 2) c.u[x + y * N] += cfg.probe.du;
    }
    const base = copy(src);
    evolve(c, P, S(cfg.tProbeRelax));
    return { respAmp: l2(c, base), state: c };
  };
  const pa = probe(A), pb = probe(B);
  // same-pulse repeat: identical pulse at same site on same base state -> deterministic floor
  const C = mk(); disk(C, cfg.pulseA[0], cfg.pulseA[1], cfg.pulseR, cfg.pulseVal); evolve(C, P, S(cfg.tPulseRelax));
  memoryRows.push({
    seed, stateDiff,
    l2OfProbedStates: l2(pa.state, pb.state),
    reportedRespDiff: reported.memory.find(m => m.seed === seed).respDiff,
    trueRespAmpDiff: Math.abs(pa.respAmp - pb.respAmp),
    respAmpA: pa.respAmp, respAmpB: pb.respAmp,
    samePulseRepeatDiff: l2(pa.state, C),
  });
}
cmp('memoryStateDiff', avg(memoryRows.map(x => x.stateDiff)), reported.summary.memoryStateDiff);
cmp('memoryRespDiff(reported=l2 of probed states)', avg(memoryRows.map(x => x.l2OfProbedStates)), reported.summary.memoryRespDiff);

console.error('[audit] stage: floor', Date.now());
// 20-seed noise floor for stateDiff at fixed pulse A/B protocol
const floor = [];
for (let seed = 11; seed <= 30; seed++) {
  const mk = () => { const st = seedState(P, cfg.sigma, seed); evolve(st, P, S(cfg.tForm)); return st; };
  const A = mk(), B = mk();
  disk(A, cfg.pulseA[0], cfg.pulseA[1], cfg.pulseR, cfg.pulseVal); evolve(A, P, S(cfg.tPulseRelax));
  disk(B, cfg.pulseB[0], cfg.pulseB[1], cfg.pulseR, cfg.pulseVal); evolve(B, P, S(cfg.tPulseRelax));
  floor.push(l2(A, B));
}
const floorMean = avg(floor), floorSd = Math.sqrt(avg(floor.map(x => (x - floorMean) ** 2)));

const out = {
  auditedAt: new Date().toISOString(),
  hashes,
  recomputation: { allExact: check.every(c => c.ok), checks: check },
  p0Controls: {
    repairWithR0Baseline: repairRows,
    memoryWithTrueResponseAndFloor: memoryRows,
    summary: {
      r0DriftLocalStd: avg(repairRows.filter(r => r.r === 0).map(r => r.localStdAfter)),
      r0DriftL2Own: avg(repairRows.filter(r => r.r === 0).map(r => r.l2Own)),
      trueRespAmpDiffMean: avg(memoryRows.map(x => x.trueRespAmpDiff)),
      l2OfProbedStatesMean: avg(memoryRows.map(x => x.l2OfProbedStates)),
      samePulseRepeatDiffMean: avg(memoryRows.map(x => x.samePulseRepeatDiff)),
      noiseFloor20SeedMean: floorMean, noiseFloor20SeedSd: floorSd,
      seed3R4LocalStd: repairRows.find(r => r.seed === 3 && r.r === 4).localStdAfter,
    },
  },
  verdict: {
    exactRecomputation: check.every(c => c.ok),
    repairClaimHolds: repairRows.filter(r => r.r === 4).every(r => r.localStdAfter > 0.2),
    memoryProbeClaimHolds: avg(memoryRows.map(x => x.trueRespAmpDiff)) > 5 * floorSd,
  },
};
writeFileSync(new URL('audit-results.json', dir), JSON.stringify(out, null, 2));
console.log(JSON.stringify({ allExact: out.recomputation.allExact, verdict: out.verdict, summary: out.p0Controls.summary }, null, 2));
