// verify/run.mjs -- formal verification runner for the Brusselator Turing 2D apparatus.
//
// Measures (all deterministic per seed):
//   1. formation   : uniform + noise -> pattern (time to std>0.5, std at t=200/2000)
//   2. neg-controls: sigma=0, autocatalysis off (auto=0), drive off (a=b=0)
//   3. decay       : steady pattern -> drive off -> std at t=10
//   4. repair      : damage disk r=4/6 -> local std recovers; global L2 vs own vs other
//   5. memory      : pulse at A vs B -> state difference; probe response difference
//
// Output: results.json (also printed to stdout).

import { writeFileSync } from 'node:fs';
import {
  alloc, initUniform, step, stats, damageDisk, pulseDisk, l2, clone, fixedPoint,
} from './sim.mjs';

const cfg = JSON.parse((await import('node:fs')).readFileSync(new URL('./config.json', import.meta.url), 'utf8'));
const P = {
  N: cfg.N, dt: cfg.dt, Du: cfg.Du, Dv: cfg.Dv,
  a: cfg.a, b: cfg.b, gamma: cfg.gamma, dx: cfg.dx,
};

function makeState(seed, overrides = {}) {
  const p = { ...P, ...overrides };
  const st = alloc(p.N);
  initUniform(st, p, cfg.sigma, seed);
  return { st, p };
}

function run(st, p, steps) {
  for (let i = 0; i < steps; i++) step(st, p);
}

function stepsFor(t, dt = P.dt) { return Math.round(t / dt); }

// local std inside a disk (periodic)
function localStd(st, p, cx, cy, r) {
  const N = p.N;
  let sum = 0, sum2 = 0, n = 0;
  for (let y = 0; y < N; y++) {
    for (let x = 0; x < N; x++) {
      let dx = x - cx, dy = y - cy;
      dx -= N * Math.round(dx / N); dy -= N * Math.round(dy / N);
      if (dx * dx + dy * dy <= r * r) {
        const v = st.u[x + y * N];
        sum += v; sum2 += v * v; n++;
      }
    }
  }
  const m = sum / n;
  return Math.sqrt(Math.max(0, sum2 / n - m * m));
}

// probe: add du to u inside small disk, relax, measure response L2 vs baseline
const out = { config: cfg, generatedAt: new Date().toISOString() };

// ---------- 1. formation + 2. neg controls + 3. decay ----------
out.formation = [];
out.negControls = [];
out.decay = [];
for (const seed of cfg.seeds) {
  const { st, p } = makeState(seed);
  let formTime = null;
  const totalSteps = stepsFor(cfg.tForm);
  for (let i = 0; i < totalSteps; i++) {
    step(st, p);
    if (formTime === null && stats(st, p).su > 0.5) formTime = (i + 1) * p.dt;
  }
  const stdAt200 = stats(st, p).su;
  run(st, p, stepsFor(cfg.tStable - cfg.tForm));
  const stdAt2000 = stats(st, p).su;
  out.formation.push({ seed, formTime, stdAt200, stdAt2000 });

  // decay: copy steady state, drive off (a=b=0)
  const d = clone(st, p.N);
  const pd = { ...p, a: 0, b: 0 };
  run(d, pd, stepsFor(cfg.tDecay));
  out.decay.push({ seed, stdAfterDecay: stats(d, pd).su });

  // neg control: sigma=0
  const n0 = alloc(p.N);
  initUniform(n0, p, 0, seed);
  run(n0, p, stepsFor(cfg.tForm));
  out.negControls.push({ seed, kind: 'sigma0', std: stats(n0, p).su });

  // neg control: autocatalysis off
  const { st: na, p: pa } = makeState(seed, { auto: 0 });
  run(na, pa, stepsFor(cfg.tForm));
  out.negControls.push({ seed, kind: 'auto0', std: stats(na, pa).su });

  // neg control: drive off from uniform+noise
  const { st: nd, p: pdn } = makeState(seed, { a: 0, b: 0 });
  run(nd, pdn, stepsFor(cfg.tForm));
  out.negControls.push({ seed, kind: 'drive0', std: stats(nd, pdn).su });
}

// ---------- 4. repair ----------
out.repair = [];
const patterns = {};
for (const seed of cfg.seeds) {
  const { st, p } = makeState(seed);
  run(st, p, stepsFor(cfg.tForm));
  patterns[seed] = clone(st, p.N);
}

for (const seed of cfg.seeds) {
  const own = patterns[seed];
  const otherSeed = cfg.seeds.find(s => s !== seed);
  const other = patterns[otherSeed];
  for (const r of cfg.repairR) {
    const st = clone(own, P.N);
    const cx = 32, cy = 32;
    const before = localStd(st, P, cx, cy, r);
    damageDisk(st, P, cx, cy, r, null); // set disk to fixed point
    const afterDamage = localStd(st, P, cx, cy, r);
    run(st, P, stepsFor(cfg.tRepair));
    const afterRepair = localStd(st, P, cx, cy, r);
    const l2Own = l2(st, own, P);
    const l2Other = l2(st, other, P);
    out.repair.push({ seed, r, before, afterDamage, afterRepair, l2Own, l2Other });
  }
  // big damage negative control
  const big = clone(own, P.N);
  damageDisk(big, P, 32, 32, cfg.repairBigR, null);
  run(big, P, stepsFor(cfg.tRepair));
  out.repair.push({
    seed, r: cfg.repairBigR, kind: 'big-damage',
    l2Own: l2(big, own, P), l2Other: l2(big, other, P),
  });
}

// ---------- 5. memory (hysteresis + probe) ----------
out.memory = [];
for (const seed of cfg.seeds) {
  const mk = () => {
    const { st, p } = makeState(seed);
    run(st, p, stepsFor(cfg.tForm));
    return { st, p };
  };
  const A = mk();
  pulseDisk(A.st, A.p, cfg.pulseA[0], cfg.pulseA[1], cfg.pulseR, cfg.pulseVal);
  run(A.st, A.p, stepsFor(cfg.tPulseRelax));
  const B = mk();
  pulseDisk(B.st, B.p, cfg.pulseB[0], cfg.pulseB[1], cfg.pulseR, cfg.pulseVal);
  run(B.st, B.p, stepsFor(cfg.tPulseRelax));

  const stateDiff = l2(A.st, B.st, P);

  // probe response on A and B: response vector difference
  const probeOn = (src) => {
    const c = clone(src, P.N);
    const base = clone(src, P.N);
    const N = P.N;
    for (let y = 0; y < N; y++) {
      for (let x = 0; x < N; x++) {
        let dx = x - cfg.probe.x, dy = y - cfg.probe.y;
        dx -= N * Math.round(dx / N); dy -= N * Math.round(dy / N);
        if (dx * dx + dy * dy <= cfg.probe.r * cfg.probe.r) c.u[x + y * N] += cfg.probe.du;
      }
    }
    run(c, P, stepsFor(cfg.tProbeRelax));
    return { resp: l2(c, base, P), state: c };
  };
  const pa = probeOn(A.st);
  const pb = probeOn(B.st);
  const respDiff = l2(pa.state, pb.state, P);
  out.memory.push({
    seed, stateDiff,
    respA: pa.resp, respB: pb.resp, respDiff,
  });
}

// ---------- summary ----------
const avg = (arr) => arr.reduce((a, b) => a + b, 0) / arr.length;
out.summary = {
  formationStdAt200: avg(out.formation.map(x => x.stdAt200)),
  formationStdAt2000: avg(out.formation.map(x => x.stdAt2000)),
  decayStd: avg(out.decay.map(x => x.stdAfterDecay)),
  negSigma0: avg(out.negControls.filter(x => x.kind === 'sigma0').map(x => x.std)),
  negAuto0: avg(out.negControls.filter(x => x.kind === 'auto0').map(x => x.std)),
  negDrive0: avg(out.negControls.filter(x => x.kind === 'drive0').map(x => x.std)),
  repairAfterRepair: avg(out.repair.filter(x => x.kind !== 'big-damage').map(x => x.afterRepair)),
  repairL2Own: avg(out.repair.filter(x => x.kind !== 'big-damage').map(x => x.l2Own)),
  repairL2Other: avg(out.repair.filter(x => x.kind !== 'big-damage').map(x => x.l2Other)),
  memoryStateDiff: avg(out.memory.map(x => x.stateDiff)),
  memoryRespDiff: avg(out.memory.map(x => x.respDiff)),
};

writeFileSync(new URL('./results.json', import.meta.url), JSON.stringify(out, null, 2));
console.log(JSON.stringify(out.summary, null, 2));
