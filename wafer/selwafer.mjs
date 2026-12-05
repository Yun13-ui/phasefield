// selwafer.mjs -- the SELECTION BENCH for the semiconductor world.
//
// world.mjs showed the world runs and saturates. That is not evidence of selection.
// The test that distinguishes selection from drift is VARIANCE CONTRACTION:
// if a trait is under selection, its spread among survivors shrinks; if it is
// neutral, the spread only wanders. So: seed a fixed population with a WIDE
// spread of the three traits, remove nucleation entirely, and watch the variance.
//
// ARMS
//   droop=0  leak=0     NEUTRAL CONTROL. no bus sag, no leakage tax. nothing can
//                       prefer one Vth over another, so variance must NOT contract.
//   droop=0  leak=1     LEAKAGE ONLY. the bus never sags, so high Vth is simply
//                       better; Vth must climb and its variance must collapse.
//   droop=1  leak=1     BOTH. the bus sags, so low Vth stops being free.
//
// The question this answers: does the winner's Vth actually track the bus voltage?

import { writeFileSync } from 'node:fs';

const opts = {
  ticks: 30000, seed: 11, G: 32,
  N0: 500,              // fixed starting population
  Eb: 7,
  Vs: 1.0,
  Rsheet: 0.0008,
  V0: 0.18,
  leak0: 1.00,
  dt: 0.05,
  qmin: 0.05,
  c0: 0.03,
  walk: 0.018,
  GRID: 48,
  cellCap: 8.0,
  maxBodies: 4000,
  carry: 900,          // hard population cap so the bench stays fast
  mu: 0.002,
  droop: 1, leak: 1, noVth: 0,
  tag: 'both',
};
for (const a of process.argv.slice(2)) {
  const [k, v] = a.split('=');
  if (k === 'tag') { opts.tag = v; continue; }
  if (k === 'noVth') { opts.noVth = 1; continue; }
  if (k in opts) opts[k] = +v;
}
const MU = opts.mu;
let s = opts.seed >>> 0;
const rnd = () => { s ^= s << 13; s >>>= 0; s ^= s >> 17; s ^= s << 5; s >>>= 0; return s / 4294967296; };

const dec = (g, a, b) => { let v = 0; for (let i = a; i < b; i++) v = v * 2 + g[i]; return v / (2 ** (b - a) - 1); };
const trait = (g) => ({ drive: 0.20 + 1.80 * dec(g,0,8), Vth: 0.05 + 0.85 * dec(g,8,16), qsplit: 1.0 + 3.0 * dec(g,16,24) });
const copy = (g) => { const h = g.slice(); for (let i = 0; i < h.length; i++) if (rnd() < MU) h[i] ^= 1; return h; };

const RS = opts.droop ? opts.Rsheet : 0;
const LK = opts.leak ? opts.leak0 : 0;
// NEUTRAL CONTROL: Vth is read nowhere. neither income nor leakage depends on it,
// so nothing can select it and its variance may only drift.
const VTH = (b) => (opts.noVth ? 0.40 : b.Vth);

let bodies = [], nextId = 1;
let Ibus = 0, Vfar = opts.Vs;
const GN = opts.GRID, occ = new Float64Array(GN*GN);

for (let i = 0; i < opts.N0; i++) {
  const g = Array.from({length: opts.G}, () => (rnd() < 0.5 ? 0 : 1));
  bodies.push({ id: nextId++, x: rnd(), y: rnd(), q: 1.5 + rnd()*1.5, g, ...trait(g), age: 0, gen: 0 });
}

function solveBus() {
  const f = (I) => { let sum = 0; for (const b of bodies) { const V = Math.max(0, opts.Vs - RS*I*b.x); const o = V - VTH(b); if (o > 0) sum += b.gEff*o*o; } return sum - I; };
  let lo = 0, hi = 1e-6;
  while (f(hi) > 0 && hi < 1e6) hi *= 2;
  for (let k = 0; k < 24; k++) { const m = 0.5*(lo+hi); if (f(m) > 0) lo = m; else hi = m; }
  return 0.5*(lo+hi);
}
function buildOcc() { occ.fill(0); for (const b of bodies) { const gx = Math.min(GN-1, Math.max(0, Math.floor(b.x*GN))); const gy = Math.min(GN-1, Math.max(0, Math.floor(b.y*GN))); occ[gy*GN+gx] += b.q; } }

let splits = 0, deaths = 0, starved = 0, culled = 0;

function tick() {
  buildOcc();
  for (const b of bodies) {
    const gx = Math.min(GN-1, Math.max(0, Math.floor(b.x*GN)));
    const gy = Math.min(GN-1, Math.max(0, Math.floor(b.y*GN)));
    const free = Math.max(0, 1 - occ[gy*GN+gx]/opts.cellCap);
    const r = Math.max(b.q,1e-6)/b.qsplit;
    b.gEff = b.drive * Math.cbrt(r*r) * free;
  }
  Ibus = solveBus();
  Vfar = Math.max(0, opts.Vs - RS*Ibus);

  const kids = [];
  for (const b of bodies) {
    const V = Math.max(0, opts.Vs - RS*Ibus*b.x);
    const o = V - VTH(b);
    const i = o > 0 ? b.gEff*o*o : 0;
    const r = Math.max(b.q,1e-6)/b.qsplit;
    const leak = LK * Math.exp(-VTH(b)/opts.V0) * Math.cbrt(r*r);
    b.q += (i - leak)*opts.dt;
    b.age += opts.dt;
    if (b.q > b.qsplit) {
      const half = b.q/2 - opts.c0;
      if (half <= opts.qmin) { b.q = b.qsplit; continue; }
      const g1 = copy(b.g), g2 = copy(b.g), t1 = trait(g1), t2 = trait(g2);
      const nx = (v) => Math.min(0.999, Math.max(0, v));
      kids.push({ id: nextId++, x: nx(b.x+(rnd()-0.5)*opts.walk), y: nx(b.y+(rnd()-0.5)*opts.walk), q: half, g: g1, ...t1, age: 0, gen: b.gen+1 });
      kids.push({ id: nextId++, x: nx(b.x+(rnd()-0.5)*opts.walk), y: nx(b.y+(rnd()-0.5)*opts.walk), q: half, g: g2, ...t2, age: 0, gen: b.gen+1 });
      b.q = -1; splits++;
    }
  }
  bodies = bodies.filter(b => b.q > 0);
  bodies.push(...kids);
  const keep = [];
  for (const b of bodies) { if (b.q < opts.qmin) { deaths++; if (b.age > 0.5) starved++; continue; } keep.push(b); }
  bodies = keep;
  // hard carrying capacity: random cull, so the bench measures selection not growth
  if (bodies.length > opts.carry) {
    while (bodies.length > opts.carry) { bodies.splice(Math.floor(rnd()*bodies.length), 1); culled++; }
  }
}

function stats() {
  const n = bodies.length || 1;
  const m = (f) => bodies.reduce((a,b)=>a+f(b),0)/n;
  const v = (f,mv) => bodies.reduce((a,b)=>a+(f(b)-mv)**2,0)/n;
  const mD = m(b=>b.drive), mV = m(b=>b.Vth), mQ = m(b=>b.qsplit);
  return { n: bodies.length, mD, mV, mQ, vD: v(b=>b.drive,mD), vV: v(b=>b.Vth,mV), vQ: v(b=>b.qsplit,mQ),
           Ibus, Vfar, split: splits, death: deaths, culled,
           maxGen: bodies.length ? Math.max(...bodies.map(b=>b.gen)) : 0 };
}

const hist = [stats()];
const t0 = Date.now();
for (let t = 1; t <= opts.ticks; t++) {
  tick();
  if (t % 2000 === 0) hist.push({ t, ...stats() });
}
const f = stats();
console.log('ARM ' + opts.tag + '  droop=' + opts.droop + ' leak=' + opts.leak + ' Rsheet=' + opts.Rsheet);
console.log('  t=0     varVth=' + hist[0].vV.toFixed(5) + '  meanVth=' + hist[0].mV.toFixed(4) + '  varDrive=' + hist[0].vD.toFixed(5));
for (const h of hist.slice(1)) console.log('  t=' + String(h.t).padEnd(6) + ' varVth=' + h.vV.toFixed(5) + '  meanVth=' + h.mV.toFixed(4) + '  varDrive=' + h.vD.toFixed(5) + '  n=' + String(h.n).padEnd(5) + ' Vfar=' + h.Vfar.toFixed(3));
console.log('RESULT tag=' + opts.tag + ' droop=' + opts.droop + ' leak=' + opts.leak +
  ' n=' + f.n + ' meanVth=' + f.mV.toFixed(4) + ' varVth=' + f.vV.toFixed(5) +
  ' meanDrive=' + f.mD.toFixed(4) + ' varDrive=' + f.vD.toFixed(5) +
  ' meanQsp=' + f.mQ.toFixed(4) + ' varQsp=' + f.vQ.toFixed(5) +
  ' Vfar=' + f.Vfar.toFixed(3) + ' maxGen=' + f.maxGen + ' ms=' + (Date.now()-t0));

writeFileSync('sel_' + opts.tag + '_s' + opts.seed + '.json', JSON.stringify({
  opts, hist, final: f,
  bodies: bodies.map(b => ({ x: b.x, y: b.y, q: b.q, drive: b.drive, Vth: b.Vth, qsplit: b.qsplit, gen: b.gen })),
}));