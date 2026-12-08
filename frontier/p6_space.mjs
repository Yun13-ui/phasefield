// p6_space.mjs -- does space become a REAL axis in the semiconductor world?
//
// THE DEFECT THIS FIXES. selwafer.mjs capped the population with `carry=900`
// and culled at random. With a hard cap, crowding costs nothing, so nobody is
// ever pushed to a worse location; the whole population piles up at x~0 and the
// bus-sag gradient is never experienced. That is why spearman(x, Vth) came out
// at -0.02 while the bus was sagging 0.975 -> 0.551.
//
// THE FIX. Replace the hard cap with a LOCAL RESOURCE that individuals actually
// consume and that regrows. Now "where you sit" is a decision with a price:
//   - x~0  : high bus voltage, but everyone wants it -> resource stripped bare
//   - x~1  : bus has sagged, but nobody competes with you there
// Carrying capacity then EMERGES from the resource, it is not declared.
//
// The measurable claim: with resource feedback, spearman(x, Vth) must move away
// from zero in the direction the bus gradient predicts, and the population must
// spread over x instead of collapsing into the first bin.
//
// ARMS
//   hardcap=1  reproduce the old behaviour (carry cull, no resource) -> control
//   hardcap=0  resource feedback only                              -> treatment
//   droop=0    bus never sags (leak still on): Vth should go UP everywhere and
//              NOT track x, because there is no x to track
//   noVth=1    Vth is read nowhere: variance must only drift (neutral control)

import { writeFileSync } from 'node:fs';

const opts = {
  ticks: 20000, seed: 11, G: 32,
  N0: 500,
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
  maxBodies: 6000,
  carry: 900,
  mu: 0.002,
  // resource field
  R0: 1.0,        // resource per cell at full
  regrow: 0.006,  // per tick regrowth rate (logistic toward R0)
                  // NOTE: 0.030 (old) left the field saturated at meanFood=0.986
                  // and flipped spearman(x,Vth) from -0.21 to +0.07. 0.006 is
                  // the value the SURVEY2 result was produced with.
  uptake: 0.150,  // resource consumed per unit of income
                  // (0.020 saturated the field; see regrow note)
  hardcap: 0, droop: 1, leak: 1, noVth: 0,
  tag: 'res',
};
for (const a of process.argv.slice(2)) {
  const [k, v] = a.split('=');
  if (k === 'tag') { opts.tag = v; continue; }
  for (const f of ['hardcap','droop','leak','noVth']) if (k === f) opts[k] = +v;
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
const VTH = (b) => (opts.noVth ? 0.40 : b.Vth);

const GN = opts.GRID;
let res = new Float64Array(GN*GN).fill(opts.R0);
const occ = new Float64Array(GN*GN);

let bodies = [], nextId = 1, Ibus = 0, Vfar = opts.Vs;
for (let i = 0; i < opts.N0; i++) {
  const g = Array.from({length: opts.G}, () => (rnd() < 0.5 ? 0 : 1));
  bodies.push({ id: nextId++, x: rnd(), y: rnd(), q: 1.5 + rnd()*1.5, g, ...trait(g), age: 0, gen: 0 });
}

const cellOf = (b) => {
  const gx = Math.min(GN-1, Math.max(0, Math.floor(b.x*GN)));
  const gy = Math.min(GN-1, Math.max(0, Math.floor(b.y*GN)));
  return gy*GN+gx;
};

function solveBus() {
  const f = (I) => { let sum = 0; for (const b of bodies) { const V = Math.max(0, opts.Vs - RS*I*b.x); const o = V - VTH(b); if (o > 0) sum += b.gEff*o*o; } return sum - I; };
  let lo = 0, hi = 1e-6;
  while (f(hi) > 0 && hi < 1e6) hi *= 2;
  for (let k = 0; k < 24; k++) { const m = 0.5*(lo+hi); if (f(m) > 0) lo = m; else hi = m; }
  return 0.5*(lo+hi);
}
function buildOcc() { occ.fill(0); for (const b of bodies) occ[cellOf(b)] += b.q; }

let splits = 0, deaths = 0, starved = 0, culled = 0;
const hist = { t: [], n: [], Vth: [], varVth: [], sp: [], xmean: [], Ibus: [], xq: [] };

function spearmanX() {
  const n = bodies.length; if (n < 8) return NaN;
  const a = bodies.map(b => b.x), b2 = bodies.map(b => VTH(b));
  const rank = (arr) => { const idx = arr.map((v,i)=>i).sort((i,j)=>arr[i]-arr[j]); const r = new Array(arr.length); let i = 0; while (i < idx.length) { let j = i; while (j+1 < idx.length && arr[idx[j+1]] === arr[idx[i]]) j++; const avg = (i+j)/2 + 1; for (let k = i; k <= j; k++) r[idx[k]] = avg; i = j+1; } return r; };
  const ra = rank(a), rb = rank(b2);
  let num = 0; const ma = (n+1)/2, mb = (n+1)/2;
  for (let i = 0; i < n; i++) num += (ra[i]-ma)*(rb[i]-mb);
  const den = n*(n*n-1)/12;
  return den > 0 ? num/den : NaN;
}

function tick(t) {
  // resource regrowth (logistic toward R0)
  for (let k = 0; k < res.length; k++) res[k] += opts.regrow * res[k] * (1 - res[k]/opts.R0) * opts.dt * 20;
  buildOcc();
  for (const b of bodies) {
    const c = cellOf(b);
    // crowding mask stays (it is the local screening of the electric field)
    const free = Math.max(0, 1 - occ[c]/opts.cellCap);
    // resource mask: how much food is actually here. this is the NEW axis.
    const food = opts.hardcap ? 1 : Math.max(0, res[c]/opts.R0);
    const r = Math.max(b.q,1e-6)/b.qsplit;
    b.gEff = b.drive * Math.cbrt(r*r) * free * (opts.hardcap ? 1 : food);
    b.food = food;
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
    if (!opts.hardcap) { const c = cellOf(b); res[c] = Math.max(0, res[c] - opts.uptake*i*opts.dt); }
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
  if (opts.hardcap && bodies.length > opts.carry) {
    while (bodies.length > opts.carry) { bodies.splice(Math.floor(rnd()*bodies.length), 1); culled++; }
  }

  if (t % 200 === 0) {
    const n = bodies.length || 1;
    const m = bodies.reduce((a,b)=>a+VTH(b),0)/n;
    const v = bodies.reduce((a,b)=>a+(VTH(b)-m)**2,0)/n;
    hist.t.push(t); hist.n.push(bodies.length); hist.Vth.push(m); hist.varVth.push(v);
    hist.sp.push(spearmanX()); hist.xmean.push(bodies.reduce((a,b)=>a+b.x,0)/n); hist.Ibus.push(Ibus);
    const qs = [0.1,0.5,0.9].map(q => { const xs = bodies.map(b=>b.x).sort((a,b)=>a-b); return xs[Math.min(xs.length-1, Math.floor(q*xs.length))]; });
    hist.xq.push(qs);
  }
}

for (let t = 0; t <= opts.ticks; t++) tick(t);

const n = bodies.length || 1;
const m = bodies.reduce((a,b)=>a+VTH(b),0)/n;
const v = bodies.reduce((a,b)=>a+(VTH(b)-m)**2,0)/n;
const xs = bodies.map(b=>b.x).sort((a,b)=>a-b);
const q = (p) => xs.length ? xs[Math.min(xs.length-1, Math.floor(p*xs.length))] : NaN;
const spFinal = spearmanX();
console.log('RESULT ' + JSON.stringify({
  tag: opts.tag, seed: opts.seed, hardcap: opts.hardcap, droop: opts.droop, noVth: opts.noVth,
  n: bodies.length, meanVth: +m.toFixed(4), varVth: +v.toFixed(5),
  spearman: Number.isFinite(spFinal) ? +spFinal.toFixed(4) : null,
  xq10: +q(0.1).toFixed(3), xq50: +q(0.5).toFixed(3), xq90: +q(0.9).toFixed(3),
  xmax: xs.length ? +xs[xs.length-1].toFixed(3) : null,
  Ibus: +Ibus.toFixed(1), Vfar: +Vfar.toFixed(3),
  splits, deaths, starved, culled,
  meanFood: +(bodies.reduce((a,b)=>a+(b.food||1),0)/n).toFixed(3),
}));
writeFileSync('p6_' + opts.tag + '_s' + opts.seed + '.json', JSON.stringify({ opts, hist }, null, 0));
