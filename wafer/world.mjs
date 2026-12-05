// world.mjs -- a SEMICONDUCTOR world.  the environment the user asked for.
//
// No chemical backbone. Energy is electricity. Information is a digital register.
// The body is a filament. The scarce resource is CURRENT on a shared bus, and the
// other scarce resource is AREA on the wafer.
//
// THREE PHYSICAL FACTS THIS SIMULATION TAKES SERIOUSLY
//
//   1. THE BUS IS SHARED AND IT SAGS.
//          V(x) = Vs - Rsheet * I_total * x
//      every filament that draws current lowers the voltage for everyone, and
//      lowers it more for filaments far from the contact. The feedback is
//      instantaneous and global.
//
//   2. THRESHOLD VOLTAGE IS THE OLDEST TRADE-OFF IN CHIP DESIGN.
//          low Vth  -> still conducts when the bus sags, but LEAKS badly
//          high Vth -> almost no leakage, but dies the moment the bus sags
//      leak = leak0 * exp(-Vth/V0)   (subthreshold conduction)
//      So the optimal Vth is not a constant. It tracks the bus voltage.
//      CHANGE Rsheet AND THE WINNER SHOULD CHANGE. That is the test.
//
//   3. AREA IS FINITE, AND CROWDING SCREENS YOU LOCALLY.
//      a filament only gets the current its patch of wafer can supply.
//      crowding is local, so competition happens between neighbours, not
//      between the two ends of the die.
//
//   4. COPYING IS PHYSICAL, NOT A KNOB.
//      each bit flips with probability exp(-Eb/kT). Fidelity is a material
//      property. You choose the material, not the mutation rate.

import { writeFileSync } from 'node:fs';

const opts = {
  ticks: 12000, seed: 7, G: 32,
  Eb: 7,                // bit-flip barrier in kT => mu = exp(-Eb) ~ 9e-4
  Vs: 1.0,              // supply voltage at the contact
  Rsheet: 0.0020,       // droop per unit total current per unit distance  <-- THE KNOB
  V0: 0.18,             // subthreshold slope
  leak0: 1.00,          // leakage prefactor
  dt: 0.05,
  qmin: 0.05,
  c0: 0.03,             // reconfiguration cost per daughter
  nDefect: 300,
  J0: 0.002,
  Enuc: 0.55,
  walk: 0.018,          // ~one grid cell: daughters colonise new patch, not their own
  GRID: 48,
  cellCap: 7.0,         // how much filament a cell of wafer can carry
  maxBodies: 30000,
  noDefects: false,     // NEGATIVE CONTROL
  muOverride: -1,       // NEGATIVE CONTROL
  noScreen: false,      // NEGATIVE CONTROL: area is infinite
  quiet: false,
};
for (const a of process.argv.slice(2)) {
  const [k, v] = a.split('=');
  if (['noDefects','quiet','noScreen'].includes(k)) { opts[k] = true; continue; }
  if (k in opts) opts[k] = v === 'true' ? true : v === 'false' ? false : +v;
}
const MU = opts.muOverride >= 0 ? opts.muOverride : Math.exp(-opts.Eb);

let s = opts.seed >>> 0;
const rnd = () => { s ^= s << 13; s >>>= 0; s ^= s >> 17; s ^= s << 5; s >>>= 0; return s / 4294967296; };

const defects = [];
for (let i = 0; i < (opts.noDefects ? 0 : opts.nDefect); i++) defects.push({ x: rnd(), y: rnd() });

const dec = (g, a, b) => { let v = 0; for (let i = a; i < b; i++) v = v * 2 + g[i]; return v / (2 ** (b - a) - 1); };
const trait = (g) => ({
  drive: 0.20 + 1.80 * dec(g, 0, 8),
  Vth: 0.05 + 0.85 * dec(g, 8, 16),
  qsplit: 1.0 + 3.0 * dec(g, 16, 24),
});
const copy = (g) => { const h = g.slice(); for (let i = 0; i < h.length; i++) if (rnd() < MU) h[i] ^= 1; return h; };

let bodies = [], nextId = 1;
let nucleations = 0, splits = 0, deaths = 0, starved = 0;
let Ibus = 0, Vfar = opts.Vs;

const GN = opts.GRID;
const occ = new Float64Array(GN * GN);

function solveBus() {
  const f = (I) => {
    let sum = 0;
    for (const b of bodies) {
      const V = opts.Vs - opts.Rsheet * I * b.x;
      const o = V - b.Vth;
      if (o > 0) sum += b.gEff * o * o;
    }
    return sum - I;
  };
  let lo = 0, hi = 1e-6;
  while (f(hi) > 0 && hi < 1e6) hi *= 2;
  for (let k = 0; k < 34; k++) { const m = 0.5 * (lo + hi); if (f(m) > 0) lo = m; else hi = m; }
  return 0.5 * (lo + hi);
}

function buildOcc() {
  occ.fill(0);
  for (const b of bodies) {
    const gx = Math.min(GN - 1, Math.max(0, Math.floor(b.x * GN)));
    const gy = Math.min(GN - 1, Math.max(0, Math.floor(b.y * GN)));
    occ[gy * GN + gx] += b.q;
  }
}

function tick() {
  // screening: how much of this cell is already taken
  if (!opts.noScreen) buildOcc();
  for (const b of bodies) {
    const gx = Math.min(GN - 1, Math.max(0, Math.floor(b.x * GN)));
    const gy = Math.min(GN - 1, Math.max(0, Math.floor(b.y * GN)));
    const load = opts.noScreen ? 0 : occ[gy * GN + gx] / opts.cellCap;
    const free = Math.max(0, 1 - load);
    const r = Math.max(b.q, 1e-6) / b.qsplit;
    b.gEff = b.drive * Math.cbrt(r * r) * free;
    b.free = free;
  }

  Ibus = solveBus();
  Vfar = opts.Vs - opts.Rsheet * Ibus;

  const kids = [];
  for (const b of bodies) {
    const V = opts.Vs - opts.Rsheet * Ibus * b.x;
    const o = V - b.Vth;
    const i = o > 0 ? b.gEff * o * o : 0;
    const r = Math.max(b.q, 1e-6) / b.qsplit;
    const leak = opts.leak0 * Math.exp(-b.Vth / opts.V0) * Math.cbrt(r * r);
    b.q += (i - leak) * opts.dt;
    b.age += opts.dt;

    if (b.q > b.qsplit) {
      const half = b.q / 2 - opts.c0;
      if (half <= opts.qmin) { b.q = b.qsplit; continue; }
      const g1 = copy(b.g), g2 = copy(b.g);
      const t1 = trait(g1), t2 = trait(g2);
      const nx = (v) => Math.min(0.999, Math.max(0, v));
      kids.push({ id: nextId++, x: nx(b.x + (rnd()-0.5)*opts.walk), y: nx(b.y + (rnd()-0.5)*opts.walk), q: half, g: g1, ...t1, age: 0, gen: b.gen + 1 });
      kids.push({ id: nextId++, x: nx(b.x + (rnd()-0.5)*opts.walk), y: nx(b.y + (rnd()-0.5)*opts.walk), q: half, g: g2, ...t2, age: 0, gen: b.gen + 1 });
      b.q = -1; splits++;
    }
  }
  bodies = bodies.filter((b) => b.q > 0);
  bodies.push(...kids);

  // 0 -> 1: filaments nucleate at lattice defects, and only where there is room
  for (const d of defects) {
    const Vloc = opts.Vs - opts.Rsheet * Ibus * d.x;
    if (Vloc < 0.05) continue;
    if (rnd() < opts.J0 * Math.exp(-opts.Enuc / Vloc) * opts.dt) {
      const g = Array.from({ length: opts.G }, () => (rnd() < 0.5 ? 0 : 1));
      bodies.push({ id: nextId++, x: d.x, y: d.y, q: opts.qmin * 2, g, ...trait(g), age: 0, gen: 0 });
      nucleations++;
    }
  }

  const keep = [];
  for (const b of bodies) {
    if (b.q < opts.qmin) { deaths++; if (b.age > 0.5) starved++; continue; }
    keep.push(b);
  }
  bodies = keep;
  if (bodies.length > opts.maxBodies) bodies.length = opts.maxBodies;
}

let Sobs = 0;
if (!opts.quiet) {
  console.log('=== semiconductor world: filaments on a shared power bus ===');
  console.log('supply ' + opts.Vs + ' V, sheet resistance ' + opts.Rsheet + ' (the knob), cell capacity ' + opts.cellCap);
  console.log('copy fidelity mu = exp(-Eb/kT) = ' + MU.toExponential(1) + '  (Eb = ' + opts.Eb + ' kT)');
  console.log('nucleation defects: ' + (opts.noDefects ? 'NONE (negative control)' : defects.length) +
              '   area screening: ' + (opts.noScreen ? 'OFF (negative control)' : 'on'));
  console.log('');
  console.log('  tick      n      Ibus   Vfar  meanDrive  meanVth  meanQsp    leak  maxGen    nuc   split  death');
  console.log('-'.repeat(104));
}

const hist = [];
const t0 = Date.now();
for (let t = 0; t <= opts.ticks; t++) {
  if (t % 500 === 0 || t === opts.ticks) {
    const n = bodies.length || 1;
    const mD = bodies.reduce((a,b)=>a+b.drive,0)/n;
    const mV = bodies.reduce((a,b)=>a+b.Vth,0)/n;
    const mQ = bodies.reduce((a,b)=>a+b.qsplit,0)/n;
    const vD = bodies.reduce((a,b)=>a+(b.drive-mD)**2,0)/n;
    const vV = bodies.reduce((a,b)=>a+(b.Vth-mV)**2,0)/n;
    const vQ = bodies.reduce((a,b)=>a+(b.qsplit-mQ)**2,0)/n;
    const lk = bodies.reduce((a,b)=>a+Math.exp(-b.Vth/opts.V0),0)/n;
    const mGen = bodies.length ? Math.max(...bodies.map(b=>b.gen)) : 0;
    hist.push({ t, n: bodies.length, I: Ibus, Vfar, mD, mV, mQ, vD, vV, vQ, leak: lk, maxGen: mGen, nuc: nucleations, split: splits, death: deaths });
    if (!opts.quiet) console.log(String(t).padStart(6) + String(bodies.length).padStart(7) +
      Ibus.toFixed(3).padStart(10) + Vfar.toFixed(3).padStart(7) +
      mD.toFixed(3).padStart(11) + mV.toFixed(3).padStart(9) + mQ.toFixed(3).padStart(9) +
      lk.toExponential(1).padStart(8) + String(mGen).padStart(8) +
      String(nucleations).padStart(7) + String(splits).padStart(8) + String(deaths).padStart(7));
  }
  if (t < opts.ticks) tick();
}

const n = bodies.length || 1;
const fD = bodies.reduce((a,b)=>a+b.drive,0)/n, fV = bodies.reduce((a,b)=>a+b.Vth,0)/n, fQ = bodies.reduce((a,b)=>a+b.qsplit,0)/n;
const vD = bodies.reduce((a,b)=>a+(b.drive-fD)**2,0)/n, vV = bodies.reduce((a,b)=>a+(b.Vth-fV)**2,0)/n, vQ = bodies.reduce((a,b)=>a+(b.qsplit-fQ)**2,0)/n;
if (!opts.quiet) console.log('');
console.log('RESULT seed=' + opts.seed + ' Rsheet=' + opts.Rsheet + ' noDefects=' + opts.noDefects + ' noScreen=' + opts.noScreen +
  ' n=' + bodies.length + ' Ibus=' + Ibus.toFixed(3) + ' Vfar=' + Vfar.toFixed(3) +
  ' meanDrive=' + fD.toFixed(4) + ' varDrive=' + vD.toFixed(5) +
  ' meanVth=' + fV.toFixed(4) + ' varVth=' + vV.toFixed(5) +
  ' meanQsp=' + fQ.toFixed(4) + ' varQsp=' + vQ.toFixed(5) +
  ' nuc=' + nucleations + ' splits=' + splits + ' deaths=' + deaths + ' starved=' + starved +
  ' ms=' + (Date.now()-t0));

if (!opts.quiet) {
  const tag = opts.noDefects ? '_nodefect' : opts.noScreen ? '_noscreen' : (opts.muOverride >= 0 ? '_mufix' : '');
  writeFileSync('wdata' + tag + '.json', JSON.stringify({
    meta: { ...opts, MU, defects: defects.length }, hist,
    final: bodies.map(b => ({ x: b.x, y: b.y, q: b.q, drive: b.drive, Vth: b.Vth, qsplit: b.qsplit, gen: b.gen })),
  }));
}