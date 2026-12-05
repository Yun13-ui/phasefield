// selpower.mjs -- what does an external power supply actually cost?
//
// The user's premise: humans supply the energy; storage is already solved.
// Both true. So run the selection rig with and without a power supply and see
// what changes.
//
//   WITHOUT power:  the body's own skin work sets both feeding and retention
//                   se = crack/2
//                   feed = kg (S-1) (1-se) / R
//                   leak = kleak exp(-cProt se)
//                   -> crack is under selection, and the optimum differs
//                      between rich and poor regions
//
//   WITH power:     an electrode strips the skin on its own schedule, se = const
//                   -> the crack trait no longer touches feed or leak
//                   -> it becomes strictly neutral and drifts
//                   -> what is left under selection is only REPLICATION SPEED
//                      (smaller splitR -> faster generations), which is a
//                      degenerate, one-directional pressure
//
// Four arms, same material, same mutation rate, same carrying capacity.
// The only difference is who pays for the skin.

const KG = 0.055, KLEAK = 0.0035, CPROT = 4.0, RMIN = 0.30, G = 32, KCAP = 800;

function run({ S, ticks, seed, mu, powered, seFixed }) {
  let s = seed >>> 0;
  const rnd = () => { s ^= s << 13; s >>>= 0; s ^= s >> 17; s ^= s << 5; s >>>= 0; return s / 4294967296; };
  const dec = (g, a, b) => { let v = 0; for (let i = a; i < b; i++) v = v * 2 + g[i]; return v / (2 ** (b - a) - 1); };
  const trait = (g) => ({ crack: 0.25 + 0.75 * dec(g, 0, G / 2), splitR: 2 + 4 * dec(g, G / 2, G) });
  const mutate = (g) => { const h = g.slice(); for (let i = 0; i < h.length; i++) if (rnd() < mu) h[i] ^= 1; return h; };

  let bodies = [];
  for (let i = 0; i < 400; i++) {
    const g = Array.from({ length: G }, () => (rnd() < 0.5 ? 0 : 1));
    bodies.push({ R: 1.0, g, t: trait(g), gen: 0 });
  }
  const hist = [];
  for (let tk = 0; tk <= ticks; tk++) {
    if (tk % 2000 === 0) {
      const n = bodies.length;
      const mc = bodies.reduce((a, b) => a + b.t.crack, 0) / n;
      const ms = bodies.reduce((a, b) => a + b.t.splitR, 0) / n;
      const vc = bodies.reduce((a, b) => a + (b.t.crack - mc) ** 2, 0) / n;
      const vs = bodies.reduce((a, b) => a + (b.t.splitR - ms) ** 2, 0) / n;
      hist.push({ t: tk, n, mc, ms, vc, vs, maxGen: Math.max(...bodies.map((b) => b.gen)) });
    }
    if (tk === ticks) break;
    const kids = [];
    for (const b of bodies) {
      const se = powered ? seFixed : b.t.crack / 2;
      const feed = KG * Math.max(0, S - 1) * (1 - se) / Math.max(b.R, 0.3);
      const leak = KLEAK * Math.exp(-CPROT * se);
      b.R += feed - leak;
      if (b.R > b.t.splitR) {
        const half = b.R / Math.cbrt(2);
        const g1 = mutate(b.g), g2 = mutate(b.g);
        kids.push({ R: half, g: g1, t: trait(g1), gen: b.gen + 1 });
        kids.push({ R: half, g: g2, t: trait(g2), gen: b.gen + 1 });
        b.R = -1;
      }
    }
    bodies = bodies.filter((b) => b.R > 0);
    bodies.push(...kids);
    while (bodies.length > KCAP) bodies.splice(Math.floor(rnd() * bodies.length), 1);
    bodies = bodies.filter((b) => b.R >= RMIN);
  }
  return hist;
}

const TICKS = 30000, SEED = 11, MU = 0.002;
const ARMS = [
  ["RICH  unpowered  S=6.0", { S: 6.0, powered: false }],
  ["POOR  unpowered  S=1.6", { S: 1.6, powered: false }],
  ["RICH  POWERED    S=6.0", { S: 6.0, powered: true, seFixed: 0.5 }],
  ["POOR  POWERED    S=1.6", { S: 1.6, powered: true, seFixed: 0.5 }],
];

console.log("=== who pays for the skin?  selection with and without an external supply ===");
console.log("400 bodies, random genomes, mu = 0.002, carrying capacity 800, " + TICKS + " ticks.");
console.log("");

const out = {};
for (const [name, cfg] of ARMS) {
  const h = run({ ticks: TICKS, seed: SEED, mu: MU, ...cfg });
  const f = h[0], l = h[h.length - 1];
  out[name] = { hist: h, dCrack: +(l.mc - f.mc).toFixed(4), dVar: +(l.vc - f.vc).toFixed(4),
                dSplit: +(l.ms - f.ms).toFixed(4), dVarS: +(l.vs - f.vs).toFixed(4), maxGen: l.maxGen };
  console.log("--- " + name + " ---");
  console.log("   tick      n   meanCrack     var     meanSplitR    varS   maxGen");
  for (const r of h.filter((_, i) => i % 5 === 0 || i === h.length - 1)) {
    console.log("   " + String(r.t).padStart(6) + String(r.n).padStart(6) + r.mc.toFixed(4).padStart(12) +
      r.vc.toFixed(4).padStart(9) + r.ms.toFixed(3).padStart(12) + r.vs.toFixed(4).padStart(9) +
      String(r.maxGen).padStart(8));
  }
  console.log("   delta crack = " + (l.mc - f.mc).toFixed(4) + "   var " + f.vc.toFixed(3) + " -> " + l.vc.toFixed(3));
  console.log("   delta splitR = " + (l.ms - f.ms).toFixed(4) + "   var " + f.vs.toFixed(3) + " -> " + l.vs.toFixed(3));
  console.log("");
}

console.log("=== summary: which trait is still under selection? ===");
console.log("   arm                        dCrack   dVarCrack   dSplitR  dVarSplitR   verdict");
for (const [name] of ARMS) {
  const o = out[name];
  const crackMoved = Math.abs(o.dCrack) > 0.05 || o.dVar < -0.005;
  const splitMoved = Math.abs(o.dSplit) > 0.05 || o.dVarS < -0.005;
  const v = (crackMoved ? "crack under selection" : "crack NEUTRAL (drift)") + "; " +
            (splitMoved ? "splitR under selection" : "splitR neutral");
  console.log("   " + name.padEnd(26) + String(o.dCrack).padStart(8) + String(o.dVar).padStart(12) +
    String(o.dSplit).padStart(10) + String(o.dVarS).padStart(12) + "   " + v);
}

import { writeFileSync } from 'node:fs';
writeFileSync("selpower.json", JSON.stringify({ meta: { TICKS, SEED, MU, KCAP, KG, KLEAK, CPROT }, out }));
console.log("");
console.log("written: selpower.json");
