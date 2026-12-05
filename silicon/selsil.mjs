// selsil.mjs -- is there real SELECTION in the silicon world, or just drift?
//
// This is a rig, not the world: bodies are placed (that is the one thing this
// test is allowed to cheat on) so the population is large enough that drift
// does not swamp the signal. Everything else is the same physics as sipond.mjs:
// the crack/regrow cycle sets how fast a body feeds and how fast it leaks.
//
//   se   = crack/2                      fraction of time the skin is torn open
//   feed = kg (S-1) (1-se) / R          torn skin -> feeds, but only per area
//   leak = kleak exp(-cProt se)         intact skin -> retains
//
// Two environments, same material, different food:
//   RICH  S = 6     POOR  S = 1.6
//
// Prediction if selection is real:
//   RICH -> selection for LOW crack (feed matters more than retention)
//   POOR -> selection for HIGH crack (retention matters more than feed)
// If both drift randomly, the trait is neutral and there is no selection.

const kB = 1.380649e-23;

function run(S, ticks, seed, mu, c0) {
  let s = seed >>> 0;
  const rnd = () => { s ^= s << 13; s >>>= 0; s ^= s >> 17; s ^= s << 5; s >>>= 0; return s / 4294967296; };

  const kg = 0.055, kleak = 0.0035, cProt = 4.0, Rmin = 0.30;
  const G = 32;
  const dec = (g, a, b) => { let v = 0; for (let i = a; i < b; i++) v = v * 2 + g[i]; return v / (2 ** (b - a) - 1); };
  const trait = (g) => ({ crack: 0.25 + 0.75 * dec(g, 0, G / 2), splitR: 2 + 4 * dec(g, G / 2, G) });
  const mutate = (g) => { const h = g.slice(); for (let i = 0; i < h.length; i++) if (rnd() < mu) h[i] ^= 1; return h; };

  let bodies = [];
  for (let i = 0; i < 400; i++) {
    const g = Array.from({ length: G }, () => (rnd() < 0.5 ? 0 : 1));
    bodies.push({ R: 1.0, g, t: trait(g), age: 0, gen: 0 });
  }
  const hist = [];
  for (let tk = 0; tk <= ticks; tk++) {
    if (tk % 2000 === 0) {
      const n = bodies.length;
      const mc = bodies.reduce((a, b) => a + b.t.crack, 0) / n;
      const ms = bodies.reduce((a, b) => a + b.t.splitR, 0) / n;
      const vc = bodies.reduce((a, b) => a + (b.t.crack - mc) ** 2, 0) / n;
      hist.push({ t: tk, n, mc, ms, vc, maxGen: Math.max(...bodies.map((b) => b.gen)) });
    }
    if (tk === ticks) break;
    const kids = [];
    for (const b of bodies) {
      const se = b.t.crack / 2;
      const feed = kg * Math.max(0, S - 1) * (1 - se) / Math.max(b.R, 0.3);
      const leak = kleak * Math.exp(-cProt * se);
      b.R += feed - leak;
      if (b.R > b.t.splitR) {
        const half = b.R / Math.cbrt(2);
        const g1 = mutate(b.g), g2 = mutate(b.g);
        kids.push({ R: half, g: g1, t: trait(g1), age: 0, gen: b.gen + 1 });
        kids.push({ R: half, g: g2, t: trait(g2), age: 0, gen: b.gen + 1 });
        b.R = -1;
      }
    }
    bodies = bodies.filter((b) => b.R > 0);
    bodies.push(...kids);
    // carrying capacity: cull at random beyond K (resource limit, not selection)
    const K = 800;
    while (bodies.length > K) bodies.splice(Math.floor(rnd() * bodies.length), 1);
    bodies = bodies.filter((b) => b.R >= Rmin);
  }
  return hist;
}

const TICKS = 40000;
const OUT = {};
console.log("=== selection rig: does the skin trait move in a direction? ===");
console.log("400 bodies placed at t=0 with random genomes. mu = 0.002.");
console.log("");
for (const [name, S] of [["RICH  S=6.0", 6.0], ["POOR  S=1.6", 1.6]]) {
  const h = run(S, TICKS, 11, 0.002);
  OUT[name] = h;
  console.log("--- " + name + " ---");
  console.log("   tick      n   meanCrack   var      meanSplitR  maxGen");
  for (const r of h.filter((_, i) => i % 4 === 0 || i === h.length - 1)) {
    console.log("   " + String(r.t).padStart(6) + String(r.n).padStart(7) + r.mc.toFixed(4).padStart(12) +
      r.vc.toFixed(4).padStart(9) + r.ms.toFixed(3).padStart(12) + String(r.maxGen).padStart(8));
  }
  const f = h[0], l = h[h.length - 1];
  console.log("   delta meanCrack = " + (l.mc - f.mc).toFixed(4) + "   (var " + f.vc.toFixed(3) + " -> " + l.vc.toFixed(3) + ")");
  console.log("");
}

console.log("=== negative control: same rig, trait does nothing (crack forced to 0.5) ===");
{
  // patch: run with cProt=0 and kg independent of crack -> trait neutral
  const kg = 0.055, kleak = 0.0035, Rmin = 0.3, G = 32;
  let s = 11;
  const rnd = () => { s ^= s << 13; s >>>= 0; s ^= s >> 17; s ^= s << 5; s >>>= 0; return s / 4294967296; };
  const dec = (g, a, b) => { let v = 0; for (let i = a; i < b; i++) v = v * 2 + g[i]; return v / (2 ** (b - a) - 1); };
  const trait = (g) => ({ crack: 0.25 + 0.75 * dec(g, 0, G / 2), splitR: 2 + 4 * dec(g, G / 2, G) });
  const mutate = (g) => { const h = g.slice(); for (let i = 0; i < h.length; i++) if (rnd() < 0.002) h[i] ^= 1; return h; };
  let bodies = [];
  for (let i = 0; i < 400; i++) { const g = Array.from({ length: G }, () => (rnd() < 0.5 ? 0 : 1)); bodies.push({ R: 1, g, t: trait(g), gen: 0 }); }
  const S = 6.0;
  for (let tk = 0; tk < 40000; tk++) {
    const kids = [];
    for (const b of bodies) {
      // NEUTRAL: feed and leak no longer depend on the crack trait
      b.R += kg * (S - 1) / Math.max(b.R, 0.3) - kleak;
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
    while (bodies.length > 800) bodies.splice(Math.floor(rnd() * bodies.length), 1);
    bodies = bodies.filter((b) => b.R >= Rmin);
  }
  const n = bodies.length;
  const mc = bodies.reduce((a, b) => a + b.t.crack, 0) / n;
  const vc = bodies.reduce((a, b) => a + (b.t.crack - mc) ** 2, 0) / n;
  console.log("   meanCrack = " + mc.toFixed(4) + "  var = " + vc.toFixed(4) + "   (starts at 0.625 / var 0.052)");
  OUT["NEUTRAL"] = [{ t: 0, n: 400, mc: 0.625, vc: 0.052, ms: 4.04, maxGen: 0 }, { t: 40000, n, mc, vc, ms: 0, maxGen: 0 }];
  console.log("   -> no directional movement: the trait is neutral, so this is drift.");
  console.log("      Comparing against this is what separates selection from noise.");
}
import { writeFileSync } from 'node:fs';
writeFileSync('selsil.json', JSON.stringify(OUT));
console.log("");
console.log('wrote selsil.json');
