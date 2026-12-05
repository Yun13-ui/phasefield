// powered.mjs -- same world as sipond.mjs, but with an EXTERNAL POWER SUPPLY.
//
// The user's premise: humans can supply the energy. So assume they do.
// What breaks? Not the energy -- the SELECTION. If an electrode does the skin
// work that the genome used to do, the crack trait has no cost and no benefit,
// and the trait that was under real selection goes neutral.
//
// run:  node powered.mjs [ticks] [seed] powered
//       node powered.mjs [ticks] [seed]            (unpowered control)
//
// Nothing is placed. The world is a vessel of liquid metal (Ga/In family --
// the metals that are liquid at room temperature, and whose oxides are the
// semiconductors SiO2's cousins: Ga2O3, In2O3). Individuals must NUCLEATE.
//
// Why this is the right material for the question:
//   * a droplet's boundary is not a lipid bilayer. It is an oxide skin the
//     droplet grows ON ITSELF (Cabrera-Mott cation hopping), and that skin
//     PASSIVATES it -- the same self-limiting 2 nm from oxide3.mjs.
//   * so "having a boundary" is something the body DOES, continuously, and
//     pays for. It is not a wall someone handed it.
//   * the Pilling-Bedworth ratio of Ga2O3/Ga is ~1.2: the skin is too big for
//     the metal under it, so it goes into compression and CRACKS when it
//     reaches its limiting thickness. Growth stress -> crack -> regrow.
//     That cycle is what lets the body keep feeding at all.
//
// The life cycle, none of it scripted:
//   nucleate on a mineral template  ->  grow (skin thin, metal exposed)
//   ->  skin thickens to its self-limited thickness -> growth stalls
//   ->  skin cracks under its own growth stress -> growth resumes
//   ->  body exceeds its stability limit -> divides
//
// The tradeoff that makes selection possible:
//   thin skin  = feeds fast, but leaks its contents out
//   thick skin = keeps its contents, but is nearly sealed and cannot feed
//   -> an optimum exists, and it is DIFFERENT in rich and poor regions.

import { writeFileSync } from 'node:fs';

const kB = 1.380649e-23, q = 1.602176634e-19, NM = 1e-9;

// ---- material: Ga-like liquid metal with a Ga2O3 skin ---------------------
const MAT = { gamma: 0.70, Omega: 1.18e-29, T: 320, VM0: 1.00, xi: 0.71, W: 0.70, a: 0.32, z: 3 };
const kT = kB * MAT.T;

// ---- options -------------------------------------------------------------
const opts = {
  L: 96, dt: 1, ticks: 20000, seed: 7,
  D: 0.24,               // um^2 per tick (explicit 5-point needs Dc <= 0.25)
  csrc: 1.0, ksrc: 0.10, cmax: 1.6,
  kcons: 0.010,          // monomer removal rate inside a body
  ceq: 0.10,
  J0: 1e5,               // nucleation prefactor per substrate cell per tick
  theta: 30,             // contact angle of the metal on the mineral template (deg)
  useTemplate: true,     // NEGATIVE CONTROL switch
  kg: 0.055,             // um per tick per unit overdrive, fully exposed
  kleak: 0.0035,         // um per tick, fully exposed
  cProt: 4.0,            // how strongly a full skin suppresses leakage
  Rmin: 0.30,            // um, below this it dissolves
  G: 32, mu: 0.002,
  epower: false,        // NEGATIVE CONTROL: an external power supply does the skin work
};
for (const a of process.argv.slice(2)) {
  const [k, v] = a.split("=");
  if (k === "powered") { opts.epower = true; continue; }
  if (k === "notemplate") { opts.useTemplate = false; continue; }
  if (k === "nomut") { opts.mu = 0; continue; }
  if (k === "quiet") { opts.quiet = true; continue; }
  if (k in opts) opts[k] = v === "true" ? true : v === "false" ? false : +v;
}

let s = opts.seed >>> 0;
const rnd = () => { s ^= s << 13; s >>>= 0; s ^= s >> 17; s ^= s << 5; s >>>= 0; return s / 4294967296; };

const N = opts.L;
const c = new Float64Array(N * N);
const tmp = new Float64Array(N * N);

// a mineral floor: a rough strip of substrate along the bottom and one island
const substrate = new Uint8Array(N * N);
for (let y = N - 6; y < N; y++) for (let x = 0; x < N; x++) substrate[y * N + x] = 1;
for (let y = 18; y < 30; y++) for (let x = 60; x < 78; x++) substrate[y * N + x] = 1;

const sources = [
  { x: 0.25 * N, y: 0.35 * N, r: 0.11 * N },
  { x: 0.72 * N, y: 0.70 * N, r: 0.11 * N },
];

// ---- nucleation ----------------------------------------------------------
const fTheta = (deg) => { const cc = Math.cos(deg * Math.PI / 180); return (2 + cc) * (1 - cc) ** 2 / 4; };
const FSUB = fTheta(opts.theta);

function barrierKT(S, f) {
  if (S <= 1) return Infinity;
  const dG = 16 * Math.PI * MAT.gamma ** 3 * MAT.Omega ** 2 / (3 * kT ** 2 * Math.log(S) ** 2);
  return (dG / kT) * f;
}

// ---- skin: self-limiting thickness (oxide3.mjs) --------------------------
function skinLimit() {
  let lo = 1e-6, hi = 100;
  const f = (L) => MAT.z * q * MAT.a * NM * (MAT.VM0 * Math.exp(-L / MAT.xi) / (L * NM)) / kT - 1;
  for (let i = 0; i < 200; i++) { const m = Math.sqrt(lo * hi); if (f(m) > 0) lo = m; else hi = m; }
  return Math.sqrt(lo * hi);
}
const SKIN_STAR = skinLimit();   // nm

// ---- genome --------------------------------------------------------------
// bits [0,G/2)  -> skinCrack : fraction of SKIN_STAR at which the skin cracks
// bits [G/2,G)  -> splitR    : radius at which the body divides
const dec = (g, a, b) => { let v = 0; for (let i = a; i < b; i++) v = v * 2 + g[i]; return v / (2 ** (b - a) - 1); };
const trait = (g) => ({
  crack: 0.25 + 0.75 * dec(g, 0, opts.G / 2),        // 0.25 .. 1.00
  splitR: 2.0 + 4.0 * dec(g, opts.G / 2, opts.G),    // 2 .. 6 um
});
function mutate(g) {
  const h = g.slice();
  for (let i = 0; i < h.length; i++) if (rnd() < opts.mu) h[i] ^= 1;
  return h;
}

let bodies = [], nextId = 1;
let nucleations = 0, splits = 0, deaths = 0, cracks = 0, Sobs = 0;

function tick() {
  // 1. monomer from sources
  for (const src of sources) {
    const x0 = Math.max(0, Math.floor(src.x - src.r)), x1 = Math.min(N - 1, Math.ceil(src.x + src.r));
    const y0 = Math.max(0, Math.floor(src.y - src.r)), y1 = Math.min(N - 1, Math.ceil(src.y + src.r));
    for (let y = y0; y <= y1; y++) for (let x = x0; x <= x1; x++) {
      const d2 = ((x - src.x) ** 2 + (y - src.y) ** 2) / (src.r * src.r);
      if (d2 < 1) {
        const room = Math.max(0, 1 - c[y * N + x] / opts.cmax);
        c[y * N + x] += opts.ksrc * opts.csrc * (1 - d2) * room * opts.dt;
      }
    }
  }

  // 2. diffusion
  const Dc = opts.D * opts.dt;
  if (Dc > 0.24) throw new Error("diffusion unstable: D*dt = " + Dc);
  for (let y = 0; y < N; y++) for (let x = 0; x < N; x++) {
    const i = y * N + x;
    const xm = x === 0 ? x : x - 1, xp = x === N - 1 ? x : x + 1;
    const ym = y === 0 ? y : y - 1, yp = y === N - 1 ? y : y + 1;
    tmp[i] = c[i] + Dc * (c[y * N + xm] + c[y * N + xp] + c[ym * N + x] + c[yp * N + x] - 4 * c[i]);
  }
  c.set(tmp);

  // 3. bodies: feed, leak, crack, divide
  const kids = [];
  for (const b of bodies) {
    const S = c[Math.min(N - 1, Math.floor(b.y)) * N + Math.min(N - 1, Math.floor(b.x))] / opts.ceq;
    // time-averaged skin, from the crack/regrow cycle
    // se = how much of the skin is currently holding the body shut.
    // WITHOUT power the genome decides it. WITH an external supply the electrode
    // strips the skin on its own schedule, and the genome's crack trait is dead weight.
    const se = opts.epower ? 0 : b.t.crack / 2;      // 0 .. 1
    // diffusion-limited uptake: a bigger body pulls in monomer more slowly per
    // unit surface, so dR/dt ~ (S-1)/R.  Without this a body grows without bound.
    const Rr = Math.max(b.R, 0.3);
    const feed = opts.kg * Math.max(0, S - 1) * (1 - se) / Rr;
    // leakage is a surface process: per unit area, so dR/dt is R-independent
    const leak = opts.kleak * Math.exp(-opts.cProt * se);
    b.R += (feed - leak) * opts.dt;
    b.age += opts.dt;
    b.cracks += 1;                                   // one cycle per tick (skin regrows fast)
    if (b.R > 0) {
      const r = Math.ceil(b.R) + 1;
      for (let dy = -r; dy <= r; dy++) for (let dx = -r; dx <= r; dx++) {
        const x = Math.floor(b.x) + dx, y = Math.floor(b.y) + dy;
        if (x < 0 || y < 0 || x >= N || y >= N) continue;
        if (dx * dx + dy * dy > r * r) continue;
        c[y * N + x] *= (1 - opts.kcons * opts.dt);
      }
    }
    if (b.R > b.t.splitR) {
      // push the daughters clear of each other, otherwise they re-merge on the
      // next tick and the body just grows forever instead of dividing
      const half = b.R / Math.cbrt(2), ang = rnd() * 2 * Math.PI, off = half * 1.35;
      kids.push({ ...b, id: nextId++, x: b.x + Math.cos(ang) * off, y: b.y + Math.sin(ang) * off, R: half, g: mutate(b.g), t: trait(mutate(b.g)), age: 0, gen: b.gen + 1, cracks: 0 });
      kids.push({ ...b, id: nextId++, x: b.x - Math.cos(ang) * off, y: b.y - Math.sin(ang) * off, R: half, g: mutate(b.g), t: trait(mutate(b.g)), age: 0, gen: b.gen + 1, cracks: 0 });
      b.R = -1; splits++;
    }
  }
  bodies = bodies.filter((b) => b.R > 0);
  bodies.push(...kids);

  // 4. nucleation -- only where there is a mineral template
  for (let k = 0; k < N * N; k++) {
    if (!substrate[k] && opts.useTemplate) continue;
    if (opts.useTemplate && !substrate[k]) continue;
    const S = c[k] / opts.ceq;
    if (S > Sobs) Sobs = S;
    if (S < 2) continue;
    const f = opts.useTemplate ? FSUB : 1.0;
    const b = barrierKT(S, f);
    if (!Number.isFinite(b) || b > 120) continue;
    if (rnd() < opts.J0 * Math.exp(-b) * opts.dt) {
      const x = k % N, y = (k - x) / N;
      const g = Array.from({ length: opts.G }, () => (rnd() < 0.5 ? 0 : 1));
      bodies.push({ id: nextId++, x, y, R: opts.Rmin, g, t: trait(g), age: 0, gen: 0, cracks: 0 });
      nucleations++;
      c[k] *= 0.5;
    }
  }

  // 5. merge on contact (bigger absorbs smaller, both survive as one)
  for (let i = 0; i < bodies.length; i++) {
    for (let j = i + 1; j < bodies.length; j++) {
      const A = bodies[i], B = bodies[j];
      if (Math.hypot(A.x - B.x, A.y - B.y) < (A.R + B.R) * 0.85) {
        const big = A.R >= B.R ? A : B, sm = A.R >= B.R ? B : A;
        const V = big.R ** 3 + sm.R ** 3;
        big.x = (big.x * big.R ** 3 + sm.x * sm.R ** 3) / V;
        big.y = (big.y * big.R ** 3 + sm.y * sm.R ** 3) / V;
        big.R = Math.cbrt(V);
        bodies.splice(bodies.indexOf(sm), 1);
        i = -1; break;
      }
    }
  }

  // 6. dissolve
  const keep = [];
  for (const b of bodies) {
    if (b.R < opts.Rmin || b.x < 0 || b.y < 0 || b.x >= N || b.y >= N) { deaths++; continue; }
    keep.push(b);
  }
  bodies = keep;
}

// ---- run -----------------------------------------------------------------
console.log("=== silicon-family world: liquid metal, self-grown oxide skin ===");
if (opts.epower) console.log("POWERED: an external electrode strips the skin. the genome's crack trait does nothing.");
console.log("material: Ga-like metal, oxide skin self-limits at L* = " + SKIN_STAR.toFixed(2) + " nm");
console.log("template: mineral floor, contact angle " + opts.theta + " deg, f(theta) = " + FSUB.toExponential(2));
console.log("template " + (opts.useTemplate ? "ON" : "OFF (negative control: homogeneous nucleation only)"));
const Sh = [2, 4, 8, 16];
console.log("nucleation barrier (kT) at S=4,6,8,10,12: " +
  [4,6,8,10,12].map((S) => S + "->" + barrierKT(S, opts.useTemplate ? FSUB : 1).toFixed(1)).join("  "));
console.log("");
console.log("  tick     n   meanR   maxR  meanCrack  meanSplit  nucleations  splits  deaths  maxGen");
console.log("-".repeat(92));

const hist = [];
const SNAPMARKS = [0, 4000, 12000, 30000];
const snaps = [];
const t0 = Date.now();
for (let t = 0; t <= opts.ticks; t++) {
  if (t % 2000 === 0 || t === opts.ticks) {
    const n = bodies.length;
    const mR = n ? bodies.reduce((a, b) => a + b.R, 0) / n : 0;
    const xR = n ? Math.max(...bodies.map((b) => b.R)) : 0;
    const mC = n ? bodies.reduce((a, b) => a + b.t.crack, 0) / n : 0;
    const mS = n ? bodies.reduce((a, b) => a + b.t.splitR, 0) / n : 0;
    const mG = n ? Math.max(...bodies.map((b) => b.gen)) : 0;
    if (!opts.quiet) console.log(String(t).padStart(6) + String(n).padStart(6) + mR.toFixed(2).padStart(8) +
      xR.toFixed(2).padStart(7) + mC.toFixed(3).padStart(11) + mS.toFixed(2).padStart(11) +
      String(nucleations).padStart(13) + String(splits).padStart(8) + String(deaths).padStart(8) + String(mG).padStart(7));
    const vC = n ? bodies.reduce((a, b) => a + (b.t.crack - mC) ** 2, 0) / n : 0;
    const vS = n ? bodies.reduce((a, b) => a + (b.t.splitR - mS) ** 2, 0) / n : 0;
    hist.push({ t, n, mR, xR, mC, mS, vC, vS, nucleations, splits, deaths, maxGen: mG });
  }
  if (SNAPMARKS.includes(t)) {
    snaps.push({
      t,
      cf: Array.from({ length: N }, (_, y) => Array.from({ length: N }, (_, x) => +c[y * N + x].toFixed(2))),
      bodies: bodies.map((b) => ({ x: +b.x.toFixed(2), y: +b.y.toFixed(2), R: +b.R.toFixed(2), crack: +b.t.crack.toFixed(3) })),
    });
  }
  if (t < opts.ticks) tick();
}
console.log("");
{
  const n = bodies.length;
  const mc = n ? bodies.reduce((a,b)=>a+b.t.crack,0)/n : 0;
  const ms = n ? bodies.reduce((a,b)=>a+b.t.splitR,0)/n : 0;
  const vc = n ? bodies.reduce((a,b)=>a+(b.t.crack-mc)**2,0)/n : 0;
  const vs = n ? bodies.reduce((a,b)=>a+(b.t.splitR-ms)**2,0)/n : 0;
  const _n=bodies.length,_mc=_n?bodies.reduce((a,b)=>a+b.t.crack,0)/_n:0,_vc=_n?bodies.reduce((a,b)=>a+(b.t.crack-_mc)**2,0)/_n:0,_ms=_n?bodies.reduce((a,b)=>a+b.t.splitR,0)/_n:0;
console.log("RESULT seed=" + opts.seed + " powered=" + opts.epower + " L=" + opts.L + " n=" + _n + " meanCrack=" + _mc.toFixed(4) + " varCrack=" + _vc.toFixed(4) + " meanSplit=" + _ms.toFixed(4));
if (!opts.quiet) console.log("TRAITS  meanCrack=" + mc.toFixed(4) + " (var " + vc.toFixed(4) + ")   meanSplitR=" + ms.toFixed(4) + " (var " + vs.toFixed(4) + ")");
}
console.log("");
if (!opts.quiet) console.log("crack-trait variance over time (selection shrinks it, neutrality lets it drift):");
console.log("   tick      n   meanCrack   varCrack");
for (const h of hist) if (!opts.quiet) console.log(String(h.t).padStart(7) + String(h.n).padStart(6) + h.mC.toFixed(4).padStart(12) + h.vC.toFixed(4).padStart(11));
if (!opts.quiet) console.log("");
console.log("elapsed " + ((Date.now() - t0) / 1000).toFixed(1) + " s   alive=" + bodies.length + "   max S seen = " + Sobs.toFixed(1));

writeFileSync(opts.epower ? "pdata.json" : "sidata.json", JSON.stringify({
  meta: { ...opts, SKIN_STAR, FSUB, sources },
  hist,
  final: bodies.map((b) => ({ x: b.x, y: b.y, R: b.R, crack: b.t.crack, splitR: b.t.splitR, gen: b.gen, age: b.age })),
  cfield: Array.from({ length: N }, (_, y) => Array.from({ length: N }, (_, x) => +c[y * N + x].toFixed(3))),
  snaps,
  substrate: Array.from({ length: N }, (_, y) => Array.from({ length: N }, (_, x) => substrate[y * N + x])),
}));