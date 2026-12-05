// oxide2.mjs -- the silicon 0->1 question, done honestly.
//
// A silicon-family metal grows its own skin in air. Two competing stories
// about why that skin stops growing:
//
//   (A) ELECTRONIC CUTOFF  V_M(L) = V_M0 * exp(-L/L_t)
//       electrons cannot tunnel through a thick oxide, so the Mott potential
//       dies and growth stops hard at L*.
//
//   (B) KINETIC SLOWDOWN   V_M = V_M0
//       field E = V/L falls as the skin thickens, ion hops get exponentially
//       rarer, growth follows an inverse-log law and never truly stops.
//       "limiting thickness" is then a statement about TIME.
//
// dL/dt = a*nu * exp(-W/kT) * 2 sinh( z e a E / kT )
//   a*nu  = jump distance x attempt frequency  (NOT a free knob: a=0.3 nm,
//           nu=1e13 /s -> 3e3 nm/s)
//   W     = activation energy for a cation hop
//   V_M0  = Mott potential, set by the metal/oxygen chemistry
//
// Nothing about the thickness is an input. Only material constants and time.

const q = 1.602176634e-19, kB = 1.380649e-23, hbar = 1.054571817e-34, me = 9.1093837015e-31;
const T = 300, kT = kB * T, NM = 1e-9, nu = 1e13;

const MAT = {
  Al: { Phi: 1.00, W: 1.00, z: 3, a: 0.30, VM0: 1.40 },
  Si: { Phi: 0.90, W: 0.90, z: 4, a: 0.27, VM0: 1.20 },
  Ga: { Phi: 0.80, W: 0.70, z: 3, a: 0.32, VM0: 1.00 },
};
const Lt = (Phi) => hbar / (2 * Math.sqrt(2 * me * Phi * q)) / NM;   // nm

const VMa = (M, L) => M.VM0 * Math.exp(-L / Lt(M.Phi));   // story A
const VMb = (M)    => M.VM0;                              // story B

// log of the rate, so we never overflow to Infinity
function lnRate(M, L, VM) {
  const E = VM / (L * NM);
  const arg = M.z * q * M.a * NM * E / kT;
  const lnPref = Math.log(M.a * nu) - M.W * q / kT;
  if (arg > 30) return lnPref + arg - Math.LN2;
  return lnPref + Math.log(2 * Math.sinh(arg));
}

function grow(M, L0, VMfun, tmax) {
  let L = L0, t = 0;
  const marks = [1e-9, 1e-6, 1e-3, 1, 60, 3600, 86400, 3.15e7, 3.15e9];
  const out = new Map(); let mi = 0;
  for (let g = 0; g < 3e6 && mi < marks.length && t < tmax; g++) {
    const lnr = lnRate(M, L, VMfun(M, L));
    let dt;
    if (lnr > 700) dt = 0.02 * L / Math.exp(700);   // treat as instantaneous
    else dt = 0.02 * L / Math.exp(lnr);             // step 2% in L
    if (!Number.isFinite(dt) || dt <= 0) dt = 1e-300;
    if (t + dt > marks[mi]) dt = Math.max(marks[mi] - t, 1e-300);
    const lnr2 = lnRate(M, L, VMfun(M, L));
    const r = lnr2 > 700 ? Math.exp(700) : Math.exp(lnr2);
    L += r * dt; t += dt;
    while (mi < marks.length && t >= marks[mi] * (1 - 1e-12)) { out.set(marks[mi], L); mi++; }
  }
  return out;
}

const fmtT = (s) => s < 1e-6 ? s.toExponential(1) + " s"
  : s < 1 ? (s * 1e3).toPrecision(3) + " ms"
  : s < 120 ? s.toPrecision(3) + " s"
  : s < 7200 ? (s / 60).toPrecision(3) + " min"
  : s < 3e5 ? (s / 3600).toPrecision(3) + " h"
  : (s / 3.15e7).toPrecision(3) + " yr";

const M = MAT.Al;
console.log("=== Al / Al2O3 : does the skin's thickness come out of the physics? ===");
console.log("inputs are MATERIAL CONSTANTS ONLY:");
console.log("  Phi (electron barrier) = " + M.Phi + " eV  -> L_t = " + Lt(M.Phi).toFixed(4) + " nm");
console.log("  W (cation hop barrier) = " + M.W + " eV");
console.log("  V_M0 (Mott potential)  = " + M.VM0 + " V");
console.log("  z = " + M.z + ",  a = " + M.a + " nm,  T = 300 K");
console.log("  attempt rate a*nu = " + (M.a * nu).toExponential(2) + " nm/s  (not tuned)");
console.log("measured native oxide: Al 2.0-2.5 nm, Si 1-2 nm");
console.log("");

for (const [name, VMfun] of [["A  electronic cutoff", VMa], ["B  kinetic slowdown", VMb]]) {
  console.log("--- STORY " + name + " ---");
  const g = grow(M, 0.3, VMfun, 3.15e9);
  const ts = [1e-6, 1e-3, 1, 60, 3600, 86400, 3.15e7];
  const parts = [];
  for (const t of ts) { const L = g.get(t); if (L != null) parts.push(fmtT(t) + ":" + L.toFixed(3) + "nm"); }
  console.log("   " + parts.join("  "));
  const L2h = g.get(7200) ?? (g.get(3600) ?? NaN);
  console.log("");
}

// precise: time to reach target thicknesses, story B
console.log("--- STORY B: the cost of each extra 0.5 nm ---");
function timeTo(M, target) {
  let L = 0.3, t = 0;
  for (let g = 0; g < 2e6; g++) {
    const lnr = lnRate(M, L, VMb(M));
    if (lnr > 700) { L *= 1.5; continue; }
    const r = Math.exp(lnr);
    const dt = Math.min(0.01 * L / r, (target - L) / r);
    L += r * dt; t += dt;
    if (L >= target * (1 - 1e-9)) break;
    if (t > 1e15) break;
  }
  return t;
}
const tg = [1.0, 1.5, 2.0, 2.5, 3.0, 4.0];
let prev = null;
for (const T2 of tg) {
  const tt = timeTo(M, T2);
  const ratio = prev ? (tt / prev).toExponential(2) + "x" : "-";
  console.log("   reach " + T2.toFixed(1) + " nm at t = " + fmtT(tt).padEnd(12) + "   (vs previous: " + ratio + ")");
  prev = tt;
}
console.log("");
console.log("   => the skin never reaches a wall. Each extra 0.5 nm costs orders of");
console.log("      magnitude more time. 2 nm is where a room-temperature experiment");
console.log("      runs out of patience, not where thermodynamics says stop.");
console.log("");

// sensitivity: is the number an output, or did I smuggle it in?
console.log("--- sensitivity: L after 1 hour, story B, varying ONE constant ---");
const base = grow(M, 0.3, VMb, 3600).get(3600);
console.log("   baseline L(1 h) = " + base.toFixed(3) + " nm");
for (const [k, vals] of [["VM0", [1.0, 1.4, 1.8]], ["W", [0.8, 1.0, 1.2]], ["Phi", [0.6, 1.0, 1.4]]]) {
  const row = [];
  for (const v of vals) {
    const m = { ...M, [k]: v };
    const g = grow(m, 0.3, VMb, 3600);
    row.push(k + "=" + v + " -> " + (g.get(3600) ?? NaN).toFixed(2) + " nm");
  }
  console.log("   " + row.join("   "));
}
console.log("");
console.log("--- STORY A for comparison (hard cutoff) ---");
function LstarA(M) {
  let lo = 1e-6, hi = 1e3;
  const f = (L) => (M.z * q * M.a * NM * (VMa(M, L) / (L * NM)) / kT) - 1;
  for (let i = 0; i < 400; i++) { const m = Math.sqrt(lo * hi); if (f(m) > 0) lo = m; else hi = m; }
  return Math.sqrt(lo * hi);
}
console.log("   hard stop L* = " + LstarA(M).toFixed(3) + " nm  (experiment: 2.0-2.5 nm)");
console.log("   => story A is 4x too thin. story B overshoots to ~" + base.toFixed(1) + " nm in an hour.");
console.log("   Neither textbook story reproduces 2 nm from first principles.");
