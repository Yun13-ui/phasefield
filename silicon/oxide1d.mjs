// oxide1d.mjs -- silicon 0->1: does a self-built skin stop at a definite
// thickness, and is that thickness an OUTPUT or an INPUT?
//
// Cabrera-Mott: cations hop through the growing oxide, driven by the Mott
// potential.  dL/dt = u * exp(-W/kT) * 2 sinh( z e a E / kT ),  E = V_M(L)/L.
//
// The Mott potential only exists while electrons can tunnel from the metal to
// oxygen adsorbed on the OUTER surface:
//     V_M(L) = V_M0 * exp(-L / L_t),   L_t = hbar / (2 sqrt(2 m Phi))
// Thin skin -> electrons reach the surface -> big field -> fast growth.
// Thick skin -> electrons cannot tunnel through -> field collapses -> it stalls.
// That stall is the candidate "size becomes an output" mechanism, in silicon.
//
// Nothing is fitted to a target thickness.  u sets only the TIME scale.

const q = 1.602176634e-19, kB = 1.380649e-23, hbar = 1.054571817e-34, me = 9.1093837015e-31;
const T = 300, kT = kB * T;
const NM = 1e-9;

const MAT = {
  Al: { Phi: 1.00, W: 1.00, z: 3, a: 0.30, VM0: 1.40 }, // Al  / Al2O3
  Si: { Phi: 0.90, W: 0.90, z: 4, a: 0.27, VM0: 1.20 }, // Si  / SiO2
  Ga: { Phi: 0.80, W: 0.70, z: 3, a: 0.32, VM0: 1.00 }, // Ga  / Ga2O3
};
const u = 1.0; // m/s prefactor -- time scale only

const Lt = (Phi) => hbar / (2 * Math.sqrt(2 * me * Phi * q)) / NM; // nm
const VM = (M, L) => M.VM0 * Math.exp(-L / Lt(M.Phi));            // volts, L in nm
const field = (M, L) => VM(M, L) / (L * NM);                      // V/m

function rate(M, L) {                       // dL/dt, nm/s
  const arg = M.z * q * M.a * NM * field(M, L) / kT;
  if (arg > 700) return Infinity;
  const s = arg > 30 ? 0.5 * Math.exp(arg) : Math.sinh(arg);
  return u * Math.exp(-M.W * q / kT) * 2 * s / NM;
}

// L* = thickness where the driving field has fallen to the thermal scale
//      z e a E / kT = 1  (below that, a hop is not thermally favoured)
const Lstar = (M) => {
  let lo = 1e-6, hi = 1e4;
  const f = (L) => M.z * q * M.a * NM * field(M, L) / kT - 1;
  if (f(lo) < 0) return 0;
  for (let i = 0; i < 300; i++) { const m = Math.sqrt(lo * hi); if (f(m) > 0) lo = m; else hi = m; }
  return Math.sqrt(lo * hi);
};

function grow(M, L0, tmax) {
  let L = L0, t = 0;
  const marks = [1, 10, 1e2, 1e3, 1e4, 1e6];
  const out = new Map();
  let mi = 0;
  for (let guard = 0; guard < 4e6 && mi < marks.length; guard++) {
    const r = rate(M, L);
    let dt = Number.isFinite(r) && r > 0 ? Math.min(0.2 * L / r, 1e3) : 1e3;
    if (t + dt > marks[mi]) dt = marks[mi] - t;
    if (!Number.isFinite(dt) || dt <= 0) dt = 1e-12;
    L += r * dt; t += dt;
    while (mi < marks.length && t >= marks[mi] * (1 - 1e-12)) { out.set(marks[mi], L); mi++; }
  }
  return out;
}

const M = MAT.Al;
console.log("=== Al / Al2O3 ===");
console.log("Phi = " + M.Phi + " eV   W = " + M.W + " eV   V_M0 = " + M.VM0 + " V");
console.log("tunnelling decay length  L_t = " + Lt(M.Phi).toFixed(4) + " nm");
console.log("analytic limiting thickness L* = " + Lstar(M).toFixed(3) + " nm");
console.log("experimental Al2O3 native oxide = 2.0-2.5 nm  (Gorobez 2021, PRL 112 146103)");
console.log("");
console.log("1. integrate from different starting thicknesses -- does L* depend on L0?");
console.log("   L0(nm)   t=1s     t=10s    t=100s   t=1e3s   t=1e4s   t=1e6s");
for (const L0 of [0.05, 0.1, 0.2, 0.5, 1.0, 1.5, 2.0, 3.0]) {
  const g = grow(M, L0, 1e6);
  const row = [1, 10, 1e2, 1e3, 1e4, 1e6].map((m) => (g.get(m) ?? NaN).toFixed(3).padStart(8));
  console.log("   " + L0.toFixed(2).padStart(6) + " " + row.join(" "));
}
console.log("");
console.log("2. L* vs the electron barrier Phi (same metal, different oxide)");
console.log("   Phi(eV)   L_t(nm)    L*(nm)");
for (const Phi of [0.3, 0.5, 0.8, 1.0, 1.5, 2.0, 3.0]) {
  const m = { ...M, Phi };
  console.log("   " + Phi.toFixed(2).padStart(6) + "  " + Lt(Phi).toFixed(4).padStart(8) + "  " + Lstar(m).toFixed(3).padStart(8));
}
console.log("");
console.log("3. NEGATIVE CONTROL: remove the tunnelling cutoff (L_t -> infinity)");
const noTun = { ...M, Phi: 1e-12 };
console.log("   L* without cutoff = " + (Lstar(noTun) > 1e3 ? ">1000 nm (runaway)" : Lstar(noTun).toFixed(3) + " nm"));
const g2 = grow(noTun, 0.05, 1e6);
console.log("   L(t) from 0.05 nm: " + [1, 10, 1e2, 1e3, 1e4, 1e6].map((m) => m + "s:" + (g2.get(m) ?? NaN).toFixed(1)).join("  "));
console.log("");
console.log("4. same model, other silicon-family systems");
for (const k of ["Si", "Ga"]) {
  const m = MAT[k];
  console.log("   " + k + ":  Phi=" + m.Phi + "  L_t=" + Lt(m.Phi).toFixed(3) + " nm   L*=" + Lstar(m).toFixed(3) + " nm");
}
console.log("");
console.log("5. what sets L* -- is it really the tunnel length?");
console.log("   vary V_M0 at fixed Phi (i.e. change the chemistry, keep the tunnelling):");
for (const VM0 of [0.5, 1.0, 1.4, 2.0, 3.0]) {
  const m = { ...M, VM0 };
  console.log("   V_M0=" + VM0.toFixed(1) + " V  ->  L* = " + Lstar(m).toFixed(3) + " nm");
}
