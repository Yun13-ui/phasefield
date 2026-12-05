// nucleate.mjs -- the real 0->1 question, quantified.
//
// An individual inorganic body (a droplet of molten Si, a Ga bead, an oxide
// particle) has to START somewhere. Classical nucleation theory says the cost
// of creating the first boundary out of a uniform medium is
//
//     dG* = 16 pi gamma^3 Omega^2 / ( 3 (kT)^2 ln^2 S )      [Joules]
//
// gamma  surface energy of the new boundary   [J/m^2]
// Omega  volume per atom in the new phase     [m^3]
// S      supersaturation (how far past equilibrium)
//
// Two things matter enormously:
//   1. dG*/kT is the number of thermal kicks you must win in a row.
//      Rate J ~ J0 exp(-dG*/kT).  Above ~60 kT nothing ever happens.
//   2. On a pre-existing surface the barrier is multiplied by f(theta),
//      f = (2+cos t)(1-cos t)^2/4,  which for good wetting is ~1e-2..1e-4.
//
// That factor is the whole reason life uses templates.

const kB = 1.380649e-23;
const kT = (T) => kB * T;
const fTheta = (deg) => { const c = Math.cos(deg * Math.PI / 180); return (2 + c) * (1 - c) ** 2 / 4; };

const MAT = {
  Si_liquid: { g: 0.80, O: 2.00e-29, T: 1687, s: "molten Si (mp 1414 C)" },
  SiO2:      { g: 0.30, O: 4.53e-29, T: 1687, s: "SiO2 nucleating from molten Si" },
  Ga_liquid: { g: 0.70, O: 1.18e-29, T: 298,  s: "Ga (mp 30 C) under a Ga2O3 skin" },
  Al2O3:     { g: 0.90, O: 4.24e-29, T: 298,  s: "Al2O3 on Al" },
  Water:     { g: 0.072, O: 3.0e-29, T: 298,  s: "reference: water droplet" },
};

function barrierKT(m, S, f = 1) {          // returns dG*/kT
  const kt = kT(m.T);
  const dG = 16 * Math.PI * m.g ** 3 * m.O ** 2 / (3 * kt ** 2 * Math.log(S) ** 2);
  return (dG * f) / kt;
}

console.log("=== cost of making the FIRST boundary out of a uniform medium ===");
console.log("units: kT.  Above ~60 kT the event never happens in a lab lifetime.");
console.log("");
const Ss = [1.5, 2, 5, 10, 30, 100, 1000];
let hdr = "material".padEnd(11) + "T(K)".padStart(7) + "  ";
for (const S of Ss) hdr += ("S=" + S).padStart(9);
console.log(hdr);
console.log("-".repeat(18 + 9 * Ss.length));
for (const [k, m] of Object.entries(MAT)) {
  let row = k.padEnd(11) + String(m.T).padStart(7) + "  ";
  for (const S of Ss) {
    const b = barrierKT(m, S);
    row += (b > 1e5 ? ">1e5" : b > 999 ? b.toExponential(0) : b.toFixed(0)).padStart(9);
  }
  console.log(row);
}
console.log("");
console.log("=== how much supersaturation is needed to get dG* down to 60 kT? ===");
for (const [k, m] of Object.entries(MAT)) {
  const kt = kT(m.T);
  const A = 16 * Math.PI * m.g ** 3 * m.O ** 2 / (3 * kt ** 2) / kt;   // dG*/kT = A/ln^2 S
  const lnS = Math.sqrt(A / 60);
  const S = Math.exp(lnS);
  console.log("   " + k.padEnd(11) + " S = " + (S > 1e6 ? S.toExponential(1) : S.toFixed(1)).padStart(10) +
    "   (" + (S * 100).toFixed(0) + "% of saturation, i.e. " + (S - 1).toFixed(1) + "x overdrive)");
}
console.log("");
console.log("=== the template escape hatch: heterogeneous nucleation ===");
console.log("   barrier multiplier f(theta); theta = contact angle of the new phase on the surface");
let h2 = "   theta(deg):  ";
for (const th of [180, 150, 120, 90, 60, 30, 10]) h2 += String(th).padStart(9);
console.log(h2);
let h3 = "   f(theta):    ";
for (const th of [180, 150, 120, 90, 60, 30, 10]) h3 += fTheta(th).toExponential(1).padStart(9);
console.log(h3);
console.log("");
const S0 = 10;
const hom = barrierKT(MAT.Si_liquid, S0);
console.log("   Si droplet at S=" + S0 + ": homogeneous barrier = " + hom.toFixed(0) + " kT");
for (const th of [180, 120, 90, 60, 30, 10]) {
  const b = barrierKT(MAT.Si_liquid, S0, fTheta(th));
  console.log("      theta=" + String(th).padStart(4) + " deg -> " + b.toFixed(1).padStart(8) + " kT   " +
    (b < 5 ? "<< forms instantly" : b < 30 ? "forms" : b < 60 ? "marginal" : "never forms"));
}
console.log("");
console.log("   same material, same overdrive, barrier drops from " + hom.toFixed(0) +
  " kT in bulk to " + barrierKT(MAT.Si_liquid, S0, fTheta(30)).toFixed(1) + " kT on a wetting surface.");
console.log("   A ~" + Math.round(hom / barrierKT(MAT.Si_liquid, S0, fTheta(30))) + "x change in the exponent, i.e. exp() of it.");
console.log("   => 0->1 is not a materials problem, it is a SURFACE problem.");
console.log("      Every real origin-of-life experiment uses a mineral template for this reason.");
console.log("");
console.log("=== and the size that comes out ===");
console.log("   closed pot: growth stops when the monomer runs out.");
console.log("   R_final = ( 3 N_total Omega / (4 pi N_nuclei) )^(1/3)");
console.log("   so the individual's SIZE is downstream of HOW MANY nuclei formed,");
console.log("   which is set by the barrier above.");
const N = 1e18;
for (const n of [1e4, 1e6, 1e8, 1e10, 1e12]) {
  const R = (3 * N * MAT.Si_liquid.O / (4 * Math.PI * n)) ** (1 / 3);
  console.log("      N_nuclei=" + n.toExponential(0).padStart(8) + "  ->  R = " + (R * 1e9).toFixed(1).padStart(9) + " nm");
}
console.log("");
console.log("=== negative control: if gamma were zero (no boundary cost at all) ===");
const g0 = { ...MAT.Si_liquid, g: 1e-6 };
console.log("   barrier = " + barrierKT(g0, 1.5).toExponential(1) + " kT  ->  everything nucleates at once,");
console.log("   you get dust, not individuals. A boundary that costs NOTHING cannot");
console.log("   select anything. The barrier is what makes size and count meaningful.");
