// The real criterion is NOT bond strength.  It is KINETIC PROTECTION.
// Thermodynamics says carbon should burn too.  It doesn't, because of a barrier.
const R = 8.314, kT = (T) => R * T / 1000;   // kJ/mol

console.log("=== A. thermodynamics alone does NOT separate carbon from silicon ===");
const E = { CC: 346, CO: 358, SiSi: 222, SiO: 452, CH: 413, SiH: 318 };
const oxC  = 2*E.CO  - E.CC;    // C-C + 1/2 O2 -> C-O-C
const oxSi = 2*E.SiO - E.SiSi;  // Si-Si + 1/2 O2 -> Si-O-Si
console.log("   oxidising a C-C bond releases  " + oxC  + " kJ/mol");
console.log("   oxidising a Si-Si bond releases " + oxSi + " kJ/mol");
console.log("   both are hugely downhill.  carbon should burn as readily as silicon.");
console.log("   it does not.  so the discriminator is the ACTIVATION BARRIER, not dH.");

console.log("");
console.log("=== B. what actually separates them: O2 sticking probability at 300 K ===");
// dissociative sticking coefficient s0 of O2 on a clean surface, 300 K
const stick = [["Si(100)", 1.0, "native oxide forms in SECONDS at 1e-6 Torr"],
               ["Ga(liquid)", 0.9, "Ga2O3 skin forms in seconds, then self-limits"],
               ["Al(111)", 0.8, "same story, 2-2.5 nm"],
               ["graphite", 1e-6, "needs 400-600 C to oxidise at a useful rate"],
               ["diamond", 1e-8, "burns only above ~700 C"],
               ["C-H terminated", 1e-10, "this is why wood sits in air for decades"]];
for (const [n,s,note] of stick)
  console.log("   " + n.padEnd(16) + "s0 ~ " + String(s).padStart(6) + "   " + note);
console.log("");
console.log("   the gap is 6-10 ORDERS OF MAGNITUDE.  that, not the bond energy,");
console.log("   is why carbon chemistry survives a 21% O2 atmosphere and silicon does not.");

console.log("");
console.log("=== C. so what happens to a silicon body in OUR air? ===");
console.log("   step 1  bare Si-Si / Si-H exposed  -> oxidises in seconds (s0 ~ 1)");
console.log("   step 2  oxide grows                -> but it SELF-LIMITS at 1-2 nm (Cabrera-Mott)");
console.log("   step 3  the 2 nm skin stops O2     -> the interior is now protected");
console.log("   step 4  ...and also stops everything else.  it is now a rock.");
console.log("");
console.log("   ==> the same layer that makes it PERSIST is the layer that makes it DEAD.");
console.log("   silica is stable in air and water for 10^9 years.  that is the problem, not the solution.");

console.log("");
console.log("=== D. the only silicon body that can stay ALIVE here ===");
console.log("   it must keep breaking its own skin.  that needs a driving force inside.");
console.log("   the physical mechanism is real and published: Pilling-Bedworth ratio > 1");
const PB = [["Ga2O3/Ga", 1.20], ["Al2O3/Al", 1.28], ["SiO2/Si", 2.27], ["Fe2O3/Fe", 2.14], ["MgO/Mg", 0.81]];
for (const [n,v] of PB) console.log("   " + n.padEnd(12) + "PB = " + v.toFixed(2) + (v>1.15 ? "   -> skin under COMPRESSION, cracks, regrows" : v<1 ? "   -> skin porous, no protection" : "   -> marginal"));
console.log("");
console.log("   PB ~ 1.2 is the sweet spot: enough stress to crack, not enough to spall.");
console.log("   that is why Ga and Al passivate with a self-healing skin and Si does not");
console.log("   (SiO2/Si = 2.27 is so large the oxide would rather flake off than seal).");

console.log("");
console.log("=== E. temperature window: weaker bonds need colder, but colder kills kinetics ===");
console.log("   requirement 1: bond must not fall apart thermally   E/kT > 30");
console.log("   requirement 2: bond must be breakable on demand     E/kT < 80  (with catalysis)");
for (const [n,Eb] of [["C-C",346],["Si-Si",222],["P-P",201],["S-S",226],["B-B",293]]) {
  const Tmax = Eb*1000/(30*R), Tmin = Eb*1000/(80*R);
  console.log("   " + n.padEnd(6) + "E=" + String(Eb).padStart(3) + "  alive window " +
    Tmin.toFixed(0).padStart(5) + " K .. " + Tmax.toFixed(0).padStart(5) + " K   (E/kT at 300 K = " + (Eb/kT(300)).toFixed(0) + ")");
}
console.log("");
console.log("   all of them include 300 K.  thermal stability is NOT the blocker.");
console.log("   the blocker is always the same: something in the environment bonds to your");
console.log("   skeleton MORE strongly than your skeleton bonds to itself.");
console.log("   C: C-O 358 vs C-C 346 -> only 12 kJ/mol worse.  survivable with a barrier.");
console.log("   Si: Si-O 452 vs Si-Si 222 -> 230 kJ/mol worse.  not survivable without a barrier.");
console.log("   and silicon has no barrier.  carbon does.");

console.log("");
console.log("=== F. should we restrict ourselves to silicon at all? ===");
const cand = [
  ["C",  "346", "C-C/C-H", "s0 1e-10 (passivated)", "THE one. window + barrier + base pairing"],
  ["Si", "222", "Si-Si/Si-O", "s0 1, self-passivates at 2 nm", "real as a MACHINE, not as chemistry"],
  ["B",  "293", "B-B/B-O 806", "boranes pyrophoric", "B-O too strong: borax/glass, dead"],
  ["P",  "201", "P-P", "white P ignites in air", "phosphates stable but inert"],
  ["S",  "226", "S-S", "stable! but solid, no solvent", "polysulfide chemistry exists, no info storage"],
  ["Ge", "188", "Ge-Ge", "worse than Si", "no"],
  ["N",  "160", "N-N", "N2 is inert, azides explode", "no chain chemistry at 300 K"],
];
console.log("   elem  E    skeleton            air behaviour                 verdict");
for (const c of cand) console.log("   " + c[0].padEnd(5) + c[1].padStart(4) + "  " + c[2].padEnd(20) + c[3].padEnd(29) + c[4]);
