// Can a silicon body pay its own bills in OUR air?  Energy budget, not hand-waving.
const NA = 6.02214076e23, kB = 1.380649e-23;

// Ga metal: density 6095 kg/m3, molar mass 69.72 g/mol
const rho = 6095, M = 0.06972;
const nDensity = rho / M * NA;              // atoms per m3

console.log("=== 1. how much fuel is inside a body ===");
for (const R of [1e-6, 5e-6, 1e-5, 5e-5]) {
  const V = 4/3 * Math.PI * R**3;
  const atoms = V * nDensity;
  // Ga -> Ga2O3 : dH ~ -350 kJ per mol Ga (approx, Ga2O3 formation -1089 kJ/mol / 2 Ga)
  const E = atoms / NA * 350e3;             // joules
  console.log("   R = " + (R*1e6).toFixed(0).padStart(3) + " um   atoms = " + atoms.toExponential(2) +
              "   total oxidation energy = " + E.toExponential(2) + " J");
}

console.log("");
console.log("=== 2. how fast can air deliver oxygen to it? ===");
// O2 solubility in water at 25 C, air: ~ 8.3 mg/L = 2.6e-4 mol/L = 0.26 mol/m3
const D = 2.0e-9, cO2 = 0.26;
console.log("   O2 in water under air: " + cO2 + " mol/m3 (8.3 mg/L)");
for (const R of [1e-6, 5e-6, 1e-5]) {
  const flux = 4 * Math.PI * D * R * cO2;   // mol/s, diffusion-limited to a sphere
  const power = flux * 350e3 * 2;           // 2 Ga per O2? use per-mol-Ga energy x2 O per O2
  console.log("   R = " + (R*1e6).toFixed(0).padStart(3) + " um   O2 flux = " + flux.toExponential(2) +
              " mol/s   -> power ceiling " + power.toExponential(2) + " W");
}

console.log("");
console.log("=== 3. compare with what real cells spend ===");
const cells = [["E. coli (1 um)", 1e-13], ["yeast (5 um)", 1e-12], ["eukaryotic cell (10 um)", 1e-11], ["human cell", 1e-11]];
for (const [n,p] of cells) console.log("   " + n.padEnd(24) + p.toExponential(1) + " W");
console.log("");
console.log("   -> oxygen supply to a 10 um body allows ~" + (4*Math.PI*D*5e-6*cO2*350e3*2).toExponential(1) + " W.");
console.log("      a real cell needs ~1e-11 W.  supply exceeds demand by ~1000x.");
console.log("      SO ENERGY IS NOT THE PROBLEM.  there is plenty of fuel in our air.");

console.log("");
console.log("=== 4. then why does it die?  because the ash is a wall ===");
for (const R of [1e-6, 5e-6, 1e-5, 5e-5]) {
  const V = 4/3 * Math.PI * R**3;
  const atoms = V * nDensity;
  const E = atoms / NA * 350e3;
  const P = 4 * Math.PI * D * R * cO2 * 350e3 * 2;   // W available
  const life = E / P;                                 // s, UPPER BOUND if all fuel were reachable
  const hrs = life / 3600;
  console.log("   R = " + (R*1e6).toFixed(0).padStart(3) + " um   fuel " + E.toExponential(2) +
              " J   supply " + P.toExponential(2) + " W   -> " +
              (hrs > 1 ? hrs.toFixed(1) + " h" : (hrs*60).toFixed(0) + " min") + "  (upper bound)");
}
console.log("");
console.log("   even the UPPER BOUND is under a day for anything smaller than 50 um.");
console.log("   and in reality it is far less, because the skin self-limits at 2 nm:");
console.log("   the body stops burning long before it runs out of fuel.");
console.log("   it does not die of starvation.  it dies of SUCCESS -- it seals itself.");
console.log("");
console.log("   after that it is a Ga2O3 particle: stable for geological time, and completely inert.");
console.log("   STABLE and ALIVE are not the same axis.  this one scores maximum on the first, zero on the second.");

console.log("");
console.log("=== 5. the one thing that would keep it alive: undo the ash ===");
console.log("   Ga2O3 + 3 H2 -> 2 Ga + 3 H2O     needs a REDUCTANT");
console.log("   our atmosphere is 21% O2 and 0.00005% H2.  the gradient points the wrong way.");
console.log("   so in air, a silicon-family body can only run DOWNHILL, once.");
console.log("   to run in a cycle you must supply the reductant yourself -> it becomes a MACHINE,");
console.log("   plugged into a power supply, not an organism.");
console.log("");
console.log("   carbon life escapes this because it does not use its own skeleton as fuel.");
console.log("   it burns SUGAR and keeps the skeleton.  that is the whole trick, and it is why");
console.log("   carbon can be both persistent AND active at the same time.");
console.log("   silicon has no equivalent: any silicon fuel is also silicon structure.");