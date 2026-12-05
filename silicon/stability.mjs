// Can a non-carbon body actually STAY here?  Numbers, not vibes.
const kB = 1.380649e-23, R = 8.314, T = 298.15;

// bond dissociation energies, kJ/mol (standard tables)
const E = { 'C-C': 346, 'C-H': 413, 'C-O': 358, 'C-N': 305,
            'Si-Si': 222, 'Si-H': 318, 'Si-O': 452,
            'B-B': 293, 'B-O': 806, 'P-P': 201, 'P-O': 335,
            'N-N': 160, 'S-S': 226, 'Ga-O': 354 };

console.log("=== 1. the window life has to sit in ===");
console.log("a bond must be STRONG ENOUGH to hold information, WEAK ENOUGH to be rewritten.");
console.log("");
const rows = Object.entries(E).sort((a,b)=>a[1]-b[1]);
for (const [k,v] of rows) {
  const bar = "#".repeat(Math.round(v/12));
  console.log("   " + k.padEnd(6) + String(v).padStart(4) + " kJ/mol  " + bar);
}
console.log("");
console.log("   window: ~250-450 kJ/mol (breaks under catalysis/heat, not under ambient jostling)");
console.log("   C-C  346  -> inside");
console.log("   Si-Si 222 -> BELOW: too weak, oxygen rips it apart at room temp");
console.log("   Si-O 452 -> ABOVE: too strong, it is glass/rock, cannot be reshuffled");

console.log("");
console.log("=== 2. why Si-Si cannot survive air ===");
// Si-Si + 1/2 O2 -> Si-O-Si ; energy released ~ 2*E(Si-O) - E(Si-Si)
const dOx = 2*E['Si-O'] - E['Si-Si'];
console.log("   Si-Si + 1/2 O2 -> Si-O-Si   dH = -" + dOx + " kJ/mol  (exothermic, no barrier issue)");
console.log("   SiH4 + 2 O2 -> SiO2 + 2 H2O  dH = -1428 kJ/mol  -> silane is PYROPHORIC in air (real)");
console.log("   Si  + 2 H2O -> SiO2 + 2 H2   dH ~ -300 kJ/mol   -> water alone eats it (slow, base-catalysed)");
console.log("");
console.log("   so a Si-Si or Si-H body in our air is not a body, it is FUEL.");
console.log("   it does not 'live', it burns.");

console.log("");
console.log("=== 3. thermodynamic floor vs kinetic shelf ===");
console.log("   rock/SiO2 : thermodynamic minimum  -> DEAD (nothing left to do)");
console.log("   silane    : far from minimum       -> BURNS (cannot persist)");
console.log("   a body has to be METASTABLE: below the activation barrier, above the floor,");
console.log("   and held there by a continuous energy flow.");
console.log("");
console.log("   the 2.02 nm oxide skin IS exactly that: it stopped growing (kinetic)");
console.log("   but it is still far above SiO2+metal (thermodynamic). that gap is the life-shaped gap.");

console.log("");
console.log("=== 4. room-temperature liquid metals (the only ones) ===");
const lm = [["Hg", -38.8, 356.7, "toxic, and it is not a semiconductor"],
            ["Ga", 29.76, 2204, "SOLID below 30 C -- winter kills it"],
            ["Galinstan GaInSn", -19, 1300, "eutectic, actually liquid at room T"],
            ["NaK", -12.6, 785, "ignites in air, reacts with water"],
            ["Cs", 28.5, 671, "ignites in air"],
            ["In", 156.6, 2072, "not room temperature"],
            ["Field metal BiInSn", 62, 1400, "not room temperature"]];
for (const [n,mp,bp,note] of lm)
  console.log("   " + n.padEnd(18) + "mp " + String(mp).padStart(7) + " C   bp " + String(bp).padStart(5) + " C   " + note);

console.log("");
console.log("=== 5. the hard part nobody talks about: INFORMATION ===");
console.log("   DNA works because of BASE PAIRING: A-T, G-C, by hydrogen bonds.");
console.log("   that requires a molecule with two faces that fit a complement.");
console.log("   carbon does this because C bonds 4 ways with direction (sp3, sp2).");
console.log("   silicon bonds 4 ways too, BUT:");
console.log("     Si-O 452 vs C-O 358  -> Si prefers oxygen over itself, so Si skeletons oxidise");
console.log("     Si-Si 222 vs C-C 346 -> Si-Si is 36% weaker, thermal jostling at 300K");
console.log("                             already breaks a useful fraction of them");
const kT = R*T/1000; // kJ/mol
console.log("     kT at 25 C = " + kT.toFixed(2) + " kJ/mol -> ratio Si-Si/kT = " + (E['Si-Si']/kT).toFixed(1) +
            ", C-C/kT = " + (E['C-C']/kT).toFixed(1));
console.log("     below ~10 kT per bond, a polymer has a short lifetime at room temperature.");
console.log("");
console.log("   NOBODY has a silicon analogue of base pairing. that is the real blocker,");
console.log("   not the membrane, not the energy.");
