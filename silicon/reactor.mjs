// reactor.mjs -- take the user's premise seriously.
//
// Premise: "energy can be supplied by humans, information storage is already solved
// by modern technology."  Both are correct.  So assume a REACTOR: powered, with an
// external digital genome.  Then ask what the numbers actually are, and what is left.

const NA = 6.02214076e23, F = 96485.332, kB = 1.380649e-23;

// ---- material constants (Ga / Ga2O3) ----
const M_Ga = 0.06972, rho_Ga = 6095;              // kg/mol, kg/m3
const M_Ox = 0.18744, rho_Ox = 5880;              // Ga2O3
const Vm_Ox = M_Ox / rho_Ox;                       // molar volume of the oxide, m3/mol
const nGa = rho_Ga / M_Ga * NA;                    // atoms/m3

console.log("=== 1. ENERGY: how much does it cost to keep a skin cycling? ===");
console.log("   the body seals itself at 2 nm. to stay alive the skin must be");
console.log("   stripped and regrown. electrochemically:  Ga2O3 + 6e- + 6H+ -> 2 Ga + 3 H2O");
console.log("");
console.log("   R(um)   skin vol(m3)   mol Ga   charge(C)   energy@1.5V(J)   power@1Hz(W)");
for (const R of [1e-6, 5e-6, 1e-5, 5e-5, 1e-4]) {
  const L = 2.02e-9;
  const Vskin = 4 * Math.PI * R * R * L;
  const molOx = Vskin / Vm_Ox;
  const molGa = 2 * molOx;
  const charge = molGa * 3 * F;                    // 3 e- per Ga
  const Erev = charge * 1.5;
  console.log("   " + (R*1e6).toFixed(0).padStart(4) + "   " + Vskin.toExponential(2).padStart(13) +
              "   " + molGa.toExponential(2).padStart(9) + "   " + charge.toExponential(2).padStart(9) +
              "   " + Erev.toExponential(2).padStart(14) + "   " + Erev.toExponential(2).padStart(13));
}
console.log("");
console.log("   a 10 um body at 1 Hz costs about 7e-8 W = 70 nanowatts.");
console.log("   compare: a real eukaryotic cell burns ~1e-11 W.  so it is ~7000x a cell,");
console.log("   which sounds like a lot until you price the battery:");
const CR2032 = 0.220 * 3600 * 3;                   // 220 mAh at 3 V, in joules
const p10 = (() => { const R=1e-5,L=2.02e-9; const V=4*Math.PI*R*R*L; const m=2*V/Vm_Ox; return m*3*F*1.5; })();
console.log("     CR2032 coin cell = " + CR2032.toFixed(0) + " J");
console.log("     one 10 um body at 1 Hz for " + (CR2032/p10/3.15e7).toFixed(0) + " years");
console.log("     one million of them for " + (CR2032/(p10*1e6)/3.15e7).toFixed(1) + " years");
console.log("");
console.log("   ==> THE ENERGY OBJECTION IS DEAD.  it is quantitatively trivial.");
console.log("       I was wrong to use it as a blocker.");

console.log("");
console.log("=== 2. INFORMATION: is storage actually a problem? ===");
console.log("   a 32-bit genome is 4 bytes.  even a 1 Mbit genome is 125 kB.");
console.log("   modern NAND: ~1e12 bit/mm3 (3D TLC).");
const bitsPerMm3 = 1e12;
for (const g of [32, 1e3, 1e6]) {
  const mm3 = g / bitsPerMm3;
  console.log("   genome " + String(g).padStart(8) + " bit -> " + mm3.toExponential(2) + " mm3 of NAND  (" +
    (g/8).toFixed(0) + " bytes)");
}
console.log("");
console.log("   ==> THE STORAGE OBJECTION IS ALSO DEAD.  it is 12+ orders of magnitude from mattering.");
console.log("       I was wrong to use it as a blocker either.");

console.log("");
console.log("=== 3. SO WHAT IS ACTUALLY LEFT?  the seam, not the storage ===");
console.log("   three things a computer CANNOT do for you, no matter how good it is:");
console.log("");
console.log("   (a) THE READOUT SEAM.  the genome is bits; the body is chemistry.");
console.log("       something must convert bit -> physical act (dispense, heat, apply potential).");
console.log("       today that is a microfluidic printer / electrode array. it works.");
console.log("       but the conversion is done BY YOU, not by the body.");
console.log("");
console.log("   (b) REPLICATION FIDELITY IS NOW YOUR CHOICE, NOT PHYSICS.");
console.log("       if the computer copies the genome, mutation rate is whatever you set.");
console.log("       evolution still happens -- but it is YOUR evolution, running on a physical");
console.log("       phenotype. that is a legitimate field (embodied evolution). it is not");
console.log("       chemical life, because the chemistry never had a say in heredity.");
console.log("");
console.log("   (c) SEMANTIC CLOSURE.  the body must maintain itself out of its own products.");
console.log("       with external power + external memory, everything the body needs is");
console.log("       supplied from outside. nothing is closed. it is a very good puppet.");

console.log("");
console.log("=== 4. the honest taxonomy ===");
const rows = [
  ["puppet",        "power + memory + actuators, all external", "buildable TODAY", "not alive, but alive-LIKE behaviour"],
  ["embodied ALife","power external, genome digital, body physical", "buildable NOW", "evolution is real, heredity is digital"],
  ["chemo-robot",   "power external, heredity chemical (self-copying)", "hard, partially done", "Cronin iCHELLs, liquid-metal active matter"],
  ["chemical life", "power AND heredity both from chemistry", "NOT achieved by anyone", "the actual open problem"],
];
console.log("   class            what is external                          status            note");
for (const r of rows) console.log("   " + r[0].padEnd(16) + r[1].padEnd(44) + r[2].padEnd(18) + r[3]);

console.log("");
console.log("=== 5. what a POWERED reactor would actually look like ===");
console.log("   vessel      : 1 mm deep layer, mineral floor (mica / ITO), 25-40 C");
console.log("   feed        : Ga droplet emulsion, 1-50 um, in water + 0.1 M salt");
console.log("   power       : ITO electrode, square wave -1.2 V / +0.6 V vs Ag|AgCl, 0.1-10 Hz");
console.log("                 the negative swing strips the skin, the positive one lets it regrow");
console.log("   readout     : camera + impedance spectroscopy per droplet (skin thickness is");
console.log("                 directly measurable: 2 nm oxide = a specific capacitance)");
console.log("   genome      : digital, but it must drive ACTUATORS, not a simulation");
console.log("");
console.log("   the honest prediction: it will work, it will be beautiful, and it will be");
console.log("   a machine. the interesting science is how much of the loop you can move");
console.log("   from 'computer does it' to 'chemistry does it'. that ratio is the real metric.");
