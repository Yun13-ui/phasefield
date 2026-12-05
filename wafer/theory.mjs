// theory.mjs -- does the simulation's winner match the analytic optimum?
// net growth g(Vth) = drive*(V-Vth)^2 - leak0*exp(-Vth/V0)
// dg/dVth = -2*drive*(V-Vth) + (leak0/V0)*exp(-Vth/V0) = 0
import { readFileSync, readdirSync } from 'node:fs';
const V0 = 0.18, leak0 = 1.0;
function optimum(V, drive) {
  let best = null, bestG = -1e9;
  for (let v = 0.01; v < 0.95; v += 0.0005) {
    const g = drive*Math.max(0,(V-v))**2 - leak0*Math.exp(-v/V0);
    if (g > bestG) { bestG = g; best = v; }
  }
  return best;
}
console.log('Rsheet   Vfar(sim)  Vth(sim)  Vth(theory)  drive(sim)');
const rows = [];
for (const f of readdirSync('.').filter(f => /^sel_r.*_s11\.json$/.test(f) || /^sel_(both|leakonly)_s11\.json$/.test(f))) {
  const d = JSON.parse(readFileSync(f,'utf8'));
  const V = d.final.Vfar, dr = d.final.mD, vs = d.final.mV;
  rows.push({ f, R: d.opts.droop ? d.opts.Rsheet : 0, V, vs, vt: optimum(V, dr), dr });
}
rows.sort((a,b)=>a.R-b.R);
for (const r of rows) console.log(String(r.R).padEnd(9) + r.V.toFixed(3).padEnd(11) + r.vs.toFixed(4).padEnd(10) + r.vt.toFixed(4).padEnd(13) + r.dr.toFixed(3));
