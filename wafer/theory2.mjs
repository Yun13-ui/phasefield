// theory2.mjs -- does each filament's Vth track the LOCAL bus voltage?
//
// This is the test that matters. The bus sags with distance from the contact:
//     V(x) = Vs - Rsheet * Ibus * x
// so a filament near the contact sees ~1.0 V and one at the far edge sees much
// less. The net growth of a filament is
//     g(Vth; V) = drive*(V - Vth)^2 - leak0*exp(-Vth/V0)
// and its optimum Vth depends on V. If the population is actually tracking the
// bus, mean Vth must RISE with x. If Vth is flat, the trait is not being read
// by the environment and the trade-off is decorative.
import { readFileSync } from 'node:fs';

const V0 = 0.18, leak0 = 1.0;
function optimum(V, drive) {
  let best = 0.01, bestG = -1e9;
  for (let v = 0.01; v < V - 1e-3; v += 0.0005) {
    const g = drive * (V - v) ** 2 - leak0 * Math.exp(-v / V0);
    if (g > bestG) { bestG = g; best = v; }
  }
  return best;
}

for (const file of process.argv.slice(2)) {
  const d = JSON.parse(readFileSync(file, 'utf8'));
  const { Vs, Rsheet } = d.opts;
  const RS = d.opts.droop ? Rsheet : 0;
  const Vfar = d.final.Vfar, drive = d.final.mD;
  // recover total current from Vfar
  const I = RS > 0 ? (Vs - Vfar) / RS : 0;
  const B = d.bodies;
  console.log('=== ' + file + '   Rsheet=' + RS + '  Ibus=' + I.toFixed(2) + '  Vfar=' + Vfar.toFixed(3) + '  drive=' + drive.toFixed(3));
  console.log('   x bin     n    V(x)    Vth(sim)   Vth(theory)   gap');
  const NB = 8;
  for (let k = 0; k < NB; k++) {
    const lo = k / NB, hi = (k + 1) / NB;
    const sub = B.filter(b => b.x >= lo && b.x < hi);
    if (!sub.length) { console.log('  ' + lo.toFixed(2) + '-' + hi.toFixed(2) + '    0      --       --          --        --'); continue; }
    const xm = sub.reduce((a,b)=>a+b.x,0)/sub.length;
    const V = Math.max(0, Vs - RS*I*xm);
    const vm = sub.reduce((a,b)=>a+b.Vth,0)/sub.length;
    const vt = optimum(V, drive);
    console.log('  ' + lo.toFixed(2) + '-' + hi.toFixed(2) + String(sub.length).padStart(6) +
      V.toFixed(3).padStart(8) + vm.toFixed(4).padStart(11) + vt.toFixed(4).padStart(13) +
      (vm - vt).toFixed(4).padStart(9));
  }
  // rank correlation between x and Vth
  const n = B.length;
  const rank = (arr, key) => { const idx = arr.map((_,i)=>i).sort((a,b)=>arr[a][key]-arr[b][key]); const r = new Array(n); idx.forEach((j,i)=>r[j]=i); return r; };
  const rx = rank(B,'x'), rv = rank(B,'Vth');
  const mx = (n-1)/2;
  let num=0, dx=0, dv=0;
  for (let i=0;i<n;i++){ const a=rx[i]-mx, b=rv[i]-mx; num+=a*b; dx+=a*a; dv+=b*b; }
  console.log('  spearman(x, Vth) = ' + (num/Math.sqrt(dx*dv)).toFixed(4));
  console.log('');
}
