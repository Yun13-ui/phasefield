import { createWorld } from './pond2.mjs';
const w = createWorld({ L: 96, n0: 300, seed: 11 });
w.seed(300);
for (let i = 0; i < 6000; i++) w.step();
// spatial profile averaged over y
const L = w.o.L;
console.log('x  cA  cB  nComps');
for (let x = 0; x < L; x += 6) {
  let sa = 0, sb = 0;
  for (let y = 0; y < L; y++) { sa += w.cA[y*L+x]; sb += w.cB[y*L+x]; }
  let nc = 0;
  for (const p of w.comps) if (Math.round(p.x) === x) nc++;
  console.log(String(x).padStart(3), (sa/L).toFixed(3), (sb/L).toFixed(3), nc);
}
// do specialists actually grow faster? correlate alphaA with local cA/cB at each comp
let rows = [];
for (const p of w.comps) {
  const xi = Math.round(p.x), yi = Math.round(p.y);
  const a = w.cA[yi*L+xi], b = w.cB[yi*L+xi];
  const [al, be] = w.aff(p.g);
  rows.push({ al, be, a, b, A: p.A });
}
// bucket by alphaA
for (let k = 0; k < 5; k++) {
  const lo = k*0.2, hi = lo+0.2;
  const sel = rows.filter(r => r.al >= lo && r.al < hi);
  if (!sel.length) { console.log('alphaA', lo.toFixed(1), 'n=0'); continue; }
  const mA = sel.reduce((s,r)=>s+r.A,0)/sel.length;
  const mCA = sel.reduce((s,r)=>s+r.a,0)/sel.length;
  const mCB = sel.reduce((s,r)=>s+r.b,0)/sel.length;
  console.log('alphaA', lo.toFixed(1)+'-'+hi.toFixed(1), 'n='+sel.length,
    'meanA='+mA.toFixed(2), 'localCA='+mCA.toFixed(3), 'localCB='+mCB.toFixed(3));
}
