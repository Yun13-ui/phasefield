
import { randomGenome, develop, describe } from './morph.mjs';
function mulberry32(a){return function(){a|=0;a=(a+0x6D2B79F5)|0;let t=Math.imul(a^(a>>>15),1|a);t=(t+Math.imul(t^(t>>>7),61|t))^t;return ((t^(t>>>14))>>>0)/4294967296;};}
const rnd = mulberry32(3);
const B = 700; globalThis.__B = B;
const rows = [];
for (let gi=0; gi<100; gi++){
  const g = randomGenome(rnd);
  for (let k=0;k<3;k++){
    const d = develop(g, k+1+gi*97, B);
    const p = describe(d);
    rows.push({ps:g.ps, aniso:g.aniso, filled:d.filled, A:p.A, comp:p.comp, elong:p.elong});
  }
}
const incomplete = rows.filter(r=>r.filled < B*0.95);
console.log("total", rows.length, "incomplete(<95% budget):", incomplete.length);
const byPs = [[0,0.2],[0.2,0.4],[0.4,0.6],[0.6,0.8],[0.8,1.01]];
console.log("ps bucket   n   meanFilled  meanA   meanComp  meanElong");
for (const [lo,hi] of byPs){
  const s = rows.filter(r=>r.ps>=lo&&r.ps<hi);
  if(!s.length){console.log(lo.toFixed(1),"-",hi.toFixed(1)," 0");continue;}
  const m = k => s.reduce((a,r)=>a+r[k],0)/s.length;
  console.log(lo.toFixed(1)+"-"+hi.toFixed(1), String(s.length).padStart(4), m('filled').toFixed(0).padStart(8), m('A').toFixed(0).padStart(7), m('comp').toFixed(3).padStart(9), m('elong').toFixed(2).padStart(9));
}
// how far does a cluster grow at each ps
console.log("");
console.log("guard hit? sample filled values:", rows.slice(0,12).map(r=>r.filled).join(","));
