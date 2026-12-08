
import { randomGenome, develop, describe } from './morph.mjs';
function mulberry32(a){return function(){a|=0;a=(a+0x6D2B79F5)|0;let t=Math.imul(a^(a>>>15),1|a);t=(t+Math.imul(t^(t>>>7),61|t))^t;return ((t^(t>>>14))>>>0)/4294967296;};}
const rnd=mulberry32(5);
const B=700;
console.log("branch aniso folds -> A P lobes elong comp rg   ms");
const t0=Date.now();
for(let i=0;i<10;i++){
  const g=randomGenome(rnd);
  const t1=Date.now();
  const d=develop(g, i+1, B);
  const p=describe(d);
  console.log(g.branch.toFixed(2), g.aniso.toFixed(2), String(g.folds).padStart(2), "->",
    String(p.A).padStart(3), String(p.P).padStart(4), String(p.lobes).padStart(2),
    p.elong.toFixed(2), p.comp.toFixed(3), p.rg.toFixed(1), String(Date.now()-t1).padStart(4));
}
console.log("total ms", Date.now()-t0);
