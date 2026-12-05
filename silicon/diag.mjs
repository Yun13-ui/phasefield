// diag.mjs -- what does the monomer field actually look like?
import { readFileSync } from 'node:fs';
const d = JSON.parse(readFileSync('sidata.json','utf8'));
const N = d.cfield.length;
let mx = 0, sum = 0;
for (const row of d.cfield) for (const v of row) { if (v>mx) mx=v; sum+=v; }
console.log("grid N =", N);
console.log("max c =", mx.toFixed(4), "  mean c =", (sum/(N*N)).toFixed(5));
console.log("sources:", JSON.stringify(d.meta.sources));
console.log("ceq =", d.meta.ceq, " ksrc =", d.meta.ksrc, " dt =", d.meta.dt);
console.log("peak c at source center:", d.cfield[Math.round(0.35*N)][Math.round(0.22*N)]);
// print a coarse 16x16 map
console.log("\ncoarse map (max in each block):");
const B = 16, S = N/B;
for (let by=0; by<B; by++) {
  let row="";
  for (let bx=0; bx<B; bx++) {
    let m=0;
    for (let y=by*S;y<(by+1)*S;y++) for (let x=bx*S;x<(bx+1)*S;x++) if (d.cfield[y][x]>m) m=d.cfield[y][x];
    row += (m*100).toFixed(0).padStart(3);
  }
  console.log(row);
}
