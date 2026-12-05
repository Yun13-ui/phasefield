// probe.mjs -- why do bodies stop at R~3?
import { readFileSync } from 'node:fs';
const d = JSON.parse(readFileSync('sidata.json','utf8'));
const N = d.cfield.length;
let mx=0,sum=0;
for (const row of d.cfield) for (const v of row){ if(v>mx)mx=v; sum+=v; }
console.log("mean c =", (sum/(N*N)).toFixed(4), " max c =", mx.toFixed(3), " ceq =", d.meta.ceq);
console.log("bodies:");
for (const b of d.final) {
  const cx = Math.round(b.x), cy = Math.round(b.y);
  console.log("  x="+b.x.toFixed(1)+" y="+b.y.toFixed(1)+" R="+b.R.toFixed(2)+
    " crack="+b.crack.toFixed(2)+" splitR="+b.splitR.toFixed(2)+
    " localC="+d.cfield[cy][cx].toFixed(3)+" S="+(d.cfield[cy][cx]/d.meta.ceq).toFixed(2));
}
// radial profile around first body
const b0 = d.final[0];
const cx = Math.round(b0.x), cy = Math.round(b0.y);
console.log("\nradial profile from body 0:");
for (let r=0;r<=20;r+=2){
  let s=0,n=0;
  for(let a=0;a<32;a++){
    const x=Math.round(cx+r*Math.cos(a*Math.PI/16)), y=Math.round(cy+r*Math.sin(a*Math.PI/16));
    if(x<0||y<0||x>=N||y>=N) continue; s+=d.cfield[y][x]; n++;
  }
  console.log("  r="+String(r).padStart(2)+"  c="+(s/n).toFixed(3)+"  S="+(s/n/d.meta.ceq).toFixed(1));
}
console.log("\nsources:", JSON.stringify(d.meta.sources), " ksrc="+d.meta.ksrc, " kg="+d.meta.kg, " kleak="+d.meta.kleak);
