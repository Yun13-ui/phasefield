import { createWorld } from './pond2.mjs';
import { writeFileSync } from 'node:fs';
const w = createWorld({ L: 128, n0: 400, seed: 21, ksrc: 0.15, maint: 0.02 });
w.seed(400);
const L = w.o.L;
const rec = [];
for (let i = 0; i <= 40000; i++) {
  w.step();
  if (i % 1000 === 0) {
    const s = w.stats();
    let nL=0,nR=0,aL=0,bL=0,aR=0,bR=0,histL=[],histR=[];
    for (const p of w.comps) {
      const [al,be] = w.aff(p.g);
      if (p.x < L*0.35) { nL++; aL+=al; bL+=be; histL.push(al); }
      else if (p.x > L*0.65) { nR++; aR+=al; bR+=be; histR.push(al); }
    }
    rec.push({t:+s.t.toFixed(0), n:s.n, aA:+s.meanAlphaA.toFixed(4), aB:+s.meanAlphaB.toFixed(4),
      cA:+s.meanCA.toFixed(4), cB:+s.meanCB.toFixed(4), nL, nR,
      leftA: nL?+(aL/nL).toFixed(4):0, leftB: nL?+(bL/nL).toFixed(4):0,
      rightA: nR?+(aR/nR).toFixed(4):0, rightB: nR?+(bR/nR).toFixed(4):0,
      histL: histL.filter((_,k)=>k%7===0).map(v=>+v.toFixed(2)),
      histR: histR.filter((_,k)=>k%7===0).map(v=>+v.toFixed(2))});
    console.log(JSON.stringify(rec[rec.length-1]));
  }
}
writeFileSync('data3.json', JSON.stringify(rec));
console.log('DONE');
