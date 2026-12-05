import { createWorld } from './pond2.mjs';
const w = createWorld({ L: 128, n0: 400, seed: 21, ksrc: 0.15, maint: 0.02 });
w.seed(400);
for (let i = 0; i < 2000; i++) w.step();
const s = w.stats();
console.log('verify t=100 n=' + s.n + ' aA=' + s.meanAlphaA.toFixed(3) + ' aB=' + s.meanAlphaB.toFixed(3) + ' cA=' + s.meanCA.toFixed(3) + ' cB=' + s.meanCB.toFixed(3));
const L = w.o.L;
let nL=0,nR=0,aL=0,bL=0,aR=0,bR=0;
for (const p of w.comps) { const [al,be]=w.aff(p.g); if(p.x<L*0.35){nL++;aL+=al;bL+=be;} else if(p.x>L*0.65){nR++;aR+=al;bR+=be;} }
console.log('left n=' + nL + ' aA=' + (aL/nL).toFixed(3) + ' aB=' + (bL/nL).toFixed(3));
console.log('right n=' + nR + ' aA=' + (aR/nR).toFixed(3) + ' aB=' + (bR/nR).toFixed(3));
