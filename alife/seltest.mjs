// decisive test: does selection on affinity work AT ALL?
// one resource, uniform supply, start with a spread of alpha values.
import { createWorld } from './pond2.mjs';
const w = createWorld({ L: 64, n0: 400, seed: 3, c0: 1.0 });
// override source: only A everywhere
const L = w.o.L;
for (let y=0;y<L;y++) for (let x=0;x<L;x++) { w.cA[y*L+x] = 1.0; w.cB[y*L+x] = 0.0; }
w.seed(400);
// re-seed genomes with a spread of alphaA
const rand = (() => { let s=99; return () => { s^=s<<13; s>>>=0; s^=s>>>17; s^=s<<5; s>>>=0; return s/4294967296; }; })();
for (const p of w.comps) {
  const target = rand(); // desired alphaA
  for (let i=0;i<16;i++) p.g[i] = rand() < target ? 1 : 0;
  for (let i=16;i<32;i++) p.g[i] = 0; // no B affinity
}
for (let i=0;i<=8000;i++){
  w.step();
  if (i%1000===0){
    const s = w.stats();
    console.log('t='+s.t.toFixed(0).padStart(4)+' n='+String(s.n).padStart(5)+
      ' aA='+s.meanAlphaA.toFixed(4)+' aB='+s.meanAlphaB.toFixed(4)+
      ' varA='+s.varAlphaA.toFixed(5)+' b='+s.births+' d='+s.deaths);
  }
}
