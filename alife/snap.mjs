import { createWorld } from './pond2.mjs';
import { writeFileSync } from 'node:fs';

const L = 128;
const w = createWorld({ L, n0: 400, seed: 21, ksrc: 0.15, maint: 0.02 });
w.seed(400);

const marks = [0, 4000, 16000, 40000];
const frames = [];
for (let i = 0; i <= 40000; i++) {
  if (marks.includes(i)) {
    // downsample resource fields to 64x64 for a compact frame
    const D = 64, step = L / D;
    const cA = new Array(D*D), cB = new Array(D*D);
    for (let y = 0; y < D; y++) for (let x = 0; x < D; x++) {
      let sa = 0, sb = 0, cnt = 0;
      for (let j = 0; j < step; j++) for (let k = 0; k < step; k++) {
        const ii = (y*step+j)*L + (x*step+k);
        sa += w.cA[ii]; sb += w.cB[ii]; cnt++;
      }
      cA[y*D+x] = +(sa/cnt).toFixed(3); cB[y*D+x] = +(sb/cnt).toFixed(3);
    }
    const orgs = w.comps.map(p => {
      const [al, be] = w.aff(p.g);
      return [+(p.x/L).toFixed(4), +(p.y/L).toFixed(4), +al.toFixed(2), +be.toFixed(2)];
    });
    frames.push({ tick: i, cA, cB, orgs });
    console.log('frame', i, 'orgs', orgs.length);
  }
  w.step();
}
writeFileSync('frames.json', JSON.stringify(frames));
console.log('done');