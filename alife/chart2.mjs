import { Canvas, encodePNG } from './png.mjs';
import { writeFileSync, readFileSync } from 'node:fs';

const frames = JSON.parse(readFileSync('frames.json', 'utf8'));
const INK = [30,30,34], MUT = [130,130,136], WHITE=[255,255,255];

const S = 300, GAP = 26, PADL = 60, PADT = 96;
const W = PADL*2 + S*4 + GAP*3, H = PADT + S + 90;
const cv = new Canvas(W, H, [252,252,250]);

cv.text(PADL, 24, 'SILICON POND  //  SPACE, NOT FITNESS, SPLITS THE POPULATION', INK, 2);
cv.text(PADL, 46, 'EACH DOT IS ONE COMPARTMENT.  RED = A-SPECIALIST (ALPHA_A HIGH), BLUE = B-SPECIALIST.', MUT, 1);
cv.text(PADL, 60, 'BACKGROUND TINT: LEFT HALF RESOURCE A, RIGHT HALF RESOURCE B.  L=128, SEED=21.', MUT, 1);

function lerp(a,b,t){ return a + (b-a)*t; }

frames.forEach((f, idx) => {
  const x0 = PADL + idx*(S+GAP), y0 = PADT;
  // background: blend of resource fields
  const D = 64;
  for (let y = 0; y < S; y++) for (let x = 0; x < S; x++) {
    const gx = Math.min(D-1, Math.floor(x / S * D));
    const gy = Math.min(D-1, Math.floor(y / S * D));
    const i = gy*D + gx;
    const ca = f.cA[i] || 0, cb = f.cB[i] || 0;
    const tot = ca + cb;
    const inten = Math.min(1, tot / 0.30);
    const fa = tot > 1e-9 ? ca/tot : 0.5;
    // resource A -> warm pink, resource B -> cool blue
    const r = lerp(255, 240, inten) - inten*10*(1-fa);
    const g = lerp(255, 232, inten);
    const b = lerp(255, 240, inten) + inten*10*fa;
    cv.set(x0+x, y0+y, [Math.round(r), Math.round(g), Math.round(b)]);
  }
  for (let i = 0; i <= S; i++) { cv.set(x0+i, y0, [210,210,206]); cv.set(x0+i, y0+S, [210,210,206]); cv.set(x0, y0+i, [210,210,206]); cv.set(x0+S, y0+i, [210,210,206]); }
  // organisms
  for (const o of f.orgs) {
    const px = x0 + Math.round(o[0]*S), py = y0 + Math.round(o[1]*S);
    const t = Math.max(0, Math.min(1, (o[2] - o[3]) * 2 + 0.5));
    const c = [Math.round(lerp(60, 215, t)), Math.round(lerp(90, 60, Math.abs(t-0.5)*2)), Math.round(lerp(200, 60, t))];
    cv.set(px, py, c);
    cv.set(px+1, py, c); cv.set(px, py+1, c);
  }
  cv.text(x0, y0 - 20, 'T=' + f.tick, INK, 2);
  cv.text(x0, y0 + S + 8, 'N=' + f.orgs.length, MUT, 1);
});

// legend
const ly = PADT + S + 34;
cv.text(PADL, ly, 'RED = HIGH ALPHA_A   BLUE = HIGH ALPHA_B   GREY = GENERALIST', MUT, 1);
cv.text(PADL, ly + 16, 'THE TWO LOBES NEVER MIX: EACH SIDE BREEDS ITS OWN SPECIALIST.', MUT, 1);

writeFileSync('fig2.png', encodePNG(W, H, Buffer.from(cv.px.buffer)));
console.log('fig2.png written', W, H);