import { Canvas, encodePNG } from './png.mjs';
import { writeFileSync, readFileSync } from 'node:fs';

const d = JSON.parse(readFileSync('data3.json', 'utf8'));

const W = 1000, H = 760;
const cv = new Canvas(W, H, [252, 252, 250]);
const INK = [30, 30, 34], GRID = [225, 225, 222], MUT = [130, 130, 136];
const A_C = [214, 62, 62], B_C = [44, 96, 200], N_C = [30, 140, 90];

function panel(x, y, w, h, title, xlab, ylab) {
  cv.rect(x, y, w, h, [255, 255, 255]);
  for (let i = x; i < x + w; i++) { cv.set(i, y, GRID); cv.set(i, y + h - 1, GRID); }
  for (let j = y; j < y + h; j++) { cv.set(x, j, GRID); cv.set(x + w - 1, j, GRID); }
  cv.text(x, y - 22, title, INK, 2);
  cv.text(x + w - cv.textWidth(xlab, 1), y + h + 8, xlab, MUT, 1);
  cv.text(x, y + 6, ylab, MUT, 1);
  return { x, y, w, h };
}

function axes(p, xs, ys, pad) {
  const x0 = p.x + 46, x1 = p.x + p.w - 14;
  const y0 = p.y + 18, y1 = p.y + p.h - 26;
  return {
    X: v => x0 + (x1 - x0) * (v - xs[0]) / (xs[1] - xs[0]),
    Y: v => y1 - (y1 - y0) * (v - ys[0]) / (ys[1] - ys[0]),
    x0, x1, y0, y1,
  };
}

function drawAxes(a, ys, fmt) {
  for (let k = 0; k <= 4; k++) {
    const v = ys[0] + (ys[1] - ys[0]) * k / 4;
    const yy = Math.round(a.Y(v));
    for (let x = a.x0; x <= a.x1; x += 3) cv.set(x, yy, GRID);
    cv.text(a.x0 - 40, yy - 3, fmt(v), MUT, 1);
  }
  for (let x = a.x0; x <= a.x1; x++) cv.set(x, a.y1, INK);
  for (let y = a.y0; y <= a.y1; y++) cv.set(a.x0, y, INK);
}

function series(a, pts, color, width = 2) {
  for (let i = 1; i < pts.length; i++) {
    const [px, py] = pts[i-1], [qx, qy] = pts[i];
    for (let w = 0; w < width; w++) cv.line(Math.round(a.X(px)), Math.round(a.Y(py)) + w, Math.round(a.X(qx)), Math.round(a.Y(qy)) + w, color);
  }
}

// ---- panel 1: population ----
const ts = [0, 2000];
const p1 = panel(60, 100, 420, 240, '1. POPULATION', 'TIME', 'N');
{
  const nmax = Math.max(...d.map(r => r.n)) * 1.1;
  const a = axes(p1, ts, [0, nmax]);
  drawAxes(a, [0, nmax], v => Math.round(v).toString());
  series(a, d.map(r => [r.t, r.n]), N_C, 2);
  const last = d[d.length-1];
  cv.text(a.x1 - 150, a.y0 + 4, 'N=' + last.n, N_C, 2);
}

// ---- panel 2: global affinity ----
const p2 = panel(560, 100, 400, 240, '2. GLOBAL AFFINITY', 'TIME', 'ALPHA');
{
  const a = axes(p2, ts, [0.3, 0.65]);
  drawAxes(a, [0.3, 0.65], v => v.toFixed(2));
  series(a, d.map(r => [r.t, r.aA]), A_C, 2);
  series(a, d.map(r => [r.t, r.aB]), B_C, 2);
  cv.text(a.x1 - 120, a.y0 + 4, 'A', A_C, 2);
  cv.text(a.x1 - 120, a.y0 + 22, 'B', B_C, 2);
}

// ---- panel 3: spatial split ----
const p3 = panel(60, 420, 420, 240, '3. LEFT VS RIGHT', 'TIME', 'ALPHA');
{
  const a = axes(p3, ts, [0.28, 0.65]);
  drawAxes(a, [0.28, 0.65], v => v.toFixed(2));
  series(a, d.map(r => [r.t, r.leftA]), A_C, 2);
  series(a, d.map(r => [r.t, r.leftB]), [240, 160, 160], 1);
  series(a, d.map(r => [r.t, r.rightB]), B_C, 2);
  series(a, d.map(r => [r.t, r.rightA]), [150, 180, 235], 1);
  const last = d[d.length-1];
  cv.text(a.x1 - 190, a.y0 + 4, 'L.A=' + last.leftA.toFixed(2), A_C, 2);
  cv.text(a.x1 - 190, a.y0 + 22, 'R.B=' + last.rightB.toFixed(2), B_C, 2);
}

// ---- panel 4: histogram ----
const p4 = panel(560, 420, 400, 240, '4. DISTRIBUTION', 'ALPHA_A', 'COUNT');
{
  const bins = 10;
  const hl = new Array(bins).fill(0), hr = new Array(bins).fill(0);
  const last = d[d.length-1];
  for (const v of last.histL) hl[Math.min(bins-1, Math.floor(v*bins))]++;
  for (const v of last.histR) hr[Math.min(bins-1, Math.floor(v*bins))]++;
  const mx = Math.max(...hl, ...hr) * 1.15;
  const a = axes(p4, [0, 1], [0, mx]);
  drawAxes(a, [0, mx], v => Math.round(v).toString());
  const bw = (a.x1 - a.x0) / bins;
  for (let i = 0; i < bins; i++) {
    const x = Math.round(a.x0 + i*bw) + 1;
    const w = Math.max(2, Math.round(bw) - 2);
    const half = Math.max(1, Math.floor(w/2));
    const yl = Math.round(a.Y(hl[i]));
    cv.rect(x, yl, half, a.y1 - yl, [224, 120, 120]);
    const yr = Math.round(a.Y(hr[i]));
    cv.rect(x + half, yr, w - half, a.y1 - yr, [110, 150, 220]);
  }
  // bin labels
  for (let i = 0; i <= bins; i += 2) {
    const x = Math.round(a.x0 + i*bw);
    cv.text(x - 5, a.y1 + 6, (i/bins).toFixed(1), MUT, 1);
  }
  cv.text(a.x0 + 6, a.y0 + 4, 'LEFT', [200, 90, 90], 1);
  cv.text(a.x0 + 46, a.y0 + 4, 'RIGHT', [80, 120, 200], 1);
  cv.text(a.x0 + 6, a.y0 + 18, 'TWO PEAKS = TWO SPECIES', MUT, 1);
}

cv.text(60, 24, 'SILICON POND  //  SPECIATION IN A RESOURCE GRADIENT', INK, 2);
cv.text(60, 44, 'L=128  N0=400  SEED=21  T=2000  NO FITNESS FUNCTION', MUT, 1);
cv.text(60, 690, 'TWO RESOURCES: A SOURCED AT X=0.15L, B AT X=0.85L.  GENOME 32 BITS, 16 -> ALPHA_A, 16 -> ALPHA_B.', MUT, 1);
cv.text(60, 706, 'MAINTENANCE COST IS PROPORTIONAL TO ALPHA_A+ALPHA_B, SO A GENERALIST PAYS FOR BOTH TRANSPORTERS.', MUT, 1);
cv.text(60, 722, 'NOTHING MAXIMIZES ANYTHING: COMPARTMENTS GROW, SPLIT, AND DIE.  THE GRADIENT DOES THE REST.', MUT, 1);

writeFileSync('fig1.png', encodePNG(W, H, Buffer.from(cv.px.buffer)));
console.log('fig1.png written');