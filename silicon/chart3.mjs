import { Canvas, encodePNG } from '../alife/png.mjs';
import { writeFileSync, readFileSync } from 'node:fs';

const d = JSON.parse(readFileSync('sidata.json', 'utf8'));
const sel = JSON.parse(readFileSync('selsil.json', 'utf8'));

const W = 1020, H = 780;
const cv = new Canvas(W, H, [250, 250, 248]);
const INK = [26, 26, 30], GRID = [226, 226, 223], MUT = [128, 128, 134];
const RED = [206, 58, 54], BLUE = [40, 96, 190], GREEN = [26, 138, 88], ORANGE = [222, 138, 30];

function panel(x, y, w, h, title, sub) {
  cv.rect(x, y, w, h, [255, 255, 255]);
  cv.hline(x, x + w - 1, y, GRID);
  cv.hline(x, x + w - 1, y + h - 1, GRID);
  cv.vline(x, y, y + h - 1, GRID);
  cv.vline(x + w - 1, y, y + h - 1, GRID);
  cv.text(x, y - 44, title, INK, 2);
  if (sub) cv.text(x, y - 22, sub, MUT, 1);
  return { x, y, w, h };
}
function ax(p, xs, ys) {
  const x0 = p.x + 52, x1 = p.x + p.w - 16;
  const y0 = p.y + 22, y1 = p.y + p.h - 34;
  return {
    X: v => x0 + (x1 - x0) * (v - xs[0]) / (xs[1] - xs[0]),
    Y: v => y1 - (y1 - y0) * (v - ys[0]) / (ys[1] - ys[0]),
    x0, x1, y0, y1,
  };
}
function frame(a, ys, fmt, xfmt) {
  for (let k = 0; k <= 4; k++) {
    const v = ys[0] + (ys[1] - ys[0]) * k / 4;
    const yy = Math.round(a.Y(v));
    for (let x = a.x0; x <= a.x1; x += 3) cv.set(x, yy, GRID);
    cv.text(a.x0 - 44, yy - 3, fmt(v), MUT, 1);
  }
  cv.hline(a.x0, a.x1, a.y1, INK);
  cv.vline(a.x0, a.y0, a.y1, INK);
  if (xfmt) for (let k = 0; k <= 4; k++) {
    const v = xfmt.min + (xfmt.max - xfmt.min) * k / 4;
    const xx = Math.round(a.X(v));
    cv.text(xx - 8, a.y1 + 8, xfmt.fmt(v), MUT, 1);
  }
}
function series(a, pts, color, width = 2) {
  for (let i = 1; i < pts.length; i++) {
    const [px, py] = pts[i - 1], [qx, qy] = pts[i];
    for (let w = 0; w < width; w++)
      cv.line(Math.round(a.X(px)), Math.round(a.Y(py)) + w, Math.round(a.X(qx)), Math.round(a.Y(qy)) + w, color);
  }
}
function dot(a, x, y, c, r = 2) {
  const X = Math.round(a.X(x)), Y = Math.round(a.Y(y));
  for (let dy = -r; dy <= r; dy++) for (let dx = -r; dx <= r; dx++)
    if (dx * dx + dy * dy <= r * r) cv.set(X + dx, Y + dy, c);
}

// ---------- 1. population ----------
const p1 = panel(60, 132, 440, 240, '1. POPULATION', 'ONE NUCLEATION EVENT, THEN DIVISION');
{
  const h = d.hist;
  const tmax = h[h.length - 1].t;
  const nmax = Math.max(...h.map(r => r.n)) * 1.15;
  const a = ax(p1, [0, tmax], [0, nmax]);
  frame(a, [0, nmax], v => Math.round(v).toString(), { min: 0, max: tmax, fmt: v => (v / 1000).toFixed(0) + 'K' });
  series(a, h.map(r => [r.t, r.n]), GREEN, 2);
  // mark the nucleation
  const tn = 3000;
  cv.vline(Math.round(a.X(tn)), a.y0, a.y1, [255, 170, 170]);
  cv.text(Math.round(a.X(tn)) + 5, a.y0 + 4, 'NUCLEATION', RED, 1);
  cv.text(a.x0 + 6, a.y0 + 4, 'N', GREEN, 1);
  const last = h[h.length - 1];
  cv.text(a.x1 - 96, a.y0 + 4, 'N=' + last.n, GREEN, 2);
  cv.text(a.x0 + 6, a.y0 + 20, 'MAXGEN=' + last.maxGen, MUT, 1);
}

// ---------- 2. nucleation barrier ----------
const p2 = panel(560, 132, 400, 240, '2. COST OF THE FIRST BOUNDARY', 'dG*/kT, LOG SCALE');
{
  const Ss = [1.5, 2, 5, 10, 30, 100, 1000];
  const kB = 1.380649e-23;
  const fTheta = deg => { const c = Math.cos(deg * Math.PI / 180); return (2 + c) * (1 - c) ** 2 / 4; };
  const bar = (g, O, T, S, f = 1) => {
    const kt = kB * T;
    return (16 * Math.PI * g ** 3 * O ** 2 / (3 * kt ** 2 * Math.log(S) ** 2)) * f / kt;
  };
  const a = ax(p2, [Math.log10(1.5), 3], [-1, 5]);
  frame(a, [-1, 5], v => '1E' + Math.round(v).toString(), { min: Math.log10(1.5), max: 3, fmt: v => { const S = 10 ** v; return S >= 100 ? Math.round(S).toString() : S.toFixed(1); } });
  const line = (g, O, T, f, col) => series(a, Ss.map(S => [Math.log10(S), Math.log10(Math.max(0.1, bar(g, O, T, S, f)))]), col, 2);
  line(0.80, 2.00e-29, 1687, 1, RED);                 // Si homogeneous
  line(0.80, 2.00e-29, 1687, fTheta(30), GREEN);      // Si on template
  line(0.70, 1.18e-29, 298, 1, BLUE);                 // Ga homogeneous
  const y60 = Math.round(a.Y(Math.log10(60)));
  for (let x = a.x0; x <= a.x1; x += 5) cv.set(x, y60, [150, 150, 160]);
  cv.text(a.x0 + 4, y60 - 10, '60 KT = NEVER', MUT, 1);
  cv.text(a.x1 - 116, a.y0 + 4, 'SI BULK', RED, 1);
  cv.text(a.x1 - 116, a.y0 + 16, 'SI ON MINERAL', GREEN, 1);
  cv.text(a.x1 - 116, a.y0 + 28, 'GA BULK', BLUE, 1);
  cv.text(a.x0 + 6, a.y1 - 18, 'X: SUPERSATURATION S', MUT, 1);
}

// ---------- 3. skin trait ----------
const p3 = panel(60, 466, 440, 240, '3. DOES THE SKIN TRAIT MOVE?', 'MEAN CRACK THRESHOLD, 40K TICKS');
{
  const a = ax(p3, [0, 40000], [0.20, 0.70]);
  frame(a, [0.20, 0.70], v => v.toFixed(2), { min: 0, max: 40000, fmt: v => (v / 1000).toFixed(0) + 'K' });
  const R = sel['RICH  S=6.0'], P = sel['POOR  S=1.6'], N = sel.NEUTRAL;
  series(a, R.map(r => [r.t, r.mc]), ORANGE, 2);
  series(a, P.map(r => [r.t, r.mc]), BLUE, 2);
  series(a, N.map(r => [r.t, r.mc]), [150, 150, 156], 2);
  cv.text(a.x1 - 150, a.y0 + 4, 'RICH S=6', ORANGE, 1);
  cv.text(a.x1 - 150, a.y0 + 16, 'POOR S=1.6', BLUE, 1);
  cv.text(a.x1 - 150, a.y0 + 28, 'NEUTRAL CTRL', [120, 120, 126], 1);
  cv.text(a.x0 + 6, a.y0 + 4, 'RICH AND POOR FALL TOGETHER:', MUT, 1);
  cv.text(a.x0 + 6, a.y0 + 16, 'SELECTION IS REAL BUT ONE-WAY.', RED, 1);
}

// ---------- 4. spatial snapshot ----------
const p4 = panel(560, 466, 400, 240, '4. THE WORLD AT T=30000', 'SKIN-COATED LIQUID METAL BODIES');
{
  const snap = d.snaps[d.snaps.length - 1];
  const N = snap.cf.length;
  const side = Math.min(p4.w - 32, p4.h - 44);
  const ox = p4.x + 16, oy = p4.y + 8;
  for (let y = 0; y < side; y++) for (let x = 0; x < side; x++) {
    const gx = Math.min(N - 1, Math.floor(x / side * N));
    const gy = Math.min(N - 1, Math.floor(y / side * N));
    const v = Math.min(1, snap.cf[gy][gx] / 1.6);
    const r = Math.round(238 - 40 * v), g = Math.round(240 - 26 * v), b = Math.round(236 - 10 * v);
    cv.set(ox + x, oy + y, [r, g, b]);
  }
  for (const b of snap.bodies) {
    const bx = ox + (b.x / N) * side, by = oy + (b.y / N) * side;
    const br = Math.max(2, (b.R / N) * side);
    const t = Math.min(1, Math.max(0, b.crack));
    const col = [Math.round(40 + 200 * t), Math.round(70 + 30 * (1 - Math.abs(t - 0.5) * 2)), Math.round(200 - 160 * t)];
    for (let dy = -br; dy <= br; dy++) for (let dx = -br; dx <= br; dx++)
      if (dx * dx + dy * dy <= br * br) cv.set(Math.round(bx + dx), Math.round(by + dy), col);
  }
  cv.rect(ox, oy + side + 4, 372, 12, [255, 255, 255]);
  cv.text(ox + 2, oy + side + 7, 'RED = TORN SKIN (FEEDS)    BLUE = INTACT (RETAINS)', MUT, 1);
}

cv.text(60, 30, 'SILICON WORLD  //  A BODY IS A LIQUID-METAL DROP WITH A SKIN IT GROWS ITSELF', INK, 2);
cv.text(60, 52, 'NO FITNESS FUNCTION, NO SCRIPTED LIFECYCLE.  SKIN SELF-LIMITS AT 2.02 NM (CABRERA-MOTT, DEFECT HOPPING)', MUT, 1);
cv.text(60, 68, 'GENOME 32 BITS: 16 -> CRACK THRESHOLD, 16 -> DIVISION SIZE.  MUTATION 0.002/BIT PER DIVISION.', MUT, 1);
cv.text(60, 730, 'THE FIRST BODY APPEARS AT T=3000 ON A MINERAL PATCH.  REMOVE THE PATCH AND NOTHING EVER APPEARS (0 BODIES IN 30000 TICKS).', MUT, 1);
cv.text(60, 746, 'THAT IS THE 0->1: NOT A RARE ACCIDENT BUT A SURFACE THAT PAYS MOST OF THE BOUNDARY COST.', MUT, 1);
cv.text(60, 762, 'PANEL 3 IS THE HONEST PART: SELECTION IS REAL BUT ONE-DIRECTIONAL.  THIS MODEL DOES NOT YET PRODUCE A TRADE-OFF.', RED, 1);

writeFileSync('fig3.png', encodePNG(W, H, Buffer.from(cv.px.buffer)));
console.log('fig3.png written');