// chart4.mjs -- who pays for the skin?  the answer to "just give it electricity".
import { Canvas, encodePNG } from '../alife/png.mjs';
import { writeFileSync, readFileSync } from 'node:fs';

const d = JSON.parse(readFileSync('selpower.json', 'utf8'));
const W = 1020, H = 760;
const cv = new Canvas(W, H, [250, 250, 248]);
const INK = [26, 26, 30], GRID = [228, 228, 224], MUT = [132, 132, 138];
const RED = [200, 52, 48], BLUE = [40, 96, 190], GREEN = [26, 138, 88], ORANGE = [222, 138, 30];

function panel(x, y, w, h, title, sub) {
  cv.rect(x, y, w, h, [255, 255, 255]);
  cv.hline(x, x + w - 1, y, GRID); cv.hline(x, x + w - 1, y + h - 1, GRID);
  cv.vline(x, y, y + h - 1, GRID); cv.vline(x + w - 1, y, y + h - 1, GRID);
  cv.text(x, y - 42, title, INK, 2);
  if (sub) cv.text(x, y - 20, sub, MUT, 1);
  return { x, y, w, h };
}
function ax(p, xs, ys) {
  const x0 = p.x + 58, x1 = p.x + p.w - 18;
  const y0 = p.y + 24, y1 = p.y + p.h - 40;
  return { X: v => x0 + (x1 - x0) * (v - xs[0]) / (xs[1] - xs[0]),
           Y: v => y1 - (y1 - y0) * (v - ys[0]) / (ys[1] - ys[0]), x0, x1, y0, y1 };
}
function frame(a, ys, fmt, xfmt) {
  for (let k = 0; k <= 4; k++) {
    const v = ys[0] + (ys[1] - ys[0]) * k / 4, yy = Math.round(a.Y(v));
    for (let x = a.x0; x <= a.x1; x += 3) cv.set(x, yy, GRID);
    cv.text(a.x0 - 48, yy - 3, fmt(v), MUT, 1);
  }
  cv.hline(a.x0, a.x1, a.y1, INK); cv.vline(a.x0, a.y0, a.y1, INK);
  if (xfmt) for (let k = 0; k <= 4; k++) {
    const v = xfmt.min + (xfmt.max - xfmt.min) * k / 4, xx = Math.round(a.X(v));
    cv.text(xx - 8, a.y1 + 10, xfmt.fmt(v), MUT, 1);
  }
}
function series(a, pts, color, width = 2) {
  for (let i = 1; i < pts.length; i++) {
    const [px, py] = pts[i - 1], [qx, qy] = pts[i];
    for (let w = 0; w < width; w++)
      cv.line(Math.round(a.X(px)), Math.round(a.Y(py)) + w, Math.round(a.X(qx)), Math.round(a.Y(qy)) + w, color);
  }
}
function legend(x, y, items) {
  cv.rect(x - 8, y - 10, 196, items.length * 18 + 14, [255, 255, 255]);
  items.forEach(([c, label, wid], i) => {
    cv.rect(x, y + i * 18, 16, wid === 1 ? 1 : 3, c);
    cv.text(x + 24, y + i * 18 - 3, label, INK, 1);
  });
}
function caption(p, s) { cv.text(p.x + 2, p.y + p.h + 10, s, MUT, 1); }

const arms = Object.entries(d.out);
const g = (env, pw) => arms.find(([k]) => k.includes(env) && k.includes(pw))[1];
const RICH_U = g('RICH', 'unpowered'), POOR_U = g('POOR', 'unpowered');
const RICH_P = g('RICH', 'POWERED'), POOR_P = g('POOR', 'POWERED');
const tmax = RICH_U.hist[RICH_U.hist.length - 1].t;
const XF = { min: 0, max: tmax, fmt: v => (v / 1000).toFixed(0) + 'K' };

// ---------- 1. variance of the crack trait ----------
const p1 = panel(56, 170, 452, 240, '1. IS THE TRAIT STILL SELECTED?',
  'VARIANCE SHRINKS ONLY IF SOMETHING IS PAYING FOR IT');
{
  const vmax = 0.075;
  const a = ax(p1, [0, tmax], [0, vmax]);
  frame(a, [0, vmax], v => v.toFixed(3), XF);
  series(a, RICH_U.hist.map(r => [r.t, r.vc]), RED, 3);
  series(a, POOR_U.hist.map(r => [r.t, r.vc]), ORANGE, 3);
  series(a, RICH_P.hist.map(r => [r.t, r.vc]), BLUE, 1);
  series(a, POOR_P.hist.map(r => [r.t, r.vc]), GREEN, 1);
  legend(p1.x + 256, p1.y + 28, [[RED, 'RICH  no power', 3], [ORANGE, 'POOR  no power', 3],
                                  [BLUE, 'RICH  POWERED', 1], [GREEN, 'POOR  POWERED', 1]]);
  caption(p1, 'no power: 0.047 -> 0.003   powered: stays 0.036-0.062');
}

// ---------- 2. mean crack ----------
const p2 = panel(548, 170, 452, 240, '2. WHERE DOES IT SETTLE?',
  'NO POWER CONVERGES. POWER WANDERS.');
{
  const a = ax(p2, [0, tmax], [0, 1.0]);
  frame(a, [0, 1.0], v => v.toFixed(1), XF);
  series(a, RICH_U.hist.map(r => [r.t, r.mc]), RED, 3);
  series(a, POOR_U.hist.map(r => [r.t, r.mc]), ORANGE, 3);
  series(a, RICH_P.hist.map(r => [r.t, r.mc]), BLUE, 1);
  series(a, POOR_P.hist.map(r => [r.t, r.mc]), GREEN, 1);
  caption(p2, 'no power: 0.64 -> 0.28   powered: drifts 0.58-0.71');
}

// ---------- 3. the surviving pressure ----------
const p3 = panel(56, 512, 452, 180, '3. THE ONE PRESSURE THAT SURVIVES',
  'SMALLER = FASTER. THAT IS NOT LIFE, IT IS A RACE.');
{
  const a = ax(p3, [0, tmax], [1.8, 4.2]);
  frame(a, [1.8, 4.2], v => v.toFixed(1), XF);
  series(a, RICH_U.hist.map(r => [r.t, r.ms]), RED, 3);
  series(a, RICH_P.hist.map(r => [r.t, r.ms]), BLUE, 1);
  caption(p3, 'both arms crash to the floor 4.04 -> 2.02. power does not change this.');
}

// ---------- 4. the ledger ----------
const p4 = panel(548, 512, 452, 180, '4. WHAT THE ELECTRICITY COSTS',
  'THE BILL IS NOT IN JOULES');
{
  const rows = [
    ['energy', '70 nW per body', 'one coin cell = 1091 yr', GREEN],
    ['storage', '125 kB per genome', '1e12 bit/mm3 of NAND', GREEN],
    ['skin trait', 'under selection', 'NEUTRAL: drifts', RED],
    ['the optimum', 'rich != poor', 'one optimum for all', RED],
    ['generation time', 'selected', 'still selected (a race)', ORANGE],
  ];
  cv.text(p4.x + 16, p4.y + 22, 'ITEM', MUT, 1);
  cv.text(p4.x + 148, p4.y + 22, 'WITHOUT POWER', MUT, 1);
  cv.text(p4.x + 292, p4.y + 22, 'WITH POWER', MUT, 1);
  rows.forEach(([k, a1, b1, c], i) => {
    const y = p4.y + 44 + i * 22;
    cv.text(p4.x + 16, y, k, INK, 1);
    cv.text(p4.x + 148, y, a1, MUT, 1);
    cv.text(p4.x + 292, y, b1, c, 1);
  });
}

cv.text(56, 42, 'WHO PAYS FOR THE SKIN?', INK, 3);
cv.text(56, 80, 'The user said: humans can supply the energy, and storage is already solved.', MUT, 1);
cv.text(56, 98, 'Both are true. Neither is where the difficulty is. This figure measures what power actually costs.', MUT, 1);

cv.save('fig4.png');
console.log('wrote fig4.png');