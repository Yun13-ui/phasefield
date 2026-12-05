// chart5.mjs -- the semiconductor world, in one figure.
import { Canvas } from '../alife/png.mjs';


const W = 1060, H = 800;
const c = new Canvas(W, H);
c.clear([16, 18, 24]);

const P = { x0: 74, y0: 172, w: 420, h: 248 };
const P2 = { x0: 570, y0: 172, w: 420, h: 248 };
const P3 = { x0: 74, y0: 500, w: 420, h: 248 };
const P4 = { x0: 570, y0: 500, w: 420, h: 248 };

function panel(p, title, sub) {
  c.rect(p.x0, p.y0, p.w, p.h, [24, 27, 35]);
  for (let i = 0; i < p.w; i++) { c.set(p.x0 + i, p.y0, [64, 70, 86]); c.set(p.x0 + i, p.y0 + p.h, [64, 70, 86]); }
  for (let i = 0; i < p.h; i++) { c.set(p.x0, p.y0 + i, [64, 70, 86]); c.set(p.x0 + p.w, p.y0 + i, [64, 70, 86]); }
  c.text(p.x0, p.y0 - 42, title, [236, 240, 250], 2);
  c.text(p.x0, p.y0 - 20, sub, [130, 140, 165], 1);
}

c.text(28, 22, 'A SEMICONDUCTOR WORLD', [240, 244, 252], 3);
c.text(28, 50, 'what the shared power bus selects for', [180, 190, 215], 2);
c.text(28, 84, 'filaments on a resistive plane. 1 V at the contact, droop with distance. genome = 32-bit register. mu = exp(-Eb/kT).', [136, 146, 172], 1);

// ---- data ----
const vs = [
  { V: 0.55, seeds: [0.8917, 0.8794, 0.8867], vars: [0.00007, 0.00015, 0.00007], n: [10, 6, 8] },
  { V: 0.65, seeds: [0.3495, 0.3527, 0.3412], vars: [0.05014, 0.04616, 0.04571], n: [75, 49, 70] },
  { V: 0.80, seeds: [0.2026, 0.2086, 0.1959], vars: [0.00156, 0.00200, 0.00265], n: [900, 900, 900] },
  { V: 1.00, seeds: [0.1596, 0.1643, 0.1395], vars: [0.00502, 0.00335, 0.00251], n: [900, 900, 900] },
];
const neu = [0.05899, 0.06997, 0.05965];
const V0init = 0.06128;

// ---------- PANEL 1: Vth vs supply ----------
panel(P, '1. THRESHOLD TRACKS THE SUPPLY', 'sag the bus, the optimum moves up. 3 seeds.');
const gx = (v) => P.x0 + 56 + (v - 0.50) / 0.55 * (P.w - 92);
const gy = (v) => P.y0 + P.h - 34 - v / 1.0 * (P.h - 62);
for (let v = 0; v <= 1.0; v += 0.2) {
  c.hline(P.x0 + 52, P.x0 + P.w - 8, gy(v), [44, 48, 60]);
  c.text(P.x0 + 20, gy(v) - 4, v.toFixed(1), [110, 120, 145], 1);
}
for (const v of [0.55, 0.65, 0.80, 1.00]) c.text(gx(v) - 12, P.y0 + P.h - 20, v.toFixed(2), [110, 120, 145], 1);
c.text(P.x0 + 8, P.y0 + 14, 'Vth', [150, 160, 185], 1);
c.text(P.x0 + P.w - 86, P.y0 + P.h - 6, 'supply (V)', [150, 160, 185], 1);
for (let i = 1; i < vs.length; i++) {
  const a = vs[i-1], b = vs[i];
  const ma = a.seeds.reduce((x,y)=>x+y,0)/3, mb = b.seeds.reduce((x,y)=>x+y,0)/3;
  c.line(gx(a.V), gy(ma), gx(b.V), gy(mb), [96, 210, 160]);
}
for (const d of vs) for (const s of d.seeds) c.rect(gx(d.V) - 2, gy(s) - 2, 5, 5, [150, 245, 195]);
// theory curve from the analytic optimum
for (let v = 0.70; v <= 1.0; v += 0.005) {
  let best = 0.02, bg = -1e9;
  for (let t = 0.02; t < v - 1e-3; t += 0.002) { const g = 1.95*(v-t)**2 - Math.exp(-t/0.18); if (g > bg) { bg = g; best = t; } }
  c.set(gx(v), gy(best), [230, 120, 110]);
}
c.text(P.x0 + 58, P.y0 + 20, 'green = simulation   red = analytic optimum', [120, 130, 155], 1);
c.text(P.x0 + 58, P.y0 + 36, 'below 0.7 V only 6-75 survive: bottleneck, not selection', [226, 160, 120], 1);

// ---------- PANEL 2: variance contraction ----------
panel(P2, '2. VARIANCE IS THE PROOF', 'selection shrinks the spread; drift does not.');
const bx = (i) => P2.x0 + 74 + i * 84;
const by = (v) => P2.y0 + P2.h - 36 - Math.min(v, 0.08) / 0.08 * (P2.h - 66);
for (let v = 0; v <= 0.08; v += 0.02) { c.hline(P2.x0 + 56, P2.x0 + P2.w - 10, by(v), [44,48,60]); c.text(P2.x0 + 24, by(v) - 4, v.toFixed(2), [110,120,145], 1); }
c.text(P2.x0 + 8, P2.y0 + 14, 'var(Vth)', [150,160,185], 1);
const bars = [
  { l: 'start', v: V0init, col: [120, 130, 160] },
  { l: 'neutral', v: neu.reduce((a,b)=>a+b,0)/3, col: [226, 138, 96] },
  { l: 'V=1.0', v: vs[3].vars.reduce((a,b)=>a+b,0)/3, col: [96, 200, 152] },
  { l: 'V=0.8', v: vs[2].vars.reduce((a,b)=>a+b,0)/3, col: [96, 200, 152] },
];
bars.forEach((b, i) => {
  const h = P2.y0 + P2.h - 36 - by(b.v);
  c.rect(bx(i) - 22, by(b.v), 45, Math.max(2, h), b.col);
  c.text(bx(i) - 14, P2.y0 + P2.h - 22, b.l, [150,160,185], 1);
  c.text(bx(i) - 18, by(b.v) - 16, b.v.toFixed(3), [220, 226, 240], 1);
});
c.text(P2.x0 + 60, P2.y0 + 22, 'neutral = Vth read nowhere, so it cannot be selected', [226, 170, 130], 1);
c.text(P2.x0 + 60, P2.y0 + 40, 'V=1.0 and V=0.8 contract 12-38x', [130, 220, 180], 1);

// ---------- PANEL 3: population cliff ----------
panel(P3, '3. SUPPLY SETS CAPACITY', 'below 0.7 V the wafer cannot support anyone.');
const p3x = (v) => P3.x0 + 62 + (v - 0.50) / 0.55 * (P3.w - 96);
const p3y = (n) => P3.y0 + P3.h - 36 - Math.min(n, 1000) / 1000 * (P3.h - 66);
for (let n = 0; n <= 1000; n += 250) { c.hline(P3.x0 + 58, P3.x0 + P3.w - 8, p3y(n), [44,48,60]); c.text(P3.x0 + 22, p3y(n) - 4, String(n), [110,120,145], 1); }
for (const v of [0.55,0.65,0.80,1.00]) c.text(p3x(v) - 12, P3.y0 + P3.h - 20, v.toFixed(2), [110,120,145], 1);
c.text(P3.x0 + 8, P3.y0 + 14, 'n', [150,160,185], 1);
for (let i = 1; i < vs.length; i++) {
  const a = vs[i-1], b = vs[i];
  c.line(p3x(a.V), p3y(a.n.reduce((x,y)=>x+y,0)/3), p3x(b.V), p3y(b.n.reduce((x,y)=>x+y,0)/3), [150, 160, 210]);
}
for (const d of vs) for (const nn of d.n) c.rect(p3x(d.V)-2, p3y(nn)-2, 5, 5, [170, 180, 240]);
c.text(P3.x0 + 64, P3.y0 + 22, 'a cliff, not a slope: viability collapses', [180, 190, 230], 1);

// ---------- PANEL 4: fitness landscape ----------
panel(P4, '4. A FIXED TAX, SHRINKING INCOME', 'g = drive*(V-Vth)^2 - exp(-Vth/0.18)');
const fx = (t) => P4.x0 + 54 + t / 1.0 * (P4.w - 88);
const fy = (g) => P4.y0 + P4.h - 40 - (g + 1.4) / 3.6 * (P4.h - 70);
for (const V of [0.80, 1.00]) {
  const col = V === 1.00 ? [120, 200, 250] : [240, 180, 110];
  let px = null, py = null;
  for (let t = 0.0; t <= 1.0; t += 0.005) {
    const g = 1.95 * Math.max(0, V - t) ** 2 - Math.exp(-t / 0.18);
    const x = fx(t), y = fy(g);
    if (px !== null) c.line(px, py, x, y, col);
    px = x; py = y;
  }
  c.text(fx(V === 1.0 ? 0.62 : 0.30), fy(0.4) - 8, 'V=' + V.toFixed(2), col, 1);
}
c.hline(P4.x0 + 52, P4.x0 + P4.w - 8, fy(0), [70, 76, 92]);
c.text(P4.x0 + 8, P4.y0 + 14, 'net', [150,160,185], 1);
for (const t of [0, 0.25, 0.5, 0.75, 1.0]) c.text(fx(t) - 8, P4.y0 + P4.h - 24, t.toFixed(2), [110,120,145], 1);
c.text(P4.x0 + P4.w - 78, P4.y0 + P4.h - 6, 'Vth', [150,160,185], 1);
c.text(P4.x0 + 56, P4.y0 + 24, 'at low V the peak is pushed right (high Vt)', [240, 200, 140], 1);

// footer
c.text(28, H - 34, 'Leakage is a fixed tax; income scales as (V-Vth)^2. When the bus sags, income shrinks but the tax does not,', [130, 140, 165], 1);
c.text(28, H - 18, 'so only high-threshold filaments survive. That is why low-voltage chips need high-Vt devices.', [130, 140, 165], 1);

c.save('fig5.png');
console.log('wrote fig5.png');