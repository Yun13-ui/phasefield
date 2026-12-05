// fitness.mjs -- the empirical fitness landscape, measured directly.
//
// The analytic g(Vth) = drive*(V-Vth)^2 - leak0*exp(-Vth/V0) is only the
// instantaneous net flux. What selection actually sees is the whole lifecycle:
// grow from qmin to qsplit, pay the reconfiguration cost c0, and divide.
// So measure it: start ONE filament, let it run, and report its intrinsic
// growth rate. No population, no cap, no drift. Pure physiology.
import { writeFileSync } from 'node:fs';

const V0 = 0.18, leak0 = 1.0, dt = 0.05, qmin = 0.05, c0 = 0.03;

// growth rate of a lineage with this Vth, at this bus voltage, for this drive
function lineageRate(Vth, drive, V, qsplit, ticks) {
  let q = qmin * 2, births = 0;
  const r0 = q / qsplit;
  for (let t = 0; t < ticks; t++) {
    const r = Math.max(q, 1e-6) / qsplit;
    const gEff = drive * Math.cbrt(r * r);
    const o = V - Vth;
    const i = o > 0 ? gEff * o * o : 0;
    const leak = leak0 * Math.exp(-Vth / V0) * Math.cbrt(r * r);
    q += (i - leak) * dt;
    if (q > qsplit) {
      const half = q / 2 - c0;
      if (half <= qmin) { q = qsplit; continue; }
      q = half; births++;
      if (births >= 6) break;   // six generations is plenty to rank
    }
    if (q < qmin) return { rate: -1, died: true };
  }
  // births per tick over the window is the growth rate proxy
  return { rate: births / (ticks * dt), died: false };
}

const Vs = [0.35, 0.50, 0.70, 1.00];
const rows = [];
console.log('V      Vth*    drive*  (best Vth at each bus voltage)');
for (const V of Vs) {
  let best = null;
  for (let v = 0.02; v <= 0.95; v += 0.01) {
    let acc = 0, n = 0;
    for (const d of [1.2, 1.6, 2.0]) { const r = lineageRate(v, d, V, 1.5, 3000); if (!r.died) { acc += r.rate; n++; } }
    const rate = n ? acc / n : -1;
    rows.push({ V, Vth: v, rate });
    if (rate > 0 && (!best || rate > best.rate)) best = { Vth: v, rate };
  }
  console.log(String(V).padEnd(7) + (best ? best.Vth.toFixed(2) : 'dead').padEnd(8) + (best ? best.rate.toFixed(4) : '--'));
}
writeFileSync('fitness.json', JSON.stringify(rows));
