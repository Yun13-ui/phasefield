// energy_test.mjs -- 积分器正确性的自证测试
//
// 判据（这是硬物理，不是调参）：
//   NVE 系综下，总能量 E = KE + PE 必须守恒。
//   守恒得好 = 积分器对。漂移大 = 数值假象，所有结论不可信。
//
// 对比三种积分器：
//   1. Euler（我原来用的）—— 一阶，会系统性漂移
//   2. Velocity-Verlet —— 二阶辛，能量有界振荡但不漂移
//   3. 半隐式 Euler —— 一阶但比显式好

import { makePotential } from "./potential.mjs";
const N = 256, RHO = 0.8, T0 = 0.85, RCUT = 2.5;
let POT = makePotential("truncated");
const L = Math.cbrt(N / RHO), H = L / 2;

let s = 42;
const rnd = () => { s ^= s << 13; s >>>= 0; s ^= s >> 17; s ^= s << 5; s >>>= 0; return s / 4294967296; };

const x = new Float64Array(N), y = new Float64Array(N), z = new Float64Array(N);
const vx = new Float64Array(N), vy = new Float64Array(N), vz = new Float64Array(N);
const fx = new Float64Array(N), fy = new Float64Array(N), fz = new Float64Array(N);

const nSide = Math.round(Math.cbrt(N));
const a0 = L / nSide;
let k = 0;
for (let iz = 0; iz < nSide && k < N; iz++)
  for (let iy = 0; iy < nSide && k < N; iy++)
    for (let ix = 0; ix < nSide && k < N; ix++, k++) {
      x[k] = (ix + 0.5) * a0; y[k] = (iy + 0.5) * a0; z[k] = (iz + 0.5) * a0;
      // 给一个确定性的小扰动，避免完美晶格
      vx[k] = 0.1 * Math.sin(k); vy[k] = 0.1 * Math.cos(k * 1.3); vz[k] = 0.1 * Math.sin(k * 0.7);
    }

function initT() {
  let ke = 0;
  for (let i = 0; i < N; i++) ke += vx[i] ** 2 + vy[i] ** 2 + vz[i] ** 2;
  const T = 2 * ke / (3 * N);
  const lam = Math.sqrt(T0 / T);
  for (let i = 0; i < N; i++) { vx[i] *= lam; vy[i] *= lam; vz[i] *= lam; }
}

function forces() {
  fx.fill(0); fy.fill(0); fz.fill(0);
  const rc2 = RCUT * RCUT;
  for (let i = 0; i < N; i++)
    for (let j = i + 1; j < N; j++) {
      let dx = x[j] - x[i], dy = y[j] - y[i], dz = z[j] - z[i];
      if (dx > H) dx -= L; else if (dx < -H) dx += L;
      if (dy > H) dy -= L; else if (dy < -H) dy += L;
      if (dz > H) dz -= L; else if (dz < -H) dz += L;
      const r2 = dx * dx + dy * dy + dz * dz;
      if (r2 < 1e-12) continue;
      const f = POT.FoverR(r2);
      if (f === 0) continue;
      fx[i] -= f * dx; fy[i] -= f * dy; fz[i] -= f * dz;
      fx[j] += f * dx; fy[j] += f * dy; fz[j] += f * dz;
    }
}

// 势能（同样截断，不加 shift，与力一致）
function potential() {
  let pe = 0;
  const rc2 = RCUT * RCUT;
  for (let i = 0; i < N; i++)
    for (let j = i + 1; j < N; j++) {
      let dx = x[j] - x[i], dy = y[j] - y[i], dz = z[j] - z[i];
      if (dx > H) dx -= L; else if (dx < -H) dx += L;
      if (dy > H) dy -= L; else if (dy < -H) dy += L;
      if (dz > H) dz -= L; else if (dz < -H) dz += L;
      const r2 = dx * dx + dy * dy + dz * dz;
      if (r2 < 1e-12) continue;
      pe += POT.V(r2);
    }
  return pe;
}

function kinetic() {
  let ke = 0;
  for (let i = 0; i < N; i++) ke += vx[i] ** 2 + vy[i] ** 2 + vz[i] ** 2;
  return 0.5 * ke;
}

// --- 三种积分器 ---
function stepEuler(dt) {
  forces();
  for (let i = 0; i < N; i++) {
    vx[i] += fx[i] * dt; vy[i] += fy[i] * dt; vz[i] += fz[i] * dt;
    x[i] += vx[i] * dt;  y[i] += vy[i] * dt;  z[i] += vz[i] * dt;
    if (x[i] < 0) x[i] += L; else if (x[i] >= L) x[i] -= L;
    if (y[i] < 0) y[i] += L; else if (y[i] >= L) y[i] -= L;
    if (z[i] < 0) z[i] += L; else if (z[i] >= L) z[i] -= L;
  }
}

function stepVerlet(dt) {
  forces();
  for (let i = 0; i < N; i++) {
    vx[i] += 0.5 * fx[i] * dt; vy[i] += 0.5 * fy[i] * dt; vz[i] += 0.5 * fz[i] * dt;
    x[i] += vx[i] * dt; y[i] += vy[i] * dt; z[i] += vz[i] * dt;
    if (x[i] < 0) x[i] += L; else if (x[i] >= L) x[i] -= L;
    if (y[i] < 0) y[i] += L; else if (y[i] >= L) y[i] -= L;
    if (z[i] < 0) z[i] += L; else if (z[i] >= L) z[i] -= L;
  }
  forces();
  for (let i = 0; i < N; i++) {
    vx[i] += 0.5 * fx[i] * dt; vy[i] += 0.5 * fy[i] * dt; vz[i] += 0.5 * fz[i] * dt;
  }
}

function stepSemiImplicit(dt) {
  forces();
  for (let i = 0; i < N; i++) {
    vx[i] += fx[i] * dt; vy[i] += fy[i] * dt; vz[i] += fz[i] * dt;
    x[i] += vx[i] * dt;  y[i] += vy[i] * dt;  z[i] += vz[i] * dt;   // 用新速度
    if (x[i] < 0) x[i] += L; else if (x[i] >= L) x[i] -= L;
    if (y[i] < 0) y[i] += L; else if (y[i] >= L) y[i] -= L;
    if (z[i] < 0) z[i] += L; else if (z[i] >= L) z[i] -= L;
  }
}

// 保存/恢复初态
const x0 = Float64Array.from(x), y0 = Float64Array.from(y), z0 = Float64Array.from(z);
const vx0 = new Float64Array(N), vy0 = new Float64Array(N), vz0 = new Float64Array(N);

// 只校准一次，作为不可变的初态
initT();
vx0.set(vx); vy0.set(vy); vz0.set(vz);

function reset() {
  // 恢复同一个初态（位置 + 已校准的速度）
  x.set(x0); y.set(y0); z.set(z0);
  vx.set(vx0); vy.set(vy0); vz.set(vz0);
}

function run(name, stepFn, dt, steps) {
  reset();
  const E0 = kinetic() + potential();
  const samples = [];
  for (let st = 1; st <= steps; st++) {
    stepFn(dt);
    if (st % Math.floor(steps / 10) === 0) {
      const E = kinetic() + potential();
      samples.push({ st, E, dE: (E - E0) / Math.abs(E0) * 100 });
    }
  }
  const drift = samples[samples.length - 1].dE;
  const maxDev = Math.max(...samples.map(q => Math.abs(q.dE)));
  console.log(`${name.padEnd(18)} dt=${dt}  E0=${E0.toFixed(3)}  末态漂移=${drift.toFixed(3)}%  最大偏离=${maxDev.toFixed(3)}%`);
  return { name, dt, E0, drift, maxDev, samples };
}

console.log(`# N=${N}, rho=${RHO}, T0=${T0}, rc=${RCUT}`);
console.log('# NVE 系综，无恒温器。判据：能量漂移应 < 1%\n');

const results = [];
for (const pk of ['truncated', 'shifted', 'switched']) {
  POT = makePotential(pk);
  console.log(`--- 势函数方案: ${pk} ---`);
  results.push(run(`${pk}/Verlet`, stepVerlet, 0.004, 2000));
  results.push(run(`${pk}/Verlet`, stepVerlet, 0.002, 2000));
  console.log('');
}

console.log('=== 判读：Verlet 积分器下，三种势函数截断方案的对比 ===');
for (const r of results) {
  const ok = Math.abs(r.drift) < 1 ? '✅' : '❌';
  console.log(`${ok} ${r.name.padEnd(20)} dt=${r.dt}  漂移 ${r.drift.toFixed(3)}%`);
}
const tr = results.find(r => r.name === 'truncated/Verlet' && r.dt === 0.002);
const sh = results.find(r => r.name === 'shifted/Verlet' && r.dt === 0.002);
const sw = results.find(r => r.name === 'switched/Verlet' && r.dt === 0.002);
console.log('');
console.log(`truncated -> shifted: ${(Math.abs(tr.drift)/Math.abs(sh.drift)).toFixed(1)}x 改善`);
console.log(`truncated -> switched: ${(Math.abs(tr.drift)/Math.abs(sw.drift)).toFixed(1)}x 改善`);
