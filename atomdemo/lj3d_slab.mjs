// lj3d_slab.mjs -- 3D 平板液膜：测表面张力 γ（全 PBC + 真空层）
//
// 全部踩过的坑都写在这里，因为每个都会静默给出错数：
//   1. 层内间距必须 = 2^(1/6)=1.122（LJ 平衡值）。用 1.09 会一步爆炸到 1e34 K
//   2. 初始 T 必须预热到目标值（v=(rnd-0.5) 只给 T≈0.08）
//   3. 速度必须限幅（vmax=5），否则局部重叠会级联成数值爆炸
//   4. 膜厚必须 > 2πw ≈ 9.4σ，否则 Rayleigh 断裂成液滴
//   5. 真空层必须 > 2*RCUT = 5σ，且不能用硬壁（硬壁是强吸引基底，原子会全部吸附）
//   6. z 方向也用 PBC，不需要壁
//
// 自检（不通过就不报 γ）：
//   1. 真空区 rho < 0.03
//   2. 体相 rho ≈ 0.79 且 |P_NN - P_TT| 小
//   3. 初始无爆炸（T 有界）

import { makeFilm } from './lattice3d.mjs';

const N = parseInt(process.argv[2] || '1590', 10);
const STEPS = parseInt(process.argv[3] || '6000', 10);
const TT = parseFloat(process.argv[4] || '0.85');
const DT = 0.002, RCUT = 2.5, EPS = 1.0, VMAX = 5.0;

const Lx = 12, Ly = 12, Lz = 60;
const HX = Lx / 2, HY = Ly / 2, HZ = Lz / 2;
const AREA = Lx * Ly;

const g = makeFilm(N, Lx, Ly, Lz, 0.79);
const x = g.x, y = g.y, z = g.z;
const vx = new Float64Array(N), vy = new Float64Array(N), vz = new Float64Array(N);

console.log(`# 3D 平板(全PBC): N=${N}, ${g.nx}x${g.ny} x ${g.nLayers} 层`);
console.log(`#   膜厚=${g.thickness.toFixed(1)} (需 > 9.4), 真空=${((Lz - g.thickness) / 2).toFixed(1)}/侧 (需 > 5)`);

// 预热到目标温度
let s = 12345;
const rnd = () => { s ^= s << 13; s >>>= 0; s ^= s >> 17; s ^= s << 5; s >>>= 0; return s / 4294967296; };
for (let i = 0; i < N; i++) {
  vx[i] = (rnd() - 0.5); vy[i] = (rnd() - 0.5); vz[i] = (rnd() - 0.5);
}
function thermostat() {
  let ke = 0;
  for (let i = 0; i < N; i++) ke += vx[i] ** 2 + vy[i] ** 2 + vz[i] ** 2;
  const T = ke / (3 * N);
  if (T < 1e-12) return;
  const lam = Math.sqrt(TT / T);
  for (let i = 0; i < N; i++) { vx[i] *= lam; vy[i] *= lam; vz[i] *= lam; }
}
thermostat();
console.log(`#   初始 T 校准完成`);

const fx = new Float64Array(N), fy = new Float64Array(N), fz = new Float64Array(N);

function forces() {
  fx.fill(0); fy.fill(0); fz.fill(0);
  const rc2 = RCUT * RCUT;
  for (let i = 0; i < N; i++)
    for (let j = i + 1; j < N; j++) {
      let dx = x[j] - x[i], dy = y[j] - y[i], dz = z[j] - z[i];
      if (dx > HX) dx -= Lx; else if (dx < -HX) dx += Lx;
      if (dy > HY) dy -= Ly; else if (dy < -HY) dy += Ly;
      if (dz > HZ) dz -= Lz; else if (dz < -HZ) dz += Lz;
      const r2 = dx * dx + dy * dy + dz * dz;
      if (r2 > rc2 || r2 < 1e-12) continue;
      const inv2 = 1 / r2, inv6 = inv2 * inv2 * inv2;
      const f = 24 * EPS * (2 * inv6 * inv6 - inv6) * inv2;
      fx[i] -= f * dx; fy[i] -= f * dy; fz[i] -= f * dz;
      fx[j] += f * dx; fy[j] += f * dy; fz[j] += f * dz;
    }
}

function step() {
  forces();
  for (let i = 0; i < N; i++) {
    vx[i] += fx[i] * DT; vy[i] += fy[i] * DT; vz[i] += fz[i] * DT;
    // 速度限幅：防止局部重叠级联爆炸
    const sp2 = vx[i] ** 2 + vy[i] ** 2 + vz[i] ** 2;
    if (sp2 > VMAX * VMAX) { const f = VMAX / Math.sqrt(sp2); vx[i] *= f; vy[i] *= f; vz[i] *= f; }
    x[i] += vx[i] * DT;  y[i] += vy[i] * DT;  z[i] += vz[i] * DT;
    if (x[i] < 0) x[i] += Lx; else if (x[i] >= Lx) x[i] -= Lx;
    if (y[i] < 0) y[i] += Ly; else if (y[i] >= Ly) y[i] -= Ly;
    if (z[i] < 0) z[i] += Lz; else if (z[i] >= Lz) z[i] -= Lz;
  }
}

// 熔化 + 平衡（恒温）
for (let st = 0; st < 4000; st++) {
  step();
  if (st % 10 === 0) thermostat();
  if (st % 500 === 499) {
    let ke = 0;
    for (let i = 0; i < N; i++) ke += vx[i] ** 2 + vy[i] ** 2 + vz[i] ** 2;
    const T = ke / (3 * N);
    if (!isFinite(T) || T > 1e6) { console.log(`# ❌ 爆炸于 st=${st}, T=${T}`); process.exit(1); }
  }
}

const NB = Math.floor(Lz);
const sNN = new Float64Array(NB), sTT = new Float64Array(NB), nA = new Float64Array(NB);
let nsamp = 0;

for (let st = 0; st < STEPS; st++) {
  step();
  if (st % 10 === 0) thermostat();
  if (st % 100 !== 0) continue;
  const bi = (zz) => Math.min(NB - 1, Math.max(0, Math.floor(zz)));
  for (let i = 0; i < N; i++) {
    const b = bi(z[i]);
    sNN[b] += vz[i] ** 2;
    sTT[b] += 0.5 * (vx[i] ** 2 + vy[i] ** 2);
    nA[b]++;
  }
  for (let i = 0; i < N; i++)
    for (let j = i + 1; j < N; j++) {
      let dx = x[j] - x[i], dy = y[j] - y[i], dz = z[j] - z[i];
      if (dx > HX) dx -= Lx; else if (dx < -HX) dx += Lx;
      if (dy > HY) dy -= Ly; else if (dy < -HY) dy += Ly;
      if (dz > HZ) dz -= Lz; else if (dz < -HZ) dz += Lz;
      const r2 = dx * dx + dy * dy + dz * dz;
      if (r2 > RCUT * RCUT || r2 < 1e-12) continue;
      const inv2 = 1 / r2, inv6 = inv2 * inv2 * inv2;
      const f = 24 * EPS * (2 * inv6 * inv6 - inv6) * inv2;
      const b = bi(0.5 * (z[i] + z[j]));
      sNN[b] += 0.5 * f * dz * dz;
      sTT[b] += 0.25 * f * (dx * dx + dy * dy);
    }
  nsamp++;
}

const Vb = AREA * 1.0;
const prof = [];
for (let b = 0; b < NB; b++) prof.push({
  z: b + 0.5,
  d: (sNN[b] - sTT[b]) / nsamp / Vb,
  rho: nA[b] / nsamp / Vb,
});

const rhoMax = Math.max(...prof.map(p => p.rho));
const bulk = prof.filter(p => p.rho > 0.5 * rhoMax);
const gas = prof.filter(p => p.rho < 0.05 * rhoMax);
const rhoBulk = bulk.reduce((a, p) => a + p.rho, 0) / bulk.length;
const dPMax = bulk.reduce((a, p) => Math.max(a, Math.abs(p.d)), 0);
const rhoGas = gas.length ? Math.max(...gas.map(p => p.rho)) : 0;

console.log('\n# 自检:');
const c1 = rhoGas < 0.03, c2 = Math.abs(rhoBulk - 0.79) < 0.15, c3 = dPMax < 0.3;
console.log(`#   1. 真空 rho_max = ${rhoGas.toFixed(4)}  (需<0.03)  ${c1 ? '✅' : '❌'}`);
console.log(`#   2. 体相 rho = ${rhoBulk.toFixed(3)}  (需≈0.79)  ${c2 ? '✅' : '❌'}`);
console.log(`#   3. 体相 |dP|max = ${dPMax.toExponential(2)}  (需<0.3)  ${c3 ? '✅' : '❌'}`);

console.log('\n# 剖面:');
for (let i = 0; i < prof.length; i += 2) {
  const p = prof[i];
  if (p.rho < 1e-3) continue;
  console.log(`  z=${p.z.toFixed(1).padStart(5)} rho=${p.rho.toFixed(3).padStart(6)} dP=${p.d.toExponential(2).padStart(10)} ${'#'.repeat(Math.round(p.rho * 20))}`);
}

let integral = 0;
for (const p of prof) integral += p.d * 1.0;
const gamma = integral / 2;

console.log(`\n# ∫[P_NN−P_TT]dz = ${integral.toFixed(4)}`);
console.log(`# γ = 积分/2 = ${gamma.toFixed(4)} eps/sigma^2   (文献 T=0.85 ≈ 0.6)`);
if (!c1 || !c2 || !c3) {
  console.log('# ⚠ 自检未过，γ 不可信');
  process.exit(1);
}
console.log(`# 比值 = ${(gamma / 0.6).toFixed(2)}  ${Math.abs(gamma / 0.6 - 1) < 0.5 ? '✅' : '❌'}`);
