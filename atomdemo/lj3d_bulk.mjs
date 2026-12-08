// lj3d_bulk.mjs -- 3D Lennard-Jones 体相，测扩散系数 D
//
// 为什么必须 3D：2D LJ 的液相区几乎不存在（三相点 T≈0.45，临界 T≈0.50），
// T=0.30 是固相。3D LJ 的液相区是 0.68 < T < 1.31，宽得多。
//
// 自检（必须先过）：体相里 P_xx = P_yy = P_zz，初始晶格要真的融化。
// 用法: node lj3d_bulk.mjs [N] [STEPS] [T] [rho]

const N = parseInt(process.argv[2] || '1000', 10);
const STEPS = parseInt(process.argv[3] || '12000', 10);
let TT = parseFloat(process.argv[4] || '0.85');
const RHO = parseFloat(process.argv[5] || '0.79');
const DT = 0.002, RCUT = 2.5, EPS = 1.0;

const L = Math.cbrt(N / RHO), H = L / 2;
const V = L * L * L;

let s = 12345;
const rnd = () => { s ^= s << 13; s >>>= 0; s ^= s >> 17; s ^= s << 5; s >>>= 0; return s / 4294967296; };

const x = new Float64Array(N), y = new Float64Array(N), z = new Float64Array(N);
const vx = new Float64Array(N), vy = new Float64Array(N), vz = new Float64Array(N);

// 用整数网格 nx^3 = N（若 N 不是完全立方数，取最接近的因数分解）
let nx = 1;
for (let i = 2; i * i * i <= N; i++) if (N % (i * i * i) === 0) nx = i;
let ny = 1, nz = 1;
if (nx * nx * nx !== N) { nx = 1; for (let i = 2; i * i <= N; i++) if (N % i === 0) nx = i; ny = N / nx; nz = 1; }
else { ny = nx; nz = nx; }
// 兜底：若还是铺不满，用最近因数
if (nx * ny * nz !== N) {
  nx = Math.round(Math.cbrt(N)); if (nx * nx * nx !== N) nx = Math.round(Math.cbrt(N));
  ny = nz = nx;
}
const ax = L / nx, ay = L / ny, az = L / nz;
let k = 0;
for (let iz = 0; iz < nz; iz++)
  for (let iy = 0; iy < ny; iy++)
    for (let ix = 0; ix < nx; ix++, k++) {
      if (k >= N) break;
      x[k] = (ix + 0.5) * ax;
      y[k] = (iy + 0.5) * ay;
      z[k] = (iz + 0.5) * az;
      vx[k] = (rnd() - 0.5); vy[k] = (rnd() - 0.5); vz[k] = (rnd() - 0.5);
    }
console.log(`# 3D LJ 体相: N=${N}, rho=${RHO}, T=${TT}, L=${L.toFixed(2)}, 晶格 ${nx}x${ny}x${nz}`);

const fx = new Float64Array(N), fy = new Float64Array(N), fz = new Float64Array(N);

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
      if (r2 > rc2 || r2 < 1e-12) continue;
      const inv2 = 1 / r2, inv6 = inv2 * inv2 * inv2;
      const f = 24 * EPS * (2 * inv6 * inv6 - inv6) * inv2;
      fx[i] -= f * dx; fy[i] -= f * dy; fz[i] -= f * dz;
      fx[j] += f * dx; fy[j] += f * dy; fz[j] += f * dz;
    }
}

function thermostat() {
  let ke = 0;
  for (let i = 0; i < N; i++) ke += vx[i] ** 2 + vy[i] ** 2 + vz[i] ** 2;
  const Tnow = ke / (3 * N);
  if (Tnow < 1e-9) return;
  const lam = Math.sqrt(TT / Tnow);
  for (let i = 0; i < N; i++) { vx[i] *= lam; vy[i] *= lam; vz[i] *= lam; }
}

function step() {
  forces();
  for (let i = 0; i < N; i++) {
    vx[i] += fx[i] * DT; vy[i] += fy[i] * DT; vz[i] += fz[i] * DT;
    x[i] += vx[i] * DT; y[i] += vy[i] * DT; z[i] += vz[i] * DT;
    if (x[i] < 0) x[i] += L; else if (x[i] >= L) x[i] -= L;
    if (y[i] < 0) y[i] += L; else if (y[i] >= L) y[i] -= L;
    if (z[i] < 0) z[i] += L; else if (z[i] >= L) z[i] -= L;
  }
}

// ---- 阶段 1：熔化（加热到 2T 再降回，绕过晶格记忆）----
console.log('# 阶段1: 熔化（先升到 2T 再退回来）');
const T0 = TT;
for (let st = 0; st < 1500; st++) { step(); if (st % 20 === 0) { TT = T0 * 2; thermostat(); } }
for (let st = 0; st < 1500; st++) { step(); if (st % 20 === 0) { TT = T0; thermostat(); } }
TT = T0;

// ---- 阶段 2：平衡 + 自检（各向异性必须 ≈ 0）----
for (let st = 0; st < 2000; st++) { step(); if (st % 20 === 0) thermostat(); }

function stress() {
  let kxx = 0, kyy = 0, kzz = 0, vxx = 0, vyy = 0, vzz = 0;
  for (let i = 0; i < N; i++) { kxx += vx[i] ** 2; kyy += vy[i] ** 2; kzz += vz[i] ** 2; }
  const rc2 = RCUT * RCUT;
  for (let i = 0; i < N; i++)
    for (let j = i + 1; j < N; j++) {
      let dx = x[j] - x[i], dy = y[j] - y[i], dz = z[j] - z[i];
      if (dx > H) dx -= L; else if (dx < -H) dx += L;
      if (dy > H) dy -= L; else if (dy < -H) dy += L;
      if (dz > H) dz -= L; else if (dz < -H) dz += L;
      const r2 = dx * dx + dy * dy + dz * dz;
      if (r2 > rc2 || r2 < 1e-12) continue;
      const inv2 = 1 / r2, inv6 = inv2 * inv2 * inv2;
      const f = 24 * EPS * (2 * inv6 * inv6 - inv6) * inv2;
      vxx += 0.5 * f * dx * dx; vyy += 0.5 * f * dy * dy; vzz += 0.5 * f * dz * dz;
    }
  return { pxx: (kxx + vxx) / V, pyy: (kyy + vyy) / V, pzz: (kzz + vzz) / V };
}

const st0 = stress();
const pMean = (st0.pxx + st0.pyy + st0.pzz) / 3;
const aniso = Math.max(Math.abs(st0.pxx - st0.pyy), Math.abs(st0.pyy - st0.pzz), Math.abs(st0.pzz - st0.pxx));
console.log(`\n# 自检（体相各向异性，必须≈0）:`);
console.log(`#   P_xx=${st0.pxx.toFixed(4)} P_yy=${st0.pyy.toFixed(4)} P_zz=${st0.pzz.toFixed(4)}`);
console.log(`#   各向异性=${aniso.toExponential(2)}   ${aniso < 0.05 * Math.abs(pMean) + 0.02 ? '✅ 通过' : '❌ 未熔化/仍是固体'}`);
console.log(`#   平均压力=${pMean.toFixed(4)}  (rho*kT=${(RHO * TT).toFixed(4)})`);

if (aniso > 0.05 * Math.abs(pMean) + 0.02) {
  console.log('# 警告：各向异性过大，测出的 D 不可信（可能是固体）');
}

// ---- 阶段 3：测 D（MSD + Einstein）----
const ox = new Float64Array(N), oy = new Float64Array(N), oz = new Float64Array(N); // 展开位移
const px = Float64Array.from(x), py = Float64Array.from(y), pz = Float64Array.from(z);

const samples = [];
const SE = Math.max(1, Math.floor(STEPS / 40));
for (let st = 0; st < STEPS; st++) {
  const bx = x, by = y, bz = z;
  forces();
  for (let i = 0; i < N; i++) {
    vx[i] += fx[i] * DT; vy[i] += fy[i] * DT; vz[i] += fz[i] * DT;
    const nxv = x[i] + vx[i] * DT, nyv = y[i] + vy[i] * DT, nzv = z[i] + vz[i] * DT;
    let dxu = nxv - x[i], dyu = nyv - y[i], dzu = nzv - z[i];
    if (dxu > H) dxu -= L; else if (dxu < -H) dxu += L;
    if (dyu > H) dyu -= L; else if (dyu < -H) dyu += L;
    if (dzu > H) dzu -= L; else if (dzu < -H) dzu += L;
    ox[i] += dxu; oy[i] += dyu; oz[i] += dzu;
    x[i] = nxv; y[i] = nyv; z[i] = nzv;
    if (x[i] < 0) x[i] += L; else if (x[i] >= L) x[i] -= L;
    if (y[i] < 0) y[i] += L; else if (y[i] >= L) y[i] -= L;
    if (z[i] < 0) z[i] += L; else if (z[i] >= L) z[i] -= L;
  }
  if (st % 20 === 0) thermostat();
  if (st % SE === 0) {
    let msd = 0;
    for (let i = 0; i < N; i++) msd += ox[i] ** 2 + oy[i] ** 2 + oz[i] ** 2;
    samples.push({ t: (st + 1) * DT, msd: msd / N });
  }
}

const cut = Math.floor(samples.length * 0.3);
const use = samples.slice(cut);
let sx = 0, sy = 0, sxx = 0, sxy = 0;
for (const p of use) { sx += p.t; sy += p.msd; sxx += p.t * p.t; sxy += p.t * p.msd; }
const n = use.length;
const slope = (n * sxy - sx * sy) / (n * sxx - sx * sx);
const D = slope / 6;      // 3D: MSD = 6Dt
const meanY = sy / n, b0 = (sy - slope * sx) / n;
let ssT = 0, ssR = 0;
for (const p of use) { ssT += (p.msd - meanY) ** 2; ssR += (p.msd - (slope * p.t + b0)) ** 2; }
const R2 = 1 - ssR / ssT;

console.log(`\n# MSD 回归（后70%）: MSD = ${slope.toFixed(5)} t + ${b0.toFixed(4)}, R^2=${R2.toFixed(5)}`);
console.log(`# D = slope/6 = ${D.toFixed(5)}  [sigma^2/tau_LJ]`);
console.log(`# 文献 (3D LJ, T=0.85, rho=0.79): D ≈ 0.05`);
console.log(`# 比值 = ${(D / 0.05).toFixed(2)}  ${Math.abs(D / 0.05 - 1) < 0.4 ? '✅ 量级对' : '❌ 不符'}`);
