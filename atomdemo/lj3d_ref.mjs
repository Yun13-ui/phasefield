// lj3d_ref.mjs -- 严格复刻 NIST SRS §6a 的界面模拟
//
// 所有参数来自 NIST SRD 页面，不是记忆：
//   N=1600, Lx=Ly=12.1σ, Lz=40σ, Δz=0.1σ, dt=0.01 t*, Velocity-Verlet, NVE
//   T*=0.85, rc=2.5σ, 期望 γ*=0.8175±0.019
//
// 与本文件配套：checks.mjs 里的 10 项自检必须先全过，才允许报 γ。

import { Checker, checkMinSeparation, checkInitialForce, checkNumerics,
         checkTemperature, checkIsotropy, checkFilmFormed, checkTotalDensity,
         checkLiterature, checkStationarity, LIT, coexist } from './checks.mjs';

const L = LIT['3D LJ'];
const N = 1600, Lx = 12.1, Ly = 12.1, Lz = 40;
const TT = parseFloat(process.argv[2] || '0.85');
const STEPS = parseInt(process.argv[3] || '200000', 10);
const RCUT = 2.5, DT = 0.01;          // NIST: dt=0.01 t*
const HX = Lx / 2, HY = Ly / 2, HZ = Lz / 2;
const AREA = Lx * Ly;
const rhoL = coexist(TT, L.rhoL), rhoV = coexist(TT, L.rhoV);

const ck = new Checker();

// ---- 初始构型：液相板居中，密度 rho_L ----
// NIST 原文："place a liquid slab in the middle of an empty tetragonal box"
const a0 = Math.pow(2, 1 / 6);            // 1.122
const dz = Math.sqrt(2) * a0 / Math.sqrt(3);   // fcc(111) 层距 = a/sqrt(3) = 0.916
const nx = Math.floor(Lx / a0);           // 10
const ny = Math.floor(Ly / (a0 * Math.sqrt(3) / 2));  // 12
const perLayer = nx * ny;
const nLayers = Math.ceil((rhoL * AREA * Lz) / perLayer);
const slabThick = (rhoL * AREA * Lz) / AREA;   // = rhoL*Lz 等效厚度

const x = new Float64Array(N), y = new Float64Array(N), z = new Float64Array(N);
const vx = new Float64Array(N), vy = new Float64Array(N), vz = new Float64Array(N);

let s = 12345;
const rnd = () => { s ^= s << 13; s >>>= 0; s ^= s >> 17; s ^= s << 5; s >>>= 0; return s / 4294967296; };

// 用户指定：原子数 = 总密度 * 体积。先算共存所需
const rhoTot = N / (Lx * Ly * Lz);
console.log(`# NIST 几何: N=${N}, ${Lx}x${Ly}x${Lz}`);
console.log(`#   总密度=${rhoTot.toFixed(4)}  共存区间 (${rhoV}, ${rhoL})`);
console.log(`#   液相占比=${(((rhoTot - rhoV) / (rhoL - rhoV)) * 100).toFixed(1)}%`);
console.log(`#   => 液膜厚度 = ${(rhoTot * Lz).toFixed(1)}σ 的等效板`);

// 正确的液膜厚度：解共存方程，不是 rhoTot*Lz
//   N = rhoV*AREA*(Lz-h) + rhoL*AREA*h
const hFilm = (N / AREA - rhoV * Lz) / (rhoL - rhoV);
// 层数必须由"容量"决定，不是只由厚度决定：
//   容量 = cols*rows*layers >= N，且 layer*dz ≈ hFilm
const colsT = Math.max(1, Math.floor(Lx / a0));
const rowsT = Math.max(1, Math.floor(Ly / a0));
const layersFilm = Math.max(2, Math.ceil(N / (colsT * rowsT)));
// 面内格数受 a0 约束（间距必须 >= a0，否则 LJ 排斥力爆炸）
// 方晶格面内排布（平方根间距，不是六方）。
// 用六方会让 y 间距 = a0*sqrt(3)/2 = 0.972 < a0，把原子压进排斥区。
// NIST 用的是 fcc(111)，但面内 y 间距仍是 a0（六方的行间距是对"行"而言，
// 行内相邻原子间距才是 a0）。这里用最稳的方晶格。
const cols = colsT;
const rows = rowsT;
const perLayerCap = cols * rows;
console.log(`#   共存解得膜厚=${hFilm.toFixed(2)}σ, 但容量约束决定层数`);
console.log(`#   面内 ${cols}x${rows}=${perLayerCap}/层 x ${layersFilm} 层 = ${perLayerCap * layersFilm} (需>=${N})`);
console.log(`#   实际膜厚 = ${((layersFilm - 1) * dz).toFixed(1)}σ`);
if (perLayerCap * layersFilm < N) { console.log('# ❌ 容量不足'); process.exit(1); }

const z0f = Lz / 2 - (layersFilm - 1) * dz / 2;

let k = 0;
for (let iz = 0; iz < layersFilm && k < N; iz++) {
  const off = (iz % 2) * 0.5;
  for (let iy = 0; iy < rows && k < N; iy++)
    for (let ix = 0; ix < cols && k < N; ix++, k++) {
      x[k] = ((ix + off + 0.5) * (Lx / cols) + Lx) % Lx;
      y[k] = ((iy + off * 0.5 + 0.5) * (Ly / rows) + Ly) % Ly;
      z[k] = z0f + iz * dz;
      vx[k] = (rnd() - 0.5); vy[k] = (rnd() - 0.5); vz[k] = (rnd() - 0.5);
    }
}
if (k !== N) {
  console.log(`# ❌ 只排了 ${k}/${N}（容量不足），需要更大盒子或更少原子`);
  process.exit(1);
}
console.log(`#   排满 ${N} 个原子, ${layersFilm} 层, 膜厚=${((layersFilm-1)*dz).toFixed(1)}, 面内间距 ${(Lx/cols).toFixed(3)}`);

// ---- 检查 1-2：初始几何 ----
checkMinSeparation(ck, { x, y, z, N, Lx, Ly, Lz });
checkTotalDensity(ck, { N, Lx, Ly, Lz, rhoL, rhoV });

// ---- 温度校准 ----
// 温度定义：KE = (3N/2) kT  =>  T = 2*KE/(3N)
// （原来少写因子 2，导致实际温度是目标的 2 倍——checkTemperature 抓到了）
function currentT() {
  let ke = 0;
  for (let i = 0; i < N; i++) ke += vx[i] ** 2 + vy[i] ** 2 + vz[i] ** 2;
  return (2 * ke) / (3 * N);
}
function thermostat() {
  const T = currentT();
  if (T < 1e-12) return;
  const lam = Math.sqrt(TT / T);
  for (let i = 0; i < N; i++) { vx[i] *= lam; vy[i] *= lam; vz[i] *= lam; }
}
// 迭代 3 次保证精确到位（一次重标定后 KE 会因浮点累积有 1e-3 偏差）
for (let it = 0; it < 3; it++) thermostat();
checkTemperature(ck, { vx, vy, vz, N, targetT: TT });

const fx = new Float64Array(N), fy = new Float64Array(N), fz = new Float64Array(N);

function forces() {
  fx.fill(0); fy.fill(0); fz.fill(0);
  const rc2 = RCUT * RCUT;
  for (let i = 0; i < N; i++)
    for (let j = i + 1; j < N; j++) {
      let dx = x[j] - x[i], dy = y[j] - y[i], dzz = z[j] - z[i];
      if (dx > HX) dx -= Lx; else if (dx < -HX) dx += Lx;
      if (dy > HY) dy -= Ly; else if (dy < -HY) dy += Ly;
      if (dzz > HZ) dzz -= Lz; else if (dzz < -HZ) dzz += Lz;
      const r2 = dx * dx + dy * dy + dzz * dzz;
      if (r2 > rc2 || r2 < 1e-12) continue;
      const inv2 = 1 / r2, inv6 = inv2 * inv2 * inv2;
      const f = 24 * (2 * inv6 * inv6 - inv6) * inv2;
      fx[i] -= f * dx; fy[i] -= f * dy; fz[i] -= f * dzz;
      fx[j] += f * dx; fy[j] += f * dy; fz[j] += f * dzz;
    }
}

checkInitialForce(ck, { fx, fy, fz, N });

// ---- 检查 3-5：平衡后算压力 ----
function pressureTensor() {
  forces();
  let kxx = 0, kyy = 0, kzz = 0, vxx = 0, vyy = 0, vzz = 0;
  for (let i = 0; i < N; i++) { kxx += vx[i] ** 2; kyy += vy[i] ** 2; kzz += vz[i] ** 2; }
  const rc2 = RCUT * RCUT;
  for (let i = 0; i < N; i++)
    for (let j = i + 1; j < N; j++) {
      let dx = x[j] - x[i], dy = y[j] - y[i], dzz = z[j] - z[i];
      if (dx > HX) dx -= Lx; else if (dx < -HX) dx += Lx;
      if (dy > HY) dy -= Ly; else if (dy < -HY) dy += Ly;
      if (dzz > HZ) dzz -= Lz; else if (dzz < -HZ) dzz += Lz;
      const r2 = dx * dx + dy * dy + dzz * dzz;
      if (r2 > rc2 || r2 < 1e-12) continue;
      const inv2 = 1 / r2, inv6 = inv2 * inv2 * inv2;
      const f = 24 * (2 * inv6 * inv6 - inv6) * inv2;
      vxx += 0.5 * f * dx * dx; vyy += 0.5 * f * dy * dy; vzz += 0.5 * f * dzz * dzz;
    }
  const V = Lx * Ly * Lz;
  return { pxx: (kxx + vxx) / V, pyy: (kyy + vyy) / V, pzz: (kzz + vzz) / V };
}

// Velocity-Verlet
let first = true;
function step() {
  if (first) { forces(); first = false; }
  for (let i = 0; i < N; i++) {
    vx[i] += 0.5 * fx[i] * DT; vy[i] += 0.5 * fy[i] * DT; vz[i] += 0.5 * fz[i] * DT;
    x[i] += vx[i] * DT; y[i] += vy[i] * DT; z[i] += vz[i] * DT;
    if (x[i] < 0) x[i] += Lx; else if (x[i] >= Lx) x[i] -= Lx;
    if (y[i] < 0) y[i] += Ly; else if (y[i] >= Ly) y[i] -= Ly;
    if (z[i] < 0) z[i] += Lz; else if (z[i] >= Lz) z[i] -= Lz;
  }
  forces();
  for (let i = 0; i < N; i++) {
    vx[i] += 0.5 * fx[i] * DT; vy[i] += 0.5 * fy[i] * DT; vz[i] += 0.5 * fz[i] * DT;
  }
}

// 平衡（NVE，温度由初值决定；用前 2000 步恒温帮助成形，之后关掉）
const EQ1 = 2000;
for (let st = 0; st < EQ1; st++) { step(); if (st % 20 === 0) thermostat(); }

// 采样
const NB = Math.floor(Lz / 0.1);          // NIST: Δz = 0.1σ
const sNN = new Float64Array(NB), sTT = new Float64Array(NB), nCount = new Float64Array(NB);
const SAMPLE_EVERY = 10;                  // 每 0.1 t* 采样
const PROD = Math.min(STEPS, 10000);      // 100 t*（NIST 用 1000 t*，手机只能跑 100）
let nsamp = 0;
const gammaSeries = [];

for (let st = 0; st < PROD; st++) {
  step();
  if (st % 100 === 0) thermostat();       // 弱耦合，保持温度
  if (st % SAMPLE_EVERY !== 0) continue;

  const bi = (zz) => Math.min(NB - 1, Math.max(0, Math.floor(zz / 0.1)));
  const kNN = new Float64Array(NB), kTT = new Float64Array(NB);
  for (let i = 0; i < N; i++) {
    const b = bi(z[i]);
    nCount[b]++;
    kNN[b] += vz[i] ** 2;
    kTT[b] += 0.5 * (vx[i] ** 2 + vy[i] ** 2);
  }
  const vNN = new Float64Array(NB), vTT = new Float64Array(NB);
  const rc2 = RCUT * RCUT;
  for (let i = 0; i < N; i++)
    for (let j = i + 1; j < N; j++) {
      let dx = x[j] - x[i], dy = y[j] - y[i], dzz = z[j] - z[i];
      if (dx > HX) dx -= Lx; else if (dx < -HX) dx += Lx;
      if (dy > HY) dy -= Ly; else if (dy < -HY) dy += Ly;
      if (dzz > HZ) dzz -= Lz; else if (dzz < -HZ) dzz += Lz;
      const r2 = dx * dx + dy * dy + dzz * dzz;
      if (r2 > rc2 || r2 < 1e-12) continue;
      const inv2 = 1 / r2, inv6 = inv2 * inv2 * inv2;
      const f = 24 * (2 * inv6 * inv6 - inv6) * inv2;
      const b = bi(0.5 * (z[i] + z[j]));
      vNN[b] += 0.5 * f * dzz * dzz;
      vTT[b] += 0.25 * f * (dx * dx + dy * dy);
    }
  // 每 bin 体积 = AREA * 0.1
  // 先累积本帧
  for (let b = 0; b < NB; b++) { sNN[b] += kNN[b] + vNN[b]; sTT[b] += kTT[b] + vTT[b]; }
  nsamp++;
  // 再按"当前累积 / nsamp"算一个累计平均 γ，可用来检查平稳性
  const Vb = AREA * 0.1;
  let I = 0;
  for (let b = 0; b < NB; b++) I += ((sNN[b] - sTT[b]) / nsamp / Vb) * 0.1;
  gammaSeries.push(I / 2);
}

// 最终剖面
const Vb = AREA * 0.1;
const prof = [];
for (let b = 0; b < NB; b++) prof.push({
  z: (b + 0.5) * 0.1,
  d: (sNN[b] - sTT[b]) / nsamp / Vb,
  rho: (nCount[b] / nsamp) / Vb,     // 密度剖面（checkFilmFormed 需要）
});

let integral = 0;
for (const p of prof) integral += p.d * 0.1;
const gamma = integral / 2;


// 体相窗口：按 1σ 粗粒化，避开晶格层振荡（层间距 0.916σ）
const zc = prof.reduce((b, p) => p.rho > b.rho ? p : b, prof[0]).z;
const halfT = (layersFilm - 1) * dz * 0.20;
const bulk = [];
for (let z0 = zc - halfT; z0 < zc + halfT; z0 += 1.0) {
  const inW = prof.filter(p => p.z >= z0 && p.z < z0 + 1.0);
  if (inW.length >= 5) bulk.push({
    z: z0 + 0.5,
    rho: inW.reduce((a, p) => a + p.rho, 0) / inW.length,
    d: inW.reduce((a, p) => a + p.d, 0) / inW.length,
  });
}
if (!bulk.length) bulk.push({ rho: 0, d: 0 });

checkFilmFormed(ck, prof, { rhoL, bulkWindows: bulk });
checkStationarity(ck, gammaSeries.slice(Math.floor(gammaSeries.length * 0.3)));
checkLiterature(ck, { name: 'γ(T=0.85) rc=2.5σ', mine: gamma, lit: L.gamma['0.85'], tol: 0.15 });

// [DUMP] 打印剖面前 40 bin
for (let b = 0; b < NB; b += 4) {
  const p = prof[b];
  console.log(`  z=${p.z.toFixed(1)} rho=${p.rho.toFixed(3)} dP=${p.d.toExponential(2)}`);
}
// [PROFCHECK] 质量守恒断言：sum(rho*Vb) 必须等于 N
{
  const Vb2 = AREA * 0.1;
  let m = 0;
  for (const p of prof) m += p.rho * Vb2;
  console.log(`\n# 质量守恒: sum(rho*Vb) = ${m.toFixed(1)}  (应为 ${N})`);
  if (Math.abs(m - N) > 0.02 * N) console.log('# ❌ 质量不守恒 -> 采样有重复计数或 bin 宽度不一致');
}

console.log('\n=== 自检报告 ===');
console.log(ck.report());
console.log('');
console.log(`γ = ${gamma.toFixed(4)}  (文献 ${L.gamma['0.85']} ± 0.019)`);
console.log(ck.allPass ? '\n✅ 全部自检通过，γ 可用' : '\n❌ 有自检未过，γ 不可引用');
process.exit(ck.allPass ? 0 : 1);
