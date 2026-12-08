// ljgamma.mjs -- 平板液膜，Kirkwood 压力张量法测表面张力 γ
//
// 2D 压力张量分量（m=1，约化单位）：
//   P_aa(z) = (1/V) [ <Σ_i v_a,i²> + (1/2)<Σ_{i<j} f_a r_a> ]_z
// 表面张力：γ = ∫ [P_NN(z) − P_TT(z)] dz      （2D 下 γ 的单位是力 = eps/sigma）
//
// 归一化要点：
//   - V = Lx*Ly（总面积），不是 Lx
//   - 压力按对的中点分 bin，一对只算一次权重 1/2
//   - 时间平均：所有累积量除以采样帧数
//   - 积分：乘 bin 宽 dy

const N = parseInt(process.argv[2] || '900', 10);
const STEPS = parseInt(process.argv[3] || '10000', 10);
const TARGET_T = parseFloat(process.argv[4] || '0.70');
const DT = 0.005, RCUT = 2.5, EPS = 1.0;

const Lx = 40, Ly = 90, Lx2 = Lx / 2, V = Lx * Ly;

let s = 12345;
const rnd = () => { s ^= s << 13; s >>>= 0; s ^= s >> 17; s ^= s << 5; s >>>= 0; return s / 4294967296; };

const x = new Float64Array(N), y = new Float64Array(N);
const vx = new Float64Array(N), vy = new Float64Array(N);

const PER = Math.floor(Lx / 1.12);
const ROWS = Math.ceil(N / PER);
const ax = Lx / PER;
const y0 = (Ly - ROWS * ax * 0.866) / 2;
let k = 0;
for (let j = 0; j < ROWS && k < N; j++)
  for (let i = 0; i < PER && k < N; i++, k++) {
    x[k] = (i + 0.5 * (j % 2)) * ax;
    y[k] = y0 + j * ax * 0.866;
  }
console.log(`# ${PER}x${ROWS}=${k} 原子, 膜厚≈${(ROWS*ax*0.866).toFixed(1)}, 盒子 ${Lx}x${Ly}, T=${TARGET_T}`);

const fx = new Float64Array(N), fy = new Float64Array(N);

function forces() {
  fx.fill(0); fy.fill(0);
  const rc2 = RCUT * RCUT;
  for (let i = 0; i < N; i++)
    for (let j = i + 1; j < N; j++) {
      let dx = x[j] - x[i]; const dy = y[j] - y[i];
      if (dx > Lx2) dx -= Lx; else if (dx < -Lx2) dx += Lx;
      const r2 = dx * dx + dy * dy;
      if (r2 > rc2 || r2 < 1e-12) continue;
      const inv2 = 1 / r2, inv6 = inv2 * inv2 * inv2;
      const f = 24 * EPS * (2 * inv6 * inv6 - inv6) * inv2;
      fx[i] -= f * dx; fy[i] -= f * dy;
      fx[j] += f * dx; fy[j] += f * dy;
    }
}

function thermostat() {
  let ke = 0;
  for (let i = 0; i < N; i++) ke += vx[i] * vx[i] + vy[i] * vy[i];
  const T = ke / (2 * N);
  if (T < 1e-9) return;
  const lam = Math.sqrt(TARGET_T / T);
  for (let i = 0; i < N; i++) { vx[i] *= lam; vy[i] *= lam; }
}

function integrate() {
  forces();
  for (let i = 0; i < N; i++) {
    vx[i] += fx[i] * DT; vy[i] += fy[i] * DT;
    x[i] += vx[i] * DT;  y[i] += vy[i] * DT;
    if (x[i] < 0) x[i] += Lx; else if (x[i] >= Lx) x[i] -= Lx;
    if (y[i] < 0.5) { y[i] = 0.5; vy[i] = Math.abs(vy[i]); }
    if (y[i] > Ly - 0.5) { y[i] = Ly - 0.5; vy[i] = -Math.abs(vy[i]); }
  }
}

// 平衡
for (let st = 0; st < Math.floor(STEPS * 0.4); st++) {
  integrate();
  if (st % 20 === 0) thermostat();
}

// 采样
const NB = Math.floor(Ly), dy = 1.0;
const sNN = new Float64Array(NB), sTT = new Float64Array(NB);
const nAtom = new Float64Array(NB);
const SAMPLE = 200;
let nsamp = 0;

for (let st = 0; st < Math.floor(STEPS * 0.6); st++) {
  integrate();
  if (st % 20 === 0) thermostat();
  if (st % SAMPLE !== 0) continue;

  // 动能
  const kNN = new Float64Array(NB), kTT = new Float64Array(NB);
  for (let i = 0; i < N; i++) {
    const b = Math.min(NB - 1, Math.max(0, Math.floor(y[i])));
    kNN[b] += vy[i] * vy[i];
    kTT[b] += vx[i] * vx[i];
    nAtom[b]++;
  }
  // 位力（virial）
  const vNN = new Float64Array(NB), vTT = new Float64Array(NB);
  for (let i = 0; i < N; i++)
    for (let j = i + 1; j < N; j++) {
      let dx = x[j] - x[i]; const dyy = y[j] - y[i];
      if (dx > Lx2) dx -= Lx; else if (dx < -Lx2) dx += Lx;
      const r2 = dx * dx + dyy * dyy;
      if (r2 > RCUT * RCUT || r2 < 1e-12) continue;
      const inv2 = 1 / r2, inv6 = inv2 * inv2 * inv2;
      const f = 24 * EPS * (2 * inv6 * inv6 - inv6) * inv2;
      const b = Math.min(NB - 1, Math.max(0, Math.floor(0.5 * (y[i] + y[j]))));
      vNN[b] += (f * dyy) * dyy * 0.5;
      vTT[b] += (f * dx) * dx * 0.5;
    }

  for (let b = 0; b < NB; b++) {
    sNN[b] += kNN[b] + vNN[b];
    sTT[b] += kTT[b] + vTT[b];
  }
  nsamp++;
}

console.log(`\n# 采样 ${nsamp} 帧`);
console.log('#  y    n      P_NN        P_TT      P_NN-P_TT');
const prof = [];
for (let b = 0; b < NB; b++) {
  if (nAtom[b] === 0) continue;
  // 每 bin 的体积 = Lx * dy（不是整体积 V！）
  const Vb = Lx * dy;
  const pNN = sNN[b] / nsamp / Vb;
  const pTT = sTT[b] / nsamp / Vb;
  prof.push({ y: b + 0.5, pNN, pTT, d: pNN - pTT, n: nAtom[b] / nsamp });
}
for (const p of prof) {
  console.log(`  ${String(p.y).padStart(3)}  ${p.n.toFixed(1).padStart(5)}  ${p.pNN.toFixed(4).padStart(9)}  ${p.pTT.toFixed(4).padStart(9)}  ${p.d.toFixed(4).padStart(9)}`);
}

// 积分（乘 dy）
let gamma = 0;
for (const p of prof) gamma += p.d * dy;

// 体相压力（远离界面的中心）
const mid = prof.filter(p => Math.abs(p.y - Ly / 2) < 5);
const pBulk = mid.reduce((a, p) => a + (p.pNN + p.pTT) / 2, 0) / mid.length;

console.log('');
console.log(`# 体相压力 P = ${pBulk.toFixed(4)}  （理想气体会是 rho*kT）`);
console.log(`# γ = ∫[P_NN − P_TT] dy = ${gamma.toFixed(4)}  [eps/sigma^2 * sigma = eps/sigma]`);
console.log(`# 2D LJ 文献值：T=0.70 时 γ ≈ 0.20-0.40（依赖截断与 rho）`);
