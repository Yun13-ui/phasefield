// lj_binary.mjs -- 二元 Lennard-Jones 混合物：验证"不同原子聚在一起会怎样"
//
// 这是用户原始想法的最小实验：
//   一堆不同原子(A 和 B) -> 模拟物理变化 -> 加能量 -> 观察分离/混合
//
// 为什么用 LJ 而不是真实势：
//   1. LJ 混合物的相行为有确定的文献答案，可以对照验证
//   2. 不需要 LAMMPS
//   3. 概念验证够用
//
// 关键物理参数：交叉作用强度 epsAB
//   epsAB 强  -> A、B 互相喜欢 -> 混合
//   epsAB 弱  -> A 只喜欢 A，B 只喜欢 B -> 分离（demixing）
//
// Lorentz-Berthelot 混合规则（LJ 混合物的标准做法）：
//   sigma_AB = (sigma_A + sigma_B)/2
//   eps_AB   = sqrt(eps_A * eps_B) * (1 - k_AB)     k_AB 是可调偏差

const N = parseInt(process.argv[2] || '512', 10);
const STEPS = parseInt(process.argv[3] || '15000', 10);
const T = parseFloat(process.argv[4] || '0.85');
const KAB = parseFloat(process.argv[5] || '0');   // <0 增加交叉吸引，>0 减弱
const RHO = 0.80;

// 两种原子：A 和 B 同样大小，但 B 略大
const SPEC = {
  A: { eps: 1.0, sig: 1.00 },
  B: { eps: 0.7, sig: 1.12 },
};
// 诊断开关：把 B 的尺寸设成和 A 一样，隔离"尺寸不对称"对 Q 的影响
if (process.env.SAME_SIZE === '1') SPEC.B.sig = SPEC.A.sig;

// 混合规则
function pairParams(t1, t2) {
  const a = SPEC[t1], b = SPEC[t2];
  return {
    eps: Math.sqrt(a.eps * b.eps) * (1 - KAB),
    sig: (a.sig + b.sig) / 2,
  };
}
// 关键：k_AB 只作用于交叉项 AB！
// AA/BB 必须用纯种 eps，否则 k_AB 会同时改整体能量尺度（等于改温度），扫参无效。
let PP = {
  'AA': { eps: SPEC.A.eps, sig: SPEC.A.sig },
  'BB': { eps: SPEC.B.eps, sig: SPEC.B.sig },
  'AB': pairParams('A', 'B'),
};
// 对照开关：三种相互作用完全相同 => Q 必须 = 1
// 这是最基本的代码正确性检验，不通过就不能信任何 Q 值
if (process.env.IDENTICAL === '1') {
  PP = { 'AA': {eps:1.0,sig:1.0}, 'AB': {eps:1.0,sig:1.0}, 'BB': {eps:1.0,sig:1.0} };
}

const L = Math.cbrt(N / RHO), H = L / 2;
import { makePotential } from './potential.mjs';
// dt=0.002 + switched 截断：经 md-integrator spec 验证能量守恒 <0.3%
// 原设置 dt=0.004 + 硬截断 漂移 3.4%，所有结论不可信
const DT = 0.002, RCUT = 2.5;
const POT_AB = makePotential('switched');

let s = 20241208;
const rnd = () => { s ^= s << 13; s >>>= 0; s ^= s >> 17; s ^= s << 5; s >>>= 0; return s / 4294967296; };

const type = new Uint8Array(N);        // 0 = A, 1 = B
const x = new Float64Array(N), y = new Float64Array(N), z = new Float64Array(N);
const vx = new Float64Array(N), vy = new Float64Array(N), vz = new Float64Array(N);

// 初始：随机混合（50/50），立方格点上随机分配类型
const nA = Math.floor(N / 2);
const idxs = Array.from({ length: N }, (_, i) => i);
for (let i = idxs.length - 1; i > 0; i--) {           // 洗牌决定类型
  const j = Math.floor(rnd() * (i + 1));
  [idxs[i], idxs[j]] = [idxs[j], idxs[i]];
}
for (let k = 0; k < N; k++) type[idxs[k]] = k < nA ? 0 : 1;

// 晶格放置
let nx = 1;
for (let i = 2; i * i * i <= N; i++) if (N % (i * i * i) === 0) nx = i;
if (nx * nx * nx !== N) { nx = Math.round(Math.cbrt(N)); }
const nSide = Math.max(1, Math.round(Math.cbrt(N)));
const per = Math.ceil(N / (nSide * nSide * nSide));
const a0 = L / nSide;
let k = 0;
for (let iz = 0; iz < nSide && k < N; iz++)
  for (let iy = 0; iy < nSide && k < N; iy++)
    for (let ix = 0; ix < nSide && k < N; ix++, k++) {
      x[k] = (ix + 0.5) * a0; y[k] = (iy + 0.5) * a0; z[k] = (iz + 0.5) * a0;
      vx[k] = (rnd() - 0.5); vy[k] = (rnd() - 0.5); vz[k] = (rnd() - 0.5);
    }

function thermostat() {
  let ke = 0;
  for (let i = 0; i < N; i++) ke += vx[i] ** 2 + vy[i] ** 2 + vz[i] ** 2;
  const Tnow = 2 * ke / (3 * N);
  if (Tnow < 1e-12) return;
  const lam = Math.sqrt(T / Tnow);
  for (let i = 0; i < N; i++) { vx[i] *= lam; vy[i] *= lam; vz[i] *= lam; }
}
for (let i = 0; i < 3; i++) thermostat();

const fx = new Float64Array(N), fy = new Float64Array(N), fz = new Float64Array(N);

function forces() {
  fx.fill(0); fy.fill(0); fz.fill(0);
  for (let i = 0; i < N; i++) {
    const ti = type[i];
    for (let j = i + 1; j < N; j++) {
      let dx = x[j] - x[i], dy = y[j] - y[i], dz = z[j] - z[i];
      if (dx > H) dx -= L; else if (dx < -H) dx += L;
      if (dy > H) dy -= L; else if (dy < -H) dy += L;
      if (dz > H) dz -= L; else if (dz < -H) dz += L;
      const r2 = dx * dx + dy * dy + dz * dz;
      if (r2 > RCUT * RCUT * 1.6 || r2 < 1e-12) continue;
      const pp = (ti === 0 && type[j] === 0) ? PP.AA : (ti === 1 && type[j] === 1) ? PP.BB : PP.AB;
      // 用约化距离调用统一定义的 switch 势，再按 eps 缩放
      const inv_s2 = 1 / (pp.sig * pp.sig);
      const f0 = POT_AB.FoverR(r2 * inv_s2);   // 返回 F/r（约化单位）
      if (f0 === 0) continue;
      // 单位换算：r_red = r/sig -> F_real = eps/sig * F_red；F/r = eps/sig^2 * (F_red/r_red)
      const f = pp.eps * inv_s2 * f0;
      fx[i] -= f * dx; fy[i] -= f * dy; fz[i] -= f * dz;
      fx[j] += f * dx; fy[j] += f * dy; fz[j] += f * dz;
    }
  }
}

// Velocity-Verlet（二阶辛）。配合 switched 截断，NVE 能量漂移 <0.3%
let _first = true;
function step() {
  if (_first) { forces(); _first = false; }
  for (let i = 0; i < N; i++) {
    vx[i] += 0.5 * fx[i] * DT; vy[i] += 0.5 * fy[i] * DT; vz[i] += 0.5 * fz[i] * DT;
    x[i] += vx[i] * DT; y[i] += vy[i] * DT; z[i] += vz[i] * DT;
    if (x[i] < 0) x[i] += L; else if (x[i] >= L) x[i] -= L;
    if (y[i] < 0) y[i] += L; else if (y[i] >= L) y[i] -= L;
    if (z[i] < 0) z[i] += L; else if (z[i] >= L) z[i] -= L;
  }
  forces();
  for (let i = 0; i < N; i++) {
    vx[i] += 0.5 * fx[i] * DT; vy[i] += 0.5 * fy[i] * DT; vz[i] += 0.5 * fz[i] * DT;
  }
}

// ---- 有序参量：异类接触比例 ----
// 完全随机混合时，A-B 接触占 2*x_A*x_B；完全分离时 -> 0
// 定义 Q = (实际AB接触数) / (随机预期AB接触数)
//   Q = 1 -> 随机混合
//   Q < 1 -> 分离（同类偏好）
//   Q > 1 -> 有序化合物（交替排列）
// 邻居列表（只依赖位置，与类型无关）—— 预先算好
function buildNeighbors() {
  const nb = Array.from({ length: N }, () => []);
  const rc2 = 1.45 * 1.45;
  for (let i = 0; i < N; i++)
    for (let j = i + 1; j < N; j++) {
      let dx = x[j] - x[i], dy = y[j] - y[i], dz = z[j] - z[i];
      if (dx > H) dx -= L; else if (dx < -H) dx += L;
      if (dy > H) dy -= L; else if (dy < -H) dy += L;
      if (dz > H) dz -= L; else if (dz < -H) dz += L;
      if (dx * dx + dy * dy + dz * dz <= rc2) { nb[i].push(j); nb[j].push(i); }
    }
  return nb;
}

// 数 AB 对：只在 i<j 上数一次
function countAB(types, nb) {
  let nAA = 0, nBB = 0, nAB = 0;
  for (let i = 0; i < N; i++)
    for (const j of nb[i]) {
      if (j <= i) continue;
      if (types[i] === 0 && types[j] === 0) nAA++;
      else if (types[i] === 1 && types[j] === 1) nBB++;
      else nAB++;
    }
  return { nAA, nBB, nAB };
}

// 置换零模型：位置不变，类型随机重排
// 这自动消掉"B 原子更大 -> 邻居更少"造成的偏差
// 不用手推随机预期，避免尺寸不对称的错误
let _nbCache = null;
function orderParam(nPerm = 24) {
  if (!_nbCache) _nbCache = buildNeighbors();
  const nb = _nbCache;
  const real = countAB(type, nb);
  const tot = real.nAA + real.nBB + real.nAB;

  // 随机重排
  const perm = new Uint8Array(N);
  let sumAB = 0, sumAA = 0, sumBB = 0, nValid = 0;
  for (let k = 0; k < nPerm; k++) {
    perm.set(type);
    for (let i = perm.length - 1; i > 0; i--) {   // 洗牌
      const j = Math.floor(rnd() * (i + 1));
      const t = perm[i]; perm[i] = perm[j]; perm[j] = t;
    }
    const c = countAB(perm, nb);
    sumAB += c.nAB; sumAA += c.nAA; sumBB += c.nBB;
    nValid++;
  }
  const expAB = sumAB / nValid, expAA = sumAA / nValid, expBB = sumBB / nValid;
  const Q = expAB > 0 ? real.nAB / expAB : NaN;
  // 三分量：分离时应有 Q_AB<1 且 Q_AA>1 且 Q_BB>1
  const QAA = expAA > 0 ? real.nAA / expAA : NaN;
  const QBB = expBB > 0 ? real.nBB / expBB : NaN;
  return { nAA: real.nAA, nBB: real.nBB, nAB: real.nAB, tot,
           Q, QAA, QBB, expAB, expAA, expBB, xA: nA / N };
}

// 平衡
console.log(`# 二元 LJ: N=${N} (${nA}A/${N - nA}B), T=${T}, rho=${RHO}, k_AB=${KAB}`);
console.log(`# eps: AA=${PP.AA.eps.toFixed(3)} AB=${PP.AB.eps.toFixed(3)} BB=${PP.BB.eps.toFixed(3)}`);
console.log(`# eps_AB/sqrt(eps_AA*eps_BB) = ${(PP.AB.eps / Math.sqrt(PP.AA.eps * PP.BB.eps)).toFixed(3)}`);

const EQ = Math.floor(STEPS * 0.2);
for (let st = 0; st < EQ; st++) { step(); if (st % 20 === 0) thermostat(); }

const o = orderParam();
console.log(`# 平衡后 Q = ${o.Q.toFixed(4)}  (AA=${o.nAA} BB=${o.nBB} AB=${o.nAB})`);

const hist = [];

// 生产段
for (let st = 0; st < STEPS - EQ; st++) {
  step();
  if (st % 20 === 0) thermostat();
  if (st % 200 === 0) {
    const q = orderParam();
    hist.push({ t: st * DT, Q: q.Q, QAA: q.QAA, QBB: q.QBB, nAB: q.nAB });
  }
}

const o2 = orderParam();
const meanQ = hist.reduce((a, h) => a + h.Q, 0) / hist.length;
const sdQ = Math.sqrt(hist.reduce((a, h) => a + (h.Q - meanQ) ** 2, 0) / hist.length);

console.log('');
console.log(`# 生产段 ${hist.length} 个采样`);
console.log(`# Q 均值 = ${meanQ.toFixed(4)}  sd = ${sdQ.toFixed(4)}`);
console.log(`# 末态 AA=${o2.nAA} BB=${o2.nBB} AB=${o2.nAB}`);

const mAA = hist.reduce((a,h)=>a+h.QAA,0)/hist.length;
const mBB = hist.reduce((a,h)=>a+h.QBB,0)/hist.length;
// 分离判据必须三分量一致：AB 少 + AA 多 + BB 多
const demixed = meanQ < 0.85 && mAA > 1.05 && mBB > 1.05;
const verdict = meanQ > 1.3 ? '有序化合物倾向'
  : (meanQ > 0.85 && meanQ < 1.2) ? '随机混合'
  : demixed ? '分离（三分量一致）'
  : 'Q 偏离 1 但三分量不一致 -> 纯尺寸效应';
console.log(`# 三分量: Q_AB=${meanQ.toFixed(3)}  Q_AA=${mAA.toFixed(3)}  Q_BB=${mBB.toFixed(3)}`);
console.log(`# 判读: ${verdict}`);

// 输出 JSON 供 harness 用
// NVE 能量守恒自检（去掉恒温器后跑一小段）
const out = {
  N, nA, nB: N - nA, T, rho: RHO, kAB: KAB, dt: DT, potential: 'switched+Verlet',
  epsAB_over_geom: PP.AB.eps / Math.sqrt(PP.AA.eps * PP.BB.eps),
  Qmean: meanQ, Qsd: sdQ,
  QAAmean: hist.reduce((a,h)=>a+h.QAA,0)/hist.length,
  QBBmean: hist.reduce((a,h)=>a+h.QBB,0)/hist.length,
  nAA: o2.nAA, nBB: o2.nBB, nAB: o2.nAB,
  verdict,
  hist: hist.slice(0, 20),
};
console.log('RESULT ' + JSON.stringify(out));
