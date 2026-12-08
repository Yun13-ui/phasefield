// selection.mjs -- "筛选"：有限能量池下的资源竞争
//
// 这是 ALife 的核心机制。设计：
//
// 1. 系统里有一个【全局能量池】E_pool，容量有限，按固定速率补充
// 2. 每个团簇（cluster）每步消耗能量：E_cost = k * N_atoms * T
// 3. 能量不足时，最"贵"的团簇被随机剥离原子（死亡）
// 4. 团簇分裂/合并自然发生（由 MD 动力学决定）
//
// 判据：
//   - 无能量限制时，团簇数/尺寸持续增长
//   - 有能量限制时，人口稳定在某水平（承载量）
//   - 承载量随供给速率变化（单调）
//
// 这是一个"选择"判据：谁能活下来不由我指定，由能量收支决定

const N = 512, RHO = 0.8, L = Math.cbrt(N / RHO), H = L / 2;
const RCUT = 2.5, DT = 0.002, HX = H, HY = H, HZ = H;

const SUPPLY = parseFloat(process.argv[2] || '0');        // 每步补充的能量
const GHOST = parseFloat(process.argv[3] || '0.02');      // 每个原子每步的基础消耗
const STEPS = parseInt(process.argv[4] || '4000', 10);
const SEED = parseInt(process.argv[5] || '11', 10);

let s = SEED;
const rnd = () => { s ^= s << 13; s >>>= 0; s ^= s >> 17; s ^= s << 5; s >>>= 0; return s / 4294967296; };

const x = new Float64Array(N), y = new Float64Array(N), z = new Float64Array(N);
const vx = new Float64Array(N), vy = new Float64Array(N), vz = new Float64Array(N);
const fx = new Float64Array(N), fy = new Float64Array(N), fz = new Float64Array(N);
const alive = new Uint8Array(N).fill(1);

const nSide = Math.round(Math.cbrt(N));
const a0 = L / nSide;
let k = 0;
for (let iz = 0; iz < nSide && k < N; iz++)
  for (let iy = 0; iy < nSide && k < N; iy++)
    for (let ix = 0; ix < nSide && k < N; ix++, k++) {
      x[k] = (ix + 0.5) * a0; y[k] = (iy + 0.5) * a0; z[k] = (iz + 0.5) * a0;
      vx[k] = (rnd() - 0.5); vy[k] = (rnd() - 0.5); vz[k] = (rnd() - 0.5);
    }

// switched 势
const SW = 0.5, RSW = RCUT - SW;
const Vraw = (r2) => { const i6 = (1 / r2) ** 3; return 4 * (i6 * i6 - i6); };
const draw = (r2) => { const i2 = 1 / r2, i6 = i2 * i2 * i2; return 24 * (2 * i6 * i6 - i6) * i2; };
const Sw = (r) => { if (r >= RCUT) return 0; if (r <= RSW) return 1; const t = (r - RSW) / SW; return 1 - (10 * t ** 3 - 15 * t ** 4 + 6 * t ** 5); };
const dSw = (r) => { if (r >= RCUT || r <= RSW) return 0; const t = (r - RSW) / SW; return -(30 * t ** 2 - 60 * t ** 3 + 30 * t ** 4) / SW; };
function FoverR(r2) {
  if (r2 >= RCUT * RCUT) return 0;
  const r = Math.sqrt(r2), dVdr = -draw(r2) * r, dV = dVdr * Sw(r) + Vraw(r2) * dSw(r);
  return -dV / r;
}

function forces() {
  fx.fill(0); fy.fill(0); fz.fill(0);
  for (let i = 0; i < N; i++) {
    if (!alive[i]) continue;
    for (let j = i + 1; j < N; j++) {
      if (!alive[j]) continue;
      let dx = x[j] - x[i], dy = y[j] - y[i], dz = z[j] - z[i];
      if (dx > HX) dx -= L; else if (dx < -HX) dx += L;
      if (dy > HY) dy -= L; else if (dy < -HY) dy += L;
      if (dz > HZ) dz -= L; else if (dz < -HZ) dz += L;
      const r2 = dx * dx + dy * dy + dz * dz;
      if (r2 < 1e-12) continue;
      const f = FoverR(r2);
      if (f === 0) continue;
      fx[i] -= f * dx; fy[i] -= f * dy; fz[i] -= f * dz;
      fx[j] += f * dx; fy[j] += f * dy; fz[j] += f * dz;
    }
  }
}

const nAlive = () => { let c = 0; for (let i = 0; i < N; i++) if (alive[i]) c++; return c; };
const temp = () => {
  let ke = 0, n = 0;
  for (let i = 0; i < N; i++) if (alive[i]) { ke += vx[i] ** 2 + vy[i] ** 2 + vz[i] ** 2; n++; }
  return n ? 2 * ke / (3 * n) : 0;
};
function thermostat(Tt) {
  const T = temp(); if (T < 1e-12) return;
  const lam = Math.sqrt(Tt / T);
  for (let i = 0; i < N; i++) if (alive[i]) { vx[i] *= lam; vy[i] *= lam; vz[i] *= lam; }
}

function step() {
  forces();
  for (let i = 0; i < N; i++) {
    if (!alive[i]) continue;
    vx[i] += 0.5 * fx[i] * DT; vy[i] += 0.5 * fy[i] * DT; vz[i] += 0.5 * fz[i] * DT;
    x[i] += vx[i] * DT; y[i] += vy[i] * DT; z[i] += vz[i] * DT;
    if (x[i] < 0) x[i] += L; else if (x[i] >= L) x[i] -= L;
    if (y[i] < 0) y[i] += L; else if (y[i] >= L) y[i] -= L;
    if (z[i] < 0) z[i] += L; else if (z[i] >= L) z[i] -= L;
  }
  forces();
  for (let i = 0; i < N; i++) {
    if (!alive[i]) continue;
    vx[i] += 0.5 * fx[i] * DT; vy[i] += 0.5 * fy[i] * DT; vz[i] += 0.5 * fz[i] * DT;
  }
}

// 连通团簇（用截断半径做并查集）
function clusters() {
  const parent = new Int32Array(N);
  for (let i = 0; i < N; i++) parent[i] = i;
  const find = (a) => { while (parent[a] !== a) { parent[a] = parent[parent[a]]; a = parent[a]; } return a; };
  const uni = (a, b) => { a = find(a); b = find(b); if (a !== b) parent[a] = b; };
  const rc2 = 1.45 * 1.45;
  for (let i = 0; i < N; i++) {
    if (!alive[i]) continue;
    for (let j = i + 1; j < N; j++) {
      if (!alive[j]) continue;
      let dx = x[j] - x[i], dy = y[j] - y[i], dz = z[j] - z[i];
      if (dx > HX) dx -= L; else if (dx < -HX) dx += L;
      if (dy > HY) dy -= L; else if (dy < -HY) dy += L;
      if (dz > HZ) dz -= L; else if (dz < -HZ) dz += L;
      if (dx * dx + dy * dy + dz * dz <= rc2) uni(i, j);
    }
  }
  const groups = new Map();
  for (let i = 0; i < N; i++) {
    if (!alive[i]) continue;
    const r = find(i);
    if (!groups.has(r)) groups.set(r, []);
    groups.get(r).push(i);
  }
  return [...groups.values()].sort((a, b) => b.length - a.length);
}

// 主循环
let E_pool = N * GHOST * 10;      // 初始给 10 步的存量
const hist = [];

for (let st = 0; st < STEPS; st++) {
  step();
  if (st % 10 === 0) thermostat(1.0);

  // 能量记账
  const n = nAlive();
  const cost = GHOST * n;
  E_pool += SUPPLY - cost;

  // 能量耗尽 => 杀掉最大的团簇（最"贵"的）
  if (E_pool < 0) {
    const cs = clusters();
    if (cs.length && cs[0].length > 1) {
      // 从最大团簇里剥离 1% 的原子
      const victim = cs[0];
      const nKill = Math.max(1, Math.floor(victim.length * 0.01));
      for (let q = 0; q < nKill; q++) {
        alive[victim[Math.floor(rnd() * victim.length)]] = 0;
      }
    }
    E_pool = 0;
  }

  if (st % Math.floor(STEPS / 12) === 0) {
    const cs = clusters();
    hist.push({ st, n: nAlive(), pool: E_pool, nClusters: cs.length, biggest: cs[0]?.length ?? 0 });
  }
}

const cs = clusters();
const out = {
  N, rho: RHO, supply: SUPPLY, ghost: GHOST, steps: STEPS,
  finalAlive: nAlive(),
  finalPool: E_pool,
  finalClusters: cs.length,
  biggestCluster: cs[0]?.length ?? 0,
  clusterSizes: cs.slice(0, 8).map(c => c.length),
  hist,
};
console.log(`# N=${N}, supply=${SUPPLY}/步, 每原子消耗=${GHOST}/步`);
console.log(`# 存活 ${out.finalAlive}/${N}  团簇 ${out.finalClusters} 个  最大 ${out.biggestCluster}`);
console.log(`# 团簇尺寸: ${out.clusterSizes.join(', ')}`);
console.log('RESULT ' + JSON.stringify(out));
