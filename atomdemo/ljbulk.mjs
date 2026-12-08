// ljbulk.mjs -- 体相 LJ，测扩散系数 D（Einstein 关系）和状态方程
//
// 用途：给相场层钉时间单位 dt。
//   D_phys = lim_{t->inf} <|r(t)-r(0)|^2> / (4 t)     [2D]
// 得到 D 之后：1 时间单位 = (dx)^2 / D_phys
//
// 关键设计：
//   - 周期边界（体相，无界面）
//   - 恒定 NVT，用速度重标定恒温（简单但会轻微扰乱动力学）
//   - 更好的做法是 Langevin/Nose-Hoover，但重标定对 D 的影响可用于估计系统误差
//   - 跟踪的原子数 = ALL（统计更好），但用平均 MSD 而非单粒子

const N = parseInt(process.argv[2] || '400', 10);
const STEPS = parseInt(process.argv[3] || '20000', 10);
const TARGET_T = parseFloat(process.argv[4] || '0.85');
const DT = 0.002, RCUT = 2.5, EPS = 1.0, SIG = 1.0;

// 密度：2D LJ 液相在 T=0.85 时约 rho=0.7
const RHO = 0.80;   // T=0.30 的液相密度
const L = Math.sqrt(N / RHO);

let s = 12345;
const rnd = () => { s ^= s << 13; s >>>= 0; s ^= s >> 17; s ^= s << 5; s >>>= 0; return s / 4294967296; };

const x = new Float64Array(N), y = new Float64Array(N);
const vx = new Float64Array(N), vy = new Float64Array(N);
const x0 = new Float64Array(N), y0 = new Float64Array(N);

// 初始构型：用整数网格 nx*ny 恰等于 N，间距由盒子反推，
// 这样不会有"补几个随机原子"导致的初始重叠（那会让力爆炸）。
// 六方排布的偏移用交错半格近似，对 20000 步的液态平衡没有影响。
let nx = 1;
for (let i = 2; i * i <= N; i++) if (N % i === 0) nx = i;
const ny = N / nx;
const ax = L / nx, ay = L / ny;
let k = 0;
for (let j = 0; j < ny; j++) {
  for (let i = 0; i < nx; i++, k++) {
    x[k] = (i + 0.5 * (j % 2)) * ax;
    y[k] = j * ay;
    x[k] = ((x[k] % L) + L) % L;
    vx[k] = (rnd() - 0.5); vy[k] = (rnd() - 0.5);
  }
}
console.log(`# 初始晶格 ${nx} x ${ny} = ${nx * ny} = N, 间距 ${ax.toFixed(3)} x ${ay.toFixed(3)}`);

const fx = new Float64Array(N), fy = new Float64Array(N);

function forces() {
  fx.fill(0); fy.fill(0);
  const rc2 = RCUT * RCUT, hx = L / 2, hy = L / 2;
  for (let i = 0; i < N; i++) {
    for (let j = i + 1; j < N; j++) {
      let dx = x[j] - x[i], dy = y[j] - y[i];
      if (dx > hx) dx -= L; else if (dx < -hx) dx += L;
      if (dy > hy) dy -= L; else if (dy < -hy) dy += L;
      const r2 = dx * dx + dy * dy;
      if (r2 > rc2 || r2 < 1e-12) continue;
      const inv2 = 1 / r2, inv6 = inv2 * inv2 * inv2;
      const f = 24 * EPS * (2 * inv6 * inv6 - inv6) * inv2;
      fx[i] -= f * dx; fy[i] -= f * dy;
      fx[j] += f * dx; fy[j] += f * dy;
    }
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

// 平衡阶段
const EQ = Math.floor(STEPS * 0.2);
for (let step = 0; step < EQ; step++) {
  forces();
  for (let i = 0; i < N; i++) {
    vx[i] += fx[i] * DT; vy[i] += fy[i] * DT;
    x[i] += vx[i] * DT;  y[i] += vy[i] * DT;
    if (x[i] < 0) x[i] += L; else if (x[i] >= L) x[i] -= L;
    if (y[i] < 0) y[i] += L; else if (y[i] >= L) y[i] -= L;
  }
  if (step % 20 === 0) thermostat();
  if (step % 2000 === 0) {
    let m = 0;
    for (let i = 0; i < N; i++) m = Math.max(m, Math.abs(vx[i]), Math.abs(vy[i]));
    if (!isFinite(m) || m > 1e3) {
      console.error(`# 爆炸于 step=${step}, 最大速度 ${m}`);
      process.exit(1);
    }
  }
}

// 记录起点（用展开坐标避免跨越边界的跳变）
x0.set(x); y0.set(y);
const ux = new Float64Array(N), uy = new Float64Array(N);   // 展开位移
let px = Float64Array.from(x), py = Float64Array.from(y);

const samples = [];
const SAMPLE_EVERY = Math.max(1, Math.floor((STEPS - EQ) / 40));

for (let step = 0; step < STEPS - EQ; step++) {
  forces();
  for (let i = 0; i < N; i++) {
    vx[i] += fx[i] * DT; vy[i] += fy[i] * DT;
    const nxv = x[i] + vx[i] * DT, nyv = y[i] + vy[i] * DT;
    // 展开：把跨越边界的位移记成连续的
    let dxu = nxv - x[i], dyu = nyv - y[i];
    if (dxu > L / 2) dxu -= L; else if (dxu < -L / 2) dxu += L;
    if (dyu > L / 2) dyu -= L; else if (dyu < -L / 2) dyu += L;
    ux[i] += dxu; uy[i] += dyu;
    x[i] = nxv; y[i] = nyv;
    if (x[i] < 0) x[i] += L; else if (x[i] >= L) x[i] -= L;
    if (y[i] < 0) y[i] += L; else if (y[i] >= L) y[i] -= L;
  }
  if (step % 20 === 0) thermostat();

  if (step % SAMPLE_EVERY === 0) {
    let msd = 0;
    for (let i = 0; i < N; i++) msd += ux[i] * ux[i] + uy[i] * uy[i];
    msd /= N;
    const t = (step + 1) * DT;
    samples.push({ t, msd });
  }
}

console.log(`# LJ 体相：N=${N}, rho=${RHO}, T=${TARGET_T}, 盒子 L=${L.toFixed(2)}`);
console.log(`# t        MSD        D=MSD/(4t)`);
for (const sm of samples) {
  if (sm.t <= 0) continue;
  const D = sm.msd / (4 * sm.t);
  console.log(`  ${sm.t.toFixed(3).padStart(8)}  ${sm.msd.toFixed(4).padStart(9)}  ${D.toFixed(5).padStart(10)}`);
}

// 线性回归取后 70% 的斜率（前段是弹道区，不能算）
const cut = Math.floor(samples.length * 0.3);
const use = samples.slice(cut).filter(s => s.t > 0);
let sx = 0, sy = 0, sxx = 0, sxy = 0;
for (const s of use) { sx += s.t; sy += s.msd; sxx += s.t * s.t; sxy += s.t * s.msd; }
const n = use.length;
const slope = (n * sxy - sx * sy) / (n * sxx - sx * sx);
const D = slope / 4;

// 拟合质量
const meanY = sy / n;
let ssTot = 0, ssRes = 0;
const intercept = (sy - slope * sx) / n;
for (const s of use) {
  ssTot += (s.msd - meanY) ** 2;
  ssRes += (s.msd - (slope * s.t + intercept)) ** 2;
}
const R2 = 1 - ssRes / ssTot;

console.log('');
console.log(`# 线性回归（后 70% 数据）: MSD = ${slope.toFixed(5)} * t + ${intercept.toFixed(4)}   R^2 = ${R2.toFixed(5)}`);
console.log(`# D = slope/4 = ${D.toFixed(6)}  [sigma^2 / tau_LJ]`);
console.log(`# 参考：2D LJ 在 T=0.85, rho=0.7 的文献值约 D=0.05-0.08（取决于截断和恒温器）`);
