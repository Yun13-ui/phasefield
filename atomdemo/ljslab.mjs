// LJ 平板界面：直接测"液-气界面"的本征宽度，避开曲率干扰
//
// 为什么需要这个：液滴的 tanh 拟合会被曲率污染（Laplace 压力压低液滴内密度，
// 拟合出的 w 随 N 变）。平板界面没有曲率，测出来的 w 才是材料常数。
//
// 盒子 x: [0, Lx) 周期性（模拟无限大液膜）
// 盒子 y: [0, Ly) 有墙，液体在中间形成一层膜，上下各有一个液-气界面

const N = parseInt(process.argv[2] || '800', 10);
const STEPS = parseInt(process.argv[3] || '6000', 10);
const TARGET_T = parseFloat(process.argv[4] || '0.70');
const DT = 0.005, RCUT = 2.5, EPS = 1.0, SIG = 1.0;

// Lx 要够大让液膜变薄；Ly 要够高留出真空
const Lx = 60, Ly = 70;

let s = 12345;
const rnd = () => { s ^= s << 13; s >>>= 0; s ^= s >> 17; s ^= s << 5; s >>>= 0; return s / 4294967296; };

const x = new Float64Array(N), y = new Float64Array(N);
const vx = new Float64Array(N), vy = new Float64Array(N);

// 初始：把 N 个原子密堆成中间一层膜
const a0 = 1.12;
const nx = Math.floor(Lx / a0);
const ny = Math.ceil(N / nx);
const y0 = (Ly - ny * a0) / 2;
let k = 0;
for (let j = 0; j < ny && k < N; j++)
  for (let i = 0; i < nx && k < N; i++, k++) {
    x[k] = (i + 0.5) * a0 + (rnd() - 0.5) * 0.05;
    y[k] = y0 + (j + 0.5) * a0 + (rnd() - 0.5) * 0.05;
    vx[k] = (rnd() - 0.5) * 0.3; vy[k] = (rnd() - 0.5) * 0.3;
  }

const fx = new Float64Array(N), fy = new Float64Array(N);

function forces() {
  fx.fill(0); fy.fill(0);
  const rc2 = RCUT * RCUT;
  for (let i = 0; i < N; i++) {
    for (let j = i + 1; j < N; j++) {
      let dx = x[j] - x[i];
      let dy = y[j] - y[i];
      // x 方向周期，y 方向开放
      if (dx > Lx / 2) dx -= Lx; else if (dx < -Lx / 2) dx += Lx;
      const r2 = dx * dx + dy * dy;
      if (r2 > rc2 || r2 < 1e-12) continue;
      const inv2 = 1 / r2, inv6 = inv2 * inv2 * inv2;
      const f = 24 * EPS * (2 * inv6 * inv6 - inv6) * inv2;
      const fxv = f * dx, fyv = f * dy;
      fx[i] -= fxv; fy[i] -= fyv;
      fx[j] += fxv; fy[j] += fyv;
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

for (let step = 0; step < STEPS; step++) {
  forces();
  for (let i = 0; i < N; i++) {
    vx[i] += fx[i] * DT; vy[i] += fy[i] * DT;
    x[i] += vx[i] * DT;  y[i] += vy[i] * DT;
    if (x[i] < 0) x[i] += Lx; else if (x[i] >= Lx) x[i] -= Lx;
    if (y[i] < 0.5) { y[i] = 0.5; vy[i] = Math.abs(vy[i]); }
    if (y[i] > Ly - 0.5) { y[i] = Ly - 0.5; vy[i] = -Math.abs(vy[i]); }
  }
  if (step % 10 === 0) thermostat();
}

// 沿 y 分 bin，算密度剖面（对 x 平均 -> 平板界面）
const NB = 70, dy = Ly / NB;   // 1 bin = 1 sigma
const cnt = new Float64Array(NB);
for (let i = 0; i < N; i++) {
  const b = Math.min(NB - 1, Math.max(0, Math.floor(y[i] / dy)));
  cnt[b]++;
}
const rhoBulk = 1 / (a0 * a0);

// 找到液膜中心（最密的 bin 段）
let yc = 0, best = -1;
for (let b = 0; b < NB; b++) if (cnt[b] > best) { best = cnt[b]; yc = (b + 0.5) * dy; }

console.log(`# LJ 平板界面：N=${N}, ${STEPS} 步, T=${TARGET_T}, 液膜中心 y=${yc.toFixed(1)}`);
console.log(`# 体相面密度 = ${rhoBulk.toFixed(4)}`);
console.log(`# y      rho     rho/rho_bulk    phi=2*rho/rho_bulk-1`);

const prof = [];
for (let b = 0; b < NB; b++) {
  const rho = cnt[b] / (Lx * dy);
  const norm = rho / rhoBulk;
  const phi = 2 * Math.min(norm, 1.3) - 1;
  prof.push({ y: (b + 0.5) * dy, rho, norm, phi });
}

for (const p of prof) {
  const bar = '#'.repeat(Math.round(Math.max(0, p.norm) * 20));
  console.log(`  ${p.y.toFixed(2).padStart(5)}  ${p.rho.toFixed(3).padStart(6)}  ${p.norm.toFixed(3).padStart(8)}    ${p.phi.toFixed(2).padStart(6)} ${bar}`);
}

// 拟合上半界面：phi = tanh((y - y_if)/w)
const half = prof.filter(p => p.y > yc + 2 && p.norm < 1.2);
let fit = null;
for (let w = 0.2; w <= 5; w += 0.02) {
  for (let yif = yc + 2; yif <= Ly - 2; yif += 0.1) {
    let e = 0, n = 0;
    for (const p of half) {
      const t = tanh((yif - p.y) / w);
      e += (t - p.phi) ** 2; n++;
    }
    if (n < 5) continue;
    e /= n;
    if (!fit || e < fit.err) fit = { yif, w, err: e, n };
  }
}
function tanh(z) { return Math.tanh(z); }

if (!fit) {
  console.log('\n# 拟合失败：没有找到有效界面（检查液膜是否填满盒子）');
  process.exit(1);
}
console.log('');
console.log(`# 拟合界面: y_if = ${fit.yif.toFixed(2)}  w = ${fit.w.toFixed(3)} sigma   残差 ${fit.err.toExponential(2)} (n=${fit.n})`);
console.log(`# 10-90 宽度 = 2*w*atanh(0.8) = ${(2 * fit.w * Math.atanh(0.8)).toFixed(2)} sigma`);
console.log('');
console.log(`# => 相场里 w = sqrt(2*kappa)。若 1 格 = 1 sigma，kappa 应为 ${(fit.w ** 2 / 2).toFixed(2)}`);
