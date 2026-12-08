// 原子级 → 场级：用 Lennard-Jones 2D 液滴，量出"界面"到底是什么
//
// 这一步要回答的问题：不用原子，怎么模拟物质？
// 答案：原子还在，只是被"数"掉了。密度场 rho(x) = 体积元里有多少原子。
//       界面宽 w 不是参数，是 LJ 的吸引-排斥平衡决定的输出。
//
// 规模限制：这是 demo，N 个原子，O(N^2) 力计算。N=400 -> 16 万对，够快。
// 真正的 MD 要 N=10^5~10^6，那就必须上 GPU/服务器。

const N = parseInt(process.argv[2] || '400', 10);
const STEPS = parseInt(process.argv[3] || '3000', 10);
const DT = 0.005, RCUT = 2.5, EPS = 1.0, SIG = 1.0;

let s = 12345;
const rnd = () => { s ^= s << 13; s >>>= 0; s ^= s >> 17; s ^= s << 5; s >>>= 0; return s / 4294967296; };

// 初始：把 N 个原子放在中心，方晶格 + 小抖动（液态起点）
const L = 40;   // 盒子边长（LJ 单位）
let x = new Float64Array(N), y = new Float64Array(N);
let vx = new Float64Array(N), vy = new Float64Array(N);
const side = Math.ceil(Math.sqrt(N));
const a0 = 1.12;                        // LJ 平衡间距
const off = (L - side * a0) / 2 + a0 / 2;
for (let i = 0; i < N; i++) {
  const gx = i % side, gy = Math.floor(i / side);
  x[i] = off + gx * a0 + (rnd() - 0.5) * 0.1;
  y[i] = off + gy * a0 + (rnd() - 0.5) * 0.1;
  vx[i] = (rnd() - 0.5) * 0.5; vy[i] = (rnd() - 0.5) * 0.5;
}

const fx = new Float64Array(N), fy = new Float64Array(N);

function forces() {
  fx.fill(0); fy.fill(0);
  const rc2 = RCUT * RCUT;
  // 液滴在真空里 -> 没有周期边界，用开放边界 + 弱约束把蒸汽拉回来没有意义，
  // 就让它自然蒸发一部分，看到的表面更真实。
  for (let i = 0; i < N; i++) {
    for (let j = i + 1; j < N; j++) {
      const dx = x[j] - x[i], dy = y[j] - y[i];
      // 开放边界：不折回。液滴悬在真空里，蒸发掉的原子就飞走（外面是墙）。
      // 用最小镜像会把液滴折到自己身上（直径 22 > L/2 = 20 时就错乱）。
      const r2 = dx * dx + dy * dy;
      if (r2 > rc2 || r2 < 1e-12) continue;
      const inv2 = 1 / r2, inv6 = inv2 * inv2 * inv2;
      const f = 24 * EPS * (2 * inv6 * inv6 - inv6) * inv2;   // F/r
      const fxv = f * dx, fyv = f * dy;
      fx[i] -= fxv; fy[i] -= fyv;
      fx[j] += fxv; fy[j] += fyv;
    }
  }
}

// 恒温器：简单速度重标定到 T=0.8（液-气共存区）
const TARGET_T = 0.30;   // 2D LJ 临界温度约 0.5，必须低于它才有液滴
function thermostat() {
  let ke = 0;
  for (let i = 0; i < N; i++) ke += vx[i] * vx[i] + vy[i] * vy[i];
  const T = ke / (2 * N);           // 2D: KE = N*T
  if (T < 1e-9) return;
  const lam = Math.sqrt(TARGET_T / T);
  for (let i = 0; i < N; i++) { vx[i] *= lam; vy[i] *= lam; }
}

// 密度网格：这就是"场"
const G = 40, dxg = L / G;
function density() {
  const rho = new Float64Array(G * G);
  for (let i = 0; i < N; i++) {
    const gx = Math.min(G - 1, Math.max(0, Math.floor(x[i] / dxg)));
    const gy = Math.min(G - 1, Math.max(0, Math.floor(y[i] / dxg)));
    rho[gy * G + gx] += 1;
  }
  for (let k = 0; k < rho.length; k++) rho[k] /= (dxg * dxg);   // 面密度
  return rho;
}

for (let step = 0; step < STEPS; step++) {
  forces();
  for (let i = 0; i < N; i++) {
    vx[i] += fx[i] * DT; vy[i] += fy[i] * DT;
    x[i] += vx[i] * DT;  y[i] += vy[i] * DT;
    // 硬墙（防止飞太远）
    if (x[i] < 0.5) { x[i] = 0.5; vx[i] = Math.abs(vx[i]); }
    if (x[i] > L - 0.5) { x[i] = L - 0.5; vx[i] = -Math.abs(vx[i]); }
    if (y[i] < 0.5) { y[i] = 0.5; vy[i] = Math.abs(vy[i]); }
    if (y[i] > L - 0.5) { y[i] = L - 0.5; vy[i] = -Math.abs(vy[i]); }
  }
  if (step % 10 === 0) thermostat();
}

// ---- 输出：径向密度剖面 = 相场里的 phi(r) ----
let cx = 0, cy = 0;
for (let i = 0; i < N; i++) { cx += x[i]; cy += y[i]; }
cx /= N; cy /= N;

const NR = 40, dr = 0.5;   // 必须盖住液滴半径(约13)+界面
const shell = new Float64Array(NR), area = new Float64Array(NR);
for (let i = 0; i < N; i++) {
  const r = Math.hypot(x[i] - cx, y[i] - cy);
  const k = Math.floor(r / dr);
  if (k < NR) shell[k]++;
}
for (let k = 0; k < NR; k++) {
  const r0 = k * dr, r1 = r0 + dr;
  area[k] = Math.PI * (r1 * r1 - r0 * r0);   // 2D 环形面积
}

const rhoBulk = 1 / (1.12 * 1.12);   // 密堆面密度
console.log(`# Lennard-Jones 2D 液滴：N=${N}, ${STEPS} 步, T=${TARGET_T}`);
console.log(`# 体相面密度 (a0=1.12) = ${rhoBulk.toFixed(4)}`);
console.log(`# r      rho(r)    rho/rho_bulk   phi_equiv=2*rho/rho_bulk-1`);
const prof = [];
for (let k = 1; k < NR; k++) {
  const rho = shell[k] / area[k];
  const norm = rho / rhoBulk;
  const phi = 2 * Math.min(norm, 1.2) - 1;
  prof.push({ r: (k + 0.5) * dr, rho, norm, phi });
  console.log(`  ${((k + 0.5) * dr).toFixed(2).padStart(5)}  ${rho.toFixed(4).padStart(7)}  ${norm.toFixed(3).padStart(8)}  ${phi.toFixed(3).padStart(10)}`);
}

// ---- 拟合界面宽：对 phi 拟合 tanh((R-r)/w) ----
let best = null;
for (let w = 0.2; w <= 4; w += 0.02) {
  for (let R = 1; R <= NR * dr; R += 0.05) {
    let e = 0, n = 0;
    for (const p of prof) {
      if (p.norm > 1.15) continue;        // 跳过体相（那里 phi 被截断）
      const t = Math.tanh((R - p.r) / w);
      e += (t - p.phi) ** 2; n++;
    }
    if (n < 4) continue;
    e /= n;
    if (!best || e < best.err) best = { R, w, err: e };
  }
}
console.log('');
console.log(`# 拟合 tanh((R-r)/w):  R = ${best.R.toFixed(2)}  w = ${best.w.toFixed(3)} (LJ 单位)  残差 ${best.err.toExponential(2)}`);
console.log(`# 对照：LJ 的 sigma = 1.0，所以界面宽约 ${(best.w / SIG).toFixed(2)} sigma`);
console.log(`# 相场模型里 w = sqrt(2*kappa) = 2 格。要让两者对应：1 格 = ${(best.w / 2).toFixed(3)} LJ 单位`);
