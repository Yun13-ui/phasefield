// energy_source.mjs -- "加个能量提供"：三种能量注入方式的对比
//
// 用户原始想法："最多再加个能量提供"
//
// 三种物理上真实的方式：
//   1. 恒温器 (Nose-Hoover / 速度重标定)  -- 粒子与热浴交换能量
//   2. 外场（电场/重力）                  -- 定向做功
//   3. 局部热源（激光/焦耳热）             -- 空间不均匀的能量注入
//
// 核心区别：前两种是"均匀"的，第三种会驱动结构（温差 -> 热泳/对流）
//
// 判据：
//   - 恒温器：温度应稳定在目标值，能量注入功率 = 能量流出功率
//   - 局部热源：必须产生稳定的温度梯度（否则没接对）

const N = 512, RHO = 0.8, L = Math.cbrt(N / RHO), H = L / 2;
const RCUT = 2.5, DT = 0.002;
const HX = H, HY = H, HZ = H;

let s = 7;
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
      vx[k] = (rnd() - 0.5); vy[k] = (rnd() - 0.5); vz[k] = (rnd() - 0.5);
    }

// switched 势（复用已验证的实现）
const SW = 0.5, RSW = RCUT - SW;
const Vraw = (r2) => { const i6 = (1 / r2) ** 3; return 4 * (i6 * i6 - i6); };
const draw = (r2) => { const i2 = 1 / r2, i6 = i2 * i2 * i2; return 24 * (2 * i6 * i6 - i6) * i2; };
const Sw = (r) => {
  if (r >= RCUT) return 0;
  if (r <= RSW) return 1;
  const t = (r - RSW) / SW;
  return 1 - (10 * t ** 3 - 15 * t ** 4 + 6 * t ** 5);
};
const dSw = (r) => {
  if (r >= RCUT || r <= RSW) return 0;
  const t = (r - RSW) / SW;
  return -(30 * t ** 2 - 60 * t ** 3 + 30 * t ** 4) / SW;
};
function FoverR(r2) {
  if (r2 >= RCUT * RCUT) return 0;
  const r = Math.sqrt(r2);
  const dVdr = -draw(r2) * r;
  const dV = dVdr * Sw(r) + Vraw(r2) * dSw(r);
  return -dV / r;
}

function forces() {
  fx.fill(0); fy.fill(0); fz.fill(0);
  for (let i = 0; i < N; i++)
    for (let j = i + 1; j < N; j++) {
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

const kinetic = () => {
  let ke = 0;
  for (let i = 0; i < N; i++) ke += vx[i] ** 2 + vy[i] ** 2 + vz[i] ** 2;
  return 0.5 * ke;
};
const temp = () => (2 * kinetic()) / (3 * N);

function thermostatSimple(Ttarget) {
  const T = temp();
  if (T < 1e-12) return 0;
  const lam = Math.sqrt(Ttarget / T);
  for (let i = 0; i < N; i++) { vx[i] *= lam; vy[i] *= lam; vz[i] *= lam; }
  // 返回注入的能量（正=加热）
  const after = temp();
  return 1.5 * N * (after - T);
}

function step() {
  forces();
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

// ---------- 实验 1：均匀恒温器 ----------
function experimentUniform(Ttarget, steps) {
  for (let i = 0; i < 3; i++) thermostatSimple(Ttarget);
  let injected = 0;
  const hist = [];
  for (let st = 0; st < steps; st++) {
    step();
    if (st % 10 === 0) injected += thermostatSimple(Ttarget);
    if (st % Math.floor(steps / 10) === 0) hist.push({ st, T: temp() });
  }
  const Tfinal = temp();
  return { name: '均匀恒温器', Ttarget, Tfinal, injected, hist };
}

// ---------- 实验 2：局部热源（z 方向中间加热）----------
function experimentLocal(Thot, steps) {
  // 初始温度给一个中间值
  for (let i = 0; i < 3; i++) thermostatSimple(Thot * 0.7);
  const R_HOT = L * 0.25;
  let injected = 0;
  const zc = L / 2;
  for (let st = 0; st < steps; st++) {
    step();
    // 只给中间球内的原子加热
    if (st % 10 === 0) {
      for (let i = 0; i < N; i++) {
        let dz = z[i] - zc;
        if (dz > HZ) dz -= L; else if (dz < -HZ) dz += L;
        let dx = x[i] - zc, dy = y[i] - zc;
        if (dx > HX) dx -= L; else if (dx < -HX) dx += L;
        if (dy > HY) dy -= L; else if (dy < -HY) dy += L;
        const r = Math.sqrt(dx * dx + dy * dy + dz * dz);
        if (r < R_HOT) {
          const ke = vx[i] ** 2 + vy[i] ** 2 + vz[i] ** 2;
          if (ke > 1e-12) {
            const lam = Math.sqrt(1.02);   // 每 10 步加 2% 速度
            vx[i] *= lam; vy[i] *= lam; vz[i] *= lam;
            injected += 0.5 * ke * (lam * lam - 1);
          }
        }
      }
    }
  }
  // 测 z 方向的温度剖面
  const NB = 20, dz = L / NB;
  const cnt = new Float64Array(NB), ke = new Float64Array(NB);
  for (let i = 0; i < N; i++) {
    let zi = z[i];
    const b = Math.min(NB - 1, Math.floor(zi / dz));
    cnt[b]++;
    ke[b] += 0.5 * (vx[i] ** 2 + vy[i] ** 2 + vz[i] ** 2);
  }
  const prof = [];
  for (let b = 0; b < NB; b++) if (cnt[b] > 3) prof.push({ z: (b + 0.5) * dz, T: 2 * ke[b] / (3 * cnt[b]) });
  const Tcenter = prof.reduce((a, b) => Math.abs(b.z - L / 2) < Math.abs(a.z - L / 2) ? b : a).T;
  const Tedge = prof[0].T;
  return { name: '局部热源', Tcenter, Tedge, gradient: (Tcenter - Tedge) / (L / 2), injected, prof };
}

const STEPS = parseInt(process.argv[2] || '6000', 10);

console.log(`# N=${N}, rho=${RHO}, dt=${DT}, switched 势 + Verlet`);
console.log('');

const u = experimentUniform(1.0, STEPS);
console.log(`=== 均匀恒温器 (目标 T=${u.Ttarget}) ===`);
console.log(`  末态 T = ${u.Tfinal.toFixed(4)}  (偏差 ${((u.Tfinal / u.Ttarget - 1) * 100).toFixed(2)}%)`);
console.log(`  累计注入能量 = ${u.injected.toFixed(2)}`);

const loc = experimentLocal(1.0, STEPS);
console.log('');
console.log(`=== 局部热源 (中心球 r=${(L * 0.25).toFixed(1)}) ===`);
console.log(`  中心 T = ${loc.Tcenter.toFixed(4)}  边缘 T = ${loc.Tedge.toFixed(4)}`);
console.log(`  温度梯度 = ${loc.gradient.toFixed(4)} / sigma`);
console.log(`  累计注入 = ${loc.injected.toFixed(2)}`);
console.log('');
console.log('  z 方向温度剖面:');
for (const q of loc.prof) console.log(`    z=${q.z.toFixed(1).padStart(5)}  T=${q.T.toFixed(3)}`);

const out = {
  N, rho: RHO, dt: DT, steps: STEPS,
  uniform: { Ttarget: u.Ttarget, Tfinal: u.Tfinal, deviationPct: (u.Tfinal / u.Ttarget - 1) * 100, injected: u.injected },
  local: { Tcenter: loc.Tcenter, Tedge: loc.Tedge, gradient: loc.gradient, injected: loc.injected },
};
console.log('RESULT ' + JSON.stringify(out));
