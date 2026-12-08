// checks.mjs -- 分子模拟的错误检测。每条都有"已知答案"作为判据，不靠肉眼。
//
// 设计原则：每个 check 返回 {name, pass, detail}，有一个失败就拒绝输出物理量。
// 宁可拒绝报数，不可报错数。

export class Checker {
  constructor() { this.results = []; }
  add(name, pass, detail) {
    this.results.push({ name, pass: !!pass, detail });
    return pass;
  }
  get allPass() { return this.results.every(r => r.pass); }
  report() {
    const w = Math.max(...this.results.map(r => r.name.length));
    const lines = this.results.map(r =>
      `  ${r.pass ? '✅' : '❌'} ${r.name.padEnd(w)}  ${r.detail}`);
    return lines.join('\n');
  }
}

// ---- 1. 数值健康 ----
export function checkNumerics(ck, { x, vx, N, L, name = '主循环' }) {
  let nan = 0, vmax = 0, out = 0;
  for (let i = 0; i < N; i++) {
    if (!isFinite(x[i]) || !isFinite(vx[i])) nan++;
    vmax = Math.max(vmax, Math.abs(vx[i]));
    if (x[i] < -1e-9 || x[i] > L + 1e-9) out++;
  }
  ck.add(`${name}: 无 NaN`, nan === 0, `${nan} 个 NaN`);
  ck.add(`${name}: 速度有界`, vmax < 100, `vmax=${vmax.toFixed(2)} (需<100)`);
  ck.add(`${name}: 位置在盒内`, out === 0, `${out} 个越界`);
  return nan === 0 && vmax < 100 && out === 0;
}

// ---- 2. 初始构型：最小间距必须 > 0.9σ ----
// 这是最重要的一条。间距 < 0.9 会让 LJ 力爆到 1e10，一步就毁掉整个模拟。
export function checkMinSeparation(ck, { x, y, z, N, Lx, Ly, Lz }) {
  let rmin = Infinity, pair = null;
  for (let i = 0; i < N; i++)
    for (let j = i + 1; j < N; j++) {
      let dx = Math.abs(x[j] - x[i]), dy = Math.abs(y[j] - y[i]), dz = Math.abs(z[j] - z[i]);
      if (Lx && dx > Lx / 2) dx = Lx - dx;
      if (Ly && dy > Ly / 2) dy = Ly - dy;
      if (Lz && dz > Lz / 2) dz = Lz - dz;
      const r = Math.sqrt(dx * dx + dy * dy + dz * dz);
      if (r < rmin) { rmin = r; pair = [i, j]; }
    }
  // 判据必须是 a0*0.95 = 1.066。用 0.90 太宽，会放行"原子在排斥区"的构型。
  // LJ 在 r=0.95σ 处力约 100；rmin 只要低于 1.066 就说明被压进排斥壁了。
  const limit = 1.066;
  const pass = rmin > limit;
  ck.add(`初始最小间距 > ${limit}σ (=a0*0.95)`, pass, `rmin=${rmin.toFixed(4)} (对 ${pair})`);
  return rmin;
}

// ---- 3. 初始力不应过大 ----
export function checkInitialForce(ck, { fx, fy, fz, N }) {
  let fmax = 0;
  for (let i = 0; i < N; i++)
    fmax = Math.max(fmax, Math.hypot(fx[i], fy[i], fz[i]));
  // LJ 在 r=0.95σ 时力约 100；超过 500 说明有重叠
  ck.add('初始最大力 < 500', fmax < 500, `fmax=${fmax.toFixed(1)}`);
  return fmax;
}

// ---- 4. 温度校准 ----
export function checkTemperature(ck, { vx, vy, vz, N, targetT }) {
  let ke = 0;
  for (let i = 0; i < N; i++) ke += vx[i] ** 2 + vy[i] ** 2 + (vz ? vz[i] ** 2 : 0);
  const dof = 3 * N;
  const T = (2 * ke) / dof;
  const ok = Math.abs(T / targetT - 1) < 0.05;
  ck.add('温度已校准', ok, `T=${T.toFixed(4)} 目标=${targetT} 偏差=${((T / targetT - 1) * 100).toFixed(1)}%`);
  return T;
}

// ---- 5. 理想气体压力（最简单，最能验出压力张量 bug）----
// 无相互作用时 P = rho*kT，这是解析解，没有可辩解的余地。
export function checkIdealGasPressure(ck, { rho, T, pMeasured }) {
  const pTheo = rho * T;
  const err = Math.abs(pMeasured / pTheo - 1);
  ck.add('理想气体 P=ρkT', err < 0.05,
    `实测=${pMeasured.toFixed(5)} 理论=${pTheo.toFixed(5)} 偏差=${(err * 100).toFixed(1)}%`);
  return err;
}

// ---- 6. 体相各向同性：P_xx = P_yy = P_zz ----
// 体相（周期边界）里这是恒等式。不成立就说明有晶格记忆（固体）或实现错。
export function checkIsotropy(ck, { pxx, pyy, pzz }) {
  const mean = (pxx + pyy + pzz) / 3;
  const aniso = Math.max(Math.abs(pxx - pyy), Math.abs(pyy - pzz), Math.abs(pzz - pxx));
  const rel = Math.abs(mean) > 1e-6 ? aniso / Math.abs(mean) : aniso;
  const pass = rel < 0.10;
  ck.add('体相各向同性 (偏差<10%)', pass,
    `Pxx=${pxx.toFixed(4)} Pyy=${pyy.toFixed(4)} Pzz=${pzz.toFixed(4)} 相对偏差=${(rel * 100).toFixed(1)}%`);
  return rel;
}

// ---- 7. 密度匹配目标（总密度决定液膜能否稳定）----
// 共存时总密度必须落在 (rho_V, rho_L) 之间，且液相占比 = (rho-rhoV)/(rhoL-rhoV)
export function checkTotalDensity(ck, { N, Lx, Ly, Lz, rhoL, rhoV }) {
  const rho = N / (Lx * Ly * Lz);
  const frac = (rho - rhoV) / (rhoL - rhoV);
  const pass = frac > 0.15 && frac < 0.85;
  ck.add('总密度落在共存区', pass,
    `rho=${rho.toFixed(4)} 液相占比=${(frac * 100).toFixed(1)}% (需 15%–85%)`);
  return { rho, frac };
}

// ---- 8. 液膜是否成形（必须有真空区和体相区）----
export function checkFilmFormed(ck, prof, { rhoL, bulkWindows } = {}) {
  const rhoMax = Math.max(...prof.map(p => p.rho));
  // 优先用调用者传入的粗粒化体相窗口（避开晶格振荡），否则自己挑
  const bulk = bulkWindows || prof.filter(p => p.rho > 0.5 * rhoMax);
  const gas = prof.filter(p => p.rho < 0.05 * rhoMax);
  const rhoBulk = bulk.length ? bulk.reduce((a, p) => a + p.rho, 0) / bulk.length : 0;
  const rhoGas = gas.length ? Math.max(...gas.map(p => p.rho)) : 0;

  ck.add('存在体相 (rho≈ρL)', Math.abs(rhoBulk / rhoL - 1) < 0.20,
    `rho_bulk=${rhoBulk.toFixed(3)} 目标=${rhoL} 偏差=${((rhoBulk / rhoL - 1) * 100).toFixed(1)}%`);
  ck.add('存在真空区 (rho<0.03)', rhoGas < 0.03, `rho_gas=${rhoGas.toFixed(4)}`);
  ck.add('有清晰界面（两相共存）', bulk.length > 3 && gas.length > 3,
    `bulk ${bulk.length} bins, gas ${gas.length} bins`);
  return { rhoBulk, rhoGas };
}

// ---- 9. 与文献值对比（最终验收）----
export function checkLiterature(ck, { name, mine, lit, tol }) {
  const ratio = mine / lit;
  const pass = Math.abs(ratio - 1) < tol;
  ck.add(`文献值 ${name}`, pass,
    `我=${mine.toFixed(4)} 文献=${lit} 比值=${ratio.toFixed(3)} (容差 ±${(tol * 100).toFixed(0)}%)`);
  return ratio;
}

// ---- 10. 收敛性：production 足够长吗 ----
// 判据：把轨迹后半段切成两半，两半的均值差 < 统计误差的 2 倍
export function checkStationarity(ck, series, name = '时间序列') {
  const h = Math.floor(series.length / 2);
  const a = series.slice(0, h), b = series.slice(h);
  const m = arr => arr.reduce((s, v) => s + v, 0) / arr.length;
  const sd = arr => { const mu = m(arr); return Math.sqrt(arr.reduce((s, v) => s + (v - mu) ** 2, 0) / arr.length); };
  const ma = m(a), mb = m(b);
  const se = Math.sqrt(sd(a) ** 2 / a.length + sd(b) ** 2 / b.length);
  const drift = Math.abs(ma - mb);
  const pass = se > 0 ? drift < 2 * se : drift < 1e-6;
  ck.add(`${name} 已平稳`, pass,
    `前半均值=${ma.toFixed(4)} 后半=${mb.toFixed(4)} 差=${drift.toExponential(2)} 标准误=${se.toExponential(2)}`);
  return drift;
}

// ---- 参考值表（来自 NIST SRS，不要凭记忆）----
export const LIT = {
  '3D LJ': {
    Tc: 1.3120, rhoC: 0.316, pc: 0.1279,
    // NIST SRS §6a: γ(T=0.85) = 0.8175 ± 0.019, rc=2.5σ, N=1600, box 12.1×12.1×40
    gamma: { 0.700: 1.1356, 0.800: 0.9043, 0.850: 0.8175, 1.000: 0.5037, 1.100: 0.3107 },
    // NIST SRS: 饱和共存密度（T=0.85, rc=3σ+sLRC）
    rhoL: { 0.700: 0.8283, 0.850: 0.7892, 1.000: 0.7057, 1.100: 0.6223 },
    rhoV: { 0.700: 0.0043, 0.850: 0.0141, 1.000: 0.0435, 1.100: 0.0825 },
    // 参考几何（NIST SRS §6a）
    setup: { N: 1600, Lx: 12.1, Ly: 12.1, Lz: 40, dz: 0.1, dt: 0.01, production: 1000 },
  },
};

// 插值共存密度
export function coexist(T, table) {
  const ts = Object.keys(table).map(Number).sort((a, b) => a - b);
  if (T <= ts[0]) return table[ts[0]];
  if (T >= ts[ts.length - 1]) return table[ts[ts.length - 1]];
  for (let i = 0; i < ts.length - 1; i++) {
    if (T >= ts[i] && T <= ts[i + 1]) {
      const f = (T - ts[i]) / (ts[i + 1] - ts[i]);
      return table[ts[i]] * (1 - f) + table[ts[i + 1]] * f;
    }
  }
  return NaN;
}

if (process.argv[1] && process.argv[1].endsWith('checks.mjs')) {
  console.log('=== 参考值表 (NIST SRS, 非记忆) ===');
  const L = LIT['3D LJ'];
  console.log(`Tc=${L.Tc}  rho_c=${L.rhoC}  p_c=${L.pc}`);
  console.log('\nγ(T):');
  for (const [t, g] of Object.entries(L.gamma)) console.log(`  T=${t}  γ=${g}`);
  console.log('\n共存密度:');
  for (const t of Object.keys(L.rhoL)) console.log(`  T=${t}  rho_L=${L.rhoL[t]}  rho_V=${L.rhoV[t]}`);
  console.log('\nNIST 标准几何:');
  console.log('  ', JSON.stringify(L.setup));
  console.log('\nT=0.85 时总密度 =', (L.setup.N / (L.setup.Lx * L.setup.Ly * L.setup.Lz)).toFixed(4));
}
