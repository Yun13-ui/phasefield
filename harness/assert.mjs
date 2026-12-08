// assert.mjs -- 断言库。每条断言都有：名字、判据、实测值、失败后果。
//
// 设计原则：
//   1. 断言失败 ≠ 程序崩溃。断言失败时，结果被标记为 INVALID，但仍然记录。
//   2. 每条断言必须说清"为什么这条重要"，否则后人不知道能不能放宽。
//   3. FAIL 分两级：FATAL（结果不可用）/ WARN（结果可用但要标注）

export const FATAL = 'FATAL';
export const WARN = 'WARN';

export class Asserts {
  constructor() { this.list = []; }

  // 基础断言
  check(name, pass, detail, { level = FATAL, why = '' } = {}) {
    // 保护 1：detail 可能是 undefined（调用方属性访问失败）
    // 这种情况下不能静默通过 —— 必须标失败，因为"无法计算"不等于"通过"
    let d = detail, ok = !!pass;
    if (detail === undefined || detail === null) {
      d = '[断言无法求值：detail 为 undefined，可能上游计算失败]';
      ok = false;
      if (level === WARN) level = FATAL;   // 无法求值一律升级为致命
    }
    // 保护 2：字符串里出现 undefined/NaN 也标出来
    if (typeof d === 'string' && /undefined|NaN/.test(d)) ok = false;
    this.list.push({ name, pass: ok, detail: d, level, why });
    return ok;
  }

  // 便捷：数值落在区间
  range(name, value, lo, hi, { level = FATAL, why = '', unit = '' } = {}) {
    const pass = isFinite(value) && value >= lo && value <= hi;
    return this.check(name, pass,
      `${value.toFixed(4)}${unit} 需在 [${lo}, ${hi}]`, { level, why });
  }

  // 便捷：相对误差
  rel(name, value, target, tol, { level = FATAL, why = '', unit = '' } = {}) {
    const rel = isFinite(value) && target !== 0 ? Math.abs(value / target - 1) : Infinity;
    const pass = rel < tol;
    return this.check(name, pass,
      `实测 ${value.toFixed(4)}${unit} 目标 ${target}${unit} 偏差 ${(rel * 100).toFixed(2)}% (容差 ${(tol * 100).toFixed(0)}%)`,
      { level, why });
  }

  // 便捷：有限性
  finite(name, ...vals) {
    const bad = vals.filter(v => !isFinite(v));
    return this.check(name, bad.length === 0,
      bad.length ? `${bad.length} 个非有限值: ${bad.slice(0, 3)}` : '全部有限');
  }

  get fatalFails() { return this.list.filter(a => !a.pass && a.level === FATAL); }
  get warnFails() { return this.list.filter(a => !a.pass && a.level === WARN); }
  get valid() {
    // 0 项断言不能算通过 —— 否则 spec 里抛异常被吞掉时，
    // 会显示"全部 0 项通过"，是完全的假绿
    if (this.list.length === 0) return false;
    return this.fatalFails.length === 0;
  }
  get allPass() { return this.list.length > 0 && this.list.every(a => a.pass); }

  report() {
    const icon = a => a.pass ? '✅' : (a.level === FATAL ? '❌' : '⚠️ ');
    const w = Math.max(4, ...this.list.map(a => a.name.length));
    return this.list.map(a => {
      let line = `  ${icon(a)} ${a.name.padEnd(w)}  ${a.detail}`;
      if (!a.pass && a.why) line += `\n      ↳ 为什么重要: ${a.why}`;
      return line;
    }).join('\n');
  }

  summary() {
    const f = this.fatalFails.length, w = this.warnFails.length;
    if (this.list.length === 0) return `❌ 没有任何断言被执行（spec 可能抛异常了）`;
    if (f === 0 && w === 0) return `✅ 全部 ${this.list.length} 项通过`;
    if (f === 0) return `⚠️  ${w} 项警告（结果可用但需标注）`;
    return `❌ ${f} 项致命失败（结果不可用），另有 ${w} 项警告`;
  }
}

// ---- 通用断言集：任何 MD 模拟都该过这些 ----
export function commonChecks(as, { x, vx, N, L, T, targetT, sumPhi0, sumPhi1, phiConserved }) {
  as.check('无 NaN/Inf', !Array.from(vx.slice(0, N)).some(v => !isFinite(v)),
    '速度场全有限', { why: 'NaN 会静默传播，最终给出看似正常的垃圾值' });

  let vmax = 0;
  for (let i = 0; i < N; i++) vmax = Math.max(vmax, Math.abs(vx[i]));
  as.check('速度有界', vmax < 100, `vmax=${vmax.toFixed(2)}`,
    { why: 'vmax>100 说明有原子重叠，一步就会把能量炸到 1e30' });

  if (targetT !== undefined) {
    as.rel('温度=目标', T, targetT, 0.05, {
      why: 'T 算错因子 2 是最常见的 bug（KE=(3N/2)kT，不是 (3N)kT）'
    });
  }

  if (phiConserved !== undefined) {
    const change = sumPhi0 !== 0 ? Math.abs(sumPhi1 / sumPhi0 - 1) : Math.abs(sumPhi1);
    as.check('序参量守恒', phiConserved || change < 0.01,
      `sum 变化 ${(change * 100).toFixed(2)}%`,
      { why: 'Cahn-Hilliard 必须守恒；不守恒说明实现成了 Allen-Cahn' });
  }
}
