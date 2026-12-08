// meltpoint_summary.mjs -- 汇总温度扫描，定位熔点
//
// 用法：node meltpoint_summary.mjs <points目录>
// 输入：point-<T>.json（每个温度点一个）
// 输出：melting-curve.json / melting-curve.txt
//
// 判据来源：见 meltpoint_point.mjs 顶部注释（键拓扑，不是 MSD）。
// 这里只做汇总，判据本身在 point 脚本里独立算好。
//
// 判读逻辑：
//   按温度排序，找**第一个 state=liquid 的点**（T_hi）和它前面最后一个非 liquid 的点（T_lo）。
//   真实熔点在这个区间内。
//   之所以是区间而不是一个数：等温加热法有残余过热，
//   第一个"确实熔了"的温度必然 ≥ 真实熔点。
//
//   三个档位：solid（邻居冻结）/ softening（部分流动）/ liquid（显著流动）。
//   softening 是真实存在的物理状态（玻璃化转变区、高黏度熔体），
//   不能简单归到"固体"或"液体"里 —— 所以单独统计。

import { readFileSync, writeFileSync, readdirSync, existsSync } from 'node:fs';
import { join } from 'node:path';

const dir = process.argv[2] || 'points';
if (!existsSync(dir)) {
  console.error(`❌ 目录不存在: ${dir}`);
  process.exit(2);
}

// ---------- 收集所有点 ----------
const pts = [];
const missing = [];
for (const f of readdirSync(dir)) {
  if (!/^point-.*\.json$/.test(f)) continue;
  try {
    const j = JSON.parse(readFileSync(join(dir, f), 'utf8'));
    if (Number.isFinite(j.temp)) pts.push(j);
  } catch (e) {
    missing.push(`${f}: 解析失败 ${e.message}`);
  }
}
pts.sort((a, b) => a.temp - b.temp);

if (!pts.length) {
  console.error(`❌ ${dir} 里没有任何 point-*.json`);
  console.error('   这通常意味着 scan job 全部失败（LAMMPS 没跑起来或输入文件有语法错）');
  process.exit(2);
}

// ---------- 找熔点区间 ----------
// state 缺失时回退到 melted 布尔（兼容旧产物）
const stateOf = (p) => p.state ?? (p.melted ? 'liquid' : 'solid');

let lo = null, hi = null;
for (let i = 0; i < pts.length; i++) {
  if (stateOf(pts[i]) === 'liquid') {
    hi = pts[i];
    for (let k = i - 1; k >= 0; k--) {
      if (stateOf(pts[k]) !== 'liquid') { lo = pts[k]; break; }
    }
    break;
  }
}

const anyLiquid = pts.some(p => stateOf(p) === 'liquid');
const allLiquid = pts.every(p => stateOf(p) === 'liquid');
const nSoft = pts.filter(p => stateOf(p) === 'softening').length;

// ---------- 输出 ----------
const lines = [];
lines.push('='.repeat(86));
lines.push('Munetoh 2007 Tersoff 势 SiO2 熔化曲线（等温加热 + 成核种子）');
lines.push('判据：每个 Si 见过的不同 O 数的**后期增长率**（键拓扑，非 MSD）');
lines.push('='.repeat(86));
lines.push('');
lines.push('  T(K)   档位     斜率/帧  partners  键存活率  CN缺陷  密度    压强(bar)   T实际   PE/atom');
lines.push('  ' + '-'.repeat(82));
for (const p of pts) {
  const st = stateOf(p);
  const tag = st === 'liquid' ? '液体  ' : st === 'softening' ? '软化  ' : '固体  ';
  const sl = Number.isFinite(p.growthSlope)
    ? (Math.abs(p.growthSlope) >= 1e-3 ? p.growthSlope.toFixed(4) : p.growthSlope.toExponential(1)).padStart(8)
    : '     n/a';
  const pt = Number.isFinite(p.distinctPartners) ? p.distinctPartners.toFixed(2).padStart(8) : '     n/a';
  const sv = Number.isFinite(p.bondSurvival) ? (p.bondSurvival * 100).toFixed(0).padStart(7) + '%' : '    n/a';
  const cd = Number.isFinite(p.cnDefect) ? (p.cnDefect * 100).toFixed(1).padStart(6) + '%' : '   n/a';
  const rho = Number.isFinite(p.density) ? p.density.toFixed(3).padStart(6) : '   n/a';
  const pr = Number.isFinite(p.pressureBar) ? p.pressureBar.toFixed(0).padStart(9) : '      n/a';
  const ta = Number.isFinite(p.tempActual) ? p.tempActual.toFixed(0).padStart(6) : '   n/a';
  const pe = Number.isFinite(p.potEngPerAtom) ? p.potEngPerAtom.toFixed(3).padStart(8) : '     n/a';
  lines.push(`  ${String(p.temp).padStart(5)}  ${tag}  ${sl}  ${pt}  ${sv}  ${cd}  ${rho}  ${pr}  ${ta}  ${pe}`);
}
lines.push('');

if (allLiquid) {
  lines.push('⚠️  所有温度点都熔化了 —— 扫描下限太高。');
  lines.push('    降低 temps 下限重跑，才能定位熔点。');
} else if (!anyLiquid) {
  lines.push('❌ 所有温度点都没到 liquid 档 —— 上限太低，或者势函数熔点确实很高。');
  lines.push(`    有 ${nSoft} 个点落在 softening 档（部分流动），说明正在接近熔点。`);
  lines.push('    提高 temps 上限重跑；若 6000 K 仍全是 solid，说明该势的 SiO2 极难熔化。');
} else if (hi) {
  lines.push(`📌 熔点区间: ${lo ? lo.temp + ' K（' + stateOf(lo) + '）' : '（最低点就已 liquid）'} → ${hi.temp} K（liquid）`);
  lines.push('   真实熔点在这两点之间。等温加热法有残余过热，所以这是**上界**。');
  if (nSoft) lines.push(`   其中 ${nSoft} 个点落在 softening 档 —— 这些点给出了软化的起始温度。`);
}

// 斜率随温度的走势 —— 熔化应该表现为斜率的持续抬升
const withP = pts.filter(p => Number.isFinite(p.growthSlope));
if (withP.length >= 3) {
  lines.push('');
  lines.push('  斜率随温度的变化（熔化应表现为斜率持续抬升）：');
  const fmtS = (v) => (Math.abs(v) >= 1e-3 ? v.toFixed(4) : v.toExponential(1));
  const minS = Math.min(...withP.map(p => p.growthSlope));
  const maxS = Math.max(...withP.map(p => p.growthSlope));
  lines.push(`    范围 ${fmtS(minS)} → ${fmtS(maxS)} /帧（固体应 ≈0，液体 >0.012）`);
  // 找最大单步跃升
  let jump = 0, jumpAt = null;
  for (let i = 1; i < withP.length; i++) {
    const d = withP[i].growthSlope - withP[i - 1].growthSlope;
    if (d > jump) { jump = d; jumpAt = [withP[i - 1].temp, withP[i].temp]; }
  }
  if (jumpAt) {
    lines.push(`    最大跃升 ${fmtS(jump)} 发生在 ${jumpAt[0]} K → ${jumpAt[1]} K 之间`);
    if (jump < 0.004) lines.push('    ⚠️ 没有明显跃升 —— 要么全程未熔，要么是连续软化（网络液体可能就是这样）');
  }
}

if (missing.length) {
  lines.push('');
  lines.push('⚠️  解析失败的文件:');
  for (const m of missing) lines.push(`    - ${m}`);
}

// 记录哪些温度点缺失（矩阵里失败了）
const expected = process.env.EXPECTED_TEMPS;
if (expected) {
  const want = expected.split(',').map(s => Number(s.trim())).filter(Number.isFinite);
  const got = new Set(pts.map(p => p.temp));
  const absent = want.filter(t => !got.has(t));
  if (absent.length) {
    lines.push('');
    lines.push(`⚠️  缺失的温度点: ${absent.join(', ')} K（对应的 matrix job 失败）`);
  }
}

const txt = lines.join('\n');
console.log(txt);
writeFileSync(join(dir, 'melting-curve.txt'), txt);
writeFileSync(join(dir, 'melting-curve.json'), JSON.stringify({
  points: pts,
  meltInterval: hi ? { loK: lo ? lo.temp : null, hiK: hi.temp } : null,
  states: { solid: pts.filter(p => stateOf(p) === 'solid').map(p => p.temp),
            softening: pts.filter(p => stateOf(p) === 'softening').map(p => p.temp),
            liquid: pts.filter(p => stateOf(p) === 'liquid').map(p => p.temp) },
  allLiquid,
  noneLiquid: !anyLiquid,
  generatedAt: new Date().toISOString(),
}, null, 2));
