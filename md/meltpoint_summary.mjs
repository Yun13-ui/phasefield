// meltpoint_summary.mjs -- 汇总温度扫描，定位熔点
//
// 用法：node meltpoint_summary.mjs <points目录>
// 输入：point-<T>.json（每个温度点一个）
// 输出：melting-curve.json / melting-curve.txt
//
// 判读逻辑：
//   按温度排序，找**第一个 melted=true 的点**（T_melt_hi）和它前一个点（T_melt_lo）。
//   真实熔点在这个区间内。
//   之所以是区间而不是一个数：等温加热法有残余过热，
//   第一个"确实熔了"的温度必然 ≥ 真实熔点。
//   要更准就再在区间内插点细化。
//
//   另外报告 D(T) 曲线本身 —— 熔化点应该表现为 D 的**突变**
//   （晶体 D≈0，液体 D~1e-9 m²/s，差 3 个数量级）。
//   如果 D 是连续缓慢增长而不是跳变，说明要么采样不够，要么体系在过冷/过热区。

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
let lo = null, hi = null;
for (let i = 0; i < pts.length; i++) {
  if (pts[i].melted) {
    hi = pts[i];
    lo = i > 0 ? pts[i - 1] : null;
    break;
  }
}

const anyMelted = pts.some(p => p.melted);
const allMelted = pts.every(p => p.melted);

// ---------- 输出 ----------
const lines = [];
lines.push('='.repeat(72));
lines.push('Munetoh 2007 Tersoff 势 SiO2 熔化曲线（等温加热 + 成核种子）');
lines.push('='.repeat(72));
lines.push('');
lines.push('  T(K)   判读    MSD(末)Å²      D(1e-9 m²/s)   R²     密度   压强(bar)');
lines.push('  ' + '-'.repeat(68));
for (const p of pts) {
  const tag = p.melted ? '液体' : '固体';
  const msd = Number.isFinite(p.msdEnd) ? p.msdEnd.toFixed(2).padStart(8) : '     n/a';
  const d = Number.isFinite(p.D_1e9m2s) ? p.D_1e9m2s.toExponential(2).padStart(12) : '         n/a';
  const r2 = Number.isFinite(p.fitR2) ? p.fitR2.toFixed(3).padStart(6) : '   n/a';
  const rho = Number.isFinite(p.density) ? p.density.toFixed(3).padStart(6) : '   n/a';
  const pr = Number.isFinite(p.pressureBar) ? p.pressureBar.toFixed(0).padStart(9) : '      n/a';
  lines.push(`  ${String(p.temp).padStart(5)}  ${tag}  ${msd}   ${d}  ${r2}  ${rho}  ${pr}`);
}
lines.push('');

if (allMelted) {
  lines.push('⚠️  所有温度点都熔化了 —— 扫描下限太高。');
  lines.push('    降低 temps 下限重跑，才能定位熔点。');
} else if (!anyMelted) {
  lines.push('❌ 所有温度点都没熔化 —— 上限太低，或者成核种子不够。');
  lines.push('    先提高 temps 上限重跑；若 4500 K 仍不熔，检查位移扰动是否生效。');
} else if (hi) {
  lines.push(`📌 熔点区间: ${lo ? lo.temp + ' K（固体）' : '（最低点就已熔化）'} → ${hi.temp} K（液体）`);
  lines.push(`   真实熔点在这两点之间。`);
  lines.push(`   第一个"确定熔了"的温度 = ${hi.temp} K。`);
  lines.push('');
  lines.push('   注意：等温加热法有残余过热，所以这是**上界**。');
  lines.push('   要更准就在这个区间内加密温度点重跑。');
}

// D 的跳变检查 —— 熔化的物理特征
const solid = pts.filter(p => !p.melted && Number.isFinite(p.D_1e9m2s));
const liquid = pts.filter(p => p.melted && Number.isFinite(p.D_1e9m2s));
if (solid.length && liquid.length) {
  const maxSolidD = Math.max(...solid.map(p => p.D_1e9m2s));
  const minLiquidD = Math.min(...liquid.map(p => p.D_1e9m2s));
  lines.push('');
  lines.push(`   D 跳变: 固体侧最大 ${maxSolidD.toExponential(2)} → 液体侧最小 ${minLiquidD.toExponential(2)}`);
  const ratio = maxSolidD > 0 ? minLiquidD / maxSolidD : Infinity;
  lines.push(`   比值 ${Number.isFinite(ratio) ? ratio.toExponential(1) : '∞'}（真熔化应差 2~3 个数量级以上）`);
  if (Number.isFinite(ratio) && ratio < 10) {
    lines.push('   ⚠️ 跳变不明显 —— 可能处在过冷/过热区，或采样时间不够');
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
  allMelted,
  noneMelted: !anyMelted,
  generatedAt: new Date().toISOString(),
}, null, 2));
