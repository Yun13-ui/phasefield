// min_compare.mjs -- 比较两个初始结构变体的 0 K 最小化能量
//
// 输入：mins/ 目录下的 min_<variant>.log
// 输出：裁决 —— 哪个变体是这个势函数认可的基态
//
// 判据设计（为什么不只看总能量）：
//   两个变体原子数相同，所以总能量可直接比。
//   但更有说服力的是"最小化掉了多少能量"：
//     · 如果 bent 起点能量就低且几乎不再下降 -> bent 本来就是极小点
//     · 如果 midpoint 起点能量高、最小化后大幅下降并收敛到 bent 的能量
//       -> 说明 180° 是鞍点，最小化直接滑到 148° 的谷底
//   第二种情况是决定性证据：它证明 180° 不是极小点。
//
// 退出码：0 = 有结论；2 = 缺文件/解析失败（不算"结论为真"）

import { readFileSync, existsSync } from 'node:fs';
import { join } from 'node:path';

const dir = process.argv[2] || 'mins';

function parseLog(path) {
  if (!existsSync(path)) return null;
  const txt = readFileSync(path, 'utf8');
  const get = (key) => {
    const m = txt.match(new RegExp(`RESULT_${key}\\s+\\w+=\\s*(-?[\\d.eE+-]+)`));
    return m ? Number(m[1]) : null;
  };
  const variantM = txt.match(/RESULT_VARIANT\s+variant=(\w+)/);
  // 从 minimize 输出里取最后一步的能量（更可信，不依赖 print 的变量展开）
  const minBlocks = [...txt.matchAll(/Energy initial, next-to-last, final =\s*\n?\s*(-?[\d.]+)\s+(-?[\d.]+)\s+(-?[\d.]+)/g)];
  return {
    variant: variantM ? variantM[1] : path,
    e0: get('FIXED_E0'),
    e1: get('FIXED_E1'),
    de: get('FIXED_DE'),
    p1: get('FIXED_P1'),
    v0: get('FIXED_VOL'),
    e2: get('RELAX_E2'),
    p2: get('RELAX_P2'),
    v2: get('RELAX_VOL'),
    rho2: get('RELAX_DENSITY'),
    pePerAtom: get('RELAX_PE_PER_ATOM'),
    minBlocks,
  };
}

const variants = ['midpoint', 'bent'];
const data = {};
for (const v of variants) {
  const p = join(dir, `min_${v}.log`);
  const d = parseLog(p);
  if (!d) {
    console.error(`❌ 缺少 ${p}`);
    process.exit(2);
  }
  data[v] = d;
}

console.log('='.repeat(78));
console.log('0 K 能量最小化对比：midpoint(180°) vs bent(~148.7°)');
console.log('='.repeat(78));
console.log('');
console.log('变体        固定盒子 E0(eV)   固定盒子 E1(eV)   弛豫掉 ΔE(eV)   P1(bar)');
console.log('-'.repeat(78));
for (const v of variants) {
  const d = data[v];
  const f = (x, w = 15) => (x === null ? 'N/A' : x.toFixed(4)).padStart(w);
  console.log(
    v.padEnd(12) +
    f(d.e0) + '  ' + f(d.e1) + '  ' + f(d.de) + '  ' +
    (d.p1 === null ? 'N/A' : d.p1.toFixed(0)).padStart(10)
  );
}
console.log('');
console.log('变体        弛豫后 E2(eV)   弛豫后 P2(bar)   V2(Å³)     密度(g/cm³)  PE/atom(eV)');
console.log('-'.repeat(78));
for (const v of variants) {
  const d = data[v];
  const f = (x, w = 14) => (x === null ? 'N/A' : x.toFixed(3)).padStart(w);
  console.log(
    v.padEnd(12) +
    f(d.e2) + '  ' +
    (d.p2 === null ? 'N/A' : d.p2.toFixed(0)).padStart(12) + '  ' +
    f(d.v2) + '  ' +
    f(d.rho2) + '  ' + f(d.pePerAtom)
  );
}
console.log('');

// ---- 裁决 ----
const bad = [];
if (data.midpoint.e2 === null || data.bent.e2 === null) {
  bad.push('缺少弛豫后能量，无法比较');
}
if (bad.length) {
  console.error('❌ 无法裁决：');
  for (const b of bad) console.error('   - ' + b);
  process.exit(2);
}

const dE = data.midpoint.e2 - data.bent.e2;   // >0 表示 midpoint 更高（更差）

console.log('裁决：');
// 注意符号方向：dE>0 表示 midpoint 能量更高（更不稳定）
if (dE > 0) {
  console.log(`  midpoint(180°) 比 bent(148.7°) 高 ${dE.toFixed(4)} eV`);
} else if (dE < 0) {
  console.log(`  bent(148.7°) 比 midpoint(180°) 高 ${(-dE).toFixed(4)} eV`);
} else {
  console.log('  两者完全相同');
}
console.log('');

const dropMid = data.midpoint.e1 - data.midpoint.e2;
const dropBent = data.bent.e1 - data.bent.e2;

if (Math.abs(dE) < 0.5) {
  console.log(`✅ 两个变体弛豫后能量几乎相同（差 ${dE.toFixed(3)} eV）`);
  console.log('   -> 180° 与 148.7° 在放开盒子后收敛到同一结构');
  console.log('   -> 初始结构选哪个都不影响下游结论');
} else if (dE > 0) {
  console.log(`🔴 midpoint(180°) 能量更高 ${dE.toFixed(3)} eV`);
  console.log(`   midpoint 最小化后还掉了 ${dropMid.toFixed(3)} eV，bent 只掉 ${dropBent.toFixed(3)} eV`);
  console.log('   -> 180° 是势能面上的**鞍点/高能态**，bent 才是极小点');
  console.log('   -> 初始结构必须用 bent，否则体系一开始就带着虚假的应变能');
} else {
  console.log(`🔴 bent(148.7°) 能量反而更高 ${(-dE).toFixed(3)} eV`);
  console.log(`   bent 最小化后掉了 ${dropBent.toFixed(3)} eV，midpoint 掉了 ${dropMid.toFixed(3)} eV`);
  console.log('   -> 这个势函数偏好的 Si-O-Si 角度不是 148.7°');
  console.log('   -> 需要扫描不同角度找真正的最小值（下一步）');
}

// 顺带报告弛豫后的 Si-O-Si 角 —— 这是最直接的证据
console.log('');
console.log('提示：弛豫后的实际 Si-O-Si 角见 min_<variant>_relaxed.data，');
console.log('      用 inputs/check_crystal.mjs 或 analyze_md.mjs 复算即可。');
