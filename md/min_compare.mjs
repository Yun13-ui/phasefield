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
// 注意：LAMMPS 的 equal 变量是惰性的，不能在 in 文件里做减法
//   （见 min_compare.in 顶部的说明），所以所有算术都在这里做。
//
// 退出码：0 = 有结论；2 = 缺文件/解析失败（不算"结论为真"）

import { readFileSync, existsSync } from 'node:fs';
import { join } from 'node:path';

const dir = process.argv[2] || 'mins';

function parseLog(path) {
  if (!existsSync(path)) return null;
  const txt = readFileSync(path, 'utf8');
  // 立即替换 $(...) 已经把数值展开成字面量，所以直接读 RESULT_ 行
  const res = {};
  for (const m of txt.matchAll(/RESULT_(\w+)\s+([^\n]*)/g)) {
    const key = m[1];
    const body = m[2];
    const obj = {};
    for (const kv of body.matchAll(/(\w+)=(-?[\d.eE+-]+)/g)) obj[kv[1]] = Number(kv[2]);
    res[key] = obj;
  }
  const variantM = txt.match(/RESULT_VARIANT\s+variant=(\w+)/);
  // minimize 的汇总行：最可信的能量来源
  const mins = [...txt.matchAll(/Energy initial, next-to-last, final =\s*\n\s*(-?[\d.eE+-]+)\s+(-?[\d.eE+-]+)\s+(-?[\d.eE+-]+)/g)]
    .map((m) => ({ init: Number(m[1]), next: Number(m[2]), final: Number(m[3]) }));

  return {
    variant: variantM ? variantM[1] : path,
    start: res.START || {},
    fixed: res.FIXED || {},
    relax: res.RELAX || {},
    mins,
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
  if (d.relax.pe2 === undefined) {
    console.error(`❌ ${p} 里没有 RESULT_RELAX —— 最小化可能中途失败`);
    process.exit(2);
  }
  data[v] = d;
}

const fmt = (x, w = 14, d = 4) => (x === undefined || x === null || !isFinite(x) ? 'N/A' : x.toFixed(d)).padStart(w);

console.log('='.repeat(80));
console.log('0 K 能量最小化对比：midpoint(180°) vs bent(~148.7°)');
console.log('='.repeat(80));
console.log('');
console.log('起点（未弛豫）');
console.log('变体         PE(eV)         Press(bar)     密度(g/cm³)');
console.log('-'.repeat(80));
for (const v of variants) {
  const s = data[v].start;
  console.log(v.padEnd(12) + fmt(s.pe0) + fmt(s.press0, 15, 0) + fmt(s.rho0, 14));
}
console.log('');
console.log('阶段 1：固定盒子，只动原子');
console.log('变体         PE(eV)         Press(bar)     掉能(eV)');
console.log('-'.repeat(80));
for (const v of variants) {
  const s = data[v].start, f = data[v].fixed;
  const drop = (s.pe0 !== undefined && f.pe1 !== undefined) ? f.pe1 - s.pe0 : undefined;
  console.log(v.padEnd(12) + fmt(f.pe1) + fmt(f.press1, 15, 0) + fmt(drop, 14));
}
console.log('');
console.log('阶段 2：放开盒子（iso）');
console.log('变体         PE(eV)         Press(bar)     Vol(Å³)      密度(g/cm³)  PE/atom(eV)');
console.log('-'.repeat(80));
for (const v of variants) {
  const r = data[v].relax;
  const nat = r.natoms || 192;
  console.log(
    v.padEnd(12) + fmt(r.pe2) + fmt(r.press2, 15, 0) + fmt(r.vol2, 14, 2) +
    fmt(r.rho2, 14) + fmt(r.pe2 / nat, 13)
  );
}
console.log('');

// ---- 裁决 ----
const eMid = data.midpoint.relax.pe2;
const eBent = data.bent.relax.pe2;
const nAtoms = data.midpoint.relax.natoms || data.bent.relax.natoms || 192;
const dE = eMid - eBent;          // >0 表示 midpoint 能量更高（更不稳定）

console.log('裁决：');
if (dE > 0) console.log(`  midpoint(180°) 比 bent(148.7°) 高 ${dE.toFixed(4)} eV  (${(dE / nAtoms).toFixed(4)} eV/atom)`);
else if (dE < 0) console.log(`  bent(148.7°) 比 midpoint(180°) 高 ${(-dE).toFixed(4)} eV  (${(-dE / nAtoms).toFixed(4)} eV/atom)`);
else console.log('  两者完全相同');
console.log('');

const dropMid = data.midpoint.fixed.pe1 - data.midpoint.start.pe0;
const dropBent = data.bent.fixed.pe1 - data.bent.start.pe0;

// 相对判据：0.01 eV/atom 以内算"同一结构"
const relTol = 0.01 * nAtoms;
if (Math.abs(dE) < relTol) {
  console.log(`✅ 两个变体弛豫后能量差 < 0.01 eV/atom（${Math.abs(dE / nAtoms).toFixed(4)} eV/atom）`);
  console.log('   -> 放开盒子后收敛到同一结构，初始几何选哪个都不影响下游');
} else if (dE > 0) {
  console.log(`🔴 midpoint(180°) 能量高出 ${(dE / nAtoms).toFixed(4)} eV/atom`);
  console.log(`   固定盒子下 midpoint 掉能 ${dropMid.toFixed(3)} eV，bent 掉能 ${dropBent.toFixed(3)} eV`);
  console.log('   -> 180° 是势能面上的**鞍点/高能态**，bent 才是极小点');
  console.log('   -> 初始结构必须用 bent，否则体系一开始就带虚假应变能');
} else {
  console.log(`🔴 bent(148.7°) 能量反而高出 ${(-dE / nAtoms).toFixed(4)} eV/atom`);
  console.log(`   固定盒子下 bent 掉能 ${dropBent.toFixed(3)} eV，midpoint 掉能 ${dropMid.toFixed(3)} eV`);
  console.log('   -> 这个势函数偏好的 Si-O-Si 角度不是 148.7°');
  console.log('   -> 需要扫描不同角度找真正的最小值（下一步）');
}

console.log('');
console.log('下一步证据：用 inputs/check_crystal.mjs 复算 min_<variant>_relaxed.data');
console.log('            的 Si-O-Si 角，看弛豫后是否真的收敛到同一角度。');
