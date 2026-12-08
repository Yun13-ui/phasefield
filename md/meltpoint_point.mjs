// meltpoint_point.mjs -- 分析单个温度点的 MSD，判断是否熔化
//
// 用法：node meltpoint_point.mjs <TEMP>
// 输入：msd.dat（melt_scan.in 产出）、md.log
// 输出：point-<TEMP>.json
//
// 判据（与 analyze_md.mjs / verify_md.mjs 保持一致，但独立实现）：
//   MSD(t) = 6·D·t，取后 50% 线性区拟合
//   液体：D > 0.01e-9 m²/s 且 MSD(10ps) > 5 Å²
//   固体：MSD 饱和（斜率≈0），D ≈ 0
//
// 关键区别：这里**必须**能容忍"MSD 饱和"这种情况。
//   run #10 的 msd.dat 就是这样：0→0.7→1.2→1.39→1.33→...→1.16，
//   先涨后平，斜率拟合出来是负的。旧代码没检查这一点，
//   会把饱和曲线当成"扩散很慢"而不是"根本没熔"。

import { readFileSync, writeFileSync, existsSync } from 'node:fs';

const TEMP = Number(process.argv[2]);
if (!Number.isFinite(TEMP)) {
  console.error('用法: node meltpoint_point.mjs <TEMP>');
  process.exit(2);
}

function fail(msg) {
  console.error(`❌ ${msg}`);
  const out = { temp: TEMP, melted: false, error: msg };
  writeFileSync(`point-${TEMP}.json`, JSON.stringify(out, null, 2));
  process.exit(1);
}

// ---------- 读 msd.dat ----------
// 格式：TimeStep MSD（LAMMPS fix ave/time 输出），# 开头是注释
if (!existsSync('msd.dat')) fail('没有 msd.dat');

const pts = [];
for (const l of readFileSync('msd.dat', 'utf8').split('\n')) {
  if (/^\s*#/.test(l) || !l.trim()) continue;
  const p = l.trim().split(/\s+/).map(Number);
  if (p.length < 2 || p.some(x => !Number.isFinite(x))) continue;
  pts.push([p[0], p[1]]);
}
if (pts.length < 20) fail(`msd.dat 只有 ${pts.length} 个点，不够拟合`);

// ---------- 拟合后 50% ----------
const half = Math.floor(pts.length / 2);
const seg = pts.slice(half);
const n = seg.length;
let sx = 0, sy = 0, sxx = 0, sxy = 0;
for (const [t, m] of seg) { sx += t; sy += m; sxx += t * t; sxy += t * m; }
const denom = n * sxx - sx * sx;
if (Math.abs(denom) < 1e-12) fail('拟合分母为 0');
const slope = (n * sxy - sx * sy) / denom;      // Å²/step
const intercept = (sy - slope * sx) / n;

// R²
const ybar = sy / n;
const ssTot = seg.reduce((s, q) => s + (q[1] - ybar) ** 2, 0);
const ssRes = seg.reduce((s, q) => s + (q[1] - (slope * q[0] + intercept)) ** 2, 0);
const r2 = ssTot > 1e-12 ? 1 - ssRes / ssTot : 1;

const tStart = pts[0][0], tEnd = pts[pts.length - 1][0];
const msdEnd = pts[pts.length - 1][1];
const msdMax = Math.max(...pts.map(p => p[1]));
const spanPs = (tEnd - tStart) / 1000;          // dt = 0.001 ps
const dAngFs = slope / 6;                       // Å²/fs
const D = dAngFs * 1e4;                         // 1e-9 m²/s

// ---------- 判据 ----------
// 三重条件，任一不满足就是固体：
//   1. 后段斜率必须为正（饱和曲线斜率为负或≈0）
//   2. D 要够大
//   3. 末态 MSD 要够大（真液体 10 ps 能走 5 Å² 以上）
const reasons = [];
if (slope <= 0) reasons.push(`后段斜率为 ${slope.toExponential(2)} Å²/step（≤0，MSD 已饱和，是热振动不是扩散）`);
if (!(D > 0.01)) reasons.push(`D = ${D.toExponential(2)}×10⁻⁹ m²/s 太小`);
if (!(msdEnd > 5.0)) reasons.push(`MSD(末) 仅 ${msdEnd.toFixed(2)} Å²（液体应 >5）`);

const melted = reasons.length === 0;

const out = {
  temp: TEMP,
  melted,
  msdEnd: +msdEnd.toFixed(3),
  msdMax: +msdMax.toFixed(3),
  spanPs: +spanPs.toFixed(1),
  slope: +slope.toExponential(3),
  fitR2: +r2.toFixed(4),
  D_1e9m2s: +D.toExponential(3),
  nPoints: pts.length,
  reasons: melted ? [] : reasons,
};

// ---------- 从 md.log 补密度/压强 ----------
try {
  const log = readFileSync('md.log', 'utf8');
  const lines = log.split('\n');
  // 找最后一个 thermo 表头，然后取其后所有数值行
  let hi = -1, cols = [];
  for (let i = 0; i < lines.length; i++) {
    if (/^\s*Step\s+Temp\s+PotEng/.test(lines[i])) {
      hi = i;
      cols = lines[i].trim().split(/\s+/);
    }
  }
  if (hi >= 0) {
    const rows = [];
    for (let i = hi + 1; i < lines.length; i++) {
      const p = lines[i].trim().split(/\s+/);
      if (p.length !== cols.length) continue;
      const nums = p.map(Number);
      if (nums.some(x => !Number.isFinite(x))) continue;
      rows.push(nums);
    }
    if (rows.length) {
      // 跳过前 20% 平衡期
      const tail = rows.slice(Math.floor(rows.length * 0.2));
      const avg = (name) => {
        const k = cols.indexOf(name);
        if (k < 0) return null;
        return tail.reduce((s, r) => s + r[k], 0) / tail.length;
      };
      out.density = +(avg('Density') ?? NaN).toFixed(4) || null;
      out.pressureBar = +(avg('Press') ?? NaN).toFixed(1) || null;
      out.potEngPerAtom = +((avg('PotEng') ?? NaN) / (avg('Atoms') ?? 1)).toFixed(4) || null;
      out.tempActual = +(avg('Temp') ?? NaN).toFixed(1) || null;
    }
  }
} catch { /* log 缺失不影响熔化判定 */ }

writeFileSync(`point-${TEMP}.json`, JSON.stringify(out, null, 2));

const tag = melted ? '✅ 液体' : '❌ 固体';
console.log(`${tag}  T=${TEMP} K  MSD(末)=${out.msdEnd} Å²  D=${out.D_1e9m2s}×10⁻⁹ m²/s  R²=${out.fitR2}`);
if (!melted) for (const r of reasons) console.log(`     - ${r}`);

// 注意：**不用非零退出码**。
// "这个温度没熔化"是合法的科学结果，不是 CI 失败 —— 温度扫描本来就是要
// 找出"从哪个温度开始熔化"。如果这里 exit 1，summarize job 就永远不会跑，
// 整条熔化曲线拿不到，扫描失去意义。
// 真正的失败（缺 msd.dat、点数不够）仍然由上面的 fail() exit 2。
process.exit(0);
