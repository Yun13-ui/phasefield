// check_crystal.mjs -- 独立验算：SiO2 结构的配位 / 键长 / 两种键角
//
// 故意不复用 analyze_md.mjs 的任何代码，用最朴素的双重循环，
// 这样"生成器对不对"和"分析器对不对"是两次独立判断。
// （A9 教训：同一个 mic bug 在两个脚本里各犯一次，就没人能发现。）
//
// 用法: node check_crystal.mjs <data文件> [期望Si-O键长]
//   不给第二个参数时只检查配位与角度，不检查键长
//   （因为 0 K 最小化后的结构和生成器的结构键长本来就不同）
//
// 判定阈值：
//   Si 4 配位 / O 2 配位   必须 100%
//   O-Si-O 键角            109.47° ± 1.5°（四面体内部角，生成器应精确）
//   Si-O-Si 键角           145~152°（beta-cristobalite 实验区间 146~148）
//                          或 180.00° ± 0.05°（midpoint 变体，需显式 --allow-180）
//   最小间距               > 1.2 Å（再近 Tersoff 会爆炸）

import { readFileSync } from 'node:fs';

const f = process.argv[2];
const expectBond = process.argv[3] ? Number(process.argv[3]) : null;
const allow180 = process.argv.includes('--allow-180');

if (!f) {
  console.error('用法: node check_crystal.mjs <data文件> [期望Si-O键长] [--allow-180]');
  process.exit(2);
}

const lines = readFileSync(f, 'utf8').split('\n');

// ---------- 盒子：必须支持非零原点（write_data 会写出 -0.0594 这种偏移）----------
let box = null;
for (const l of lines) {
  let m = l.match(/^\s*(-?[\d.eE+-]+)\s+(-?[\d.eE+-]+)\s+xlo xhi/);
  if (m) { box = [[+m[1], +m[2]]]; continue; }
  m = l.match(/^\s*(-?[\d.eE+-]+)\s+(-?[\d.eE+-]+)\s+ylo yhi/);
  if (m) { box.push([+m[1], +m[2]]); continue; }
  m = l.match(/^\s*(-?[\d.eE+-]+)\s+(-?[\d.eE+-]+)\s+zlo zhi/);
  if (m) { box.push([+m[1], +m[2]]); }
}
if (!box || box.length !== 3) {
  console.error('❌ 读不出盒子尺寸');
  process.exit(2);
}
const L = box.map((b) => b[1] - b[0]);

// ---------- 原子 ----------
let i = lines.findIndex((l) => /^\s*Atoms\b/.test(l));
if (i < 0) {
  console.error('❌ 找不到 Atoms 段');
  process.exit(2);
}
const atoms = [];
for (i++; i < lines.length; i++) {
  const p = lines[i].trim().split(/\s+/);
  if (p.length < 5 || isNaN(+p[0])) continue;
  atoms.push({ id: +p[0], t: +p[1], x: +p[2], y: +p[3], z: +p[4] });
}

const Si = atoms.filter((a) => a.t === 1);
const O = atoms.filter((a) => a.t === 2);
const vol = L[0] * L[1] * L[2];
const massG = (Si.length * 28.0855 + O.length * 15.9994) / 6.02214076e23;
const rho = massG / (vol * 1e-24);

console.log(`读入 ${atoms.length} 原子  L = ${L.map((x) => x.toFixed(3)).join(' × ')} Å`);
console.log(`Si = ${Si.length}, O = ${O.length}, O/Si = ${(O.length / Si.length).toFixed(3)}, 密度 ${rho.toFixed(4)} g/cm³`);

// 最小镜像（返回**位移向量**，键角必须用向量而不是坐标差 —— A9）
function micVec(a, b) {
  const v = [b.x - a.x, b.y - a.y, b.z - a.z];
  for (let k = 0; k < 3; k++) v[k] -= L[k] * Math.round(v[k] / L[k]);
  return v;
}
const norm = (v) => Math.hypot(v[0], v[1], v[2]);

// 用格点分箱加速（1536 原子双重循环 = 2.4M 次，够慢但能跑；
// 分箱后是线性。这里保留双重循环的**语义**，只加速。）
const CUT = 2.2;
const NB = Math.max(1, Math.floor(L[0] / CUT));
const cellOf = (a) => [
  Math.floor(((a.x - box[0][0]) / L[0]) * NB) % NB,
  Math.floor(((a.y - box[1][0]) / L[1]) * NB) % NB,
  Math.floor(((a.z - box[2][0]) / L[2]) * NB) % NB,
];
const grid = new Map();
for (const a of atoms) {
  const [cx, cy, cz] = cellOf(a);
  const k = `${cx},${cy},${cz}`;
  if (!grid.has(k)) grid.set(k, []);
  grid.get(k).push(a);
}
function near(a) {
  const [cx, cy, cz] = cellOf(a);
  const out = [];
  for (let dx = -1; dx <= 1; dx++)
    for (let dy = -1; dy <= 1; dy++)
      for (let dz = -1; dz <= 1; dz++) {
        const k = `${(cx + dx + NB) % NB},${(cy + dy + NB) % NB},${(cz + dz + NB) % NB}`;
        const c = grid.get(k);
        if (c) for (const b of c) if (b.id !== a.id) out.push(b);
      }
  return out;
}

// ---------- 配位 ----------
const siNb = new Map(), oNb = new Map();
for (const s of Si) {
  const nb = near(s).filter((b) => b.t === 2 && norm(micVec(s, b)) < CUT);
  siNb.set(s.id, nb);
}
for (const o of O) {
  const nb = near(o).filter((b) => b.t === 1 && norm(micVec(o, b)) < CUT);
  oNb.set(o.id, nb);
}
const hist = (arr) => arr.reduce((m, c) => ((m[c] = (m[c] || 0) + 1), m), {});
const siHist = hist(Si.map((s) => siNb.get(s.id).length));
const oHist = hist(O.map((o) => oNb.get(o.id).length));
const frac4 = (siHist[4] || 0) / Si.length;
const frac2 = (oHist[2] || 0) / O.length;
console.log(`Si 配位直方图: ${JSON.stringify(siHist)}  -> 4 配位 ${(frac4 * 100).toFixed(1)}%`);
console.log(`O  配位直方图: ${JSON.stringify(oHist)}  -> 2 配位 ${(frac2 * 100).toFixed(1)}%`);

// ---------- 键长 ----------
const bonds = [];
for (const s of Si) for (const o of siNb.get(s.id)) bonds.push(norm(micVec(s, o)));
const mean = (a) => a.reduce((x, y) => x + y, 0) / a.length;
const sd = (a) => { const m = mean(a); return Math.sqrt(mean(a.map((x) => (x - m) ** 2))); };
const bmean = mean(bonds), bsd = sd(bonds);
console.log(`Si-O 键长: ${bmean.toFixed(4)} ± ${bsd.toFixed(4)} Å（文献 1.62）`);

// ---------- O-Si-O（四面体内部角）----------
const oSiO = [];
for (const s of Si) {
  const nb = siNb.get(s.id);
  for (let a = 0; a < nb.length; a++)
    for (let b = a + 1; b < nb.length; b++) {
      const u = micVec(s, nb[a]), v = micVec(s, nb[b]);
      const c = (u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) / (norm(u) * norm(v));
      oSiO.push((Math.acos(Math.max(-1, Math.min(1, c))) * 180) / Math.PI);
    }
}
const oMean = mean(oSiO), oSd = sd(oSiO);
console.log(`O-Si-O 键角: ${oMean.toFixed(2)}° ± ${oSd.toFixed(2)}°（理想四面体 109.47°）`);

// ---------- Si-O-Si（四面体**之间**的连接角）----------
// 这一项是第四轮才加的。没有它，"全 4 配位 + 109.47°" 会同时
// 放过 180° 的错误结构和 148° 的正确结构（AUDIT.md A15）。
const siOSi = [];
for (const o of O) {
  const nb = oNb.get(o.id);
  if (nb.length !== 2) continue;
  const u = micVec(o, nb[0]), v = micVec(o, nb[1]);
  const c = (u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) / (norm(u) * norm(v));
  siOSi.push((Math.acos(Math.max(-1, Math.min(1, c))) * 180) / Math.PI);
}
const sMean = mean(siOSi), sSd = sd(siOSi);
console.log(`Si-O-Si 键角: ${sMean.toFixed(2)}° ± ${sSd.toFixed(2)}°（n=${siOSi.length}，β-cristobalite 实验 146~148°）`);

// ---------- 最小间距 ----------
let minAll = Infinity, minOO = Infinity;
for (const o of O) {
  for (const b of near(o)) {
    if (b.id <= o.id) continue;
    const d = norm(micVec(o, b));
    if (d < minAll) minAll = d;
    if (b.t === 2 && d < minOO) minOO = d;
  }
}
console.log(`最小间距: ${minAll.toFixed(3)} Å（O-O ${minOO.toFixed(3)} Å）`);

// ---------- 判定 ----------
const bad = [];
if (frac4 < 0.999) bad.push(`Si 4 配位只有 ${(frac4 * 100).toFixed(1)}%，应为 100%`);
if (frac2 < 0.999) bad.push(`O 2 配位只有 ${(frac2 * 100).toFixed(1)}%，应为 100%`);
if (Math.abs(oMean - 109.4712) > 1.5) bad.push(`O-Si-O ${oMean.toFixed(2)}° 偏离 109.47° 超过 1.5°`);

// Si-O-Si：默认要求落在实验区间；180° 只有显式 --allow-180 才放行
if (allow180) {
  if (Math.abs(sMean - 180) > 0.05) bad.push(`midpoint 变体的 Si-O-Si 应为 180.00°，实测 ${sMean.toFixed(2)}°`);
} else {
  if (sMean < 145 || sMean > 152) bad.push(`Si-O-Si ${sMean.toFixed(2)}° 不在 145~152° 区间（β-cristobalite 实验值 146~148°）`);
  if (sSd > 3.0) bad.push(`Si-O-Si 标准差 ${sSd.toFixed(2)}° 过大（>3°），说明网络不是规则连接`);
}

if (expectBond !== null && Math.abs(bmean - expectBond) > 0.02)
  bad.push(`Si-O 键长 ${bmean.toFixed(4)} Å 偏离期望 ${expectBond} 超过 0.02 Å`);

if (minAll < 1.2) bad.push(`最小间距 ${minAll.toFixed(3)} Å < 1.2 Å（Tersoff 会爆炸）`);

console.log('');
if (bad.length) {
  console.log('❌ 结构不合格:');
  for (const b of bad) console.log('   - ' + b);
  process.exit(1);
}
console.log(`✅ 结构合格：Si 全 4 配位 / O 全 2 配位 / O-Si-O ${oMean.toFixed(2)}° / Si-O-Si ${sMean.toFixed(2)}°`);
