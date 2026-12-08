// check_crystal.mjs -- 独立验算：ideal beta-cristobalite 的配位/键角
// 故意不复用 analyze_md.mjs 的任何代码，用最朴素的双重循环，
// 这样"生成器对不对"和"分析器对不对"是两次独立判断。
import { readFileSync } from 'node:fs';

const f = process.argv[2];
const lines = readFileSync(f, 'utf8').split('\n');
let i = 0;
// 找 Atoms 段
while (i < lines.length && !/^\s*Atoms/.test(lines[i])) i++;
i++;
const atoms = [];
for (; i < lines.length; i++) {
  const p = lines[i].trim().split(/\s+/);
  if (p.length < 5) continue;
  const [id, type, x, y, z] = p.map(Number);
  if (!isFinite(x)) continue;
  atoms.push({ id, t: type, x, y, z });
}
// 盒子
let L = 0;
for (const l of lines) {
  const m = l.match(/^0(?:\.0+)?\s+([\d.]+)\s+xlo xhi/);
  if (m) { L = +m[1]; break; }
}
console.log(`读入 ${atoms.length} 原子, L = ${L} Å`);

const Si = atoms.filter(a => a.t === 1);
const O = atoms.filter(a => a.t === 2);
console.log(`Si = ${Si.length}, O = ${O.length}, O/Si = ${(O.length / Si.length).toFixed(3)}`);

// 最小镜像（返回位移向量，键角必须用向量而不是坐标差）
function micVec(a, b) {
  let dx = b.x - a.x, dy = b.y - a.y, dz = b.z - a.z;
  dx -= L * Math.round(dx / L);
  dy -= L * Math.round(dy / L);
  dz -= L * Math.round(dz / L);
  return [dx, dy, dz];
}
function mic(a, b) {
  const [x, y, z] = micVec(a, b);
  return Math.sqrt(x * x + y * y + z * z);
}

// --- Si 的 O 配位 ---
const CUT = 2.0;
const siCN = Si.map(s => O.filter(o => mic(s, o) < CUT).length);
const h = siCN.reduce((m, c) => (m[c] = (m[c] || 0) + 1, m), {});
const frac4 = (h[4] || 0) / Si.length;
console.log(`Si 配位直方图: ${JSON.stringify(h)}  -> 4 配位 ${(frac4 * 100).toFixed(1)}%`);

// --- O 的 Si 配位 ---
const oCN = O.map(o => Si.filter(s => mic(s, o) < CUT).length);
const ho = oCN.reduce((m, c) => (m[c] = (m[c] || 0) + 1, m), {});
const frac2 = (ho[2] || 0) / O.length;
console.log(`O  配位直方图: ${JSON.stringify(ho)}  -> 2 配位 ${(frac2 * 100).toFixed(1)}%`);

// --- Si-O 键长 ---
const bonds = [];
for (const s of Si) for (const o of O) { const d = mic(s, o); if (d < CUT) bonds.push(d); }
const bmean = bonds.reduce((a, b) => a + b, 0) / bonds.length;
const bsd = Math.sqrt(bonds.reduce((a, b) => a + (b - bmean) ** 2, 0) / bonds.length);
console.log(`Si-O 键长: ${bmean.toFixed(4)} ± ${bsd.toFixed(4)} Å（文献 1.62）`);

// --- O-Si-O 键角 ---
// 必须用最小镜像**位移向量**，用原始坐标差会把盒子边界的键算成长度十几埃
const angles = [];
for (const s of Si) {
  const nb = O.filter(o => mic(s, o) < CUT);
  for (let a = 0; a < nb.length; a++)
    for (let b = a + 1; b < nb.length; b++) {
      const [ux, uy, uz] = micVec(s, nb[a]);
      const [vx, vy, vz] = micVec(s, nb[b]);
      const dot = ux * vx + uy * vy + uz * vz;
      const nu = Math.hypot(ux, uy, uz), nv = Math.hypot(vx, vy, vz);
      angles.push(Math.acos(Math.max(-1, Math.min(1, dot / (nu * nv)))) * 180 / Math.PI);
    }
}
const amean = angles.reduce((a, b) => a + b, 0) / angles.length;
const asd = Math.sqrt(angles.reduce((a, b) => a + (b - amean) ** 2, 0) / angles.length);
console.log(`O-Si-O 键角: ${amean.toFixed(2)}° ± ${asd.toFixed(2)}°（理想四面体 109.47°）`);

// --- 判定 ---
const bad = [];
if (frac4 < 0.999) bad.push(`Si 4 配位只有 ${(frac4 * 100).toFixed(1)}%，应为 100%`);
if (frac2 < 0.999) bad.push(`O 2 配位只有 ${(frac2 * 100).toFixed(1)}%，应为 100%`);
if (Math.abs(amean - 109.4712) > 1.0) bad.push(`键角 ${amean.toFixed(2)}° 偏离 109.47° 超过 1°`);
if (Math.abs(bmean - 1.55) > 0.02) bad.push(`键长 ${bmean.toFixed(3)} Å 偏离 1.550 超过 0.02`);

console.log('');
if (bad.length) {
  console.log('❌ 晶体结构不合格:');
  for (const b of bad) console.log('   - ' + b);
  process.exit(1);
}
console.log('✅ 理想 beta-cristobalite 结构正确：全 4 配位、全 2 配位、键角精确 109.47°');
