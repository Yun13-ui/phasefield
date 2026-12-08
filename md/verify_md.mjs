// verify_md.mjs -- 检查 MD 结果是否是物理的（不是数值爆炸）
// 判据：温度、密度、能量、原子数都在合理范围
import { readFileSync, existsSync } from 'node:fs';

const fails = [];
const info = {};

if (!existsSync('md.log')) {
  console.error('❌ 没有 md.log，MD 没跑起来');
  process.exit(1);
}

const log = readFileSync('md.log', 'utf8');

// 抽 thermo 表：表头含 Step Temp PotEng ... 之后是数字行
const lines = log.split('\n');
let headerIdx = -1;
for (let i = lines.length - 1; i >= 0; i--) {
  if (/Step\s+Temp\s+PotEng/.test(lines[i])) { headerIdx = i; break; }
}
if (headerIdx < 0) {
  console.error('❌ 找不到 thermo 表头');
  process.exit(1);
}

const headers = lines[headerIdx].trim().split(/\s+/);
let lastRow = null;
for (let i = headerIdx + 1; i < lines.length; i++) {
  const p = lines[i].trim().split(/\s+/);
  if (p.length !== headers.length) continue;
  if (!p.every(x => /^-?[\d.eE+]+$/.test(x))) continue;
  lastRow = p.map(Number);
}
if (!lastRow) {
  console.error('❌ 没有 thermo 数据行');
  process.exit(1);
}

const get = (name) => {
  const i = headers.indexOf(name);
  return i >= 0 ? lastRow[i] : NaN;
};

info.step = get('Step');
info.temp = get('Temp');
info.potEng = get('PotEng');
info.totEng = get('TotEng');
info.press = get('Press');
info.density = get('Density');
info.atoms = get('Atoms');

console.log('末态 thermo:');
for (const [k, v] of Object.entries(info)) {
  console.log(`  ${k} = ${typeof v === 'number' ? v.toFixed(4) : v}`);
}

// --- 判据 ---
if (!isFinite(info.totEng)) fails.push(`总能量非有限值（${info.totEng}）—— 数值爆炸`);
if (info.temp > 5000) fails.push(`温度 ${info.temp} K 失控（淬火后应 ≈300 K）`);
if (info.temp < 50) fails.push(`温度 ${info.temp} K 过低（可能冻结成不合理结构）`);
if (info.density < 1.5 || info.density > 3.0) {
  fails.push(`密度 ${info.density} g/cm3 不合理（SiO2 室温实验值 2.2）`);
}
if (info.atoms < 100) fails.push(`原子数 ${info.atoms} 太少`);

// 势能符号：凝聚相应该为负
if (info.potEng > 0) fails.push(`势能 ${info.potEng} eV 为正，说明原子没结合`);

// 密度应在淬火后仍接近初始（NVT 系综体积固定）
if (Math.abs(info.density - 2.175) / 2.175 > 0.1) {
  fails.push(`密度偏离初始太多（${info.density} vs 2.175）`);
}

console.log('');
if (fails.length) {
  console.log('❌ 物理检查失败:');
  for (const f of fails) console.log(`   - ${f}`);
  process.exit(1);
}
console.log('✅ 物理检查全部通过');
