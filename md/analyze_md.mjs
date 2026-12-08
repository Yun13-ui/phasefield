// analyze_md.mjs -- 从 LAMMPS 输出提取 Si-O 结构量
// 判据：Si-O 第一峰 ≈ 1.62 Å（文献值）
import { readFileSync, writeFileSync, existsSync } from 'node:fs';

const out = { rdf: null, coordination: null, verdict: [] };

// ---------- RDF ----------
if (existsSync('rdf.dat')) {
  const lines = readFileSync('rdf.dat', 'utf8').split('\n');
  // LAMMPS fix ave/time mode vector 输出：第 1 行注释，第 2 行 "TimeStep Number-of-rows"，
  // 第 3 行是时间步和行数，之后是数据
  let dataStart = -1;
  for (let i = 0; i < lines.length; i++) {
    if (/^#/.test(lines[i])) continue;
    if (/^\s*\d+\s+\d+\s*$/.test(lines[i])) { dataStart = i + 1; break; }
  }
  if (dataStart > 0) {
    const rows = [];
    for (let i = dataStart; i < lines.length; i++) {
      const p = lines[i].trim().split(/\s+/);
      if (p.length < 4) continue;
      const nums = p.map(Number);
      if (nums.some(x => !isFinite(x))) continue;
      // 列：bin, r, g(1-1), g(1-2), g(2-1), g(2-2), coord(1-1)...
      rows.push(nums);
    }
    if (rows.length > 10) {
      // 找 Si-O 的第一峰（假设列 3 = g(1-2)）
      const r = rows.map(x => x[1]);
      const gSiO = rows.map(x => x[3]);
      let peak = -1, peakG = -1;
      for (let i = 1; i < gSiO.length - 1; i++) {
        if (gSiO[i] > gSiO[i - 1] && gSiO[i] > gSiO[i + 1] && gSiO[i] > peakG && r[i] < 3.0) {
          peakG = gSiO[i]; peak = i;
        }
      }
      if (peak > 0) {
        out.rdf = { firstPeakR: +r[peak].toFixed(3), firstPeakG: +peakG.toFixed(3), nBins: rows.length };
        // 文献：Si-O 第一峰 1.62 Å
        const dev = Math.abs(r[peak] - 1.62) / 1.62;
        out.rdf.literature = 1.62;
        out.rdf.deviationPct = +(dev * 100).toFixed(1);
        if (dev < 0.10) out.verdict.push(`✅ Si-O 第一峰 ${r[peak].toFixed(2)} Å 与文献 1.62 Å 吻合（${(dev * 100).toFixed(1)}% 偏差）`);
        else out.verdict.push(`❌ Si-O 第一峰 ${r[peak].toFixed(2)} Å 偏离文献 1.62 Å 达 ${(dev * 100).toFixed(1)}%`);
      }
    }
  }
}

// ---------- 配位数 ----------
if (existsSync('cn.dat')) {
  const lines = readFileSync('cn.dat', 'utf8').split('\n').filter(l => /^\s*\d/.test(l));
  if (lines.length) {
    const last = lines[lines.length - 1].trim().split(/\s+/).map(Number);
    // 列：Step, Nrows, c_cn_avg
    const cn = last[last.length - 1];
    out.coordination = { mean: +cn.toFixed(3), rows: lines.length };
    // SiO2 中 Si 应为 4 配位，O 为 2；cutoff 2.0 只数 Si-O 键
    // 平均值（按原子数加权）应为 (216*4 + 432*2)/648 = 2.667
    const expected = 2.667;
    const dev = Math.abs(cn - expected) / expected;
    out.coordination.expected = expected;
    out.coordination.deviationPct = +(dev * 100).toFixed(1);
    if (dev < 0.25) out.verdict.push(`✅ 平均配位数 ${cn.toFixed(2)} 与理想值 ${expected} 吻合（${(dev * 100).toFixed(1)}% 偏差）`);
    else out.verdict.push(`⚠️ 平均配位数 ${cn.toFixed(2)} 偏离理想值 ${expected} 达 ${(dev * 100).toFixed(1)}%`);
  }
}

// ---------- 从 log 里提 RESULT_ 行 ----------
if (existsSync('md.log')) {
  const log = readFileSync('md.log', 'utf8');
  out.atoms = {};
  for (const m of log.matchAll(/RESULT_ATOMS nSi=(\d+) nO=(\d+)/g)) {
    out.atoms = { nSi: +m[1], nO: +m[2], ratio: +(m[2] / m[1]).toFixed(3) };
  }
  const dm = log.match(/RESULT_DENSITY rho=([\d.]+)/);
  if (dm) out.density = +dm[1];
  const em = log.match(/RESULT_ENERGY pe_per_atom=(-?[\d.]+)/);
  if (em) out.pePerAtom = +em[1];
}

console.log('=== Si-O 结构分析 ===');
console.log(JSON.stringify(out, null, 2));
writeFileSync('analysis.json', JSON.stringify(out, null, 2));

const hardFail = out.verdict.filter(v => v.startsWith('❌'));
if (hardFail.length) {
  console.log('');
  for (const v of hardFail) console.log(v);
  process.exit(1);
}
console.log('');
console.log('✅ 结构分析通过');
