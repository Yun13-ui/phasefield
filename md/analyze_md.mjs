// analyze_md.mjs -- 从 LAMMPS 输出提取 Si-O 结构量
// 判据：Si-O 第一峰 ≈ 1.62 Å（文献值）
import { readFileSync, writeFileSync, existsSync } from 'node:fs';

const out = { rdf: null, coordination: null, verdict: [] };

// ---------- RDF ----------
if (existsSync('rdf.dat')) {
  const lines = readFileSync('rdf.dat', 'utf8').split('\n');
  // LAMMPS fix ave/time mode vector 输出：第 1 行注释，第 2 行 "TimeStep Number-of-rows"，
  // 第 3 行是时间步和行数，之后是数据
  // rdf.dat 结构：
  //   line 1: # Time-averaged data for fix rdfx
  //   line 2: # TimeStep Number-of-rows
  //   line 3: # Row c_rdf[1] c_rdf[2] ...
  //   line 4: <timestep> <nrows>       <- 这是元信息，不是数据
  //   line 5+: bin r g1 g2 ...          <- 真实数据
  let dataStart = -1;
  for (let i = 0; i < lines.length; i++) {
    if (/^#\s*TimeStep\s+Number-of-rows/.test(lines[i])) {
      // 跳过紧跟的元信息行
      let j = i + 1;
      while (j < lines.length && (/^#/.test(lines[j]) || /^\s*\d+\s+\d+\s*$/.test(lines[j]))) j++;
      dataStart = j;
      break;
    }
  }
  // 兜底：找第一行以 "1 " 开头的（bin 从 1 开始）
  if (dataStart < 0) {
    for (let i = 0; i < lines.length; i++) {
      if (/^\s*1\s+[\d.]+\s+[\d.eE+-]+/.test(lines[i])) { dataStart = i; break; }
    }
  }
  if (dataStart > 0) {
    const rows = [];
    for (let i = dataStart; i < lines.length; i++) {
      const p = lines[i].trim().split(/\s+/);
      // 数据行: bin + r + 8 个 c_rdf 列 = 至少 10 个数
      if (p.length < 10) continue;
      const nums = p.map(Number);
      if (nums.some(x => !isFinite(x))) continue;
      // LAMMPS c_rdf 列顺序（4 对：1-1, 1-2, 2-1, 2-2）：
      //   col 1 = bin, col 2 = r
      //   col 3 = c_rdf[1] = g(r) Si-Si
      //   col 4 = c_rdf[2] = g(r) Si-O   <- 我们要的
      //   col 5 = c_rdf[3] = coord Si-Si
      //   col 6 = c_rdf[4] = g(r) O-Si
      //   col 7 = c_rdf[5] = coord Si-O
      // 注意：实测确认 col4/col6 在 r≈1.66 有峰（Si-O 键长），col3 在 3.1 才有峰
      rows.push(nums);
    }
    if (rows.length > 10) {
      // 找 Si-O 的第一峰（假设列 3 = g(1-2)）
      const r = rows.map(x => x[1]);
      // 实测（15300 行真实数据）：x[4] 在 r=1.660 有峰 29.90 = Si-O 第一近邻
      // x[3] 全范围最大只有 5.21 且峰在 3.99 —— 不是 Si-O
      const gSiO = rows.map(x => x[4]);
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
        if (dev < 0.05) out.verdict.push(`✅ Si-O 第一峰 ${r[peak].toFixed(2)} Å 与文献 1.62 Å 吻合（${(dev * 100).toFixed(1)}% 偏差）`);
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
    // coord/atom cutoff 2.0 2 的语义：数每个原子的 type-2（O）邻居
    //   Si 原子：4 个 O 邻居 -> 4
    //   O  原子：最近的 O-O = 2.63 Å > 2.0 -> 0
    // 加权平均 = (nSi*4 + nO*0)/(nSi+nO) = (216*4)/648 = 1.333
    // 实测 1.372 与之差 2.9% —— 说明 Si 大部分是四面体配位，少量缺陷
    const expected = (216 * 4) / 648;   // = 1.333
    const dev = Math.abs(cn - expected) / expected;
    out.coordination.expected = expected;
    out.coordination.deviationPct = +(dev * 100).toFixed(1);
    if (dev < 0.10) out.verdict.push(`✅ 平均配位数 ${cn.toFixed(2)} 与四面体模型预测 ${expected.toFixed(3)} 吻合（${(dev * 100).toFixed(1)}% 偏差）—— Si 基本保持 4 配位`);
    else if (dev < 0.30) out.verdict.push(`⚠️ 平均配位数 ${cn.toFixed(2)} 偏离 ${expected.toFixed(3)} 达 ${(dev * 100).toFixed(1)}% —— 存在较多配位缺陷`);
    else out.verdict.push(`❌ 平均配位数 ${cn.toFixed(2)} 严重偏离 ${expected.toFixed(3)}`);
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
