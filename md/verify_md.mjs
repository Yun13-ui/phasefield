// verify_md.mjs -- 检查 MD 结果是否是物理的（不是数值爆炸、不是带残余应力）
//
// 本文件修的三条（见 AUDIT.md）：
//   A2: 加压强判据。旧版完全不查压强，run #9 末态 −3.32 GPa 张应力照样判"通过"。
//   A4: 密度判据改成绝对区间 + 相对实验值，不再硬编码 2.175
//       （NVT 下体积固定，密度恒等初值，那个检查永远通过）。
//   A5: analysis.json 缺失/解不出时显式 fail，不再让"没解出来"变成"没报错"。
//
// 单位：units metal -> 压强单位是 **bar**（1 GPa = 10000 bar）
//
// 数据来源分工：
//   md.log        -> 热力学量（本文件负责判）
//   analysis.json -> 结构量（由 analyze_md.mjs 产出，本文件只做最终裁定）
//
// 用法: node verify_md.mjs            # 检查当前目录
//       node verify_md.mjs <dir>      # 检查指定目录
import { readFileSync, existsSync } from 'node:fs';
import { join } from 'node:path';
import { judgeMeltFromDump, TopologyError } from './topology.mjs';

const DIR = process.argv[2] || '.';
const P = (f) => join(DIR, f);

const fails = [];
const warns = [];
const info = {};
const fmtNum = (x) => (Number.isFinite(x) ? (Math.abs(x) >= 1e-3 ? x.toFixed(4) : x.toExponential(1)) : 'NaN');

// ============================================================
// 1. 读 thermo 表
// ============================================================
if (!existsSync(P('md.log'))) {
  console.error('❌ 没有 md.log，MD 没跑起来');
  process.exit(1);
}
const log = readFileSync(P('md.log'), 'utf8');
const lines = log.split('\n');

// 取**最后一个**表头（各阶段各有一个表头，最后一个才是生产段的）
let headerIdx = -1;
for (let i = lines.length - 1; i >= 0; i--) {
  if (/^\s*Step\s+Temp\s+PotEng/.test(lines[i])) { headerIdx = i; break; }
}
if (headerIdx < 0) {
  console.error('❌ 找不到 thermo 表头');
  process.exit(1);
}

const headers = lines[headerIdx].trim().split(/\s+/);
const rows = [];
for (let i = headerIdx + 1; i < lines.length; i++) {
  const p = lines[i].trim().split(/\s+/);
  if (p.length !== headers.length) continue;
  if (!p.every(x => /^-?[\d.]+(?:[eE][-+]?\d+)?$/.test(x))) continue;
  rows.push(p.map(Number));
}
if (!rows.length) {
  console.error('❌ 没有 thermo 数据行');
  process.exit(1);
}

const col = (name) => {
  const i = headers.indexOf(name);
  return i < 0 ? null : rows.map(r => r[i]);
};
const last = (name) => { const c = col(name); return c ? c[c.length - 1] : NaN; };

// 生产段内部取平均（跳过前 20% 作为平衡期）
const mean = (name, skipFrac = 0.2) => {
  const c = col(name);
  if (!c) return NaN;
  const w = c.slice(Math.floor(c.length * skipFrac));
  return w.reduce((a, b) => a + b, 0) / w.length;
};

info.step = last('Step');
info.temp = mean('Temp');
info.potEng = mean('PotEng');
info.totEng = mean('TotEng');
info.press = mean('Press');
info.vol = mean('Volume');
info.density = mean('Density');
info.atoms = last('Atoms');

console.log('生产段 thermo（跳过前 20% 平衡期，取平均）:');
for (const [k, v] of Object.entries(info)) {
  console.log(`  ${k.padEnd(9)} = ${typeof v === 'number' && isFinite(v) ? v.toFixed(4) : v}`);
}

// ============================================================
// 2. 热力学判据
// ============================================================

// --- 数值爆炸 ---
if (!isFinite(info.totEng)) fails.push(`总能量非有限值（${info.totEng}）—— 数值爆炸`);
if (!isFinite(info.press)) fails.push(`压强非有限值（${info.press}）—— 数值爆炸`);

// --- 温度 ---
if (info.temp > 1000) fails.push(`温度 ${info.temp.toFixed(1)} K 失控（生产段应 ≈300 K）`);
if (info.temp < 250) fails.push(`温度 ${info.temp.toFixed(1)} K 过低（恒温器失效？）`);

// --- 原子数 ---
if (info.atoms < 100) fails.push(`原子数 ${info.atoms} 太少`);

// --- 势能符号：凝聚相应该为负 ---
if (info.potEng > 0) fails.push(`势能 ${info.potEng.toFixed(3)} eV/atom 为正，说明原子没结合`);

// --- 压强（A2：旧版缺的最关键一条）---
// units metal 下 Press 单位是 bar。1 GPa = 10000 bar。
// 非晶 SiO2 体模量 K ≈ 37 GPa，1 GPa 残余应力约对应 2.7% 体积误差。
// 判据：|P| < 0.5 GPa 通过；0.5~2 GPa 警告；> 2 GPa 失败
const P_BAR = info.press;
info.press_GPa = P_BAR / 10000;
if (Math.abs(P_BAR) > 20000) {
  fails.push(
    `压强 ${info.press_GPa.toFixed(2)} GPa 残余应力过大（|P| > 2 GPa）` +
    ` —— NPT 弛豫不够或时间太短`
  );
} else if (Math.abs(P_BAR) > 5000) {
  warns.push(
    `压强 ${info.press_GPa.toFixed(2)} GPa 偏高（0.5~2 GPa）` +
    ` —— 建议延长 NPT 退火或加大 PDAMP`
  );
}

// --- 密度（A4）---
// 非晶 SiO2 实验 2.20 g/cm3；Tersoff 势通常低估 1~3%
if (!isFinite(info.density)) {
  fails.push('拿不到密度（thermo_style 里没有 Density？）');
} else if (info.density < 2.0 || info.density > 2.45) {
  fails.push(`密度 ${info.density.toFixed(3)} g/cm3 超出 [2.00, 2.45]（实验 2.20）`);
} else if (Math.abs(info.density - 2.20) / 2.20 > 0.05) {
  warns.push(`密度 ${info.density.toFixed(3)} g/cm3 偏离实验 2.20 超过 5%`);
}

// ============================================================
// 3. 结构判据（读 analyze_md.mjs 产出的 analysis.json）
// ============================================================
if (!existsSync(P('analysis.json'))) {
  fails.push('没有 analysis.json —— 结构没分析，不能算通过（先跑 analyze_md.mjs）');
} else {
  let a = null;
  try {
    a = JSON.parse(readFileSync(P('analysis.json'), 'utf8'));
  } catch (e) {
    fails.push(`analysis.json 解析失败: ${e.message}`);
  }

  if (a) {
    // analyze_md.mjs 自己已经判过一遍；这里做**独立复算**，不直接抄它的 verdict
    // （抄 verdict 就等于让被检查者自己给自己打分）

    // --- RDF ---
    if (!a.rdf || !isFinite(a.rdf.firstPeakR)) {
      fails.push('analysis.json 里没有 rdf.firstPeakR —— analyze_md.mjs 没解出 RDF');
    } else {
      info.rdfSiO = a.rdf.firstPeakR;
      const dev = Math.abs(a.rdf.firstPeakR - 1.62) / 1.62;
      if (dev > 0.08) {
        fails.push(`Si-O 第一峰 ${a.rdf.firstPeakR.toFixed(3)} Å 偏离文献 1.62 超过 8%`);
      } else if (dev > 0.05) {
        warns.push(`Si-O 第一峰 ${a.rdf.firstPeakR.toFixed(3)} Å 偏离文献 1.62 超过 5%`);
      }
    }

    // --- 配位数 ---
    if (!a.coordination || !Array.isArray(a.coordination.siHist) || !a.coordination.nSi) {
      fails.push('analysis.json 里没有 coordination.siHist —— analyze_md.mjs 没解出结构');
    } else {
      const { siHist, oHist, nSi, nO } = a.coordination;
      const cn4 = (siHist[4] || 0) / nSi;
      const cn2 = (oHist[2] || 0) / nO;
      info.siCN4 = cn4;
      info.oCN2 = cn2;

      // 非晶 SiO2 应 >90% 的 Si 是 4 配位（玻璃网络）
      if (cn4 < 0.85) {
        fails.push(
          `只有 ${(cn4 * 100).toFixed(1)}% 的 Si 是 4 配位（非晶 SiO2 应 >85%）` +
          ` —— 结构不合格，初始晶体可能没熔透`
        );
      } else if (cn4 < 0.90) {
        warns.push(`Si 4 配位比例 ${(cn4 * 100).toFixed(1)}% 偏低（理想 >90%）`);
      }

      // 桥氧应 >90%
      if (cn2 < 0.85) {
        fails.push(`只有 ${(cn2 * 100).toFixed(1)}% 的 O 是 2 配位（桥氧应 >85%）`);
      } else if (cn2 < 0.90) {
        warns.push(`O 2 配位比例 ${(cn2 * 100).toFixed(1)}% 偏低（理想 >90%）`);
      }

      // --- 键角 ---
      if (a.angles && isFinite(a.angles.oSiOmean)) {
        info.oSio = a.angles.oSiOmean;
        const adev = Math.abs(a.angles.oSiOmean - 109.47);
        if (adev > 15) {
          fails.push(`O-Si-O 键角 ${a.angles.oSiOmean.toFixed(2)}° 偏离理想四面体 109.47° 超过 15°`);
        } else if (adev > 8) {
          warns.push(`O-Si-O 键角 ${a.angles.oSiOmean.toFixed(2)}° 偏离 109.47° 超过 8°`);
        }
      } else {
        warns.push('没有 O-Si-O 键角数据');
      }

      // --- 键长 ---
      if (a.bonds && isFinite(a.bonds.mean)) {
        info.bond = a.bonds.mean;
        const bdev = Math.abs(a.bonds.mean - 1.62) / 1.62;
        if (bdev > 0.08) {
          fails.push(`Si-O 平均键长 ${a.bonds.mean.toFixed(3)} Å 偏离文献 1.62 超过 8%`);
        }
      }
    }
  }
}

// ============================================================
// 3b. 熔化判据：键拓扑（独立复算，不抄 analyze_md.mjs）
//
// 为什么必须有：这是整条链的前提。如果体系根本没熔化，
// "玻璃结构"就是空话 —— 淬火的只是一块被加热过的晶体。
//
// 🔴 为什么不是 MSD（A18 的核心教训）：
//   SiO2 是网络液体。2000 K 时黏度 ~10^6 Pa·s，
//   Si 自扩散系数 D ~ 1e-17 m²/s，10 ps 内 MSD ≈ 6e-4 Å²，
//   比热振动（~0.5 Å²）小 3 个数量级。
//   旧版用 "MSD > 5 Å²" 判液体，对 SiO2 **永远不可能通过**：
//   熔点扫描 7 个温度点（2000~4000 K）全部报"固体"就是这么来的，
//   而那些点里 4000 K 已接近该势熔点（实测 ≈5100 K）。
//
//   正确判据：每个 Si 见过的不同 O 数的**后期增长率**。
//   固体邻居冻结 -> 严格 0；液体持续换伙伴 -> 单调上升。
//   阈值与持续性过滤见 topology.mjs（与熔点扫描、analyze_md.mjs 同一份代码）。
// ============================================================
if (!existsSync(P('traj_melt.dump'))) {
  fails.push('没有 traj_melt.dump —— 无法证明体系熔化过，玻璃结构结论不成立');
} else {
  try {
    const m = judgeMeltFromDump(P('traj_melt.dump'));
    info.melt = {
      state: m.state, growthSlope: m.growthSlope,
      distinctPartners: m.distinctPartners, bondSurvival: m.bondSurvival,
      cnDefect: m.cnDefect, nFrames: m.nFrames, cutoffMain: m.cutoffMain,
      cutoffSensitive: m.cutoffSensitive,
    };
    if (m.state === 'liquid') {
      info.verdictMelt = `液体（增长率 ${fmtNum(m.growthSlope)} /帧 > ${m.thresholds.liquidMinSlope}）`;
    } else if (m.state === 'softening') {
      warns.push(
        `熔化不充分：键拓扑增长率 ${fmtNum(m.growthSlope)} /帧落在软化档 ` +
        `(${m.thresholds.solidMaxSlope}~${m.thresholds.liquidMinSlope})，` +
        `伙伴数 ${m.distinctPartners.toFixed(2)} —— 部分流动，玻璃结构可能有晶体记忆`
      );
    } else {
      fails.push(
        `体系没熔化：键拓扑增长率仅 ${fmtNum(m.growthSlope)} /帧` +
        `（固体阈值 <= ${m.thresholds.solidMaxSlope}），伙伴数 ${m.distinctPartners.toFixed(2)} —— ` +
        `邻居冻结，后续玻璃结构结论无意义`
      );
    }
    if (m.cutoffSensitive) {
      warns.push(
        `cutoff 敏感性：扫 ${m.cutoffScan ? Object.keys(m.cutoffScan).join("/") : "?"} Å 时档位翻转 —— ` +
        `判据不稳，需检查是否有中间态`
      );
    }
  } catch (e) {
    if (e instanceof TopologyError) fails.push(`键拓扑判据失败: ${e.message}`);
    else throw e;
  }
}

// ============================================================
// 3b. 晶体 vs 玻璃：Si-Si 壳层间隙 g_min（独立复算，不抄 analysis.json）
//
// 为什么必须有这一条：
//   配位数、键长、键角这三条**区分不了完美晶体和完美玻璃**。
//   run #10 就是活证据：结构 100% 四配位、1.640 Å、109.41°，
//   三条全绿，但实际上体系一步都没熔化（MSD 饱和在 1.16 Å²）。
//   只看这三条会把一块晶体判成合格玻璃。
//
//   实测数据（本仓库两轮 run）：
//     完美晶体：Si-Si 峰 r=3.15 g=13.07，壳层间隙 g_min = 0.000 @ r=3.38
//     真实非晶：Si-Si 峰 r=3.18 g=6.11， 壳层间隙 g_min = 0.301 @ r=3.53
//   晶体壳层之间严格回落到 0（周期结构在壳层间没有原子）；
//   玻璃壳层之间始终有原子（中程有序被破坏）。
//
//   注意：Steinhardt q4 在这里没有区分力，已实测排除
//   （晶体 0.5091±0.0018 vs 非晶 0.5106±0.0624，均值一样）。
// ============================================================
if (!existsSync(P('rdf.dat'))) {
  fails.push('没有 rdf.dat —— 无法判断是晶体还是玻璃');
} else {
  const rl = readFileSync(P('rdf.dat'), 'utf8').split('\n');
  const raw = [];
  for (const l of rl) {
    if (/^\s*#/.test(l)) continue;
    const p = l.trim().split(/\s+/);
    if (p.length < 10) continue;
    const n = p.map(Number);
    if (n.some(x => !Number.isFinite(x))) continue;
    raw.push(n);
  }
  const NB = 300;
  const nWin = Math.floor(raw.length / NB);
  if (nWin < 2) {
    fails.push(`rdf.dat 只有 ${raw.length} 行，切不出 ${NB} bin 的时间窗`);
  } else {
    // 逐 bin 时间平均 x[2] = g(Si-Si)（实测确认列语义）
    const r = [], g = [];
    for (let b = 0; b < NB; b++) {
      let s = 0;
      for (let w = 0; w < nWin; w++) s += raw[w * NB + b][2];
      r.push(raw[b][1]);
      g.push(s / nWin);
    }
    // 第一峰（2.0 < r < 4.0）
    let pi = -1, pg = -1;
    for (let i = 1; i < NB - 1; i++) {
      if (r[i] > 2.0 && r[i] < 4.0 && g[i] > g[i - 1] && g[i] > g[i + 1] && g[i] > pg) {
        pg = g[i]; pi = i;
      }
    }
    if (pi < 0) {
      fails.push('Si-Si RDF 在 2.0~4.0 Å 内找不到第一峰');
    } else {
      let vi = -1, vg = Infinity;
      for (let i = pi + 1; i < NB && r[i] <= 4.0; i++) {
        if (g[i] < vg) { vg = g[i]; vi = i; }
      }
      info.siSiPeakR = +r[pi].toFixed(2);
      info.siSiPeakG = +pg.toFixed(2);
      info.siSiGapG = +vg.toFixed(3);
      info.siSiGapR = vi > 0 ? +r[vi].toFixed(2) : null;
      if (vi < 0) {
        fails.push('找不到 Si-Si 壳层间隙');
      } else if (vg < 0.10) {
        fails.push(
          `Si-Si 壳层间隙 g_min = ${vg.toFixed(3)} @ r=${r[vi].toFixed(2)} Å ` +
          `—— 壳层之间严格回落到 0，这是**晶体**特征，不是玻璃。` +
          `（配位数/键长/键角都会判绿，只有这一条能抓到。）`
        );
      } else if (vg < 0.20) {
        warns.push(`Si-Si 壳层间隙 g_min = ${vg.toFixed(3)}，介于晶体(0)与玻璃(~0.3)之间，可能部分晶化`);
      } else {
        console.log(`   ✅ 非晶判据: Si-Si 壳层间隙 g_min = ${vg.toFixed(3)} @ r=${r[vi].toFixed(2)} Å（峰 g=${pg.toFixed(2)}），中程有序已破坏`);
      }
    }
  }
}

// ============================================================
// 4. 汇总
// ============================================================
console.log('');
if (warns.length) {
  console.log('⚠️  警告:');
  for (const w of warns) console.log(`   - ${w}`);
  console.log('');
}
if (fails.length) {
  console.log('❌ 物理检查失败:');
  for (const f of fails) console.log(`   - ${f}`);
  process.exit(1);
}
console.log('✅ 物理检查全部通过');
