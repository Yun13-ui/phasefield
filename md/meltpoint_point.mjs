// meltpoint_point.mjs -- 分析单个温度点，判断熔化程度
//
// 用法：node meltpoint_point.mjs <TEMP>
// 输入：traj.dump（melt_scan.in 测量段）、msd.dat、md.log
// 输出：point-<TEMP>.json
//
// ============================================================================
// 为什么判据不是 MSD（A18）
// ============================================================================
// SiO2 是**网络液体**：每个 Si 连 4 个 O、每个 O 桥接 2 个 Si，
// 整个体系是一个无限连通的网络。真 SiO2 熔体在 2000 K 的黏度约 10^6 Pa·s
// （水的 10^9 倍），Si 自扩散系数 D ~ 10^-17 m^2/s。
// 10 ps 内 MSD = 6·D·t ≈ 6e-4 Å² —— 比热振动幅度（~0.5 Å²）小 3 个数量级。
//
// 也就是说：**即使体系真的熔化了，MSD 判据也永远判不出来。**
// 之前用的 "MSD(末) > 5 Å²" 阈值是从 Ar 这类简单液体借来的。
// 阈值本身没错，错在拿它判网络液体 —— 这属于"用错判据"，
// 不是"阈值没调好"，所以不能靠调阈值解决。
// MSD 仍然计算并写进 json，但**不参与判定**，只作诊断参考。
//
// ============================================================================
// 主判据：每个 Si「见过的不同 O 数」的**后期增长率**
// ============================================================================
// 为什么用增长率而不是绝对个数：
//   固体的 partners 会**迅速饱和** —— 4 个找齐就停（振动偶尔抖进一个第 5 个，
//   但抖进来的会被记住，所以绝对值会随轨迹变长缓慢抬升）。
//   液体的 partners 会**持续线性增长** —— 不断换到新伙伴。
//
//   实测（100 帧，cutoff 2.2，真实 bent 结构 + 可控热扰动）：
//     情形              末值   半程   后期斜率/帧  键存活
//     固体 amp0.10      4.00   4.00    0.0000     100%
//     固体 amp0.15      4.00   4.00    0.0000      99%
//     固体 amp0.25      4.00   4.00    0.0002      95%
//     固体 amp0.35      4.24   4.15    0.0016      85%
//     慢扩散 w0.02      4.00   4.00    0.0000      97%
//     慢扩散 w0.05      4.04   4.01    0.0007      82%
//     慢扩散 w0.08      4.43   4.09    0.0073      64%
//     快扩散 w0.12      5.49   4.57    0.0185      46%
//     快扩散 w0.20      8.49   6.14    0.0476      19%
//     极快 w0.35       15.60  10.00    0.1131       5%
//
//   固体最大 0.0016 vs 液体最小 0.0185 —— **差 11.6 倍**，中间有清楚的空档。
//   而绝对值在长轨迹下会被假信号抬高（100 帧的 amp0.35 固体末值 4.24，
//   50 帧时只有 4.28 但半程 4.15 —— 绝对值随帧数漂，斜率不漂）。
//
// ============================================================================
// cutoff 必须选在 Si-O RDF 的第一间隙里（这是判据的地基）
// ============================================================================
// 从 run #10 的 251 窗时间平均 RDF 实测（/tmp/art2/rdf.dat）：
//     Si-O 第一峰  r = 1.633 Å  g = 40.06
//     峰后极小     r = 1.793 Å  g = 0.00
//     之后 g 严格为 0 一直到 r = 3.0 Å
//
// 即晶体里 1.8~3.0 Å 完全没有任何原子。所以 cutoff 取 2.2 Å 时，
// 平衡键长 1.61 Å 到 cutoff 有 0.59 Å 余量，热振动（0.15~0.25 Å/轴）
// 不会把键抖出去。
//
// 反例（实测）：cutoff 取 2.0 Å 时余量只有 0.39 Å，振幅 0.15 Å 的
// **纯振动固体**就会报出 30.9% 的"键交换率"、16.9% 的"配位数缺陷"
// —— 全部是 cutoff 噪声，拓扑根本没变。
//
// ============================================================================
// 判据是**连续谱**，不是二值
// ============================================================================
// 三个档位（按后期斜率）：
//     slope <= 0.003 /帧    solid     邻居冻结（晶体 / 玻璃）
//     0.003 ~ 0.012         softening 部分流动（软化区 / 高黏度网络液体）
//     > 0.012               liquid    显著流动（真熔体）
// 副判据 bondSurvival（帧0 的键到末帧还剩多少）做交叉验证。
// partners 的绝对值也报出来（固体基线 4.00），但**不用它判定**。

import { readFileSync, writeFileSync, existsSync } from 'node:fs';
import {
  parseDump, neighborSets, topologyStats,
  judgeMeltFromDump, stateFromSlope, THRESHOLDS, TopologyError,
} from './topology.mjs';

const TEMP = Number(process.argv[2]);
if (!Number.isFinite(TEMP)) {
  console.error('用法: node meltpoint_point.mjs <TEMP>');
  process.exit(2);
}

function fail(msg) {
  console.error(`❌ ${msg}`);
  const out = { temp: TEMP, melted: false, error: msg };
  writeFileSync(`point-${TEMP}.json`, JSON.stringify(out, null, 2));
  process.exit(2);
}

// 斜率格式化：0.0016 → "0.0016"，0.00004 → "4.0e-5"
const fmtSlope = (s) => {
  if (!Number.isFinite(s)) return 'NaN';
  const a = Math.abs(s);
  if (a === 0) return '0.0000';
  if (a >= 1e-3) return s.toFixed(4);
  return s.toExponential(1);
};

// 判据实现全部在 topology.mjs（与 analyze_md.mjs / verify_md.mjs 共用一份）
// ============================================================================

// ============================================================================
// 主流程
// ============================================================================
if (!existsSync('traj.dump')) fail('没有 traj.dump（melt_scan.in 的测量段应产出它）');
const frames = parseDump('traj.dump');
if (frames.length < 3) fail(`traj.dump 只有 ${frames.length} 帧，不够算拓扑`);

// 主 cutoff 2.2 Å（Si-O RDF 第一间隙中部）；另扫 2.0 / 2.4 检查结论稳健性
const CUT_MAIN = 2.2;
const CUTS = [2.0, 2.2, 2.4];
const scan = {};
for (const c of CUTS) scan[c] = topologyStats(frames, c);
const main = scan[CUT_MAIN];

// 判据档位（按后期斜率，单位：个新 O / 帧）
const S_SOLID = THRESHOLDS.solidMaxSlope;
const S_LIQUID = THRESHOLDS.liquidMinSlope;

const slopeOf = (s) => s.growthSlope;
let state, melted, verdictText;
state = stateFromSlope(main.growthSlope);
melted = state === 'liquid';
if (state === 'solid') {
  verdictText = `固态/玻璃：partners 后期增长率 ${fmtSlope(main.growthSlope)}/帧（≤${S_SOLID}），邻居集合冻结；全程只见过 ${main.distinctPartners.toFixed(2)} 个不同 O`;
} else if (state === 'softening') {
  verdictText = `部分流动：partners 后期增长率 ${fmtSlope(main.growthSlope)}/帧（${S_SOLID}~${S_LIQUID}），高黏度网络液体/软化；共见过 ${main.distinctPartners.toFixed(2)} 个不同 O`;
} else {
  verdictText = `显著流动：partners 后期增长率 ${fmtSlope(main.growthSlope)}/帧（>${S_LIQUID}），共见过 ${main.distinctPartners.toFixed(2)} 个不同 O`;
}

// 交叉验证：增长率高但 survival 也高 = 抖动假信号
const crossCheck = [];
if (main.growthSlope > S_SOLID && main.lifetime > 0.85) {
  crossCheck.push(`⚠️ 增长率偏高但帧0 键存活率仍 ${(main.lifetime * 100).toFixed(0)}% —— 更像大振幅振动而非真换邻居`);
}
if (!(main.growthSlope > S_SOLID) && main.lifetime < 0.7) {
  crossCheck.push(`⚠️ 增长率低但键存活率仅 ${(main.lifetime * 100).toFixed(0)}% —— 键在断但接回同一批 O（局部重排）`);
}

// cutoff 稳健性：只看**档位判定会不会翻转**。
// 不用"数值变化幅度"当判据 —— 液体里距离分布是连续的，
// partners 随 cutoff 从 8.3 涨到 9.6 是物理的（不是噪声）。
// 真正要防的是"换个 cutoff 结论就从固态变液体"。
const stateOf = (s) => stateFromSlope(s.growthSlope);
const states = CUTS.map(c => stateOf(scan[c]));
const cutoffSensitive = new Set(states).size > 1;

// ---------- MSD（只作诊断，不参与判定）----------
let msd = null;
if (existsSync('msd.dat')) {
  const pts = [];
  for (const l of readFileSync('msd.dat', 'utf8').split('\n')) {
    if (/^\s*#/.test(l) || !l.trim()) continue;
    const p = l.trim().split(/\s+/).map(Number);
    if (p.length < 2 || p.some(x => !Number.isFinite(x))) continue;
    pts.push([p[0], p[1]]);
  }
  if (pts.length >= 20) {
    const half = Math.floor(pts.length / 2);
    const seg = pts.slice(half);
    const n = seg.length;
    let sx = 0, sy = 0, sxx = 0, sxy = 0;
    for (const [t, m] of seg) { sx += t; sy += m; sxx += t * t; sxy += t * m; }
    const denom = n * sxx - sx * sx;
    const slope = Math.abs(denom) < 1e-12 ? NaN : (n * sxy - sx * sy) / denom;
    msd = {
      nPoints: pts.length,
      msdEnd: +pts[pts.length - 1][1].toFixed(3),
      msdMax: +Math.max(...pts.map(p => p[1])).toFixed(3),
      slope: Number.isFinite(slope) ? +slope.toExponential(3) : null,
      D_1e9m2s: Number.isFinite(slope) ? +(slope / 6 * 1e4).toExponential(3) : null,
    };
  }
}

const out = {
  temp: TEMP,
  state,
  melted,
  verdict: verdictText,
  criterion: 'distinct-O-partners-growth-slope',
  cutoffMain: CUT_MAIN,
  distinctPartners: +main.distinctPartners.toFixed(3),
  growthSlope: Number.isFinite(main.growthSlope) ? +main.growthSlope.toExponential(3) : null,
  bondSurvival: +main.lifetime.toFixed(4),
  cnDefect: +main.cnDefect.toFixed(5),
  nFrames: main.nFrames,
  thresholds: { solidMaxSlope: S_SOLID, liquidMinSlope: S_LIQUID },
  cutoffScan: Object.fromEntries(CUTS.map(c => [c, {
    partners: +scan[c].distinctPartners.toFixed(3),
    slope: Number.isFinite(scan[c].growthSlope) ? +scan[c].growthSlope.toExponential(3) : null,
    survival: +scan[c].lifetime.toFixed(3),
    state: stateOf(scan[c]),
  }])),
  cutoffSensitive,
  crossCheck,
  msdDiagnostic: msd,
  msdNote: 'MSD 不参与判定：SiO2 是网络液体，D~1e-17 m²/s，10 ps 内 MSD≈6e-4 Å²，比热振动小 3 个数量级',
};

// ---------- 从 md.log 补密度/压强 ----------
try {
  const log = readFileSync('md.log', 'utf8');
  const lines = log.split('\n');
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
} catch { /* log 缺失不影响判定 */ }

writeFileSync(`point-${TEMP}.json`, JSON.stringify(out, null, 2));

const icon = state === 'liquid' ? '🔥 液体' : state === 'softening' ? '🟡 软化' : '🧊 固体';
console.log(`${icon}  T=${TEMP} K  slope=${fmtSlope(out.growthSlope)}/帧  partners=${out.distinctPartners}  bondSurvival=${(out.bondSurvival * 100).toFixed(1)}%  cnDefect=${(out.cnDefect * 100).toFixed(1)}%  (${out.nFrames} 帧)`);
console.log(`     ${verdictText}`);
console.log(`     cutoff 扫描 slope: ${CUTS.map(c => `${c}→${fmtSlope(scan[c].growthSlope)}(${stateOf(scan[c])})`).join('  ')}${cutoffSensitive ? '  ⚠️ 对 cutoff 敏感' : ''}`);
for (const c of crossCheck) console.log(`     ${c}`);
if (msd) console.log(`     [诊断] MSD(末)=${msd.msdEnd} Å²  D=${msd.D_1e9m2s}×10⁻⁹ m²/s —— 不参与判定`);

// 注意：**不用非零退出码**。
// "这个温度没熔化"是合法的科学结果，不是 CI 失败 —— 温度扫描本来就是要
// 找出"从哪个温度开始熔化"。如果这里 exit 1，summarize job 就永远不会跑，
// 整条熔化曲线拿不到，扫描失去意义。
// 真正的失败（缺 traj.dump、帧数不够）仍然由上面的 fail() exit 2。
process.exit(0);
