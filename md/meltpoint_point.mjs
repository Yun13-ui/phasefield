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

// ============================================================================
// dump 解析
// ============================================================================
function parseDump(path) {
  const lines = readFileSync(path, 'utf8').split('\n');
  const frames = [];
  let i = 0;
  while (i < lines.length) {
    if (!/^ITEM:\s*TIMESTEP/.test(lines[i])) { i++; continue; }
    const timestep = Number(lines[i + 1].trim());

    let j = i + 1;
    while (j < lines.length && !/^ITEM:\s*NUMBER OF ATOMS/.test(lines[j])) j++;
    if (j >= lines.length) break;
    const n = Number(lines[j + 1].trim());

    while (j < lines.length && !/^ITEM:\s*BOX BOUNDS/.test(lines[j])) j++;
    if (j >= lines.length) break;
    const bx = lines[j + 1].trim().split(/\s+/).map(Number);
    const by = lines[j + 2].trim().split(/\s+/).map(Number);
    const bz = lines[j + 3].trim().split(/\s+/).map(Number);

    while (j < lines.length && !/^ITEM:\s*ATOMS/.test(lines[j])) j++;
    if (j >= lines.length) break;
    const header = lines[j].trim().split(/\s+/).slice(2);   // 去掉 "ITEM:" "ATOMS"
    const col = {};
    header.forEach((h, k) => { col[h] = k; });
    // 支持缩放坐标（dump_modify scale yes 时列名是 xs/ys/zs，需乘盒子长）
    // 和未缩放的 xu/yu/zu（列名不同但语义等价）
    const pick = (names) => {
      for (const nm of names) if (col[nm] !== undefined) return { key: nm, scaled: nm.endsWith('s') && nm.length === 2 };
      return null;
    };
    const cx = pick(['x', 'xu', 'xs']);
    const cy = pick(['y', 'yu', 'ys']);
    const cz = pick(['z', 'zu', 'zs']);
    if (!cx || !cy || !cz) {
      fail(`traj.dump 的 ATOMS 行缺少坐标列（实际列：${header.join(',')}；需要 x/y/z 或 xu/yu/zu 或 xs/ys/zs）`);
    }
    if (col.id === undefined || col.type === undefined) {
      fail(`traj.dump 的 ATOMS 行缺少 id/type 列（实际列：${header.join(',')}）`);
    }

    const Lx = bx[1] - bx[0], Ly = by[1] - by[0], Lz = bz[1] - bz[0];
    const atoms = new Array(n);
    for (let k = 0; k < n; k++) {
      const line = lines[j + 1 + k];
      if (line === undefined) fail(`traj.dump 被截断：帧声明 ${n} 个原子，但只读到 ${k} 行`);
      const p = line.trim().split(/\s+/);
      if (p.length < header.length) fail(`traj.dump 第 ${j + 1 + k + 1} 行列数不足（${p.length} < ${header.length}）`);
      const gx = +p[col[cx.key]], gy = +p[col[cy.key]], gz = +p[col[cz.key]];
      if (!Number.isFinite(gx) || !Number.isFinite(gy) || !Number.isFinite(gz)) {
        fail(`traj.dump 第 ${j + 1 + k + 1} 行坐标不是数字`);
      }
      atoms[k] = {
        id: +p[col.id], type: +p[col.type],
        x: cx.scaled ? bx[0] + gx * Lx : gx,
        y: cy.scaled ? by[0] + gy * Ly : gy,
        z: cz.scaled ? bz[0] + gz * Lz : gz,
      };
    }
    frames.push({
      timestep,
      box: [[bx[0], bx[1]], [by[0], by[1]], [bz[0], bz[1]]],
      atoms,
    });
    i = j + 1 + n;
  }
  return frames;
}

// ============================================================================
// 每帧 Si -> {O 邻居 id}，格点分箱 + 最小镜像，O(N)
// ============================================================================
function neighborSets(frame, cutoff) {
  const [bx, by, bz] = frame.box;
  const Lx = bx[1] - bx[0], Ly = by[1] - by[0], Lz = bz[1] - bz[0];
  const nc = Math.max(1, Math.floor(Math.min(Lx, Ly, Lz) / cutoff));
  const nx = nc, ny = nc, nz = nc;
  const cw = [Lx / nx, Ly / ny, Lz / nz];

  const cellIdx = (a) => {
    const cx = Math.min(nx - 1, Math.floor(((a.x - bx[0]) % Lx + Lx) % Lx / cw[0]));
    const cy = Math.min(ny - 1, Math.floor(((a.y - by[0]) % Ly + Ly) % Ly / cw[1]));
    const cz = Math.min(nz - 1, Math.floor(((a.z - bz[0]) % Lz + Lz) % Lz / cw[2]));
    return (cx * ny + cy) * nz + cz;
  };

  const grid = new Map();
  for (const a of frame.atoms) {
    const c = cellIdx(a);
    let g = grid.get(c);
    if (!g) { g = []; grid.set(c, g); }
    g.push(a);
  }

  const mic = (dx, dy, dz) => [
    dx - Lx * Math.round(dx / Lx),
    dy - Ly * Math.round(dy / Ly),
    dz - Lz * Math.round(dz / Lz),
  ];

  const cut2 = cutoff * cutoff;
  const sets = new Map();

  for (const a of frame.atoms) {
    if (a.type !== 1) continue;
    const cx = Math.min(nx - 1, Math.floor(((a.x - bx[0]) % Lx + Lx) % Lx / cw[0]));
    const cy = Math.min(ny - 1, Math.floor(((a.y - by[0]) % Ly + Ly) % Ly / cw[1]));
    const cz = Math.min(nz - 1, Math.floor(((a.z - bz[0]) % Lz + Lz) % Lz / cw[2]));
    const s = new Set();
    for (let ox = -1; ox <= 1; ox++) {
      for (let oy = -1; oy <= 1; oy++) {
        for (let oz = -1; oz <= 1; oz++) {
          const gx = (cx + ox + nx) % nx, gy = (cy + oy + ny) % ny, gz = (cz + oz + nz) % nz;
          const g = grid.get((gx * ny + gy) * nz + gz);
          if (!g) continue;
          for (const b of g) {
            if (b.type !== 2) continue;
            const [dx, dy, dz] = mic(b.x - a.x, b.y - a.y, b.z - a.z);
            if (dx * dx + dy * dy + dz * dz < cut2) s.add(b.id);
          }
        }
      }
    }
    sets.set(a.id, s);
  }
  return sets;
}

// ============================================================================
// 拓扑量
// ============================================================================
function topologyStats(frames, cutoff) {
  const raw = frames.map(f => neighborSets(f, cutoff));

  // (0) 持续性过滤：一个 Si-O 对必须在**连续 PERSIST 帧**都落在 cutoff 内，
  //     才算"真键"。这是把热振动和真键交换分开的关键。
  //
  //     为什么必须做：真实固体在 0.35 Å 振幅下（高温下就是这个量级），
  //     原子会瞬时摆进 cutoff，被记成"新伙伴"，但下一帧就摆回去了。
  //     不过滤时 amp0.35 纯振动固体会报出 0.0041/帧、partners 4.54，
  //     被判成"软化"—— 完全假的信号。
  //
  //     实测（100 帧，cutoff 2.2，真实 bent 结构）：
  //       K=1  a0.35=0.0041(软化!)  w0.05=0.0058  w0.08=0.0196
  //       K=3  a0.35=0.0000(固体✓)  w0.05=0.0016  w0.08=0.0102
  //       K=5  a0.35=0.0000          w0.05=0.0005  w0.08=0.0084
  //
  //     K=3 让三个纯振动固体（amp 0.10/0.25/0.35）**全部严格 0.0000**，
  //     同时保留扩散体系的单调梯度（0.0016 → 0.0102 → 0.0238 → 0.0593 → 0.1276）。
  //     K 不能太大：真实键寿命在液体里也有几百 fs，K=5 会开始削掉真信号。
  const PERSIST = 3;
  const perFrame = [];
  // 只有前 len-PERSIST+1 帧能完整判定持续性；尾部直接沿用最后一次有效判定，
  // 否则最后 PERSIST-1 帧会因为没有"后续帧"而被判成空邻居集，
  // 人为压低后期斜率、并把 bondSurvival 打成 0%（已实测踩过）。
  const lastFull = raw.length - PERSIST;
  for (let k = 0; k <= lastFull; k++) {
    const m = new Map();
    for (const [sid, s] of raw[k]) {
      const keep = new Set();
      for (const o of s) {
        let ok = true;
        for (let t = 1; t < PERSIST; t++) {
          const nxt = raw[k + t];
          if (!nxt || !nxt.get(sid) || !nxt.get(sid).has(o)) { ok = false; break; }
        }
        if (ok) keep.add(o);
      }
      m.set(sid, keep);
    }
    perFrame.push(m);
  }
  const tail = perFrame[perFrame.length - 1];
  while (perFrame.length < raw.length) {
    const cp = new Map();
    for (const [sid, s] of tail) cp.set(sid, new Set(s));
    perFrame.push(cp);
  }

  // (1) 每个 Si 在整条轨迹里见过的**不同** O 数，逐帧累积成曲线
  const partners = new Map();
  for (const m of perFrame) {
    for (const [sid, s] of m) {
      let p = partners.get(sid);
      if (!p) { p = new Set(); partners.set(sid, p); }
      for (const o of s) p.add(o);
    }
  }
  let psum = 0, pcnt = 0;
  for (const [, p] of partners) { psum += p.size; pcnt++; }
  const distinctPartners = pcnt ? psum / pcnt : NaN;

  // 逐帧累积曲线：curve[k] = 第 k 帧时，平均每个 Si 已见过的不同 O 数
  const seen = new Map();
  for (const sid of partners.keys()) seen.set(sid, new Set());
  const curve = [];
  for (const m of perFrame) {
    for (const [sid, s] of m) {
      const acc = seen.get(sid);
      if (!acc) continue;
      for (const o of s) acc.add(o);
    }
    let t = 0, c = 0;
    for (const [, acc] of seen) { t += acc.size; c++; }
    curve.push(c ? t / c : NaN);
  }

  // 后期斜率：只拟合后半段（前半段是"找齐 4 个"的饱和过程，不是流动）
  const half = Math.floor(curve.length / 2);
  const seg = curve.slice(half);
  const nn = seg.length;
  let sx = 0, sy = 0, sxx = 0, sxy = 0;
  for (let k = 0; k < nn; k++) {
    const x = k, y = seg[k];
    sx += x; sy += y; sxx += x * x; sxy += x * y;
  }
  const den = nn * sxx - sx * sx;
  const growthSlope = Math.abs(den) < 1e-12 ? NaN : (nn * sxy - sx * sy) / den;

  // (2) 键存活率：帧 0 就存在的 Si-O 键，到末帧还剩多少（副判据）
  //     必须用 raw（未经持续性过滤）—— 过滤只用于主判据的"新伙伴"计数，
  //     用在存活率上会把"瞬时离开 cutoff"也算成断键，把固体打成 50%。
  let lifetime = NaN;
  if (raw.length >= 2) {
    const first = raw[0], last = raw[raw.length - 1];
    let born = 0, alive = 0;
    for (const [sid, s] of first) {
      const l = last.get(sid);
      if (!l) continue;
      for (const o of s) { born++; if (l.has(o)) alive++; }
    }
    lifetime = born ? alive / born : NaN;
  }

  // (3) 配位数缺陷率（诊断用，同样用 raw）
  let defect = 0, cells = 0;
  for (const m of raw) {
    for (const [, s] of m) { cells++; if (s.size !== 4) defect++; }
  }
  const cnDefect = cells ? defect / cells : NaN;

  return { distinctPartners, growthSlope, curve, lifetime, cnDefect, nFrames: perFrame.length };
}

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
const S_SOLID = 0.003;     // <= 此值：邻居冻结
const S_LIQUID = 0.012;    // >  此值：显著流动

const slopeOf = (s) => s.growthSlope;
let state, melted, verdictText;
if (!(main.growthSlope > S_SOLID)) {
  state = 'solid';
  melted = false;
  verdictText = `固态/玻璃：partners 后期增长率 ${fmtSlope(main.growthSlope)}/帧（≤${S_SOLID}），邻居集合冻结；全程只见过 ${main.distinctPartners.toFixed(2)} 个不同 O`;
} else if (main.growthSlope <= S_LIQUID) {
  state = 'softening';
  melted = false;
  verdictText = `部分流动：partners 后期增长率 ${fmtSlope(main.growthSlope)}/帧（${S_SOLID}~${S_LIQUID}），高黏度网络液体/软化；共见过 ${main.distinctPartners.toFixed(2)} 个不同 O`;
} else {
  state = 'liquid';
  melted = true;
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
const stateOf = (s) => !(s.growthSlope > S_SOLID) ? 'solid' : s.growthSlope <= S_LIQUID ? 'softening' : 'liquid';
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
