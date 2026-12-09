// ============================================================================
// 键拓扑判据（共享模块）
// ============================================================================
// 从 meltpoint_point.mjs 抽出，供 analyze_md.mjs / verify_md.mjs 复用。
//
// 为什么这个判据要共享而不是各写一份：
//   "体系熔没熔"是整条下游的地基。如果熔点扫描用一个判据、
//   玻璃制备流程用另一个（旧版是 MSD），就会出现
//   "扫描说 5100 K 才熔，制备在 3500 K 就当它是液体了" 这种自相矛盾。
//   共享同一份代码是唯一能保证口径一致的做法。
//
// 判据的完整论证（为什么用后期增长率、为什么要持续性过滤、
// cutoff 为什么取 2.2）见 meltpoint_point.mjs 顶部注释。

import { readFileSync } from "node:fs";

// 模块内自带的错误类型：调用方可以 catch 后自己决定怎么报告。
export class TopologyError extends Error {}

// ============================================================================
// dump 解析
// ============================================================================
export function parseDump(path) {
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
      throw new TopologyError(`traj.dump 的 ATOMS 行缺少坐标列（实际列：${header.join(',')}；需要 x/y/z 或 xu/yu/zu 或 xs/ys/zs）`);
    }
    if (col.id === undefined || col.type === undefined) {
      throw new TopologyError(`traj.dump 的 ATOMS 行缺少 id/type 列（实际列：${header.join(',')}）`);
    }

    const Lx = bx[1] - bx[0], Ly = by[1] - by[0], Lz = bz[1] - bz[0];
    const atoms = new Array(n);
    for (let k = 0; k < n; k++) {
      const line = lines[j + 1 + k];
      if (line === undefined) throw new TopologyError(`traj.dump 被截断：帧声明 ${n} 个原子，但只读到 ${k} 行`);
      const p = line.trim().split(/\s+/);
      if (p.length < header.length) throw new TopologyError(`traj.dump 第 ${j + 1 + k + 1} 行列数不足（${p.length} < ${header.length}）`);
      const gx = +p[col[cx.key]], gy = +p[col[cy.key]], gz = +p[col[cz.key]];
      if (!Number.isFinite(gx) || !Number.isFinite(gy) || !Number.isFinite(gz)) {
        throw new TopologyError(`traj.dump 第 ${j + 1 + k + 1} 行坐标不是数字`);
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
export function neighborSets(frame, cutoff) {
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
// 拓扑统计：持续性过滤 + 后期斜率
// ============================================================================
export function topologyStats(frames, cutoff) {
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
// 高层封装：给定 dump 文件路径，返回判定结果
// ============================================================================
export const THRESHOLDS = { solidMaxSlope: 0.003, liquidMinSlope: 0.012 };

export function stateFromSlope(slope) {
  if (!(slope > THRESHOLDS.solidMaxSlope)) return "solid";
  if (slope <= THRESHOLDS.liquidMinSlope) return "softening";
  return "liquid";
}

export function judgeMeltFromDump(dumpPath, opts = {}) {
  const cutMain = opts.cutoff ?? 2.2;
  const cuts = opts.cuts ?? [cutMain];
  const frames = parseDump(dumpPath);
  if (frames.length < 3) {
    throw new TopologyError(`traj dump 只有 ${frames.length} 帧，不够算拓扑（至少 3 帧）`);
  }
  const scan = {};
  for (const c of cuts) scan[c] = topologyStats(frames, c);
  const main = scan[cutMain];
  const state = stateFromSlope(main.growthSlope);
  return {
    state,
    melted: state === "liquid",
    growthSlope: main.growthSlope,
    distinctPartners: main.distinctPartners,
    bondSurvival: main.lifetime,
    cnDefect: main.cnDefect,
    nFrames: main.nFrames,
    cutoffMain: cutMain,
    thresholds: THRESHOLDS,
    cutoffScan: Object.fromEntries(cuts.map(c => [c, {
      slope: scan[c].growthSlope,
      state: stateFromSlope(scan[c].growthSlope),
      partners: scan[c].distinctPartners,
    }])),
    cutoffSensitive: new Set(cuts.map(c => stateFromSlope(scan[c].growthSlope))).size > 1,
  };
}
