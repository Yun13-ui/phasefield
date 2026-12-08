// analyze_md.mjs -- Si-O 玻璃结构分析（修正版）
//
// 相比旧版的改动（见 AUDIT.md）：
//   A1: rdf.dat 是 N 个时间窗 × 300 bin，必须按窗切块、逐 bin 时间平均，
//       并报告块间标准差。旧版把 51 个窗拼成一条序列找峰 —— 方法错误。
//   A3: 配位数预期值不再硬编码，从实际原子数与 cutoff 算。
//   A5: rdf/coordination 解不出来时显式 fail，不再静默通过。
//   NEW: 直接从 final.data 算键长/键角/配位数分布，比只看 RDF 峰强得多。
import { readFileSync, writeFileSync, existsSync } from 'node:fs';

const out = { rdf: null, coordination: null, bonds: null, angles: null, verdict: [] };
const fail = (msg) => { out.verdict.push('❌ ' + msg); };

// ============================================================
// 1. 读 LAMMPS data 文件（final.data）
// ============================================================
function readData(path) {
  if (!existsSync(path)) return null;
  const lines = readFileSync(path, 'utf8').split('\n');
  let nAtoms = 0, box = null, atomStart = -1;
  for (let i = 0; i < lines.length; i++) {
    const l = lines[i];
    const m = l.match(/^\s*(\d+)\s+atoms\s*$/);
    if (m) nAtoms = +m[1];
    if (/xlo xhi/.test(l)) {
      const p = l.trim().split(/\s+/);
      box = { xlo: +p[0], xhi: +p[1] };
    }
    if (/^Atoms\b/.test(l)) { atomStart = i + 1; break; }
  }
  if (atomStart < 0 || !box) return null;
  const atoms = [];
  for (let i = atomStart; i < lines.length; i++) {
    const p = lines[i].trim().split(/\s+/);
    if (p.length < 5) continue;
    const id = +p[0], type = +p[1], x = +p[2], y = +p[3], z = +p[4];
    if (![id, type, x, y, z].every(Number.isFinite)) continue;
    atoms.push({ id, type, x, y, z });
  }
  return { atoms, box, L: box.xhi - box.xlo };
}

// ============================================================
// 2. RDF：按时间窗切块 + 逐 bin 平均
// ============================================================
function analyzeRDF(path, nBinsExpected = 300) {
  if (!existsSync(path)) return null;
  const lines = readFileSync(path, 'utf8').split('\n');

  // 数据行 = 以数字开头、字段数 >= 10
  const raw = [];
  for (const l of lines) {
    if (/^\s*#/.test(l)) continue;
    const p = l.trim().split(/\s+/);
    if (p.length < 10) continue;
    const n = p.map(Number);
    if (n.some(x => !Number.isFinite(x))) continue;
    raw.push(n);
  }
  if (raw.length < nBinsExpected * 2) return null;

  // 按 bin 号归零切窗（bin 从 1 开始，到 nBinsExpected 后回 1）
  const windows = [];
  let cur = [];
  for (const row of raw) {
    cur.push(row);
    if (row[0] === nBinsExpected) { windows.push(cur); cur = []; }
  }
  if (cur.length) windows.push(cur);
  if (windows.length < 2) return null;

  // 每个窗的 bin 数必须一致
  const nBins = Math.min(...windows.map(w => w.length));
  const nWin = windows.length;

  // 逐 bin 时间平均 + 标准差
  const r = [], mean = [], sd = [];
  const siSi = [];                            // x[2] = c_rdf[1] = g(Si-Si)，实测确认
  for (let b = 0; b < nBins; b++) {
    const vals = windows.map(w => w[b][4]);   // x[4] = c_rdf[2] = g(Si-O)，实测确认
    const m = vals.reduce((s, v) => s + v, 0) / nWin;
    const varr = vals.reduce((s, v) => s + (v - m) ** 2, 0) / Math.max(1, nWin - 1);
    r.push(windows[0][b][1]);
    mean.push(m);
    sd.push(Math.sqrt(varr));
    siSi.push(windows.reduce((s, w) => s + w[b][2], 0) / nWin);
  }

  // 在平均曲线上找 Si-O 第一峰（r < 3.0）
  let peak = -1, peakG = -1;
  for (let i = 1; i < mean.length - 1; i++) {
    if (r[i] < 3.0 && mean[i] > mean[i - 1] && mean[i] > mean[i + 1] && mean[i] > peakG) {
      peakG = mean[i]; peak = i;
    }
  }
  if (peak < 0) return null;

  // ---- Si-Si 壳层间隙：第一峰之后的极小值（判晶体 vs 玻璃）----
  // 晶体壳层之间 g(r) 严格回落到 0；玻璃里壳层之间始终有原子。
  let siPeak = -1, siPeakG = -1;
  for (let i = 1; i < siSi.length - 1; i++) {
    if (r[i] > 2.0 && r[i] < 4.0 && siSi[i] > siSi[i - 1] && siSi[i] > siSi[i + 1] && siSi[i] > siPeakG) {
      siPeakG = siSi[i]; siPeak = i;
    }
  }
  let siSiShellGap = null;
  if (siPeak > 0) {
    // 峰后到 r=4.0 之间找最小
    let vi = -1, vv = Infinity;
    for (let i = siPeak + 1; i < siSi.length && r[i] <= 4.0; i++) {
      if (siSi[i] < vv) { vv = siSi[i]; vi = i; }
    }
    if (vi > 0) {
      siSiShellGap = {
        peakR: +r[siPeak].toFixed(2),
        peakG: +siPeakG.toFixed(2),
        minR: +r[vi].toFixed(2),
        gMin: +vv.toFixed(3),
        ratio: vv > 1e-9 ? +(siPeakG / vv).toFixed(1) : null,
      };
    }
  }

  return {
    nWindows: nWin,
    nBins,
    firstPeakR: +r[peak].toFixed(3),
    firstPeakG: +peakG.toFixed(2),
    peakGStd: +sd[peak].toFixed(3),          // 块间涨落 = 统计不确定度
    relUncertainty: +(sd[peak] / peakG * 100).toFixed(1),  // %
    literature: 1.62,
    siSiShellGap,
    _curve: { r, mean, sd },
  };
}

// ============================================================
// 3. 键长 / 配位数 / 键角（从 final.data 直接算）
// ============================================================
function analyzeStructure(data, cutoff = 2.0) {
  const { atoms, L } = data;
  const si = atoms.filter(a => a.type === 1);
  const ox = atoms.filter(a => a.type === 2);
  if (!si.length || !ox.length) return null;

  // ⚠️ A9: 键角必须用**最小镜像位移向量**，不能用原始坐标差。
  // 旧版 neighborsOf 用 mic 判距离（正确），但算键角时又拿回 a.x - s.x
  // 原始差值 —— 盒子边界上的 Si 会把跨边界的 O 当成相距十几埃，
  // 于是键角全乱（实测 97.91° 而理想 109.47°，就是这个 bug 造成的）。
  const micVec = (dx, dy, dz) => {
    if (dx > L / 2) dx -= L; else if (dx < -L / 2) dx += L;
    if (dy > L / 2) dy -= L; else if (dy < -L / 2) dy += L;
    if (dz > L / 2) dz -= L; else if (dz < -L / 2) dz += L;
    return [dx, dy, dz];
  };
  const mic = (dx, dy, dz) => {
    const [x, y, z] = micVec(dx, dy, dz);
    return Math.sqrt(x * x + y * y + z * z);
  };

  // 用格点加速（O 数量最多几千，暴力 O(N²) 也可以，但分箱更稳）
  const bins = new Map();
  const cell = cutoff;
  const nb = Math.max(1, Math.floor(L / cell));
  const key = (i, j, k) => `${i},${j},${k}`;
  for (const a of ox) {
    const i = Math.floor(a.x / cell) % nb, j = Math.floor(a.y / cell) % nb, k = Math.floor(a.z / cell) % nb;
    const kk = key(i, j, k);
    if (!bins.has(kk)) bins.set(kk, []);
    bins.get(kk).push(a);
  }
  const neighborsOf = (a) => {
    const i0 = Math.floor(a.x / cell), j0 = Math.floor(a.y / cell), k0 = Math.floor(a.z / cell);
    const found = [];
    for (let di = -1; di <= 1; di++) for (let dj = -1; dj <= 1; dj++) for (let dk = -1; dk <= 1; dk++) {
      const kk = key(((i0 + di) % nb + nb) % nb, ((j0 + dj) % nb + nb) % nb, ((k0 + dk) % nb + nb) % nb);
      for (const b of bins.get(kk) || []) {
        const [mx, my, mz] = micVec(b.x - a.x, b.y - a.y, b.z - a.z);
        const d = Math.sqrt(mx * mx + my * my + mz * mz);
        if (d < cutoff && d > 0.1) found.push({ atom: b, d, dx: mx, dy: my, dz: mz });
      }
    }
    return found;
  };

  // Si 的 O 配位数 + 键长
  const siCN = [], bondLens = [];
  const siNeigh = new Map();
  for (const s of si) {
    const nb2 = neighborsOf(s);
    siCN.push(nb2.length);
    siNeigh.set(s.id, nb2);
    for (const n of nb2) bondLens.push(n.d);
  }
  // O 的 Si 配位数
  const oCN = [];
  for (const o of ox) {
    // 反向：数 O 周围 cutoff 内的 Si（O 比 Si 多，用 Si 分箱）
    let c = 0;
    for (const s of si) {
      if (mic(s.x - o.x, s.y - o.y, s.z - o.z) < cutoff) c++;
    }
    oCN.push(c);
  }

  const hist = (arr, max = 8) => {
    const h = new Array(max + 1).fill(0);
    for (const v of arr) h[Math.min(v, max)]++;
    return h;
  };

  // O-Si-O 键角（每个 Si 的 4 个 O 两两之间）
  // A9: 用 neighborsOf 已经算好的最小镜像位移向量，不要重算原始坐标差
  const anglesOSiO = [];
  for (const s of si) {
    const n = siNeigh.get(s.id) || [];
    if (n.length < 2) continue;
    for (let i = 0; i < n.length; i++)
      for (let j = i + 1; j < n.length; j++) {
        const u = n[i], v = n[j];
        const na = u.d, nbv = v.d;
        if (na < 1e-6 || nbv < 1e-6) continue;
        let cos = (u.dx * v.dx + u.dy * v.dy + u.dz * v.dz) / (na * nbv);
        cos = Math.max(-1, Math.min(1, cos));
        anglesOSiO.push(Math.acos(cos) * 180 / Math.PI);
      }
  }

  const avg = (a) => a.length ? a.reduce((s, v) => s + v, 0) / a.length : NaN;
  const sdOf = (a) => {
    if (a.length < 2) return NaN;
    const m = avg(a);
    return Math.sqrt(a.reduce((s, v) => s + (v - m) ** 2, 0) / (a.length - 1));
  };

  return {
    nSi: si.length, nO: ox.length,
    cutoff,
    siCNMean: +avg(siCN).toFixed(3),
    siCNHist: hist(siCN, 6),
    oCNMean: +avg(oCN).toFixed(3),
    oCNHist: hist(oCN, 6),
    bondLenMean: +avg(bondLens).toFixed(4),
    bondLenSd: +sdOf(bondLens).toFixed(4),
    bondLenLit: 1.62,
    angleMean: +avg(anglesOSiO).toFixed(2),
    angleSd: +sdOf(anglesOSiO).toFixed(2),
    angleLit: 109.5,           // 理想四面体
    nBonds: bondLens.length,
    nAngles: anglesOSiO.length,
  };
}

// ============================================================
// 3b. MSD -> 扩散系数 D（判"到底熔没熔"）
//
// 为什么必须有这一步：
//   旧版（run #6~#9）只看能量和密度，没有任何"熔化了没有"的客观判据。
//   一个只是振幅变大的固体和一个真液体，在能量/密度上几乎无法区分。
//   MSD 是唯一能区分的量：固体 MSD 饱和（D≈0），液体 MSD ∝ t（D>0）。
//
//   判据用 Einstein 关系：MSD(t) = 6·D·t + offset（3 维）
//   取 MSD 曲线后 50% 的线性区做最小二乘拟合，斜率 = 6D。
//
//   单位：LAMMPS metal 下 MSD 是 Å²，时间步是 fs。
//         D 换成常用单位 10^-9 m²/s：1 Å²/fs = 1e-20 m² / 1e-15 s = 1e-5 m²/s = 1e4 × 1e-9 m²/s
//         所以 D[1e-9 m²/s] = D[Å²/fs] × 1e4
// ============================================================
function analyzeMSD(path) {
  if (!existsSync(path)) return null;
  const lines = readFileSync(path, 'utf8').split('\n');
  const pts = [];
  for (const l of lines) {
    if (/^\s*#/.test(l)) continue;
    const p = l.trim().split(/\s+/);
    if (p.length < 2) continue;
    const t = +p[0], m = +p[1];
    if (Number.isFinite(t) && Number.isFinite(m)) pts.push([t, m]);
  }
  if (pts.length < 10) return null;

  // 后 50% 做线性拟合（前段是弹道区，MSD ∝ t²，不能用来算 D）
  const i0 = Math.floor(pts.length * 0.5);
  const seg = pts.slice(i0);
  const n = seg.length;
  const sx = seg.reduce((s, q) => s + q[0], 0);
  const sy = seg.reduce((s, q) => s + q[1], 0);
  const sxx = seg.reduce((s, q) => s + q[0] * q[0], 0);
  const sxy = seg.reduce((s, q) => s + q[0] * q[1], 0);
  const den = n * sxx - sx * sx;
  if (Math.abs(den) < 1e-12) return null;
  const slope = (n * sxy - sx * sy) / den;     // Å²/fs

  // 拟合质量 R²
  const ybar = sy / n;
  const ssTot = seg.reduce((s, q) => s + (q[1] - ybar) ** 2, 0);
  const ssRes = seg.reduce((s, q) => s + (q[1] - (slope * q[0] + (sy - slope * sx) / n)) ** 2, 0);
  const r2 = ssTot > 1e-12 ? 1 - ssRes / ssTot : 1;

  const tStart = pts[0][0], tEnd = pts[pts.length - 1][0];
  const msdEnd = pts[pts.length - 1][1];
  const dAngFemt = slope / 6;                  // Å²/fs
  const dSi = dAngFemt * 1e4;                  // 1e-9 m²/s

  return {
    nPoints: n,
    timeSpanPs: +((tEnd - tStart) / 1000).toFixed(1),
    msdEnd: +msdEnd.toFixed(2),                // Å²
    slope: +slope.toExponential(3),            // Å²/fs
    fitR2: +r2.toFixed(4),
    D_angfs: +dAngFemt.toExponential(3),
    D_1e9m2s: +dSi.toExponential(3),
    // 参考文献：液态 SiO2 在 2000~2500 K 附近 D ≈ 1e-9 ~ 1e-8 m²/s 量级；
    // 固态（玻璃/晶体）D < 1e-12 m²/s，在本模拟的时间尺度上表现为 0。
    // 所以判据只需要"能不能分辨出 D 明显 > 0"，不追求绝对精度。
  };
}

// ============================================================
// 主流程
// ============================================================
const rdf = analyzeRDF('rdf.dat');
if (!rdf) {
  fail('RDF 解析失败（文件缺失、窗数不足或找不到峰）—— 旧版在这里会静默通过');
} else {
  out.rdf = rdf;
  delete out.rdf._curve;
  const dev = Math.abs(rdf.firstPeakR - 1.62) / 1.62;
  out.rdf.deviationPct = +(dev * 100).toFixed(1);
  if (dev < 0.05) {
    out.verdict.push(`✅ RDF: Si-O 第一峰 ${rdf.firstPeakR} Å vs 文献 1.62 Å（${(dev * 100).toFixed(1)}%），` +
                     `${rdf.nWindows} 窗平均，块间涨落 ${rdf.relUncertainty}%`);
  } else {
    fail(`RDF: Si-O 第一峰 ${rdf.firstPeakR} Å 偏离文献 1.62 Å 达 ${(dev * 100).toFixed(1)}%`);
  }
}

// ---- MSD：判"到底熔没熔" ----
const msd = analyzeMSD('msd.dat');
if (!msd) {
  fail('MSD 解析失败（msd.dat 缺失或点数不足）—— 无法证明体系真的熔化过');
} else {
  out.msd = msd;
  // 判据：D 明显大于 0 = 液体。用 msdEnd 与时间跨度一起看，避免拟合噪声误判。
  // 阈值依据：玻璃态 D < 1e-12 m²/s = 1e-16 Å²/fs，10 ps 内 MSD < 0.001 Å²，
  // 远低于数值噪声；液体 D ~ 1e-9 m²/s = 1e-13 Å²/fs，10 ps 内 MSD ~ 6 Å²。
  // 取 0.5 Å² 作为分界，两边各差 3 个数量级以上。
  if (msd.msdEnd > 5.0 && msd.D_1e9m2s > 0.01) {
    out.verdict.push(`✅ 熔化判据: ${msd.timeSpanPs} ps 内 MSD 达 ${msd.msdEnd} Å²，` +
                     `D = ${msd.D_1e9m2s}×10⁻⁹ m²/s（R²=${msd.fitR2}）→ 确认是液体`);
  } else if (msd.msdEnd > 0.5) {
    out.verdict.push(`⚠️ 熔化判据: MSD 仅 ${msd.msdEnd} Å²，D = ${msd.D_1e9m2s}×10⁻⁹ m²/s，` +
                     `扩散偏慢 —— 可能温度不够或时间太短`);
  } else {
    fail(`熔化判据: MSD 只有 ${msd.msdEnd} Å²（D=${msd.D_1e9m2s}×10⁻⁹ m²/s），` +
         `体系根本没熔化，后续玻璃结构无意义`);
  }
}

const data = readData('final.data');
if (!data) {
  fail('读不到 final.data');
} else {
  const st = analyzeStructure(data, 2.0);
  if (!st) {
    fail('结构分析失败（缺 Si 或 O）');
  } else {
    out.bonds = {
      mean: st.bondLenMean, sd: st.bondLenSd, literature: st.bondLenLit,
      count: st.nBonds,
    };
    out.coordination = {
      siMean: st.siCNMean, siHist: st.siCNHist,
      oMean: st.oCNMean, oHist: st.oCNHist,
      nSi: st.nSi, nO: st.nO, cutoff: st.cutoff,
    };
    out.angles = {
      oSiOmean: st.angleMean, oSiOstd: st.angleSd, literature: st.angleLit,
      count: st.nAngles,
    };

    // ---- 壳层间隙 g_min：区分晶体与玻璃（网络层面，不是局部配位层面）----
    //
    // 为什么用这个而不是 Steinhardt q4：
    //   实测 q4 对 SiO2 没有区分力 —— 晶体 0.5091±0.0018，非晶 0.5106±0.0624，
    //   均值几乎一样。原因是 SiO4 四面体在晶体和玻璃里局部都是近完美四面体，
    //   差别在**网络连通性**（环分布、中程有序），不在局域键方向。
    //   （q4 实现本身是对的：晶体 0.5091 与金刚石理论值 0.509 精确吻合。）
    //
    // 正确判据：Si-Si 偏 RDF 在**第一壳层与第二壳层之间**的极小值。
    //   晶体：壳层之间 g(r) 严格回落到 0.00
    //   非晶：壳层之间始终有原子，g(r) 从不低于 0.3
    // 实测（本数据）：
    //   run #10 完美晶体：峰 r=3.15 g=13.07，谷 g=0.00（区间 3.35~3.99 全 0）
    //   run #9  真实非晶：峰 r=3.18 g=6.11，谷 g=0.30 @ r=3.53
    const shell = rdf && rdf.siSiShellGap;
    if (shell) {
      out.shellGap = shell;
      if (shell.gMin < 0.10) {
        fail(`壳层间隙 g_min = ${shell.gMin}（@ r=${shell.minR} Å）—— Si-Si 壳层之间严格回落到 0，` +
             `这是**晶体**特征。玻璃里壳层之间始终有原子（g_min > 0.2）。`);
      } else if (shell.gMin < 0.20) {
        out.verdict.push(`⚠️ 壳层间隙 g_min = ${shell.gMin} @ r=${shell.minR} Å，介于晶体(0)与玻璃(~0.3)之间`);
      } else {
        out.verdict.push(`✅ 壳层间隙 g_min = ${shell.gMin} @ r=${shell.minR} Å —— ` +
                         `壳层之间未回零，中程有序被破坏，是非晶态`);
      }
    } else {
      fail('算不出 Si-Si 壳层间隙（RDF 缺 Si-Si 列或区间内没有峰）');
    }

    // 键长判据
    const bdev = Math.abs(st.bondLenMean - 1.62) / 1.62;
    if (bdev < 0.05) out.verdict.push(`✅ 键长: Si-O 平均 ${st.bondLenMean} Å（±${st.bondLenSd}）vs 文献 1.62 Å，偏差 ${(bdev * 100).toFixed(1)}%`);
    else fail(`键长: Si-O 平均 ${st.bondLenMean} Å 偏离 1.62 Å 达 ${(bdev * 100).toFixed(1)}%`);

    // Si 配位数：玻璃里应该几乎全是 4
    const frac4 = st.siCNHist[4] / st.nSi;
    if (frac4 > 0.90) out.verdict.push(`✅ Si 配位: ${(frac4 * 100).toFixed(1)}% 的 Si 是 4 配位（玻璃态应 > 90%）`);
    else if (frac4 > 0.70) out.verdict.push(`⚠️ Si 配位: 只有 ${(frac4 * 100).toFixed(1)}% 的 Si 是 4 配位（目标 > 90%）`);
    else fail(`Si 配位: 仅 ${(frac4 * 100).toFixed(1)}% 的 Si 是 4 配位，结构不像 SiO₂ 玻璃`);

    // O 配位数：玻璃里应该几乎全是 2（桥氧）
    const frac2 = st.oCNHist[2] / st.nO;
    if (frac2 > 0.90) out.verdict.push(`✅ O 配位: ${(frac2 * 100).toFixed(1)}% 的 O 是 2 配位（桥氧）`);
    else if (frac2 > 0.70) out.verdict.push(`⚠️ O 配位: 只有 ${(frac2 * 100).toFixed(1)}% 的 O 是 2 配位（有非桥氧缺陷）`);
    else fail(`O 配位: 仅 ${(frac2 * 100).toFixed(1)}% 的 O 是 2 配位`);

    // 键角
    const adev = Math.abs(st.angleMean - 109.5);
    if (adev < 5) out.verdict.push(`✅ O-Si-O 键角 ${st.angleMean}°（±${st.angleSd}）接近理想四面体 109.5°`);
    else if (adev < 12) out.verdict.push(`⚠️ O-Si-O 键角 ${st.angleMean}° 偏离理想四面体 109.5° 达 ${adev.toFixed(1)}°`);
    else fail(`O-Si-O 键角 ${st.angleMean}° 严重偏离四面体`);
  }
}

// 从 log 提 RESULT_ 行
if (existsSync('md.log')) {
  const log = readFileSync('md.log', 'utf8');
  const am = log.match(/RESULT_ATOMS nSi=(\d+) nO=(\d+)/);
  if (am) out.atoms = { nSi: +am[1], nO: +am[2], ratio: +(am[2] / am[1]).toFixed(3) };
  const dm = log.match(/RESULT_DENSITY rho=([\d.]+)/);
  if (dm) out.density = +dm[1];
  const em = log.match(/RESULT_ENERGY pe_per_atom=(-?[\d.]+)/);
  if (em) out.pePerAtom = +em[1];
  const pm = log.match(/RESULT_PRESSURE p=(-?[\d.eE+]+)/);
  if (pm) out.pressureBar = +pm[1];
}

console.log('=== Si-O 玻璃结构分析 ===');
console.log(JSON.stringify(out, null, 2));
writeFileSync('analysis.json', JSON.stringify(out, null, 2));

const hardFail = out.verdict.filter(v => v.startsWith('❌'));
if (hardFail.length) {
  console.log('');
  console.log('❌ 失败项:');
  for (const v of hardFail) console.log('   ' + v);
  process.exit(1);
}
console.log('');
console.log(`✅ 结构分析通过（${out.verdict.length} 项判据）`);
