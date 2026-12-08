// make_sio2.mjs -- 生成 beta-cristobalite SiO2 的 LAMMPS data 文件
//
// 为什么自己生成：
//   1. create_atoms random 会重叠 -> 爆炸
//   2. 只放 Si 没有 O -> 化学计量错
//   3. 外部数据文件不可信/可能失效
//
// beta-cristobalite（立方，Fd-3m，a = 7.16 Å）：
//   Si 在金刚石格子的 8 个位置（fcc + 1/4 偏移）
//   O  在每条 Si-Si 键上，但**不在中点**
//
// ⚠️ 修正史（见 AUDIT.md A6 / A15）：
//   v1: 手写 16 个 O 分数坐标，其中 8 个是错的
//       -> 初始结构只有 50% 的 Si 是 4 配位
//   v2: 从 Si-Si 键的**中点**算 O
//       -> 配位对了（100% 四配位），但 **Si-O-Si 键角 = 180.00° ± 0.00°**
//          这是物理错误：真实 beta-cristobalite 是 ~147°，
//          非晶 SiO2 的 Si-O-Si 分布中心也在 144~150°。
//          180° 是"完全伸展"的最刚性构型，导致
//          (a) 初始 PE 比末态高 2.7 eV/atom（高能亚稳态）
//          (b) 加热后体系往更致密的折叠构型弛豫 -> 密度反常升高
//          (c) 无软化机制 -> 严重过热、测不出熔点
//   v3: O 从中点沿 Si-Si 键的**垂直方向偏移** d_perp，
//       使 Si-O 键长和 Si-O-Si 键角同时命中目标值。
//       注意 a 仍保持真实的 7.16 Å —— 不是去改晶格常数凑角度。
//
// 几何关系（给定 a 与目标 Si-O 键长）：
//   Si-Si 距离  b = a * sqrt(3) / 4          (金刚石格子, a=7.16 -> 3.1004 Å)
//   O 偏离中点  p = sqrt(SiO^2 - (b/2)^2)    (SiO=1.61 -> 0.4348 Å)
//   Si-O-Si 角  θ = 2 * asin((b/2)/SiO)      (-> 148.67°)
// 所以角度不是输入，是 a 与 SiO 的**结果**；用 a=7.16 + SiO=1.61
// 恰好落在 beta-cristobalite 的实验区间内，不是拟合出来的。
//
// 用法: node make_sio2.mjs <n_cells> [variant] > sio2.data
//   n_cells=2 -> 2x2x2 晶胞 = 64 Si + 128 O = 192 原子
//   n_cells=3 -> 648 原子，n_cells=4 -> 1536 原子
//   variant = bent（默认，O 偏离中点，Si-O-Si ~148.7°）—— 势函数认可的基态
//           | midpoint（O 在 Si-Si 键中点，Si-O-Si 严格 180°）—— 仅作对照
//
//   为什么默认 bent：0 K 最小化裁决（AUDIT.md A15/A16，CI run #3）——
//     固定盒子下 midpoint 掉能严格 0.0000 eV（真驻点），
//     但一放开盒子就膨胀 19.2%，密度掉到 1.8242（真实 SiO2 是 2.2）；
//     bent 只膨胀 2.5%，密度 2.1212。
//     能量差 0.1360 eV/atom，比 SiO2 的熔化潜热（~0.10 eV/atom）还大。
//   -> 180° 是"体积撑出来的假极小值"，拿它当初始结构等于预装虚假应变能。

const NC = parseInt(process.argv[2] || '2', 10);
const VARIANT = (process.argv[3] || 'bent').toLowerCase();
if (VARIANT !== 'midpoint' && VARIANT !== 'bent') {
  console.error(`❌ variant 只能是 midpoint 或 bent，收到 "${VARIANT}"`);
  process.exit(1);
}
const A = 7.16;                       // 晶格常数 Å（beta-cristobalite 实验值）
const TARGET_SiO = 1.61;              // 目标 Si-O 键长 Å（实验 1.61）
const DPERP = VARIANT === 'bent'
  ? Math.sqrt(TARGET_SiO ** 2 - (A * Math.sqrt(3) / 8) ** 2)
  : 0;                                // midpoint 变体偏移为 0 -> 严格 180°
const L = A * NC;

// ---------- Si：金刚石格子的 8 个分数坐标 ----------
const SiFrac = [
  [0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0],
  [0.25, 0.25, 0.25], [0.25, 0.75, 0.75], [0.75, 0.25, 0.75], [0.75, 0.75, 0.25],
];

const si = [];
for (let i = 0; i < NC; i++)
  for (let j = 0; j < NC; j++)
    for (let k = 0; k < NC; k++)
      for (const [fx, fy, fz] of SiFrac)
        si.push({ x: (i + fx) * A, y: (j + fy) * A, z: (k + fz) * A });

const BOND = A * Math.sqrt(3) / 4;                        // Si-Si 3.1004 Å
// midpoint 变体下 DPERP=0，Si-O = BOND/2 = 1.5502，Si-O-Si = 180°
const THETA = DPERP > 0
  ? 2 * Math.asin((BOND / 2) / TARGET_SiO) * 180 / Math.PI
  : 180;

const mic = (dx, dy, dz) => {
  dx -= L * Math.round(dx / L);
  dy -= L * Math.round(dy / L);
  dz -= L * Math.round(dz / L);
  return [dx, dy, dz];
};
const dist = (p, q) => {
  const [dx, dy, dz] = mic(q.x - p.x, q.y - p.y, q.z - p.z);
  return Math.sqrt(dx * dx + dy * dy + dz * dz);
};
const wrap = (v) => ((v % L) + L) % L;

// ---------- 找全部 Si-Si 键 ----------
const TOL = 0.02;
const pairs = [];
for (let a = 0; a < si.length; a++) {
  for (let b = a + 1; b < si.length; b++) {
    let dx = si[b].x - si[a].x, dy = si[b].y - si[a].y, dz = si[b].z - si[a].z;
    if (dx > L / 2) dx -= L; if (dx < -L / 2) dx += L;
    if (dy > L / 2) dy -= L; if (dy < -L / 2) dy += L;
    if (dz > L / 2) dz -= L; if (dz < -L / 2) dz += L;
    const d = Math.sqrt(dx * dx + dy * dy + dz * dz);
    if (Math.abs(d - BOND) > TOL) continue;
    pairs.push({ a, b, dx, dy, dz, d });
  }
}

// ---------- O：Si-Si 键中点 + 垂直偏移 ----------
// 垂直方向有两个符号可选，用贪心"离已有 O 最远"来选，
// 避免两条相邻键的 O 撞在一起。
const seen = new Set();
const ox = [];
for (const p of pairs) {
  const s0 = si[p.a];
  const mx = s0.x + p.dx / 2, my = s0.y + p.dy / 2, mz = s0.z + p.dz / 2;
  const u = [p.dx / p.d, p.dy / p.d, p.dz / p.d];
  // 取一个与 u 不平行的参考轴，叉乘得到垂直方向
  const ax = Math.abs(u[0]) < 0.9 ? [1, 0, 0] : [0, 1, 0];
  let c = [
    u[1] * ax[2] - u[2] * ax[1],
    u[2] * ax[0] - u[0] * ax[2],
    u[0] * ax[1] - u[1] * ax[0],
  ];
  const cn = Math.hypot(c[0], c[1], c[2]);
  c = [c[0] / cn, c[1] / cn, c[2] / cn];

  let best = null, bestMin = -1;
  for (const sgn of [1, -1]) {
    const px = wrap(mx + c[0] * sgn * DPERP);
    const py = wrap(my + c[1] * sgn * DPERP);
    const pz = wrap(mz + c[2] * sgn * DPERP);
    let mind = Infinity;
    for (const o of ox) {
      const [ex, ey, ez] = mic(o.x - px, o.y - py, o.z - pz);
      mind = Math.min(mind, Math.sqrt(ex * ex + ey * ey + ez * ez));
    }
    if (mind > bestMin) { bestMin = mind; best = { x: px, y: py, z: pz }; }
  }
  const key = [best.x.toFixed(3), best.y.toFixed(3), best.z.toFixed(3)].join(',');
  if (seen.has(key)) continue;
  seen.add(key);
  ox.push(best);
}

// ---------- 自检（任一不过就 exit 1）----------
const CUT = 2.0;
const fail = (msg) => {
  console.error(`❌ ${msg}`);
  process.exit(1);
};

// 1) 化学计量
const ratio = ox.length / si.length;
if (Math.abs(ratio - 2) > 1e-6) fail(`化学计量 O/Si = ${ratio.toFixed(4)}，应为 2.000`);

// 2) 最小间距（Tersoff 在 <1.2 Å 会爆炸）
const minPair = (list) => {
  let m = Infinity;
  for (let i = 0; i < list.length; i++)
    for (let j = i + 1; j < list.length; j++)
      m = Math.min(m, dist(list[i], list[j]));
  return m;
};
const minOO = minPair(ox);
if (minOO < 1.2) fail(`最小 O-O 间距 ${minOO.toFixed(3)} Å < 1.2 Å`);

// 3) 配位：每个 Si 恰好 4 个 O，每个 O 恰好 2 个 Si
const hist = (arr) => {
  const h = {};
  for (const v of arr) h[v] = (h[v] || 0) + 1;
  return h;
};
const siCN = si.map((s) => ox.filter((o) => dist(s, o) < CUT).length);
const oCN = ox.map((o) => si.filter((s) => dist(o, s) < CUT).length);
const siH = hist(siCN), oH = hist(oCN);
if (siCN.some((c) => c !== 4)) fail(`Si 配位不全是 4：${JSON.stringify(siH)}`);
if (oCN.some((c) => c !== 2)) fail(`O 配位不全是 2：${JSON.stringify(oH)}`);

// 4) Si-O-Si 键角必须落在物理区间（这一条 v2 没有，正是漏掉 180° 的原因）
//    midpoint 变体是**故意**的 180°（教科书理想结构），单独放行并标注；
//    bent 变体必须落在 beta-cristobalite 的实验区间。
const angle = (a, b, c) => {
  const [ux, uy, uz] = mic(a.x - b.x, a.y - b.y, a.z - b.z);
  const [vx, vy, vz] = mic(c.x - b.x, c.y - b.y, c.z - b.z);
  const cs = (ux * vx + uy * vy + uz * vz) / (Math.hypot(ux, uy, uz) * Math.hypot(vx, vy, vz));
  return Math.acos(Math.max(-1, Math.min(1, cs))) * 180 / Math.PI;
};
const siOSi = [];
for (const o of ox) {
  const nb = si.filter((s) => dist(o, s) < CUT);
  if (nb.length === 2) siOSi.push(angle(nb[0], o, nb[1]));
}
const mean = (a) => a.reduce((x, y) => x + y, 0) / a.length;
const sd = (a) => { const m = mean(a); return Math.sqrt(mean(a.map((v) => (v - m) ** 2))); };
const thMean = mean(siOSi);
if (VARIANT === 'bent') {
  if (thMean < 140 || thMean > 156) fail(`Si-O-Si 平均键角 ${thMean.toFixed(2)}°，应在 140~156°`);
  if (sd(siOSi) > 2.0) fail(`Si-O-Si 键角标准差 ${sd(siOSi).toFixed(2)}° 过大`);
} else {
  if (Math.abs(thMean - 180) > 0.01) fail(`midpoint 变体的 Si-O-Si 应为 180°，实测 ${thMean.toFixed(2)}°`);
}

// 5) 键长
const bonds = [];
for (const s of si) for (const o of ox) { const d = dist(s, o); if (d < CUT) bonds.push(d); }
const blMean = mean(bonds);
const blTarget = VARIANT === 'bent' ? TARGET_SiO : BOND / 2;
if (Math.abs(blMean - blTarget) > 0.02) fail(`Si-O 平均键长 ${blMean.toFixed(4)} Å，应接近 ${blTarget.toFixed(4)}`);

// ---------- 输出 LAMMPS data ----------
const nAtom = si.length + ox.length;
const mass = (si.length * 28.0855 + ox.length * 15.9994) * 1.66054;
const density = mass / (L * L * L);

let out = '';
out += `beta-cristobalite SiO2 (${VARIANT} variant)\n\n`;
out += `${nAtom} atoms\n2 atom types\n\n`;
out += `0.0 ${L.toFixed(6)} xlo xhi\n`;
out += `0.0 ${L.toFixed(6)} ylo yhi\n`;
out += `0.0 ${L.toFixed(6)} zlo zhi\n\n`;
out += 'Masses\n\n1 28.0855  # Si\n2 15.9994  # O\n\n';
out += 'Atoms # atomic\n\n';
let id = 0;
for (const s of si) out += `${++id} 1 ${s.x.toFixed(6)} ${s.y.toFixed(6)} ${s.z.toFixed(6)}\n`;
for (const o of ox) out += `${++id} 2 ${o.x.toFixed(6)} ${o.y.toFixed(6)} ${o.z.toFixed(6)}\n`;
process.stdout.write(out);

// ---------- 摘要到 stderr（不污染重定向的 data 文件）----------
console.error(`# n_cells=${NC}  a=${A}  L=${L.toFixed(3)} Å`);
console.error(`# 原子 ${nAtom} (${si.length} Si + ${ox.length} O)  O/Si=${ratio.toFixed(3)}`);
console.error(`# Si-Si ${BOND.toFixed(4)} Å  O 偏离中点 ${DPERP.toFixed(4)} Å`);
console.error(`# Si-O ${blMean.toFixed(4)} Å   Si-O-Si ${thMean.toFixed(2)}° ± ${sd(siOSi).toFixed(2)}°`);
console.error(`# O-Si-O ${mean((() => { const a = []; for (const s of si) { const nb = ox.filter((o) => dist(s, o) < CUT); for (let i = 0; i < nb.length; i++) for (let j = i + 1; j < nb.length; j++) a.push(angle(nb[i], s, nb[j])); } return a; })()).toFixed(2)}°`);
console.error(`# 配位 Si ${JSON.stringify(siH)}  O ${JSON.stringify(oH)}`);
console.error(`# min O-O ${minOO.toFixed(3)} Å   密度 ${density.toFixed(4)} g/cm³`);
