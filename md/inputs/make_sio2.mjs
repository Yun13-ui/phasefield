// make_sio2.mjs -- 生成 beta-cristobalite SiO2 的 LAMMPS data 文件
//
// 为什么自己生成：
//   1. create_atoms random 会重叠 -> 爆炸
//   2. 只放 Si 没有 O -> 化学计量错
//   3. 外部数据文件不可信/可能失效
//
// beta-cristobalite（立方，Fd-3m，a = 7.16 Å）：
//   Si 在金刚石格子的 8 个位置（fcc + 1/4 偏移）
//   O  在每条 Si-Si 键的**中点**
//
// ⚠️ 关键修正（见 AUDIT.md A6）：
//   旧版手写了 16 个 O 的分数坐标，其中 8 个是错的 ——
//   导致初始结构里只有 50% 的 Si 是 4 配位（应该是 100%）。
//   现在改为**从 Si-Si 键的中点计算 O 位置**，不再手写。
//
// 用法: node make_sio2.mjs <n_cells> > sio2.data
//   n_cells=2 -> 2x2x2 晶胞 = 64 Si + 128 O = 192 原子
//   n_cells=3 -> 648 原子，n_cells=4 -> 1536 原子

const NC = parseInt(process.argv[2] || '2', 10);
const A = 7.16;                    // 晶格常数 Å
const L = A * NC;

// ---------- Si：金刚石格子的 8 个分数坐标 ----------
// fcc 的 4 个 + 偏移 (1/4,1/4,1/4) 的 4 个
const SiFrac = [
  [0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0],
  [0.25, 0.25, 0.25], [0.25, 0.75, 0.75], [0.75, 0.25, 0.75], [0.75, 0.75, 0.25],
];

// ---------- 生成全部 Si ----------
const si = [];
for (let i = 0; i < NC; i++)
  for (let j = 0; j < NC; j++)
    for (let k = 0; k < NC; k++)
      for (const [fx, fy, fz] of SiFrac)
        si.push({ x: (i + fx) * A, y: (j + fy) * A, z: (k + fz) * A });

// ---------- O：Si-Si 键的中点（用最小镜像，自动去重）----------
const BOND = A * Math.sqrt(3) / 4;   // 理想 Si-Si 距离 = 3.100 Å
const TOL = 0.02;
const seen = new Set();
const ox = [];
for (let a = 0; a < si.length; a++) {
  for (let b = a + 1; b < si.length; b++) {
    let dx = si[b].x - si[a].x, dy = si[b].y - si[a].y, dz = si[b].z - si[a].z;
    // 最小镜像
    if (dx > L / 2) dx -= L; if (dx < -L / 2) dx += L;
    if (dy > L / 2) dy -= L; if (dy < -L / 2) dy += L;
    if (dz > L / 2) dz -= L; if (dz < -L / 2) dz += L;
    const d = Math.sqrt(dx * dx + dy * dy + dz * dz);
    if (Math.abs(d - BOND) > TOL) continue;
    // 中点（折回盒子）
    let mx = (si[a].x + dx / 2 + L) % L;
    let my = (si[a].y + dy / 2 + L) % L;
    let mz = (si[a].z + dz / 2 + L) % L;
    const key = [mx.toFixed(3), my.toFixed(3), mz.toFixed(3)].join(',');
    if (seen.has(key)) continue;
    seen.add(key);
    ox.push({ x: mx, y: my, z: mz });
  }
}

// ---------- 组装 ----------
const atoms = [
  ...si.map(a => ({ t: 1, ...a })),
  ...ox.map(a => ({ t: 2, ...a })),
];
const nSi = si.length, nO = ox.length;

// ---------- 自检 1：化学计量 ----------
if (Math.abs(nO / nSi - 2) > 1e-6) {
  console.error(`❌ 化学计量 O/Si = ${(nO / nSi).toFixed(4)}，应为 2.000`);
  process.exit(1);
}

// ---------- 自检 2：最小间距 ----------
const micDist = (a, b) => {
  let dx = Math.abs(b.x - a.x), dy = Math.abs(b.y - a.y), dz = Math.abs(b.z - a.z);
  if (dx > L / 2) dx = L - dx;
  if (dy > L / 2) dy = L - dy;
  if (dz > L / 2) dz = L - dz;
  return Math.sqrt(dx * dx + dy * dy + dz * dz);
};
let rmin = Infinity;
for (let i = 0; i < atoms.length; i++)
  for (let j = i + 1; j < atoms.length; j++) {
    const r = micDist(atoms[i], atoms[j]);
    if (r < rmin) rmin = r;
  }
if (rmin < 1.2) {
  console.error(`❌ 最小间距 ${rmin.toFixed(3)} Å < 1.2 Å，会爆炸`);
  process.exit(1);
}

// ---------- 自检 3：每个 Si 必须恰好 4 个 O，每个 O 恰好 2 个 Si ----------
// 这是旧版最严重的问题（只有 50% 的 Si 是 4 配位），必须硬检查
const CUT = 2.0;
let badSi = 0, badO = 0;
const siCN = [];
for (const s of si) {
  let c = 0;
  for (const o of ox) if (micDist(s, o) < CUT) c++;
  siCN.push(c);
  if (c !== 4) badSi++;
}
for (const o of ox) {
  let c = 0;
  for (const s of si) if (micDist(s, o) < CUT) c++;
  if (c !== 2) badO++;
}
if (badSi || badO) {
  console.error(`❌ 初始配位错误：${badSi}/${nSi} 个 Si 不是 4 配位，${badO}/${nO} 个 O 不是 2 配位`);
  console.error(`   Si 配位直方图: ${JSON.stringify(siCN.reduce((h, c) => (h[c] = (h[c] || 0) + 1, h), {}))}`);
  process.exit(1);
}

// ---------- 输出 LAMMPS data ----------
const out = [];
out.push('Beta-cristobalite SiO2 (generated, O = Si-Si midpoints)');
out.push('');
out.push(`${atoms.length} atoms`);
out.push(`2 atom types`);
out.push('');
out.push(`0.0 ${L.toFixed(6)} xlo xhi`);
out.push(`0.0 ${L.toFixed(6)} ylo yhi`);
out.push(`0.0 ${L.toFixed(6)} zlo zhi`);
out.push('');
out.push('Masses');
out.push('');
out.push('1 28.0855   # Si');
out.push('2 15.9994   # O');
out.push('');
out.push('Atoms  # atomic');
out.push('');
atoms.forEach((a, i) => {
  out.push(`${i + 1} ${a.t} ${a.x.toFixed(6)} ${a.y.toFixed(6)} ${a.z.toFixed(6)}`);
});
console.log(out.join('\n'));

// ---------- 统计到 stderr ----------
const massG = (nSi * 28.0855 + nO * 15.9994) / 6.02214076e23;
const volCm3 = L ** 3 * 1e-24;
console.error(`# 生成 ${atoms.length} 原子 (${nSi} Si + ${nO} O), 盒子 ${L.toFixed(2)} Å`);
console.error(`# 化学计量 O/Si = ${(nO / nSi).toFixed(3)} (目标 2.0) ✅`);
console.error(`# 最小间距 ${rmin.toFixed(3)} Å ✅`);
console.error(`# Si-O 键长 ${(BOND / 2).toFixed(3)} Å (文献 1.62)`);
console.error(`# 配位: 全部 Si=4, 全部 O=2 ✅`);
console.error(`# 密度 = ${(massG / volCm3).toFixed(3)} g/cm3 (SiO2 实验值 2.2)`);
