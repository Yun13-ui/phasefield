// make_sio2.mjs -- 生成 beta-cristobalite SiO2 的 LAMMPS data 文件
//
// 为什么自己生成：
//   1. create_atoms random 会重叠 -> 爆炸
//   2. 只放 Si 没有 O -> 化学计量错
//   3. 外部数据文件不可信/可能失效
//
// beta-cristobalite（立方，Fd-3m）：
//   a = 7.16 Å
//   Si 在 (0,0,0) 和 (1/4,1/4,1/4) 的 fcc 位置 -> 8 个/晶胞
//   O  在 Si-Si 中点 -> 16 个/晶胞
//   => 化学计量 1:2 ✓
//
// 用法: node make_sio2.mjs <n_cells> > sio2.data
//   n_cells=2 -> 2x2x2 晶胞 = 64 Si + 128 O = 192 原子

const NC = parseInt(process.argv[2] || '2', 10);
const A = 7.16;              // Å

// beta-cristobalite 的原子位置（分数坐标）
// Si: fcc 的两套子格
const SiFrac = [
  [0, 0, 0], [0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0],
  [0.25, 0.25, 0.25], [0.25, 0.75, 0.75], [0.75, 0.25, 0.75], [0.75, 0.75, 0.25],
];
// O: 每个 Si-Si 键的中点（简化：取 Si 与其 4 个最近邻的中点）
// 用理想化的位置：O 在 (x, x, x) 型位置
const OFrac = [
  [0.125, 0.125, 0.125], [0.125, 0.625, 0.625], [0.625, 0.125, 0.625], [0.625, 0.625, 0.125],
  [0.375, 0.375, 0.375], [0.375, 0.875, 0.875], [0.875, 0.375, 0.875], [0.875, 0.875, 0.375],
  [0.375, 0.125, 0.125], [0.375, 0.625, 0.625], [0.875, 0.125, 0.625], [0.875, 0.625, 0.125],
  [0.125, 0.375, 0.375], [0.125, 0.875, 0.875], [0.625, 0.375, 0.875], [0.625, 0.875, 0.375],
];

const atoms = [];
const L = A * NC;
for (let ix = 0; ix < NC; ix++)
  for (let iy = 0; iy < NC; iy++)
    for (let iz = 0; iz < NC; iz++) {
      for (const [fx, fy, fz] of SiFrac)
        atoms.push({ t: 1, x: (ix + fx) * A, y: (iy + fy) * A, z: (iz + fz) * A });
      for (const [fx, fy, fz] of OFrac)
        atoms.push({ t: 2, x: (ix + fx) * A, y: (iy + fy) * A, z: (iz + fz) * A });
    }

// 类型编码：1=Si, 2=O
const nSi = atoms.filter(a => a.t === 1).length;
const nO = atoms.length - nSi;

// 最小间距检查（周期边界）—— 必须 > 1.2 Å，否则 LJ/Tersoff 会爆炸
let rmin = Infinity, pair = null;
for (let i = 0; i < atoms.length; i++)
  for (let j = i + 1; j < atoms.length; j++) {
    let dx = Math.abs(atoms[j].x - atoms[i].x);
    let dy = Math.abs(atoms[j].y - atoms[i].y);
    let dz = Math.abs(atoms[j].z - atoms[i].z);
    if (dx > L / 2) dx = L - dx;
    if (dy > L / 2) dy = L - dy;
    if (dz > L / 2) dz = L - dz;
    const r = Math.sqrt(dx * dx + dy * dy + dz * dz);
    if (r < rmin) { rmin = r; pair = [i, j]; }
  }

if (rmin < 1.2) {
  console.error(`❌ 最小间距 ${rmin.toFixed(3)} Å < 1.2 Å（原子 ${pair}），会爆炸`);
  process.exit(1);
}

// 输出 LAMMPS data
const out = [];
out.push('Beta-cristobalite SiO2 (generated)');
out.push('');
out.push(`${atoms.length} atoms`);
out.push(`2 atom types`);
out.push('');
out.push(`0.0 ${L} xlo xhi`);
out.push(`0.0 ${L} ylo yhi`);
out.push(`0.0 ${L} zlo zhi`);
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

// 统计到 stderr，不污染 stdout
console.error(`# 生成 ${atoms.length} 原子 (${nSi} Si + ${nO} O), 盒子 ${L.toFixed(2)} Å`);
console.error(`# 化学计量 O/Si = ${(nO / nSi).toFixed(3)} (目标 2.0)`);
console.error(`# 最小间距 ${rmin.toFixed(3)} Å ${rmin > 1.2 ? '✅' : '❌'}`);
const massG = (nSi * 28.0855 + nO * 15.9994) / 6.02214076e23;
const volCm3 = L ** 3 * 1e-24;
console.error(`# 密度 = ${(massG / volCm3).toFixed(3)} g/cm3 (SiO2 实验值 2.2)`);
