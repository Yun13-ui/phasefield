// lattice3d.mjs -- 3D 液膜的正确初始化（六方密排，间距 = LJ 平衡值）
//
// 踩过的坑（全部记录）：
//   1. 层内间距 1.09 < 2^(1/6)=1.122 -> 落在排斥陡坡 -> 一步就爆炸到 1e34 K
//   2. 初始 T 只有 0.084（v=(rnd-0.5) 的方差太小），目标 0.85，需要预热
//   3. 没有速度上限 -> 局部重叠会级联成数值爆炸
//
// 正确做法：fcc(111) 面内的六方密排，间距 = a0 = 2^(1/6)，层间距 = a0*sqrt(2/3)

export function makeFilm(N, Lx, Ly, Lz, rho) {
  const a0 = Math.pow(2, 1 / 6);          // LJ 平衡距离
  const dx = a0, dy = a0 * Math.sqrt(3) / 2;   // 六方排布
  const dz = a0 * Math.sqrt(2 / 3);            // fcc(111) 层间距
  const nx = Math.floor(Lx / dx);
  const ny = Math.floor(Ly / dy);
  const perLayer = nx * ny;
  const nLayers = Math.ceil(N / perLayer);
  const z0 = Lz / 2 - (nLayers - 1) * dz / 2;

  const x = new Float64Array(N), y = new Float64Array(N), z = new Float64Array(N);
  let k = 0;
  for (let iz = 0; iz < nLayers && k < N; iz++) {
    const off = (iz % 2) * 0.5;           // ABAB 堆垛
    for (let iy = 0; iy < ny && k < N; iy++) {
      for (let ix = 0; ix < nx && k < N; ix++, k++) {
        x[k] = (ix + off + 0.5) * dx;
        y[k] = (iy + off * 0.5 + 0.5) * dy;
        z[k] = z0 + iz * dz;
      }
    }
  }
  return { x, y, z, nx, ny, nLayers, dz, perLayer, used: k, a0,
           thickness: (nLayers - 1) * dz,
           rhoExpected: perLayer / (Lx * Ly * dz) };
}

if (process.argv[1] && process.argv[1].endsWith('lattice3d.mjs')) {
  const N = 1590, Lx = 12, Ly = 12, Lz = 60;
  const g = makeFilm(N, Lx, Ly, Lz, 0.79);
  console.log(`六方密排: ${g.nx}x${g.ny} 每层 = ${g.perLayer}, ${g.nLayers} 层, 使用 ${g.used}/${N}`);
  console.log(`a0=${g.a0.toFixed(3)}, 层间距=${g.dz.toFixed(3)}, 膜厚=${g.thickness.toFixed(1)}`);
  console.log(`真空层=${((Lz - g.thickness) / 2).toFixed(1)} sigma/侧`);
  console.log(`预期密度 = ${g.rhoExpected.toFixed(3)} (目标 0.79)`);
}
