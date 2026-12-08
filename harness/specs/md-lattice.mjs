// spec: md-lattice -- 验证初始晶格几何是否落在 LJ 排斥区
//
// 由来：我连续三次把原子排进排斥壁
//   - 层内间距 1.008 < a0=1.122
//   - 六方 y 间距 a0*√3/2 = 0.972 < a0
//   - 160 个坐标未初始化（rmin=0），一步爆炸到 1e34 K
import { define } from '../registry.mjs';

function minSep(x, y, z, N, Lx, Ly, Lz) {
  let rmin = Infinity, pair = null;
  for (let i = 0; i < N; i++)
    for (let j = i + 1; j < N; j++) {
      let dx = Math.abs(x[j] - x[i]), dy = Math.abs(y[j] - y[i]), dz = Math.abs(z[j] - z[i]);
      if (Lx && dx > Lx / 2) dx = Lx - dx;
      if (Ly && dy > Ly / 2) dy = Ly - dy;
      if (Lz && dz > Lz / 2) dz = Lz - dz;
      const r = Math.sqrt(dx * dx + dy * dy + dz * dz);
      if (r < rmin) { rmin = r; pair = [i, j]; }
    }
  return { rmin, pair };
}

define('md-lattice', {
  description: '验证初始晶格几何（最小间距是否落在 LJ 排斥区）',
  params: {
    N: 400, Lx: 12.1, Ly: 12.1, Lz: 40,
    spacing: 1.21,
    layerDz: 0.916,
    a0: 1.12231,
  },
  files: ['harness/specs/md-lattice.mjs'],
  async run(p, as) {
    const N = p.N;
    const cols = Math.max(1, Math.floor(p.Lx / p.spacing));
    const rows = Math.max(1, Math.floor(p.Ly / p.spacing));
    const perLayer = cols * rows;
    const layers = Math.ceil(N / perLayer);
    const z0 = p.Lz / 2 - (layers - 1) * p.layerDz / 2;
    const sx = p.Lx / cols, sy = p.Ly / rows;

    const x = new Float64Array(N), y = new Float64Array(N), z = new Float64Array(N);
    let k = 0;
    for (let iz = 0; iz < layers && k < N; iz++) {
      // fcc(111) ABAB：奇偶层错开半格，层间最近邻 = a0
      const ox = (iz % 2) * 0.5 * sx;
      const oy = (iz % 2) * 0.5 * sy;
      for (let iy = 0; iy < rows && k < N; iy++)
        for (let ix = 0; ix < cols && k < N; ix++, k++) {
          x[k] = (ix + 0.5) * sx + ox;
          y[k] = (iy + 0.5) * sy + oy;
          z[k] = z0 + iz * p.layerDz;
        }
    }

    as.check('原子数排满', k === N, `排了 ${k}/${N}`,
      { why: '未排满说明有原子坐标停在默认 0，会和第一个原子重合，LJ 力爆炸' });

    let rmin = NaN, pair = null, fr = NaN;
    if (k === N) {
      ({ rmin, pair } = minSep(x, y, z, N, p.Lx, p.Ly, p.Lz));
      const limit = p.a0 * 0.95;
      as.check('最小间距 > a0*0.95', rmin > limit,
        `rmin=${rmin.toFixed(4)}σ (限 ${limit.toFixed(3)}σ, a0=${p.a0.toFixed(3)}σ)，最紧一对 ${pair}`,
        { why: 'LJ 在 r<1.066σ 已进排斥壁，力>100，几十步内能量爆到 1e30' });
      fr = 24 * (2 * Math.pow(1 / rmin, 13) - Math.pow(1 / rmin, 7));
      as.check('最大力 < 500', fr < 500, `rmin 处力 ≈ ${fr.toFixed(0)}`,
        { why: '力>500 时 dt=0.01 一步位移超 5σ，直接穿过邻居' });
    }

    return {
      cols, rows, perLayer, layers, used: k,
      spacingX: sx, spacingY: sy, layerDz: p.layerDz,
      rmin, forceAtRmin: fr,
      geometryValid: k === N && rmin > p.a0 * 0.95,
    };
  },
});
