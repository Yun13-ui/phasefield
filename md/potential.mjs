// potential.mjs -- 势函数方案对比：硬截断 / shift / switch
//
// 这是 LJ 模拟最基础也最常被忽视的一环：
//   硬截断    V(r>rc)=0 但 V(rc)≠0  => 能量跳变，不守恒
//   shift     V(r) -= V(rc)         => 能量连续，但力在 rc 处跳变
//   switch    平滑窗衰减到 0        => 能量和力都连续（推荐）
//
// 判据：NVE 下总能量漂移 < 1%

const RCUT = 2.5, SWITCH_W = 0.5;   // switch 窗宽

export const POT = {
  // 原始 LJ
  lj(r2) {
    const inv6 = (1 / r2) ** 3;
    return 4 * (inv6 * inv6 - inv6);
  },

  // 硬截断：r>rc 直接 0
  truncated: {
    name: 'truncated',
    V(r2) { return r2 > RCUT * RCUT ? 0 : this.lj ? 0 : 0; },
  },
};

// 直接写成函数集合，避免 this 绑定的坑
export function makePotential(kind) {
  const rc2 = RCUT * RCUT;
  const Vrc = 4 * ((1 / rc2) ** 3 * (1 / rc2) ** 3 - (1 / rc2) ** 3);   // V(rc)
  const rsw = RCUT - SWITCH_W;
  const rsw2 = rsw * rsw;

  const Vraw = (r2) => {
    const inv6 = (1 / r2) ** 3;
    return 4 * (inv6 * inv6 - inv6);
  };
  const draw = (r2) => {
    const inv2 = 1 / r2, inv6 = inv2 * inv2 * inv2;
    return 24 * (2 * inv6 * inv6 - inv6) * inv2;   // F/r（正的 = 排斥）
  };

  // switch 函数 S(r) 和它的导数
  const S = (r) => {
    if (r >= RCUT) return 0;
    if (r <= rsw) return 1;
    const t = (r - rsw) / SWITCH_W;
    return 1 - (10 * t ** 3 - 15 * t ** 4 + 6 * t ** 5);   // 5 次平滑，S,S' 在两端都连续
  };
  const dS = (r) => {
    if (r >= RCUT || r <= rsw) return 0;
    const t = (r - rsw) / SWITCH_W;
    return -(30 * t ** 2 - 60 * t ** 3 + 30 * t ** 4) / SWITCH_W;
  };

  if (kind === 'truncated') {
    return {
      name: 'truncated',
      V(r2) { return r2 > rc2 ? 0 : Vraw(r2); },
      FoverR(r2) { return r2 > rc2 ? 0 : draw(r2); },
    };
  }
  if (kind === 'shifted') {
    return {
      name: 'shifted',
      V(r2) { return r2 > rc2 ? 0 : Vraw(r2) - Vrc; },
      FoverR(r2) { return r2 > rc2 ? 0 : draw(r2); },   // 力不变（常数平移不改力）
    };
  }
  if (kind === 'switched') {
    return {
      name: 'switched',
      V(r2) {
        if (r2 > rc2) return 0;
        const r = Math.sqrt(r2);
        return Vraw(r2) * S(r);
      },
      FoverR(r2) {
        if (r2 > rc2) return 0;
        const r = Math.sqrt(r2);
        // F(r) = -dV/dr = -[dVraw/dr * S + Vraw * dS/dr]
        // dVraw/dr = -draw(r2)*r   （因为 draw = F/r，F = -dV/dr）
        const dVdr = -draw(r2) * r;
        const dVtotal = dVdr * S(r) + Vraw(r2) * dS(r);
        const F = -dVtotal;
        return F / r;     // 返回 F/r
      },
    };
  }
  throw new Error('unknown kind ' + kind);
}
