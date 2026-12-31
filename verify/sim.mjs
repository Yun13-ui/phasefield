// verify/sim.mjs -- CSTR Brusselator (Turing) 2D simulator, periodic BC.
//   du/dt = a - (b+1)u + u^2 v - gamma*u + Du*lap(u)
//   dv/dt = b*u - u^2 v - gamma*v + Dv*lap(v)
// Explicit Euler on a periodic N x N grid.

export function makeRng(seed) {
  let a = seed >>> 0;
  return function () {
    a |= 0; a = (a + 0x6D2B79F5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
}

// homogeneous steady state (a - (b+1+g)u + u^2 * b*u/(u^2+g) = 0)
export function fixedPoint(p) {
  const { a, b, gamma } = p;
  let lo = 1e-9, hi = 100;
  const F = (u) => a - (b + 1 + gamma) * u + u * u * (b * u) / (u * u + gamma);
  for (let i = 0; i < 200; i++) {
    const mid = 0.5 * (lo + hi);
    if (F(mid) > 0) lo = mid; else hi = mid;
  }
  const u = 0.5 * (lo + hi);
  const v = (b * u) / (u * u + gamma);
  return { u, v };
}

export function alloc(N) {
  return { u: new Float64Array(N * N), v: new Float64Array(N * N),
           un: new Float64Array(N * N), vn: new Float64Array(N * N) };
}

// one explicit Euler step
export function step(st, p) {
  const { u, v, un, vn } = st;
  const N = p.N, dt = p.dt, a = p.a, b = p.b, gamma = p.gamma, Du = p.Du, Dv = p.Dv;
  const c = 1 / (p.dx * p.dx);
  for (let y = 0; y < N; y++) {
    const ym = (y === 0 ? N - 1 : y - 1) * N;
    const yp = (y === N - 1 ? 0 : y + 1) * N;
    const yr = y * N;
    for (let x = 0; x < N; x++) {
      const xm = x === 0 ? N - 1 : x - 1;
      const xp = x === N - 1 ? 0 : x + 1;
      const i = x + yr;
      const uu = u[i], vv = v[i];
      const lu = u[xm + yr] + u[xp + yr] + u[x + ym] + u[x + yp] - 4 * uu;
      const lv = v[xm + yr] + v[xp + yr] + v[x + ym] + v[x + yp] - 4 * vv;
      const uuv = (p.auto === undefined ? 1 : p.auto) * uu * uu * vv;
      un[i] = uu + dt * (a - (b + 1) * uu + uuv - gamma * uu + Du * lu * c);
      vn[i] = vv + dt * (b * uu - uuv - gamma * vv + Dv * lv * c);
    }
  }
  st.u = un; st.v = vn; st.un = u; st.vn = v;
}

export function initUniform(st, p, sigma, seed) {
  const fp = fixedPoint(p);
  const rng = makeRng(seed);
  const n = p.N * p.N;
  for (let i = 0; i < n; i++) {
    st.u[i] = fp.u + sigma * (rng() * 2 - 1);
    st.v[i] = fp.v + sigma * (rng() * 2 - 1);
  }
  return fp;
}

// deterministic damage: set disk to the homogeneous fixed point (or a value)
export function damageDisk(st, p, cx, cy, r, val) {
  const N = p.N, n = N * N;
  const fp = fixedPoint(p);
  const uu = val ? val.u : fp.u, vv = val ? val.v : fp.v;
  for (let y = 0; y < N; y++) {
    for (let x = 0; x < N; x++) {
      let dx = x - cx, dy = y - cy;
      // periodic wrap distance
      dx = dx - N * Math.round(dx / N); dy = dy - N * Math.round(dy / N);
      if (dx * dx + dy * dy <= r * r) { const i = x + y * N; st.u[i] = uu; st.v[i] = vv; }
    }
  }
}

export function pulseDisk(st, p, cx, cy, r, val) {
  damageDisk(st, p, cx, cy, r, val);
}

export function stats(st, p) {
  const { u, v } = st; const n = p.N * p.N;
  let mu = 0, mv = 0;
  for (let i = 0; i < n; i++) { mu += u[i]; mv += v[i]; }
  mu /= n; mv /= n;
  let su = 0, sv = 0;
  for (let i = 0; i < n; i++) { const du = u[i] - mu, dv = v[i] - mv; su += du * du; sv += dv * dv; }
  return { mu, mv, su: Math.sqrt(su / n), sv: Math.sqrt(sv / n) };
}

export function l2(stA, stB, p) {
  const n = p.N * p.N; let s = 0;
  for (let i = 0; i < n; i++) { const du = stA.u[i] - stB.u[i], dv = stA.v[i] - stB.v[i]; s += du * du + dv * dv; }
  return Math.sqrt(s / n);
}

export function clone(st, N) {
  return { u: Float64Array.from(st.u), v: Float64Array.from(st.v),
           un: new Float64Array(N * N), vn: new Float64Array(N * N) };
}
