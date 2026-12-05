// pond2.mjs -- two resources, a fixed protein budget, and a spatial gradient.
//
// Genome layout (G bits, G even):
//   first  G/2 bits -> affinity for resource A   (alphaA = ones / (G/2))
//   second G/2 bits -> affinity for resource B   (alphaB = ones / (G/2))
//
// The two affinities share one budget:  alphaA + alphaB <= 1.
// A generalist splits it; a specialist spends it all on one side.
// Resource A is replenished on the left, B on the right, so neither
// strategy wins everywhere -- that is what keeps both alive.

export function rngFrom(seed) {
  let s = (seed >>> 0) || 1;
  return function () {
    s ^= s << 13; s >>>= 0;
    s ^= s >>> 17;
    s ^= s << 5;  s >>>= 0;
    return s / 4294967296;
  };
}

export const DEFAULTS = {
  L: 96, D: 1.0, ksrc: 0.04, c0: 1.0, dt: 0.05,
  G: 32, mu: 0.001,
  P: 0.5, Y: 1.0, maint: 0.005, decay: 0.001,
  Abirth: 8, Asplit: 16, Amin: 3,
  mobility: 0.08,
  n0: 200, seed: 12345,
};

const KW = [1,2,1,2,4,2,1,2,1], KSUM = 16;

export function createWorld(opt) {
  const o = Object.assign({}, DEFAULTS, opt || {});
  const L = o.L, H = o.G / 2;
  const rand = rngFrom(o.seed);
  const cA = new Float64Array(L*L).fill(0), cB = new Float64Array(L*L).fill(0);
  const bA = new Float64Array(L*L), bB = new Float64Array(L*L);
  let comps = [], t = 0, births = 0, deaths = 0;

  function aff(g) {
    let a = 0, b = 0;
    for (let i = 0; i < H; i++) a += g[i];
    for (let i = H; i < o.G; i++) b += g[i];
    // no budget normalization: a generalist carries BOTH transporters and pays
    // for both (maintenance is proportional to al+be).  That is the whole
    // specialist/generalist tradeoff, and it is what selection can act on.
    return [a / H, b / H];
  }

  function mutate(g) {
    const n = new Uint8Array(g.length);
    for (let i = 0; i < g.length; i++) n[i] = rand() < o.mu ? 1 - g[i] : g[i];
    return n;
  }

  // pre-fill both resource fields with their source profile so the first
  // generation is not starved while diffusion is still spinning up
  function warmFields() {
    for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) {
      cA[y*L+x] = srcA(x); cB[y*L+x] = srcB(x);
    }
  }

  function seed(n) {
    warmFields();
    comps = [];
    for (let i = 0; i < n; i++) {
      const g = new Uint8Array(o.G);
      for (let j = 0; j < o.G; j++) g[j] = rand() < 0.5 ? 1 : 0;
      comps.push({ x: rand()*L, y: rand()*L, A: o.Abirth, g, gotA: 0, gotB: 0 });
    }
  }

  // resource sources: A on the left, B on the right, both with a smooth profile
  const SIG = 0.10;
  function srcA(x) { const d = x - L*0.15; return o.c0 * Math.exp(-d*d/(2*(SIG*L)*(SIG*L))); }
  function srcB(x) { const d = x - L*0.85; return o.c0 * Math.exp(-d*d/(2*(SIG*L)*(SIG*L))); }

  function uptake() {
    for (const p of comps) {
      const xi = Math.round(p.x), yi = Math.round(p.y);
      if (xi < 0 || xi >= L || yi < 0 || yi >= L) { p.gotA = p.gotB = 0; continue; }
      const [al, be] = aff(p.g);
      const wantA = o.P * al * p.A * cA[yi*L+xi] * o.dt;
      const wantB = o.P * be * p.A * cB[yi*L+xi] * o.dt;
      let gA = 0, gB = 0;
      for (let dy = -1; dy <= 1; dy++) for (let dx = -1; dx <= 1; dx++) {
        const X = xi+dx, Y = yi+dy;
        if (X < 0 || X >= L || Y < 0 || Y >= L) continue;
        const i = Y*L + X, w = KW[(dy+1)*3 + (dx+1)] / KSUM;
        const tA = Math.min(cA[i], wantA*w); cA[i] -= tA; gA += tA;
        const tB = Math.min(cB[i], wantB*w); cB[i] -= tB; gB += tB;
      }
      p.gotA = gA; p.gotB = gB;
    }
  }

  function diffuse() {
    const D = o.D, k = o.ksrc, dt = o.dt;
    for (let y = 0; y < L; y++) for (let x = 0; x < L; x++) {
      const i = y*L + x;
      const xl = x>0?i-1:i, xr = x<L-1?i+1:i, yu = y>0?i-L:i, yd = y<L-1?i+L:i;
      const lA = cA[xl]+cA[xr]+cA[yu]+cA[yd]-4*cA[i];
      const lB = cB[xl]+cB[xr]+cB[yu]+cB[yd]-4*cB[i];
      let vA = cA[i] + dt*(D*lA + k*(srcA(x) - cA[i]));
      let vB = cB[i] + dt*(D*lB + k*(srcB(x) - cB[i]));
      bA[i] = vA < 0 ? 0 : vA; bB[i] = vB < 0 ? 0 : vB;
    }
    cA.set(bA); cB.set(bB);
  }

  function grow() {
    const dt = o.dt, Y = o.Y, dec = o.decay, mt = o.maint;
    const kids = [], keep = [];
    for (const p of comps) {
      const [al, be] = aff(p.g);
      p.A += dt * (Y*(p.gotA + p.gotB)/dt - mt*(al + be)*p.A - dec*p.A);
      const ang = rand()*2*Math.PI;
      const st = Math.sqrt(2*o.mobility*dt)*(rand()+rand()-1);
      p.x += Math.cos(ang)*st; p.y += Math.sin(ang)*st;
      if (p.x < 0) p.x += L; if (p.x >= L) p.x -= L;
      if (p.y < 0) p.y += L; if (p.y >= L) p.y -= L;
      if (p.A < o.Amin) { deaths++; continue; }
      if (p.A >= o.Asplit) {
        const r = Math.sqrt(p.A/Math.PI)*0.5, a = rand()*2*Math.PI;
        const g1 = mutate(p.g), g2 = mutate(p.g);
        p.g = g1; p.A = o.Abirth;
        let qx = (p.x + Math.cos(a)*r + L) % L, qy = (p.y + Math.sin(a)*r + L) % L;
        kids.push({ x: qx, y: qy, A: o.Abirth, g: g2, gotA: 0, gotB: 0 });
        births++;
      }
      keep.push(p);
    }
    comps = keep.concat(kids);
  }

  function step() { uptake(); diffuse(); grow(); t += o.dt; }

  function stats() {
    let n = comps.length, sA = 0, sB = 0, sA2 = 0, sB2 = 0, sAmp = 0;
    for (const p of comps) {
      const [al, be] = aff(p.g);
      sA += al; sB += be; sA2 += al*al; sB2 += be*be; sAmp += p.A;
    }
    let sAfield = 0, sBfield = 0;
    for (let i = 0; i < cA.length; i++) { sAfield += cA[i]; sBfield += cB[i]; }
    const mA = n ? sA/n : 0, mB = n ? sB/n : 0;
    return { t, n, meanAlphaA: mA, meanAlphaB: mB,
      varAlphaA: n ? sA2/n - mA*mA : 0, varAlphaB: n ? sB2/n - mB*mB : 0,
      meanA: n ? sAmp/n : 0, meanCA: sAfield/cA.length, meanCB: sBfield/cB.length,
      births, deaths };
  }

  return { o, cA, cB, seed, step, stats, aff, get comps() { return comps; } };
}