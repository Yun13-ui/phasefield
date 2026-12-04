
// stencil1d.mjs -- is the 5% 1-D / 3-D gap the SHAPE of the discrete Laplacian?
//
// The 3-D code uses the 7-point Cartesian stencil
//     L7 f = [ f(x+dx) + f(x-dx) + 4 f(|x|+dx radial) - 6 f(x) ] / dx^2
// Shell-averaged over a sphere this becomes
//     L f(r) = [ f(r+dr) + f(r-dr) + 4 f(sqrt(r^2+dr^2)) - 6 f(r) ] / dr^2
// which is consistent (same continuum limit) but has a DIFFERENT error constant
// than the finite-volume radial Laplacian used in the 1-D solver:
//     L f(r) = [ (r+dr/2)^2 (f(r+dr)-f(r)) - (r-dr/2)^2 (f(r)-f(r-dr)) ] / (r^2 dr^2)
//
// If the 5% gap is the stencil, then running the SAME 1-D problem with L7
// should reproduce the 3-D number at the same dx. If it does not, the gap is
// dimensionality (the c field sees a 3-D box, not a sphere).

function run(P, R0, tmax, rec, useShell) {
  const { kap, lam, c0, gam, D, ksrc, Rout, dr, dt, cth, M = 1 } = P;
  const w = Math.sqrt(2 * kap), Nr = Math.round(Rout / dr), A = 1 / (dr * dr);
  const phi = new Float64Array(Nr + 1), c = new Float64Array(Nr + 1), pn = new Float64Array(Nr + 1);
  const ifd = new Float64Array(Nr + 1);
  const a = new Float64Array(Nr + 1), b = new Float64Array(Nr + 1), cc = new Float64Array(Nr + 1),
        dd = new Float64Array(Nr + 1), x = new Float64Array(Nr + 1);
  for (let i = 0; i <= Nr; i++) { phi[i] = Math.tanh((R0 - i * dr) / w); c[i] = c0; }
  const upd = () => { for (let i = 0; i <= Nr; i++) { const q = 1 - phi[i] * phi[i]; ifd[i] = 0.75 * q * q; } };
  const interp = (idx) => {
    if (idx >= Nr) return -1;
    const jf = Math.floor(idx), fr = idx - jf;
    const v1 = (jf + 1 <= Nr) ? phi[jf + 1] : -1;
    return phi[jf] * (1 - fr) + v1 * fr;
  };
  const lapRad = (i) => {
    if (i === 0) return 6 * (phi[1] - phi[0]) * A;
    const out = (i === Nr) ? 0 : (i + 0.5) * (i + 0.5) * (phi[i + 1] - phi[i]);
    const inn = (i - 0.5) * (i - 0.5) * (phi[i] - phi[i - 1]);
    return (out - inn) * A / (i * i);
  };
  const lapShell = (i) => {
    if (i === 0) return 6 * (phi[1] - phi[0]) * A;
    const r = i * dr, j = Math.sqrt(r * r + dr * dr) / dr;
    const fp = interp(j);
    const vp = (i + 1 <= Nr) ? phi[i + 1] : -1, vm = phi[i - 1];
    return (vp + vm + 4 * fp - 6 * phi[i]) * A;
  };
  const lap = useShell ? lapShell : lapRad;
  const Rof = () => {
    for (let i = Nr - 1; i >= 1; i--) if (phi[i] >= 0 && phi[i + 1] < 0) return i * dr + dr * phi[i] / (phi[i] - phi[i + 1]);
    return phi[Nr] >= 0 ? Rout : 0;
  };
  const solveC = () => {
    for (let i = 0; i <= Nr; i++) {
      const al = D * A; let aw, ae;
      if (i === 0) { aw = 0; ae = al * 6; }
      else if (i === Nr) { aw = al * ((i - 0.5) / i) ** 2; ae = 0; }
      else { aw = al * ((i - 0.5) / i) ** 2; ae = al * ((i + 0.5) / i) ** 2; }
      a[i] = -aw; cc[i] = -ae; b[i] = aw + ae + gam * ifd[i] + ksrc + 1 / dt; dd[i] = ksrc * c0 + c[i] / dt;
    }
    for (let i = 1; i <= Nr; i++) { const m = a[i] / b[i - 1]; b[i] -= m * cc[i - 1]; dd[i] -= m * dd[i - 1]; }
    x[Nr] = dd[Nr] / b[Nr];
    for (let i = Nr - 1; i >= 0; i--) x[i] = (dd[i] - cc[i] * x[i + 1]) / b[i];
    for (let i = 0; i <= Nr; i++) c[i] = x[i];
  };
  upd();
  const n = Math.round(tmax / dt); const tr = [];
  for (let s = 0; s < n; s++) {
    for (let i = 0; i <= Nr; i++) {
      const p = phi[i];
      pn[i] = p + dt * (M * (kap * lap(i) - (p * p * p - p)) + lam * (c[i] - cth) * (1 - p * p));
    }
    phi.set(pn); upd(); solveC();
    if (rec && s % rec === 0) tr.push([+(s * dt).toFixed(1), +Rof().toFixed(2)]);
  }
  let cif = 0, nif = 0;
  for (let i = 0; i <= Nr; i++) if (Math.abs(phi[i]) < 0.6) { cif += c[i]; nif++; }
  return { R: Rof(), cif: nif ? cif / nif : 0, trace: tr };
}

const dtOf = (kap, dr, lam) => 0.4 / (6 * kap / (dr * dr) + 2 + 2 * lam);
const base = { kap: 2, lam: 16, c0: 0.52, gam: 4, D: 500, ksrc: 1.25, Rout: 96, cth: 0.45, M: 1 };

console.log("3-D reference at dx=1, N=192, Rout=96, lam=16:  R = 20.06  cif = 0.45552");
console.log("");
console.log("operator          dr     R*       cif");
for (const dr of [1.0, 0.75, 0.5]) {
  const dt = dtOf(2, dr, 16);
  const r1 = run({ ...base, dr, dt }, 10, 800, 0, false);
  console.log("radial (1-D FV)  " + dr.toFixed(2) + "  " + r1.R.toFixed(3).padStart(7) + "  " + r1.cif.toFixed(5));
  const r2 = run({ ...base, dr, dt }, 10, 800, 0, true);
  console.log("shell  (7-point) " + dr.toFixed(2) + "  " + r2.R.toFixed(3).padStart(7) + "  " + r2.cif.toFixed(5));
}
