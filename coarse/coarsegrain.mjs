// coarsegrain.mjs -- 从细尺度场里提取"下一层要用的量"，并检验压缩是否无损
//
// 细尺度：3D 相场，每帧 N^3 个格子的 phi（有没有物质）与 c（营养）
// 粗尺度：一个球 + 一条响应曲线 v(R)
//
// 要回答三个问题：
//   1. 能不能从场里稳定提取 R、界面宽 w、界面浓度 c_if、影子深度 Δc？
//   2. 提取出的 v(R) 能不能反过来积分出真实轨迹？（= 压缩有没有丢东西）
//   3. 哪些量必须带上大尺度，哪些是可以积分掉的快变量？
//
// 用法：
//   node coarsegrain.mjs <restart.bin> [...]     单个快照分析
//   node coarsegrain.mjs --series t1.bin t2.bin  按 tick 排序做轨迹对比

import { readFileSync, writeFileSync } from 'node:fs';

// pf 二进制格式：N(int) NF(int) tick(long) + 10 double + phi(s3*NF) + c(s3)
export function loadRestart(path) {
  const b = readFileSync(path);
  const N = b.readInt32LE(0);
  const NF = b.readInt32LE(4);
  const tick = Number(b.readBigInt64LE(8));
  const hdr = [];
  for (let i = 0; i < 10; i++) hdr.push(b.readDoubleLE(16 + i * 8));
  const [dt, M, kappa, lam, cth, D, gamma, ksrc, Km, c0] = hdr;
  const S = N + 2, s3 = S * S * S;
  let o = 96;
  const phi = new Float64Array(b.buffer, b.byteOffset + o, s3 * NF); o += s3 * NF * 8;
  const c = new Float64Array(b.buffer, b.byteOffset + o, s3);
  return { N, NF, S, s3, tick, dt, M, kappa, lam, cth, D, gamma, ksrc, Km, c0, phi, c };
}

// 以质心为原点做球壳平均，壳厚 1 格
export function radialProfile(g) {
  const { N, S, phi, c } = g;
  const idx = (x, y, z) => ((z * S + y) * S + x);

  let n = 0, sx = 0, sy = 0, sz = 0;
  for (let z = 1; z <= N; z++) for (let y = 1; y <= N; y++) for (let x = 1; x <= N; x++) {
    if (phi[idx(x, y, z)] > 0) { n++; sx += x; sy += y; sz += z; }
  }
  if (!n) return null;
  const cx = sx / n, cy = sy / n, cz = sz / n;
  // 用 phi>0 的质心。对小球会被界面不对称拉偏一点，但球对称时误差 <0.5 格
  const rmax = Math.ceil(Math.max(cx, N - cx, cy, N - cy, cz, N - cz)) + 2;
  const sPhi = new Float64Array(rmax + 2), sC = new Float64Array(rmax + 2);
  const cnt = new Float64Array(rmax + 2);
  for (let z = 1; z <= N; z++) for (let y = 1; y <= N; y++) for (let x = 1; x <= N; x++) {
    const r = Math.hypot(x - cx, y - cy, z - cz);
    const k = Math.round(r);
    if (k > rmax) continue;
    const i = idx(x, y, z);
    sPhi[k] += phi[i]; sC[k] += c[i]; cnt[k]++;
  }
  const prof = [];
  for (let k = 0; k <= rmax; k++)
    if (cnt[k] > 0) prof.push({ r: k, phi: sPhi[k] / cnt[k], c: sC[k] / cnt[k], n: cnt[k] });
  return { cx, cy, cz, nSolid: n, prof };
}

// 对 tanh((R-r)/w) 做最小二乘，只用界面区的点
export function fitInterface(prof) {
  const pts = prof.filter(p => Math.abs(p.phi) < 0.98);
  if (pts.length < 5) return null;
  let best = null;
  for (let w = 0.5; w <= 8; w += 0.05) {
    for (let R = 0.5; R <= prof[prof.length - 1].r + 3; R += 0.1) {
      let e = 0;
      for (const p of pts) e += (Math.tanh((R - p.r) / w) - p.phi) ** 2;
      e /= pts.length;
      if (!best || e < best.err) best = { R, w, err: e, nPts: pts.length };
    }
  }
  return best;
}

function interpC(prof, r) {
  if (!isFinite(r)) return NaN;
  const i = Math.max(0, Math.min(prof.length - 1, Math.round(r)));
  return prof[i].c;
}

// 真·界面浓度：只用 |phi|<0.05 的格子直接平均。
// 不能用球壳平均——球壳会把"内部"和"外部"混在一起，
// 而内部浓度和界面浓度几乎相同（都被同一个坑罩住），会把 c_if 抬高。
function trueInterfaceC(g) {
  const { N, S, phi, c } = g;
  const idx = (x, y, z) => ((z * S + y) * S + x);
  let s = 0, n = 0, mn = Infinity, mx = -Infinity;
  for (let z = 1; z <= N; z++) for (let y = 1; y <= N; y++) for (let x = 1; x <= N; x++) {
    const i = idx(x, y, z);
    if (Math.abs(phi[i]) < 0.05) {
      const v = c[i]; s += v; n++;
      if (v < mn) mn = v; if (v > mx) mx = v;
    }
  }
  if (!n) return { cIf: NaN, n: 0, mn: NaN, mx: NaN };
  return { cIf: s / n, n, mn, mx };
}

export function coarseGrain(path) {
  const g = loadRestart(path);
  const rp = radialProfile(g);
  if (!rp) return { file: path.split('/').pop(), tick: g.tick, empty: true, ...g };
  const { prof, cx, cy, cz, nSolid } = rp;
  const fit = fitInterface(prof);

  const cFar = prof[prof.length - 1].c;
  const cIn = prof[0].c;
  const cIfShell = fit ? interpC(prof, fit.R) : NaN;   // 球壳口径（偏大，仅作对照）
  const tif = trueInterfaceC(g);
  const cIf = isFinite(tif.cIf) ? tif.cIf : cIfShell;   // 真·界面口径（判据用这个）
  const shadow = cFar - cIf;
  // 影子宽度：c 从 c_if 恢复一半所需的距离
  let shadowW = NaN;
  if (fit && isFinite(shadow) && shadow > 1e-9) {
    const half = cIf + shadow / 2;
    for (let r = Math.ceil(fit.R); r < prof.length; r++)
      if (prof[r].c >= half) { shadowW = r - fit.R; break; }
  }
  const filled = prof[prof.length - 1].phi > 0.5;
  const Rvol = Math.cbrt(3 * nSolid / (4 * Math.PI));

  return {
    file: path.split('/').pop(), tick: g.tick, N: g.N, filled,
    dt: g.dt, M: g.M, kappa: g.kappa, lam: g.lam, cth: g.cth,
    D: g.D, gamma: g.gamma, ksrc: g.ksrc, c0: g.c0,
    R_vol: Rvol, cells: nSolid,
    R_fit: fit ? fit.R : NaN, w_fit: fit ? fit.w : NaN, fitErr: fit ? fit.err : NaN,
    cIn, cFar, cIfShell, cIf, cIfN: tif.n, cIfMin: tif.mn, cIfMax: tif.mx, shadow, shadowW, prof,
  };
}

// 粗尺度方程：v/M = lam*(c_if - cth) - 2*kappa/R
export function vAnalytic(r) {
  if (!isFinite(r.cIf)) return NaN;
  return r.M * (r.lam * (r.cIf - r.cth) - 2 * r.kappa / r.R_fit);
}

// ---------------- CLI ----------------
import { pathToFileURL } from "node:url";
const isMain = process.argv[1] && import.meta.url === pathToFileURL(process.argv[1]).href;
const args = isMain ? process.argv.slice(2) : [];
if (!isMain) { /* 被 import 时不跑 CLI */ }
else if (args.length === 0) {
  console.log('用法: node coarsegrain.mjs <restart.bin> [...]   或 --series <bin...>');
  process.exit(0);
}
const seriesMode = args[0] === '--series';
const files = seriesMode ? args.slice(1) : args;

const rows = [];
for (const f of files) {
  let r;
  try { r = coarseGrain(f); } catch (e) { console.log(`  ${f}: ${e.message}`); continue; }
  rows.push(r);
  console.log(`\n===== ${r.file}  tick=${r.tick}  N=${r.N} =====`);
  if (r.empty) { console.log('  空（没有凝聚相）'); continue; }
  console.log(`  物质格子 ${r.cells}   体积半径 R_vol = ${r.R_vol.toFixed(2)} 格`);
  if (r.filled) { console.log('  ⚠ 已填满盒子 —— 没有界面可拟合（这不是平衡尺寸）'); continue; }
  console.log(`  拟合半径 R_fit = ${r.R_fit.toFixed(2)} 格   界面宽 w = ${r.w_fit.toFixed(2)} 格   残差 ${r.fitErr.toExponential(2)}`);
  console.log(`  c: 中心 ${r.cIn.toFixed(4)}  界面(真) ${r.cIf.toFixed(4)} [${r.cIfMin.toFixed(4)}~${r.cIfMax.toFixed(4)}, n=${r.cIfN}]  界面(球壳) ${r.cIfShell.toFixed(4)}  远处 ${r.cFar.toFixed(4)}   阈值 ${r.cth}`);
  console.log(`  影子深度 Δc = ${r.shadow.toFixed(4)}   影子宽度 = ${r.shadowW} 格`);
  console.log(`  粗尺度方程给出 v = ${vAnalytic(r).toExponential(2)} 格/时间单位`);
}

if (seriesMode && rows.length >= 2) {
  const s = rows.filter(r => !r.filled && !r.empty).sort((a, b) => a.tick - b.tick);
  console.log('\n===== 轨迹对比：把 v(R) 积分回去，看能不能重现真实轨迹 =====');
  console.log('   tick   R_实测  v_实测      v_粗模型    时间步    R_积分    误差');
  let Rc = s.length ? s[0].R_fit : NaN;
  let prev = null;
  for (const r of s) {
    const dTick = prev ? (r.tick - prev.tick) : 0;
    const dtReal = dTick * r.dt;
    // 真实速度（用两个相邻实测点）
    const vReal = prev && dtReal > 0 ? (r.R_fit - prev.R_fit) / dtReal : NaN;
    // 粗模型速度（在当前的 R 上评估，用当前实测的 c_if）
    const vModel = vAnalytic(r);
    // 用粗模型推进
    const dR = isFinite(vModel) && dtReal > 0 ? vModel * dtReal : 0;
    Rc += dR;
    const err = isFinite(Rc) ? Rc - r.R_fit : NaN;
    console.log(`  ${String(r.tick).padStart(5)}  ${r.R_fit.toFixed(3).padStart(7)}  ${(isFinite(vReal) ? vReal.toExponential(2) : '   -').padStart(10)}  ${(isFinite(vModel) ? vModel.toExponential(2) : '   -').padStart(10)}  ${dtReal.toFixed(2).padStart(6)}  ${Rc.toFixed(3).padStart(8)}  ${(isFinite(err) ? err.toFixed(3) : '  -').padStart(7)}`);
    prev = r;
  }
  console.log('\n  （R_积分 = 从上一点开始只用粗尺度方程外推；误差 = 积分值与实测值之差）');
}

if (isMain) writeFileSync(new URL('./coarse-data.json', import.meta.url),
  JSON.stringify(rows.map(({ prof, ...rest }) => rest), null, 1));
if (isMain) console.log('\n已写 coarse/coarse-data.json');
