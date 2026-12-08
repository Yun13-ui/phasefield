// bf_check.mjs -- 暴力法独立复算配位数/RDF，不复用 analyze_md.mjs 的任何加速结构
// 目的：如果 analyze_md.mjs 的格点分箱有 bug，这里能看出来
import { readFileSync } from 'node:fs';

const f = process.argv[2] || 'final.data';
const lines = readFileSync(f, 'utf8').split('\n');
let i = 0;
while (i < lines.length && !/^\s*Atoms/.test(lines[i])) i++;
i++;
const at = [];
for (; i < lines.length; i++) {
  const p = lines[i].trim().split(/\s+/);
  if (p.length < 5) continue;
  const [id, t, x, y, z] = p.map(Number);
  if (!isFinite(x)) continue;
  at.push({ id, t, x, y, z });
}
let L = 0;
for (const l of lines) {
  const m = l.match(/^0(?:\.0+)?\s+([\d.]+)\s+xlo/);
  if (m) { L = +m[1]; break; }
}
const Si = at.filter(a => a.t === 1), O = at.filter(a => a.t === 2);
console.log(`文件 ${f}: ${at.length} 原子 (${Si.length} Si + ${O.length} O), L=${L}`);

const d2 = (a, b) => {
  let dx = b.x - a.x, dy = b.y - a.y, dz = b.z - a.z;
  dx -= L * Math.round(dx / L);
  dy -= L * Math.round(dy / L);
  dz -= L * Math.round(dz / L);
  return dx * dx + dy * dy + dz * dz;
};

// ---- 配位数（多 cutoff 扫描，看结论稳不稳）----
for (const CUT of [1.9, 2.0, 2.1, 2.2, 2.4, 2.6]) {
  const c2 = CUT * CUT;
  const siCN = Si.map(s => O.reduce((n, o) => n + (d2(s, o) < c2 ? 1 : 0), 0));
  const oCN = O.map(o => Si.reduce((n, s) => n + (d2(s, o) < c2 ? 1 : 0), 0));
  const h = (arr) => arr.reduce((m, c) => (m[c] = (m[c] || 0) + 1, m), {});
  const hs = h(siCN), ho = h(oCN);
  const f4 = (hs[4] || 0) / Si.length, f2 = (ho[2] || 0) / O.length;
  const ms = siCN.reduce((a, b) => a + b, 0) / Si.length;
  console.log(`cutoff=${CUT}: Si mean=${ms.toFixed(3)} hist=${JSON.stringify(hs)} 4配位=${(f4 * 100).toFixed(1)}% | ` +
              `O hist=${JSON.stringify(ho)} 2配位=${(f2 * 100).toFixed(1)}%`);
}

// ---- 独立 RDF（自算，不看 LAMMPS 的）----
const NB = 200, RMAX = 8.0;
const dr = RMAX / NB;
const hist = { 'Si-Si': new Float64Array(NB), 'Si-O': new Float64Array(NB), 'O-O': new Float64Array(NB) };
const cnt = (A, B, key, same) => {
  for (let a = 0; a < A.length; a++)
    for (let b = same ? a + 1 : 0; b < B.length; b++) {
      const r2 = d2(A[a], B[b]);
      if (r2 > RMAX * RMAX || r2 < 1e-6) continue;
      const bin = Math.floor(Math.sqrt(r2) / dr);
      if (bin < NB) hist[key][bin] += same ? 2 : 1;
    }
};
cnt(Si, Si, 'Si-Si', true);
cnt(Si, O, 'Si-O', false);
cnt(O, O, 'O-O', true);

const V = L * L * L;
const nrm = (nA, nB, same) => {
  const pairs = same ? nA * (nA - 1) / 2 : nA * nB;
  return pairs / V;
};
const out = {};
for (const [key, [nA, nB, same]] of Object.entries({
  'Si-Si': [Si.length, Si.length, true],
  'Si-O': [Si.length, O.length, false],
  'O-O': [O.length, O.length, true],
})) {
  const rho = nrm(nA, nB, same);
  const g = [];
  for (let b = 0; b < NB; b++) {
    const r0 = b * dr, r1 = (b + 1) * dr;
    const shell = (4 / 3) * Math.PI * (r1 ** 3 - r0 ** 3);
    g.push(hist[key][b] / (rho * shell * (same ? 1 : 1)));
  }
  out[key] = g;
}

console.log('\n独立计算的 RDF（自算，非 LAMMPS）:');
console.log('r(Å)   g(Si-Si)  g(Si-O)  g(O-O)');
for (let b = 0; b < NB; b += 8) {
  const r = (b + 0.5) * dr;
  console.log(`${r.toFixed(2).padStart(5)}  ${out['Si-Si'][b].toFixed(2).padStart(8)} ` +
              `${out['Si-O'][b].toFixed(2).padStart(8)} ${out['O-O'][b].toFixed(2).padStart(7)}`);
}

// ---- 第一峰位置 ----
for (const key of ['Si-Si', 'Si-O', 'O-O']) {
  const g = out[key];
  let best = -1, bi = -1;
  for (let b = 1; b < NB - 1; b++) if (g[b] > best && g[b] > g[b - 1] && g[b] >= g[b + 1]) { best = g[b]; bi = b; }
  // 只取第一个显著峰（r < 4）
  let first = -1;
  for (let b = 1; b < NB - 1; b++) {
    if (g[b] > 1.5 && g[b] > g[b - 1] && g[b] >= g[b + 1]) { first = b; break; }
  }
  console.log(`${key}: 第一峰 r=${first >= 0 ? ((first + 0.5) * dr).toFixed(3) : 'n/a'} ` +
              `g=${first >= 0 ? g[first].toFixed(2) : 'n/a'} | 全局最高峰 r=${((bi + 0.5) * dr).toFixed(3)} g=${best.toFixed(2)}`);
}
