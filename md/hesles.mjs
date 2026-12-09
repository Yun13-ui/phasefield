// 按 Dechant et al. JPCC 2026 的判据，检查熔体处于 HES 还是 LES
// 关键量：最小 Si-Si 距离。HES ~2.3 Å（有短 Si-Si = 边共享四面体/三配位 Si）
//                          LES ~2.6 Å（无缺陷）
import { readFileSync } from 'node:fs';

const path = process.argv[2];
const txt = readFileSync(path, 'utf8').split('\n');

// 解析 LAMMPS custom dump
const frames = [];
let i = 0;
while (i < txt.length) {
  if (!/^ITEM: TIMESTEP/.test(txt[i])) { i++; continue; }
  const step = +txt[i + 1];
  // ITEM: NUMBER OF ATOMS
  const nAtoms = +txt[i + 3];
  // ITEM: BOX BOUNDS ...
  const boxHdr = txt[i + 4];
  const b1 = txt[i + 5].trim().split(/\s+/).map(Number);
  const b2 = txt[i + 6].trim().split(/\s+/).map(Number);
  const b3 = txt[i + 7].trim().split(/\s+/).map(Number);
  const lo = [b1[0], b2[0], b3[0]];
  const L = [b1[1] - b1[0], b2[1] - b2[0], b3[1] - b3[0]];
  // ITEM: ATOMS id type x y z
  const colHdr = txt[i + 8];
  const cols = colHdr.replace(/^ITEM: ATOMS\s*/, '').trim().split(/\s+/);
  const iId = cols.indexOf('id'), iTy = cols.indexOf('type');
  const iX = cols.findIndex(c => /^(x|xs|xu)$/.test(c));
  const iY = cols.findIndex(c => /^(y|ys|yu)$/.test(c));
  const iZ = cols.findIndex(c => /^(z|zs|zu)$/.test(c));
  const scaled = /^xs$/.test(cols[iX]);

  const atoms = [];
  for (let k = 0; k < nAtoms; k++) {
    const p = txt[i + 9 + k].trim().split(/\s+/);
    let x = +p[iX], y = +p[iY], z = +p[iZ];
    if (scaled) { x = x * L[0] + lo[0]; y = y * L[1] + lo[1]; z = z * L[2] + lo[2]; }
    atoms.push({ id: +p[iId], type: +p[iTy], x, y, z });
  }
  frames.push({ step, atoms, L });
  i += 9 + nAtoms;
}

const mic = (d, L) => d - L * Math.round(d / L);

console.log(`帧数: ${frames.length}`);
console.log('');
console.log('  step   最小Si-Si(Å)   <2.8Å的对数   3配位Si   4配位Si   5配位Si');
console.log('  ' + '-'.repeat(68));

let lesCount = 0, hesCount = 0;
for (const f of frames) {
  const si = f.atoms.filter(a => a.type === 1);
  const ox = f.atoms.filter(a => a.type === 2);
  let minSiSi = Infinity, nShort = 0;
  for (let a = 0; a < si.length; a++) {
    for (let b = a + 1; b < si.length; b++) {
      const dx = mic(si[a].x - si[b].x, f.L[0]);
      const dy = mic(si[a].y - si[b].y, f.L[1]);
      const dz = mic(si[a].z - si[b].z, f.L[2]);
      const d = Math.sqrt(dx * dx + dy * dy + dz * dz);
      if (d < minSiSi) minSiSi = d;
      if (d < 2.8) nShort++;
    }
  }
  // Si 配位数（O 邻居，cutoff 2.2）
  const cn = [0, 0, 0, 0, 0, 0, 0, 0];
  for (const s of si) {
    let c = 0;
    for (const o of ox) {
      const dx = mic(s.x - o.x, f.L[0]);
      const dy = mic(s.y - o.y, f.L[1]);
      const dz = mic(s.z - o.z, f.L[2]);
      if (dx * dx + dy * dy + dz * dz < 2.2 * 2.2) c++;
    }
    cn[Math.min(c, 7)]++;
  }
  if (minSiSi > 2.5) lesCount++; else hesCount++;
  console.log(`  ${String(f.step).padStart(6)}  ${minSiSi.toFixed(3).padStart(10)}  ${String(nShort).padStart(12)}  ${String(cn[3]).padStart(8)}  ${String(cn[4]).padStart(8)}  ${String(cn[5]).padStart(8)}`);
}

console.log('');
console.log(`LES 帧（最小 Si-Si > 2.5 Å）: ${lesCount} / ${frames.length}`);
console.log(`HES 帧（最小 Si-Si < 2.5 Å）: ${hesCount} / ${frames.length}`);
console.log('');
if (lesCount === 0) {
  console.log('❌ 整个熔化段都在 HES —— 淬火必然产生短 Si-Si 缺陷（边共享四面体 + 三配位 Si）');
  console.log('   Dechant et al. 2026 指出：缺陷不是冷却速率造成的，是从 HES 淬火造成的。');
} else if (hesCount === 0) {
  console.log('✅ 整个熔化段都在 LES —— 淬火应得到无缺陷玻璃');
} else {
  console.log('⚠️  HES/LES 交替 —— 淬火时刻落在哪一态决定结果，不可控');
}
