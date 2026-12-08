// spec: pf-conserve -- 检查相场层的 φ 是否守恒（这决定它是 Cahn-Hilliard 还是 Allen-Cahn）
//
// 为什么要单独一个 spec：这是"方程族是否正确"的元问题。
// 如果不守恒，那么用液-气表面张力标定它就是错的，所有 R* 结论都要重新审视。
import { define } from '../registry.mjs';
import { readFileSync } from 'node:fs';
import { join } from 'node:path';

const ROOT = '/sdcard/dsh/phasefield';

function loadRestart(p) {
  const b = readFileSync(p);
  const N = b.readInt32LE(0), NF = b.readInt32LE(4);
  const tick = Number(b.readBigInt64LE(8));
  const hdr = [];
  for (let i = 0; i < 10; i++) hdr.push(b.readDoubleLE(16 + i * 8));
  const S = N + 2, s3 = S * S * S;
  let o = 96;
  const phi = new Float64Array(b.buffer, b.byteOffset + o, s3 * NF); o += s3 * NF * 8;
  const c = new Float64Array(b.buffer, b.byteOffset + o, s3);
  return { N, NF, S, s3, tick, hdr, phi, c };
}

function sumPhi(g) {
  let s = 0;
  for (let i = 0; i < g.s3; i++) for (let f = 0; f < g.NF; f++) s += g.phi[i * g.NF + f];
  return s;
}

define('pf-conserve', {
  description: '检查相场 phi 是否守恒（判断 Allen-Cahn vs Cahn-Hilliard）',
  params: { a: '/tmp/t200.bin', b: '/tmp/t800.bin', tol: 0.01 },
  files: ['src/pf.c', 'harness/specs/pf-conserve.mjs'],
  async run(p, as) {
    const A = loadRestart(p.a), B = loadRestart(p.b);
    const s0 = sumPhi(A), s1 = sumPhi(B);
    const change = Math.abs(s1 / s0 - 1);

    as.finite('sum(phi) 有限', s0, s1);
    const conserved = change < p.tol;
    as.check('φ 守恒（判定为 Cahn-Hilliard）', conserved,
      `sum(phi): ${s0.toExponential(4)} -> ${s1.toExponential(4)}，变化 ${(change * 100).toFixed(1)}%`,
      { why: 'φ 不守恒 => 实现是 Allen-Cahn（描述"有序度"），此时用液-气表面张力 γ_LV 标定 κ 在物理上不成立' });

    return {
      sumPhi0: s0, sumPhi1: s1, changePct: change * 100,
      verdict: conserved ? 'Cahn-Hilliard (守恒)' : 'Allen-Cahn (非守恒)',
      ticks: [A.tick, B.tick],
      gridN: A.N,
    };
  },
});
