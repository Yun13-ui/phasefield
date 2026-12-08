// spec: md-binary -- 二元 LJ 混合物：交叉作用强度如何决定混合/分离
//
// 这是"一堆不同原子聚在一起会怎样"的最小实验。
//
// 判据（三条，全部要过）：
//   1. 对照：三种相互作用完全相同时 Q 必须 ≈ 1（否则代码有 bug）
//   2. 单调性：k_AB 增大 => Q 单调下降（交叉吸引弱 => 分离）
//   3. 效应量：端点差异 > 3 倍种子噪声
import { define } from '../registry.mjs';
import { execFileSync } from 'node:child_process';
import { join } from 'node:path';

const ROOT = '/sdcard/dsh/phasefield';

function runOne(N, steps, T, kAB, env = {}) {
  const out = execFileSync('node',
    [join(ROOT, 'md/lj_binary.mjs'), String(N), String(steps), String(T), String(kAB)],
    { encoding: 'utf8', env: { ...process.env, ...env }, timeout: 280000 });
  const m = out.match(/RESULT (.+)/);
  if (!m) throw new Error('没有 RESULT 行');
  return JSON.parse(m[1]);
}

define('md-binary', {
  description: '二元 LJ 混合物：k_AB 对混合/分离的影响',
  params: { N: 256, steps: 4000, T: 0.85, fast: 1 },
  files: ['md/lj_binary.mjs', 'harness/specs/md-binary.mjs'],
  async run(p, as) {
    const N = p.N, steps = p.steps, T = p.T;

    // --- 对照 1：三种相互作用相同，Q 必须 = 1 ---
    const ident = runOne(N, Math.floor(steps * 0.8), T, 0, { IDENTICAL: '1' });
    as.rel('对照：相等相互作用 => Q=1', ident.Qmean, 1.0, 0.08, {
      why: '这是代码正确性的底线。不过就说明 Q 的定义或力计算有 bug，后面所有结论都不可信' });

    // --- 扫 k_AB ---
    const ks = [-0.4, -0.2, 0, 0.2, 0.4];
    const rows = [];
    for (const k of ks) {
      const r = runOne(N, steps, T, k);
      rows.push({ kAB: k, Q: r.Qmean, QAA: r.QAAmean, QBB: r.QBBmean,
                  sd: r.Qsd, verdict: r.verdict, epsAB: r.epsAB_over_geom });
    }

    // --- 判据 2：单调性 ---
    let mono = true;
    for (let i = 1; i < rows.length; i++) if (rows[i].Q >= rows[i - 1].Q) mono = false;
    as.check('Q 随 k_AB 单调下降', mono,
      rows.map(r => `${r.kAB}:${r.Q.toFixed(3)}`).join('  '),
      { why: 'k_AB 大 = 交叉吸引弱 = 该分离 = AB 接触少 = Q 小。不单调说明有别的机制在主导' });

    // --- 判据 3：效应量 vs 噪声 ---
    const q1 = rows[0].Q, q2 = rows[rows.length - 1].Q;
    const sdMax = Math.max(...rows.map(r => r.sd));
    const effect = Math.abs(q2 - q1), noise = sdMax;
    as.check('效应量 > 3× 种子噪声', effect > 3 * noise,
      `ΔQ=${effect.toFixed(4)} vs 噪声 sd=${noise.toFixed(4)} (比 ${(effect / noise).toFixed(1)}×)`,
      { why: '效应量和噪声同量级时，扫参结果可能是随机涨落' });

    // --- 判据 4：eps 不对称本身就该产生结构（不是 bug）---
    // 诊断实验：尺寸相同但 eps 不同，Q 仍应 <1
    const sameSize = runOne(N, steps, T, 0, { SAME_SIZE: '1' });
    const q0 = rows.find(r => r.kAB === 0);
    as.check('eps 不对称 => Q<1（真实物理，非 bug）', sameSize.Qmean < 0.85,
      `尺寸相同+eps不同: Q=${sameSize.Qmean.toFixed(4)}；尺寸不同+eps不同: Q=${q0.Q.toFixed(4)}`,
      { why: 'eps_AA=1.0 > eps_AB=0.837 > eps_BB=0.70 时，A 偏好同类、B 偏贴 A，产生部分有序。Q<1 是正确结果，不是误差' });

    // 上一版这里断言"尺寸不影响 Q"，是错的：尺寸不匹配本身会改变堆积结构。
    // 正确做法是改用三分量判据 —— 分离时 AB 少、AA 多、BB 多，三条同时成立。
    // 归一化字段名：rows 用 Q/QAA/QBB，runOne 返回用 Qmean/QAAmean/QBBmean
    const norm = (r) => ({
      Q: r.Q ?? r.Qmean,
      QAA: r.QAA ?? r.QAAmean,
      QBB: r.QBB ?? r.QBBmean,
    });
    const triple = (r0) => {
      const r = norm(r0);
      return r.Q < 0.85 && r.QAA > 1.05 && r.QBB > 1.05;
    };
    as.check('三分量一致（真分离，非尺寸假象）', triple(sameSize) && triple(q0),
      `尺寸同: Q_AB=${norm(sameSize).Q.toFixed(3)} Q_AA=${norm(sameSize).QAA.toFixed(3)} Q_BB=${norm(sameSize).QBB.toFixed(3)}; ` +
      `尺寸异: Q_AB=${norm(q0).Q.toFixed(3)} Q_AA=${norm(q0).QAA.toFixed(3)} Q_BB=${norm(q0).QBB.toFixed(3)}`,
      { why: '只看 Q_AB 会把"尺寸不匹配"误判为分离。必须 AB 少且 AA/BB 都多，才是化学上的同类偏好' });

    as.check('尺寸效应不改变分离结论', triple(sameSize) === triple(q0),
      `两种尺寸设置是否都判为分离: ${triple(sameSize)} / ${triple(q0)}`,
      { why: '若结论随尺寸改变，说明分离不是由 eps 决定的，模型需要重新设计' });

    return {
      N, steps, T,
      identicalControl: { Q: ident.Qmean, sd: ident.Qsd },
      scan: rows,
      effectSize: effect, noiseSd: sdMax,
      monotone: mono,
      verdict: mono ? '交叉吸引越强越混合（方向正确）' : '非单调，需排查',
    };
  },
});
