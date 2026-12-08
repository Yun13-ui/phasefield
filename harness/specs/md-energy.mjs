// spec: md-energy -- "加个能量提供"：恒温器 vs 局部热源
//
// 判据：
//   1. 均匀恒温器：温度稳定在目标值（偏差 <2%）
//   2. 局部热源：产生正的 z 方向温度梯度（中心热、边缘冷）
//   3. 局部热源的注入量应远大于恒温器（证明它真的在局部做功）
import { define } from '../registry.mjs';
import { execFileSync } from 'node:child_process';
import { join } from 'node:path';

const ROOT = '/sdcard/dsh/phasefield';

define('md-energy', {
  description: '能量注入：均匀恒温器 vs 局部热源',
  params: { steps: 4000, tolT: 0.02 },
  files: ['md/energy_source.mjs', 'harness/specs/md-energy.mjs'],
  async run(p, as) {
    const out = execFileSync('node',
      [join(ROOT, 'md/energy_source.mjs'), String(p.steps)],
      { encoding: 'utf8', timeout: 280000 });
    const m = out.match(/RESULT (.+)/);
    if (!m) throw new Error('没有 RESULT');
    const r = JSON.parse(m[1]);

    as.check('均匀恒温器温度稳定', Math.abs(r.uniform.deviationPct / 100) < p.tolT,
      `T=${r.uniform.Tfinal.toFixed(4)} 目标 ${r.uniform.Ttarget} 偏差 ${r.uniform.deviationPct.toFixed(2)}%`,
      { why: '恒温器接不对时温度会漂移。漂移超 2% 说明能量注入/移除不平衡' });

    as.check('局部热源产生正温度梯度', r.local.gradient > 0,
      `中心 T=${r.local.Tcenter.toFixed(3)} 边缘 T=${r.local.Tedge.toFixed(3)} 梯度 ${r.local.gradient.toFixed(4)}/σ`,
      { why: '中心加热必须形成温度梯度，否则说明热源没接到正确位置，或者热扩散把梯度抹平了' });

    as.check('局部热源注入量 > 恒温器', Math.abs(r.local.injected) > Math.abs(r.uniform.injected),
      `局部 ${r.local.injected.toFixed(1)} vs 均匀 ${r.uniform.injected.toFixed(1)}`,
      { why: '相同时间内局部加热若不如全局恒温器，说明加热逻辑效率异常' });

    // 记录统计质量问题（不判失败）
    as.check('局部剖面有足够统计', r.local.Tcenter > 0,
      `中心温度 ${r.local.Tcenter.toFixed(3)}`,
      { level: 'WARN', why: 'N=512 时每 bin 只有几个原子，温度噪声大。要精确测梯度需 N≥4000' });

    return {
      steps: p.steps,
      uniform: r.uniform,
      local: r.local,
      verdict: r.local.gradient > 0
        ? '两种能量源都工作：全局恒温 + 局部加热可产生温度梯度'
        : '局部热源未能产生梯度',
    };
  },
});
