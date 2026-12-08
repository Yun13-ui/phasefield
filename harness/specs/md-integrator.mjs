// spec: md-integrator -- 积分器与势函数截断方案的正确性
//
// 这是所有 MD 结论的地基。判据是硬物理：NVE 下总能量必须守恒。
//
// 由来：我原来用"硬截断 LJ + 一阶 Euler"，跑了几十个实验。
// 后来换 Velocity-Verlet 反而更差，追下去发现根因是【势函数在 rc 处跳变】，
// 而不是积分器阶数。Verlet 忠实地跟踪跳变，Euler 靠数值耗散掩盖它。
import { define } from '../registry.mjs';
import { execFileSync } from 'node:child_process';
import { join } from 'node:path';

const ROOT = '/sdcard/dsh/phasefield';

function runTest() {
  const out = execFileSync('node', [join(ROOT, 'md/energy_test.mjs')],
    { encoding: 'utf8', timeout: 280000 });
  // 解析输出行： "❌ truncated/Verlet     dt=0.004  漂移 -3.443%"
  const rows = [];
  for (const line of out.split('\n')) {
    const m = line.match(/(✅|❌)\s+(\S+)\s+dt=(\S+)\s+漂移\s+(-?[\d.]+)%/);
    if (m) rows.push({ ok: m[1] === '✅', pot: m[2].split('/')[0], integrator: m[2].split('/')[1], dt: +m[3], drift: +m[4] });
  }
  const ratios = out.match(/truncated -> (\w+): ([\d.]+)x 改善/g) || [];
  return { rows, ratios, raw: out };
}

define('md-integrator', {
  description: 'NVE 能量守恒：积分器 + 势函数截断方案',
  params: { tol: 1.0 },
  files: ['md/energy_test.mjs', 'md/potential.mjs', 'harness/specs/md-integrator.mjs'],
  async run(p, as) {
    const { rows, ratios, raw } = runTest();
    if (!rows.length) throw new Error('解析失败，检查 energy_test.mjs 输出格式');

    const get = (pot, dt) => rows.find(r => r.pot === pot && r.dt === dt);

    // 判据 1：硬截断必须明显更差（证明这个检查有判别力）
    const tr4 = get('truncated', 0.004), sw4 = get('switched', 0.004);
    as.check('硬截断确实更差（检查有判别力）', Math.abs(tr4.drift) > Math.abs(sw4.drift) * 1.5,
      `truncated dt=0.004 漂移 ${tr4.drift}% vs switched ${sw4.drift}%`,
      { why: '如果两者差不多，说明这个测试测不出截断问题，也就无法用它来验收' });

    // 判据 2：switched 在 dt=0.002 必须达标
    const sw2 = get('switched', 0.002);
    as.check(`switched + dt=0.002 能量守恒 (<${p.tol}%)`, Math.abs(sw2.drift) < p.tol,
      `漂移 ${sw2.drift}%`,
      { why: 'NVE 总能量漂移超 1% 时，相分离/混合等结论可能是数值假象而非物理' });

    // 判据 3：shifted 也应达标（两种方案独立验证）
    const sh2 = get('shifted', 0.002);
    as.check(`shifted + dt=0.002 能量守恒 (<${p.tol}%)`, Math.abs(sh2.drift) < p.tol,
      `漂移 ${sh2.drift}%`,
      { why: '两个独立方案都达标，才排除是某个方案碰巧对上' });

    // 判据 4：改善倍数
    const tr2 = get('truncated', 0.002);
    const improve = Math.abs(tr2.drift) / Math.abs(sw2.drift);
    as.check('改善 > 5 倍', improve > 5,
      `truncated ${get('truncated', 0.002).drift}% -> switched ${sw2.drift}% (${improve.toFixed(1)}x)`,
      { why: '改善倍数太小说明截断不是主因，要另找原因' });

    return {
      grid: rows.map(r => ({ ...r })),
      improvements: ratios,
      verdict: `必须用 ${Math.abs(sw2.drift) < Math.abs(sh2.drift) ? 'switched' : 'shifted'} 截断 + dt<=0.002`,
      recommendation: '所有 MD 实验应使用 switched 势 + Velocity-Verlet + dt=0.002',
    };
  },
});
