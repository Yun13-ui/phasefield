// spec: md-phase -- 自动判定 MD 构型是液态还是固态
//
// 判据（三条独立，全部要过才算液态）：
//   1. 密度剖面振荡 < 15%（液体的体相是平坦的；晶体的层状结构会产生 >50% 振荡）
//   2. 扩散系数 D > 0.01 σ²/τ（固体在 T<0.5 时 D ~ 1e-4）
//   3. 密度接近该温度的饱和液相密度 ρ_L（偏差 < 20%）
//
// 为什么需要它：我曾经跑了半天 γ，从未验证过"它是不是液体"。
// 结果是晶体（振荡 56%，周期 0.916σ = 晶格层间距）。
import { define } from '../registry.mjs';
import { readFileSync } from 'node:fs';

define('md-phase', {
  description: '判定构型是液态还是固态（三条独立判据）',
  params: {
    profile: '',          // JSON: [{z, rho}, ...]
    rhoL: 0.7892,         // 该温度 NIST 饱和液相密度
    D: -1,                // 扩散系数（可选，-1 表示未测）
    oscTol: 0.15,
    rhoTol: 0.20,
  },
  files: ['harness/specs/md-phase.mjs'],
  async run(p, as) {
    if (!p.profile) throw new Error('需要 profile=<path.json>（[{z,rho},...]）');
    const prof = JSON.parse(readFileSync(p.profile, 'utf8'));
    if (!Array.isArray(prof) || prof.length < 10) throw new Error('profile 太短');

    // 体相 = rho > 50% 最大值
    const rhoMax = Math.max(...prof.map(q => q.rho));
    const bulk = prof.filter(q => q.rho > 0.5 * rhoMax);
    const mean = bulk.reduce((a, q) => a + q.rho, 0) / bulk.length;
    const osc = (Math.max(...bulk.map(q => q.rho)) - Math.min(...bulk.map(q => q.rho))) / mean;

    // 峰间距（晶体特征）
    const peaks = [];
    for (let i = 1; i < bulk.length - 1; i++)
      if (bulk[i].rho > bulk[i - 1].rho && bulk[i].rho > bulk[i + 1].rho) peaks.push(bulk[i].z);
    const spacings = [];
    for (let i = 1; i < peaks.length; i++) spacings.push(peaks[i] - peaks[i - 1]);
    const meanSpacing = spacings.length ? spacings.reduce((a, b) => a + b, 0) / spacings.length : NaN;

    as.finite('体相密度有限', mean);
    as.check('体相密度剖面平坦（液体判据）', osc < p.oscTol,
      `振荡 ${(osc * 100).toFixed(0)}% (容差 ${(p.oscTol * 100).toFixed(0)}%)，峰间距 ${isFinite(meanSpacing) ? meanSpacing.toFixed(2) + 'σ' : 'n/a'}`,
      { why: '晶体有周期等于层间距的密度振荡，液体没有。我曾把振荡 56% 的晶体当成液体跑了半天 γ' });

    as.rel('体相密度≈ρ_L', mean, p.rhoL, p.rhoTol, {
      why: '超过 ρ_L 说明被压缩，可能进入固-液共存区' });

    if (p.D >= 0) {
      as.range('扩散系数 D（液体判据）', p.D, 0.01, 10, {
        why: '3D LJ 液相在 T=0.85 的 D≈0.05；固体 D<0.001' });
    } else {
      as.check('扩散系数已测量', false, '未提供 D，无法排除"高振荡但仍在扩散"的情况',
        { level: 'WARN', why: '建议用 MSD 测 D 作为独立证据' });
    }

    const isLiquid = osc < p.oscTol && Math.abs(mean / p.rhoL - 1) < p.rhoTol && (p.D < 0 || p.D > 0.01);
    return {
      rhoBulk: mean, oscillationPct: osc * 100, meanPeakSpacing: meanSpacing,
      D: p.D, verdict: isLiquid ? '液态' : '固态/晶体',
      nBulkBins: bulk.length, nPeaks: peaks.length,
    };
  },
});
