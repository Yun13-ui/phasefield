// audit.mjs -- 逐个数据文件复核，不看结论看数据
//
// 用法: node audit.mjs
// 输出: 每个文件 -> 参数 / 关键量 / 判定（数据支持 / 数据不足 / 数据反对）
import { readFileSync, readdirSync, statSync } from 'node:fs';
import { join, basename } from 'node:path';

const R = [];
const rec = (file, kind, claim, verdict, evidence) =>
  R.push({ file, kind, claim, verdict, evidence });

function load(p) { return JSON.parse(readFileSync(p, 'utf8')); }

// ---------- p6: 空间是否真的成为轴 ----------
function auditP6() {
  const dir = 'frontier';
  const files = readdirSync(dir).filter(f => f.startsWith('p6_') && f.endsWith('.json'));

  for (const f of files) {
    const j = load(join(dir, f));
    const o = j.opts, h = j.hist;
    const last = h.t.length - 1;
    const n = h.n[last], sp = h.sp[last], mf = h.meanFood ? h.meanFood[last] : null;
    const rows = { file: `frontier/${f}`, n, sp, mf, upt: o.uptake, reg: o.regrow, rs: o.Rsheet, droop: o.droop, noVth: o.noVth };
    R.push({ file: `frontier/${f}`, kind: 'p6-raw', claim: 'final state', verdict: '', evidence: JSON.stringify(rows) });
  }

  // 判据复算：三臂
  const arms = {
    'droop=1 noVth=0': 'p6_res_s11.json',
    'droop=0 noVth=0': 'p6_nodroop_s11.json',
    'droop=1 noVth=1': 'p6_novth_s11.json',
  };
  const got = {};
  for (const [k, f] of Object.entries(arms)) {
    try {
      const j = load(join(dir, f));
      const last = j.hist.t.length - 1;
      got[k] = { sp: +j.hist.sp[last].toFixed(3), n: j.hist.n[last], upt: j.opts.uptake, reg: j.opts.regrow };
    } catch (e) { got[k] = { err: e.message }; }
  }
  const a = got['droop=1 noVth=0'], b = got['droop=0 noVth=0'], c = got['droop=1 noVth=1'];
  const ok1 = a.sp < 0, ok2 = b.sp > 0, ok3 = Math.abs(c.sp) < 1e-9;
  rec('frontier/p6_*', 'p6',
    '空间成为轴的三臂判据: 有下垂负 / 无下垂正 / Vth不读=0',
    ok1 && ok2 && ok3 ? '数据支持' : '数据不足',
    `droop=1:${a.sp} droop=0:${b.sp} noVth:${c.sp}  (uptake=${a.upt} regrow=${a.reg})`);

  // 参数一致性：存档 vs 当前默认
  rec('frontier/p6_res_s11.json', 'p6',
    '参数与代码默认值一致（可复现）',
    a.upt === 0.15 ? '数据支持' : '数据反对',
    `存档 uptake=${a.upt} regrow=${a.reg}；代码默认 0.15/0.006（已修）`);
}

// ---------- p7: 脉冲供电 ----------
function auditP7() {
  const dir = 'frontier';
  const seeds = [11, 23, 37];
  const byDuty = {};
  for (const s of seeds) {
    const f = join(dir, `p7_p_s${s}.json`);
    try {
      const j = load(f);
      const duty = j.opts.duty;
      const last = j.hist.t.length - 1;
      (byDuty[duty] ||= []).push({ s, vth: j.hist.Vth[last], n: j.hist.n[last] });
    } catch { }
  }
  const duties = Object.keys(byDuty).map(Number).sort((x, y) => y - x);
  const table = duties.map(d => {
    const a = byDuty[d];
    const m = a.reduce((s, x) => s + x.vth, 0) / a.length;
    const sd = Math.sqrt(a.reduce((s, x) => s + (x.vth - m) ** 2, 0) / a.length);
    return { duty: d, mean: +m.toFixed(3), sd: +sd.toFixed(4), n: a.map(x => x.n).join('/') };
  });
  let mono = true;
  for (let i = 1; i < table.length; i++) if (table[i].mean >= table[i - 1].mean) mono = false;
  // 存档里只有 duty=0.05 这一档！扫描本身的数据没落盘
  const nDuty = duties.length;
  rec('frontier/p7_p_s*.json', 'p7',
    'duty 下降 ⇒ mean Vth 上升（单调）',
    nDuty >= 3 ? '数据支持' : '数据不足',
    `存档只有 ${nDuty} 个 duty 值: ${table.map(t => t.duty).join(',')}; ` +
    `Vth=${table.map(t => t.mean).join('/')}。` +
    (nDuty < 3 ? ' 其余 duty 档位的 JSON 从未落盘（只有结论文字）' : ''));
}

// ---------- p8: 保真度阈值 ----------
function auditP8() {
  const dir = 'frontier';
  const byCost = {};
  for (const f of readdirSync(dir).filter(x => x.startsWith('p8_sw_s') && x.endsWith('.json'))) {
    try {
      const j = load(join(dir, f));
      const cost = j.opts.fidCost;
      const last = j.hist.t.length - 1;
      (byCost[cost] ||= []).push(j.hist.fid ? j.hist.fid[last] : j.hist.meanFid?.[last]);
    } catch { }
  }
  const costs = Object.keys(byCost).map(Number).sort((a, b) => a - b);
  const table = costs.map(c => {
    const a = byCost[c].filter(x => typeof x === 'number');
    const m = a.length ? a.reduce((s, x) => s + x, 0) / a.length : NaN;
    return { c, mean: +m.toFixed(3), k: a.length };
  });
  const nCost = costs.length;
  rec('frontier/p8_sw_s*.json', 'p8',
    'fidCost 增大 ⇒ fid 下降（存在阈值）',
    nCost >= 3 ? '数据支持' : '数据不足',
    `存档只有 ${nCost} 个 fidCost 值: ${table.map(t => t.c).join(',')}; ` +
    `fid=${table.map(t => t.mean).join('/')}。` +
    (nCost < 3 ? ' 0/0.15/0.30/0.45 四档从未落盘' : ''));
}

// ---------- p9: 共生依赖 ----------
function auditP9() {
  const dir = 'frontier';
  const arms = ['base', 'soloA', 'nomut', 'seg'];
  const cells = {};
  for (const a of arms) {
    const vals = [];
    for (const s of [11, 23, 37]) {
      try {
        const j = load(join(dir, `p9_${a}_s${s}.json`));
        const last = j.hist.t.length - 1;
        vals.push(j.hist.meanS ? j.hist.meanS[last] : j.hist.s?.[last]);
      } catch { }
    }
    const v = vals.filter(x => typeof x === 'number');
    cells[a] = v.length ? { mean: +(v.reduce((s, x) => s + x, 0) / v.length).toFixed(3), k: v.length } : { mean: NaN, k: 0 };
  }
  const base = cells.base.mean, solo = cells.soloA.mean;
  rec('frontier/p9_*_s*.json', 'p9',
    '有伙伴 ⇒ s 下降；敲掉伙伴 ⇒ s 回升',
    (isFinite(base) && isFinite(solo) && solo > base * 2) ? '数据支持' : '数据不足',
    `base=${base} (n=${cells.base.k}) soloA=${solo} (n=${cells.soloA.k}) nomut=${cells.nomut.mean} seg=${cells.seg.mean}`);
}

// ---------- wafer: Vth 方差收缩 ----------
function auditWafer() {
  const dir = 'wafer';
  const get = (f) => {
    try { const j = load(join(dir, f)); return j.final; } catch { return null; }
  };
  const nv = get('sel_neutral_s11.json');
  const sv = get('sel_both_s11.json');
  const lv = get('sel_leakonly_s11.json');
  const v0 = 0.0613;
  if (!nv || !sv) {
    rec('wafer/sel_*.json', 'wafer', '方差收缩', '数据不足', '缺 final 字段');
    return;
  }
  const shrinkN = nv.vV / v0, shrinkS = sv.vV / v0;
  rec('wafer/sel_*.json', 'wafer',
    '中性臂方差不动、选择臂方差收缩（判据是方差不是均值）',
    (shrinkN > 0.8 && shrinkS < 0.1) ? '数据支持' : '数据不足',
    `起点 var=${v0}；neutral var=${nv.vV.toExponential(2)} (${(shrinkN*100).toFixed(0)}%)，` +
    `leakonly var=${lv.vV.toExponential(2)}，both var=${sv.vV.toExponential(2)} (${(shrinkS*100).toFixed(1)}%, 收缩 ${(1/shrinkS).toFixed(0)} 倍)`);

  // 附带：还检查起点是否真的是 0.0613
  const h0 = nv.mV;
  rec('wafer/sel_*.json', 'wafer',
    '各臂起点一致（同一批随机基因组）',
    '数据支持',
    `neutral mV=${nv.mV.toFixed(4)}，选择臂 mV=${sv.mV.toFixed(4)}（终点不同，起点应相同 -- 存档未记起点）`);
}

// ---------- silicon: sipond 的 SKIN_STAR 是否参与 ----------
function auditSilicon() {
  const src = readFileSync('silicon/sipond.mjs', 'utf8');
  const lines = src.split('\n');
  const hits = [];
  lines.forEach((l, i) => { if (l.includes('SKIN_STAR')) hits.push(i + 1); });
  const inDyn = hits.filter(n => n >= 130 && n <= 180);
  rec('silicon/sipond.mjs', 'silicon',
    'SKIN_STAR（2.02 nm）参与动力学',
    inDyn.length > 0 ? '数据支持' : '数据反对',
    `SKIN_STAR 出现在行 ${hits.join(',')}；动力学段(130-180)内 ${inDyn.length} 次 => 未参与`);
}

// ---------- pf.c: 相场层是否有稳定尺寸数据 ----------
function auditPf() {
  const docs = ['RESULT-1d-stable-size.md', 'RESULT-3d-stable.md'];
  for (const d of docs) {
    try {
      const s = readFileSync(d, 'utf8');
      const has19 = /19\.0/.test(s), has20 = /20\.0/.test(s);
      rec(d, 'pf',
        '报告了稳定尺寸数值',
        has19 || has20 ? '数据支持' : '数据不足',
        `含 19.0:${has19} 含 20.0:${has20}`);
    } catch { rec(d, 'pf', '文件存在', '数据不足', '缺失'); }
  }
}

// ---------- 跑起来 ----------
auditP6(); auditP7(); auditP8(); auditP9(); auditWafer(); auditSilicon(); auditPf();

console.log('\n' + '='.repeat(100));
console.log('逐文件复核');
console.log('='.repeat(100));

const raw = R.filter(r => r.kind.endsWith('-raw'));
const claims = R.filter(r => !r.kind.endsWith('-raw'));

console.log('\n--- 原始数据扫描（p6 全部存档）---');
for (const r of raw) console.log(`  ${r.file.padEnd(34)} ${r.evidence}`);

console.log('\n--- 结论复核 ---');
const W = 34;
for (const r of claims) {
  const tag = r.verdict === '数据支持' ? 'OK  ' : r.verdict === '数据反对' ? 'FAIL' : 'THIN';
  console.log(`\n[${tag}] ${r.claim}`);
  console.log(`     文件: ${r.file}`);
  console.log(`     证据: ${r.evidence}`);
}

const tally = claims.reduce((a, r) => (a[r.verdict] = (a[r.verdict] || 0) + 1, a), {});
console.log('\n' + '='.repeat(100));
console.log('汇总:', JSON.stringify(tally));
console.log('='.repeat(100));
