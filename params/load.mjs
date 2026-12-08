// 参数加载器：读 schema，算 derived（支持 derived 依赖 derived），导出扁平常量 + 可引用性判定
//
// 关键设计：每个 derived 可以带 applicable_when。加载器不猜，只报告
// "在当前参数下，哪些判据适用、哪些不适用"。这是为了防止把
// Dirichlet 浴的阈值公式拿去判 chemostat 的稳定性。
import { readFileSync } from 'node:fs';

const MATH = ['sqrt', 'exp', 'log', 'pow', 'abs'];

export function loadParams(path, layer) {
  const j = JSON.parse(readFileSync(path, 'utf8'));
  const L = j.layers[layer];
  if (!L) throw new Error(`no layer ${layer} in ${path}`);

  // 扁平化 base values
  const v = {};
  for (const grp of ['grid', 'time', 'boundary', 'physics']) {
    if (!L[grp]) continue;
    for (const [k, spec] of Object.entries(L[grp])) v[k] = spec.value;
  }

  // derived：可能互相依赖（a 依赖 w），迭代到收敛
  const derived = {};
  const pending = Object.entries(L.derived || {});
  let guard = 0;
  while (pending.length && guard++ < 20) {
    for (let i = pending.length - 1; i >= 0; i--) {
      const [k, spec] = pending[i];
      const scope = { ...v, ...derived };
      const need = Object.keys(scope);
      try {
        const f = new Function(...need, ...MATH, `return ${spec.formula};`);
        derived[k] = f(...need.map(n => scope[n]), Math.sqrt, Math.exp, Math.log, Math.pow, Math.abs);
        pending.splice(i, 1);
      } catch { /* 依赖未就绪，下轮再试 */ }
    }
  }
  if (pending.length) throw new Error(`unresolved derived: ${pending.map(([k]) => k).join(', ')}`);

  return {
    ...v, derived,
    _citable: L.verdict?.citable ?? [],
    _notCitable: L.verdict?.not_citable ?? [],
    _warnings: L.verdict?.warnings ?? [],
    _raw: L,
  };
}

export function summarize(p) {
  const d = p.derived || {};
  const L = [];
  L.push(`w          = ${d.w.toFixed(3)} cells      (sqrt(2*kappa))`);
  L.push(`lambda_s   = ${d.lambda_s.toFixed(1)} cells      (sqrt(D/ksrc))`);
  L.push(`a          = ${d.a.toExponential(2)} 1/cells   (gamma*w/D)`);
  L.push(`lam/(a*k)  = ${d.lam_over_ak.toFixed(1)}`);
  L.push('');

  if (p.chemo === 0) {
    L.push(`[Dirichlet bath]  threshold = ${d.threshold_bath.toFixed(2)}`);
    L.push(`                  actual    = ${d.lam_over_ak.toFixed(1)}  ->  ` +
      (d.lam_over_ak > d.threshold_bath ? 'ABOVE: stable size exists' : 'BELOW: no stable size'));
  } else {
    L.push(`[chemostat]       c_if_floor = ${d.c_if_floor.toFixed(4)}   cth = ${p.cth}`);
    L.push(`                  ->  ` +
      (d.c_if_floor < p.cth ? 'floor < cth: stable size EXISTS' : 'floor > cth: never stops growing'));
    L.push(`                  margin = ${((1 - d.c_if_floor / p.cth) * 100).toFixed(1)}%`);
    L.push(`                  NOTE  threshold_bath = ${d.threshold_bath.toFixed(1)} does NOT apply (chemo=1)`);
  }

  const boxR = p.N / 2 / d.lambda_s;
  L.push('');
  L.push(`box/lambda_s = ${boxR.toFixed(2)}            ` +
    (boxR > 3 ? 'OK (>3)' : 'TOO SMALL: size squeezed by box'));
  return L.join('\n');
}

if (process.argv[1] && process.argv[1].endsWith('load.mjs')) {
  const p = loadParams(new URL('./schema.json', import.meta.url), 'S0');
  console.log(summarize(p));
  console.log('\ncitable    :', p._citable.join(', '));
  console.log('not cite   :', p._notCitable.join(', '));
  console.log('warnings   :', p._warnings.join('; '));
}
