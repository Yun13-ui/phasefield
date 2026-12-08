// selftest.mjs -- harness 自身的回归测试
// 核心思想：用已知答案的输入，验证判定器给出正确结论
import { Asserts, FATAL, WARN } from '../assert.mjs';

let pass = 0, fail = 0;
const t = (name, fn) => {
  try { fn(); console.log(`  ✅ ${name}`); pass++; }
  catch (e) { console.log(`  ❌ ${name}\n      ${e.message}`); fail++; }
};
const eq = (a, b, msg) => { if (JSON.stringify(a) !== JSON.stringify(b)) throw new Error(`${msg}: 期望 ${JSON.stringify(b)}，得到 ${JSON.stringify(a)}`); };

console.log('=== Asserts 基础行为 ===\n');

t('check 记录 pass/fail', () => {
  const as = new Asserts();
  as.check('x', true, 'ok');
  as.check('y', false, 'bad');
  eq(as.list.length, 2, '条数');
  eq(as.allPass, false, 'allPass');
});

t('FATAL 失败 => valid=false', () => {
  const as = new Asserts();
  as.check('fatal', false, 'x', { level: FATAL });
  eq(as.valid, false, 'valid');
  eq(as.fatalFails.length, 1, 'fatalFails');
});

t('WARN 失败 => valid 仍为 true', () => {
  const as = new Asserts();
  as.check('warn', false, 'x', { level: WARN });
  eq(as.valid, true, 'valid 应仍为 true');
  eq(as.warnFails.length, 1, 'warnFails');
});

t('range 边界：含端点', () => {
  const as = new Asserts();
  as.range('lo', 1, 1, 2);
  as.range('hi', 2, 1, 2);
  eq(as.allPass, true, '端点应通过');
});

t('range 越界', () => {
  const as = new Asserts();
  as.range('out', 2.1, 1, 2);
  eq(as.allPass, false, '越界应失败');
});

t('rel 相对误差', () => {
  const as = new Asserts();
  as.rel('near', 1.04, 1.0, 0.05);   // 4% < 5%
  eq(as.allPass, true, '4% 应通过');
  const as2 = new Asserts();
  as2.rel('far', 1.06, 1.0, 0.05);   // 6% > 5%
  eq(as2.allPass, false, '6% 应失败');
});

t('finite 抓 NaN', () => {
  const as = new Asserts();
  as.finite('nan', 1, NaN, 3);
  eq(as.allPass, false, 'NaN 应被抓');
});

t('NaN 在 range 里失败', () => {
  const as = new Asserts();
  as.range('nan', NaN, 0, 1);
  eq(as.allPass, false, 'NaN 应失败');
});

console.log('\n=== 已知答案的判定场景 ===\n');

// 晶体剖面：周期性振荡
t('晶体剖面被判非平坦', () => {
  const as = new Asserts();
  // 模拟晶体：rho 在 0.5-1.5 之间振荡，周期 0.9
  const bulk = [];
  for (let i = 0; i < 30; i++) bulk.push({ z: i * 0.9, rho: 1.0 + 0.5 * Math.cos(Math.PI * i) });
  const mean = bulk.reduce((a, q) => a + q.rho, 0) / bulk.length;
  const osc = (Math.max(...bulk.map(q => q.rho)) - Math.min(...bulk.map(q => q.rho))) / mean;
  as.check('平坦', osc < 0.15, `振荡 ${(osc * 100).toFixed(0)}%`);
  eq(as.allPass, false, '晶体不该判为平坦');
});

t('液体剖面被判平坦', () => {
  const as = new Asserts();
  const bulk = [];
  for (let i = 0; i < 30; i++) bulk.push({ z: i, rho: 0.79 + (i % 3) * 0.01 });
  const mean = bulk.reduce((a, q) => a + q.rho, 0) / bulk.length;
  const osc = (Math.max(...bulk.map(q => q.rho)) - Math.min(...bulk.map(q => q.rho))) / mean;
  as.check('平坦', osc < 0.15, `振荡 ${(osc * 100).toFixed(0)}%`);
  eq(as.allPass, true, '液体应判平坦');
});

// 温度因子 bug 的回归测试
t('温度算错因子2能被抓', () => {
  const as = new Asserts();
  const N = 100;
  // 构造 vx 使得 2KE/(3N) = 0.85（正确）
  const v = Math.sqrt(0.85 * 3 * N / (2 * N));   // 每分量速度
  const vx = new Float64Array(N).fill(v);
  let ke = 0; for (let i = 0; i < N; i++) ke += vx[i] * vx[i];
  const Tcorrect = 2 * ke / (3 * N);
  const Tbuggy = ke / (3 * N);
  as.rel('温度', Tcorrect, 0.85, 0.01);
  eq(as.allPass, true, `正确公式应通过 (T=${Tcorrect.toFixed(3)})`);
  const dev = Math.abs(Tbuggy / 0.85 - 1);
  eq(dev >= 0.49, true, `错误公式偏差应≈50% (实际 ${(dev*100).toFixed(1)}%)`);
});

console.log('\n=== 断言库防漏报 ===\n');

t('detail=undefined 必须判失败', () => {
  const as = new Asserts();
  const obj = {};   // 模拟上游计算失败
  as.check('测试', true, obj.missing, {});
  eq(as.allPass, false, 'detail undefined 不该通过');
});

t('detail 含 undefined 必须判失败', () => {
  const as = new Asserts();
  const v = {};
  as.check('测试', true, `值=${v.x}`, {});
  eq(as.allPass, false, '字符串含 undefined 不该通过');
});

t('detail 含 NaN 必须判失败', () => {
  const as = new Asserts();
  as.check('测试', true, `值=${0/0}`, {});
  eq(as.allPass, false, '字符串含 NaN 不该通过');
});

t('WARN + undefined 升级为 FATAL', () => {
  const as = new Asserts();
  as.check('测试', false, undefined, { level: WARN });
  eq(as.valid, false, '无法求值的 WARN 应升级为致命');
});

t('0 项断言不算通过（防假绿）', () => {
  const as = new Asserts();
  eq(as.valid, false, '空断言集 valid 应为 false');
  eq(as.allPass, false, '空断言集 allPass 应为 false');
  eq(as.summary().includes('没有任何断言'), true, 'summary 应提示无断言');
});

t('0 项断言时 summary 不是绿', () => {
  const as = new Asserts();
  eq(as.summary().startsWith('❌'), true, 'summary 应以 ❌ 开头');
});

console.log(`\n${'─'.repeat(50)}`);
console.log(`通过 ${pass}, 失败 ${fail}`);
process.exit(fail ? 1 : 0);
