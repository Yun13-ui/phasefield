// 汇总 HES/LES 扫描：每个温度点判"熔体是否进入过低能态"
import { readFileSync, existsSync, readdirSync } from 'node:fs';
import { join } from 'node:path';

const dir = process.argv[2] || 'hl';
if (!existsSync(dir)) {
  console.error(`❌ 目录不存在: ${dir}`);
  process.exit(2);
}

const subs = readdirSync(dir).filter((d) => /^hesles-\d+K$/.test(d));
if (subs.length === 0) {
  console.error(`❌ ${dir} 下没有 hesles-*K 目录`);
  process.exit(2);
}

const rows = [];
for (const s of subs) {
  const temp = +s.match(/hesles-(\d+)K/)[1];
  const txt = join(dir, s, 'md', 'hesles.txt');
  const alt = join(dir, s, 'hesles.txt');
  const p = existsSync(txt) ? txt : existsSync(alt) ? alt : null;
  if (!p) { rows.push({ temp, error: '缺 hesles.txt' }); continue; }

  const t = readFileSync(p, 'utf8');
  const lesM = t.match(/LES 帧（最小 Si-Si > 2\.5 Å）:\s*(\d+)\s*\/\s*(\d+)/);
  const hesM = t.match(/HES 帧（最小 Si-Si < 2\.5 Å）:\s*(\d+)\s*\/\s*(\d+)/);

  // 从表格里取最小 Si-Si 的最小值/最大值
  const vals = [...t.matchAll(/^\s+\d+\s+([\d.]+)\s+\d+\s+\d+\s+\d+\s+\d+\s*$/gm)].map((m) => +m[1]);
  const minOfMin = vals.length ? Math.min(...vals) : NaN;
  const maxOfMin = vals.length ? Math.max(...vals) : NaN;

  // 末帧 3/4/5 配位
  const last = t.match(/^\s+(\d+)\s+[\d.]+\s+\d+\s+(\d+)\s+(\d+)\s+(\d+)\s*$/gm);
  let lastRow = null;
  if (last && last.length) {
    const p2 = last[last.length - 1].trim().split(/\s+/).map(Number);
    lastRow = { step: p2[0], minSiSi: p2[1], cn3: p2[3], cn4: p2[4], cn5: p2[5] };
  }

  rows.push({
    temp,
    les: lesM ? +lesM[1] : null,
    total: lesM ? +lesM[2] : null,
    hes: hesM ? +hesM[1] : null,
    minOfMin, maxOfMin, lastRow,
  });
}

rows.sort((a, b) => a.temp - b.temp);

console.log('');
console.log('='.repeat(78));
console.log('HES / LES 判定（Dechant et al., JPCC 2026）');
console.log('  HES = 最小 Si-Si ≈ 2.3 Å（有短键 → 淬火必产生缺陷）');
console.log('  LES = 最小 Si-Si ≈ 2.6 Å（无缺陷）');
console.log('='.repeat(78));
console.log('');
console.log('   T(K)   LES帧/总帧   最小Si-Si范围(Å)   末帧 3配位 4配位 5配位   判定');
console.log('   ' + '-'.repeat(74));

let anyLes = false;
for (const r of rows) {
  if (r.error) {
    console.log(`   ${String(r.temp).padStart(5)}   ❌ ${r.error}`);
    continue;
  }
  const frac = r.total ? (r.les / r.total) : 0;
  let verdict;
  if (frac === 0) verdict = '❌ 全程 HES';
  else if (frac === 1) { verdict = '✅ 全程 LES'; anyLes = true; }
  else { verdict = `⚠️  交替 ${(frac * 100).toFixed(0)}%`; anyLes = true; }
  const lr = r.lastRow;
  const cnStr = lr ? `${String(lr.cn3).padStart(6)} ${String(lr.cn4).padStart(5)} ${String(lr.cn5).padStart(5)}` : '     -     -     -';
  console.log(
    `   ${String(r.temp).padStart(5)}   ${String(r.les).padStart(3)}/${String(r.total).padEnd(4)}   ` +
    `${r.minOfMin.toFixed(2)} ~ ${r.maxOfMin.toFixed(2)}`.padStart(15) + `   ${cnStr}   ${verdict}`
  );
}

console.log('');
if (!anyLes) {
  console.log('❌ 所有温度点全程 HES —— 熔化条件（温度/时间/恒温器）需要重调，');
  console.log('   淬火得到的玻璃必然含短 Si-Si 缺陷（三配位 Si + 边共享四面体）。');
  console.log('   这不是冷却速率的问题，是从 HES 淬火的问题。');
  // 刻意不退出非零：'全部是 HES' 是合法科学结论，不是 CI 故障。
  // （同 meltpoint_point.mjs 的约定：只有缺文件/格式错才 exit 2。）
} else {
  console.log('✅ 至少有一个温度点进入过 LES —— 该条件可用于制备无缺陷玻璃。');
}
