// 静态检查 LAMMPS input：变量自洽 + fix 配对 + **指令顺序**
//
// 顺序检查是补上来的：2026-12-09 那次 CI 失败就是
// pair_coeff 写在了 read_data 之前 →
// ERROR: Pair_coeff command before simulation box is defined
// 变量检查完全看不出这类错，必须按"前置条件"逐条判。
import { readFileSync } from 'node:fs';
const f = process.argv[2];
const raw = readFileSync(f, 'utf8').split('\n');

// 去掉注释（行首 # 整行；行内 " #" 之后）
const lines = raw.map((l, i) => ({
  no: i + 1,
  t: l.replace(/(^|\s)#.*$/, '').trim(),
})).filter((l) => l.t);

const defined = new Map();
const used = [];

for (const { no, t } of lines) {
  const def = t.match(/^variable\s+(\w+)\s+(\w+)/);
  if (def) defined.set(def[1], { kind: def[2], line: no });
  for (const m of t.matchAll(/\$\{(\w+)\}/g)) used.push({ name: m[1], line: no, form: '${}' });
  for (const m of t.matchAll(/(?<![\w$])\$([a-zA-Z])(?![\w{])/g)) used.push({ name: m[1], line: no, form: '$' });
}

const thermoKw = new Set(['pe','ke','etotal','temp','press','vol','density','atoms','step','lx','ly','lz','xy','xz','yz','cpu','epair','evdwl','ecoul','enthalpy','pxx','pyy','pzz','nbuild','ndanger','cellalpha','cellbeta','cellgamma','lxy','mass','time','spcpu','poteng','kineng','dt']);
const missing = [];
for (const u of used) {
  if (defined.has(u.name) || thermoKw.has(u.name)) continue;
  missing.push(u);
}

console.log(`文件 ${f}: ${lines.length} 条有效指令, ${defined.size} 个变量定义`);
console.log('定义:', [...defined.entries()].map(([k,v])=>`${k}(${v.kind}@${v.line})`).join(' '));

let bad = false;
if (missing.length) {
  bad = true;
  console.log('❌ 引用了未定义的变量:');
  for (const m of missing) console.log(`   第 ${m.line} 行: ${m.form}${m.name}`);
} else {
  console.log('✅ 所有 ${} / $x 引用都有定义');
}

// ---------- fix 配对 ----------
const fixes = [], unfixes = [];
for (const { no, t } of lines) {
  const fm = t.match(/^fix\s+(\w+)/); if (fm) fixes.push({ id: fm[1], line: no });
  const um = t.match(/^unfix\s+(\w+)/); if (um) unfixes.push({ id: um[1], line: no });
}
console.log('fix:', fixes.map(x=>`${x.id}@${x.line}`).join(' ') || '(无)', '| unfix:', unfixes.map(x=>`${x.id}@${x.line}`).join(' ') || '(无)');

// unfix 必须对应已定义的 fix
const fixIds = new Set(fixes.map(x => x.id));
for (const u of unfixes) {
  if (!fixIds.has(u.id)) { bad = true; console.log(`❌ unfix ${u.id}@${u.line} 没有对应的 fix`); }
}

// ---------- 指令顺序（模拟 LAMMPS 的状态机）----------
//
// LAMMPS 的核心约束：有些命令需要"盒子已定义"，有些需要"模拟盒已定义且原子类型已知"。
// 这里只覆盖最容易踩的几条（都是真实踩过的）：
//   read_data / create_box  -> 定义盒子
//   pair_coeff              -> 需要盒子 + 原子类型（所以必须在 read_data 之后）
//   pair_style              -> 只需要"势函数选择"，可以在 read_data 之前
//   run / minimize          -> 需要 pair_style 与 pair_coeff 都设好
//   compute / fix（大多数）  -> 需要盒子
//   dump                    -> 需要盒子
const needsBox = new Set(['pair_coeff', 'run', 'minimize', 'compute', 'dump', 'fix', 'thermo_style', 'group', 'velocity', 'displace_atoms', 'write_data']);
const definesBox = new Set(['read_data', 'create_box']);
const needsPair = new Set(['run', 'minimize']);

let boxLine = -1;
let pairStyleLine = -1;
let pairCoeffLine = -1;
const orderErrs = [];

for (const { no, t } of lines) {
  const cmd = t.split(/\s+/)[0];

  if (definesBox.has(cmd) && boxLine < 0) boxLine = no;

  // 注意：create_box 之后才有盒子，但这里如果先 create_box 再 read_data 也能跑；
  // 简化成"任意一个定义了盒子就算"。
  if (needsBox.has(cmd) && boxLine < 0) {
    // create_box 之前的 read_data 是唯一合法例外
    orderErrs.push(`第 ${no} 行 ${cmd} 在盒子定义之前（需要先 read_data 或 create_box）`);
  }

  if (cmd === 'pair_style') pairStyleLine = no;
  if (cmd === 'pair_coeff') pairCoeffLine = no;

  if (needsPair.has(cmd)) {
    if (pairStyleLine < 0) orderErrs.push(`第 ${no} 行 ${cmd} 在 pair_style 之前`);
    else if (pairCoeffLine < 0) orderErrs.push(`第 ${no} 行 ${cmd} 在 pair_coeff 之前`);
  }
}

if (orderErrs.length) {
  bad = true;
  console.log('❌ 指令顺序问题:');
  for (const e of orderErrs) console.log('   ' + e);
} else {
  console.log('✅ 指令顺序正确（read_data → pair_coeff → run）');
}

if (bad) process.exit(1);
