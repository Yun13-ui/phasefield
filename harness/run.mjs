#!/usr/bin/env node
// run.mjs -- 统一的运行器。所有实验都走这里。
//
//   node harness/run.mjs <spec> key=val ...
//   node harness/run.mjs --list
//   node harness/run.mjs --history [spec]
//   node harness/run.mjs --show <runId>
//   node harness/run.mjs --diff <id1> <id2>

import { pathToFileURL, fileURLToPath } from 'node:url';
import { dirname, join } from 'node:path';
import { existsSync, readdirSync } from 'node:fs';
import * as store from './store.mjs';
import { Asserts } from './assert.mjs';
import { SPECS } from './registry.mjs';

const HERE = dirname(fileURLToPath(import.meta.url));
const ROOT = store.ROOT;

// ---- 加载 specs ----
async function loadSpecs() {
  const dir = join(HERE, 'specs');
  if (!existsSync(dir)) return;
  for (const f of readdirSync(dir).filter(x => x.endsWith('.mjs'))) {
    const url = pathToFileURL(join(dir, f)).href;
    try { await import(url); }
    catch (e) { console.error(`加载 spec 失败 ${f}: ${e.message}`); }
  }
}

// ---- CLI ----
function cmdList() {
  console.log('可用 spec:\n');
  const entries = Object.entries(SPECS);
  if (!entries.length) { console.log('  （无）'); return; }
  for (const [k, v] of entries) {
    console.log(`  ${k}`);
    console.log(`     ${v.description || ''}`);
    if (v.params) {
      console.log(`     参数: ${Object.entries(v.params).map(([a, b]) => `${a}=${b}`).join('  ')}`);
    }
  }
}

function cmdHistory(spec) {
  const rows = store.listRuns({ spec, limit: 30 });
  if (!rows.length) { console.log('没有运行记录'); return; }
  console.log('id'.padEnd(14) + 'spec'.padEnd(24) + 'status'.padEnd(10) + '断言'.padEnd(10) + 'at');
  for (const r of rows) {
    console.log(String(r.id).padEnd(14) + String(r.spec).padEnd(24) +
      String(r.status).padEnd(10) + `${r.passed}/${r.total}`.padEnd(10) + String(r.at || ''));
  }
}

function cmdShow(id) {
  const r = store.loadRun(id);
  if (!r) { console.error('没有这个 run:', id); process.exit(1); }
  console.log(`# ${r.meta.spec}  id=${id}  status=${r.meta.status}`);
  console.log(`参数: ${JSON.stringify(r.meta.params)}`);
  console.log(`代码: ${r.meta.codeHash}  耗时: ${(r.meta.durationMs / 1000).toFixed(1)}s`);
  console.log('\n--- 结果 ---');
  console.log(JSON.stringify(r.result, null, 1));
  console.log('\n--- 断言 ---');
  for (const a of r.asserts || [])
    console.log(`  ${a.pass ? '✅' : (a.level === 'FATAL' ? '❌' : '⚠️ ')} ${a.name}: ${a.detail}`);
}

function cmdDiff(id1, id2) {
  const A = store.loadRun(id1), B = store.loadRun(id2);
  if (!A || !B) { console.error('runId 不存在'); process.exit(1); }
  console.log(`A = ${id1} (${A.meta.spec})`);
  console.log(`B = ${id2} (${B.meta.spec})\n`);
  const pDiff = [];
  const pd = (x, y, p) => {
    if (x && y && typeof x === 'object' && typeof y === 'object') {
      for (const k of new Set([...Object.keys(x), ...Object.keys(y)])) pd(x[k], y[k], p ? `${p}.${k}` : k);
    } else if (x !== y) pDiff.push([p, x, y]);
  };
  pd(A.meta.params, B.meta.params, '');
  if (pDiff.length) {
    console.log('参数差异:');
    for (const [p, x, y] of pDiff) console.log(`  ${p}: ${x} -> ${y}`);
    console.log('');
  }
  const rDiff = [];
  const rd = (x, y, p) => {
    if (typeof x === 'number' && typeof y === 'number') {
      if (x !== y) rDiff.push([p, x, y, x !== 0 ? (y / x - 1) : NaN]);
    } else if (x && y && typeof x === 'object' && typeof y === 'object') {
      for (const k of new Set([...Object.keys(x), ...Object.keys(y)])) rd(x[k], y[k], p ? `${p}.${k}` : k);
    } else if (x !== y) rDiff.push([p, x, y, NaN]);
  };
  rd(A.result, B.result, '');
  console.log('数值差异:');
  for (const [p, x, y, rel] of rDiff.slice(0, 40))
    console.log(`  ${p}: ${x} -> ${y}${isFinite(rel) ? `  (${(rel * 100).toFixed(1)}%)` : ''}`);
}

async function cmdRun(specName, args) {
  const spec = SPECS[specName];
  if (!spec) {
    console.error(`未知 spec: ${specName}\n可用: ${Object.keys(SPECS).join(', ')}`);
    process.exit(2);
  }

  // 解析 & 校验参数
  const params = { ...(spec.params || {}) };
  for (const a of args) {
    const i = a.indexOf('=');
    if (i < 0) { console.error(`参数格式错误: ${a}`); process.exit(2); }
    const k = a.slice(0, i), v = a.slice(i + 1);
    params[k] = isNaN(Number(v)) ? v : Number(v);
  }
  if (spec.params) {
    const known = new Set(Object.keys(spec.params));
    for (const k of Object.keys(params))
      if (!known.has(k)) { console.error(`未知参数: ${k}\n可用: ${[...known].join(', ')}`); process.exit(2); }
  }

  const ch = store.codeHash(spec.files || []);
  const id = store.makeRunId(specName, params, ch);

  if (store.exists(id) && !process.env.FORCE) {
    const old = store.loadRun(id);
    const passed = (old.asserts || []).every(a => a.pass);
    console.log(`# 已存在 ${id}  status=${old.meta.status}  ${(old.asserts || []).filter(a => a.pass).length}/${(old.asserts || []).length} 断言`);
    if (passed) { console.log('# 跳过（FORCE=1 可强制重跑）'); return 0; }
    console.log('# 上次未全过，重跑');
  }

  const t0 = Date.now();
  const as = new Asserts();
  let result = null, status = 'ok', err = null, out = '';

  const orig = console.log;
  console.log = (...a) => { out += a.join(' ') + '\n'; orig(...a); };
  try {
    result = await spec.run(params, as);
  } catch (e) {
    status = 'error';
    err = { message: e.message, stack: (e.stack || '').split('\n').slice(0, 6).join('\n') };
    orig('运行失败:', e.message);
  }
  console.log = orig;

  if (!as.valid) status = (status === 'ok') ? 'invalid' : status;
  else if (as.warnFails.length) status = 'warn';

  const meta = {
    id, spec: specName, params, codeHash: ch, files: spec.files || [],
    startedAt: new Date(t0).toISOString(), durationMs: Date.now() - t0,
    status, error: err, node: process.version,
  };
  const dir = store.saveRun({ id, meta, result, asserts: as.list, stdout: out });

  orig('');
  orig('─'.repeat(72));
  orig(`spec=${specName}  id=${id}  status=${status}`);
  orig(`参数: ${JSON.stringify(params)}`);
  orig(`代码哈希: ${ch}   耗时: ${((Date.now() - t0) / 1000).toFixed(1)}s`);
  orig('');
  orig(as.report());
  orig('');
  orig(as.summary());
  orig(`落盘: ${dir}`);

  return (status === 'ok' || status === 'warn') ? 0 : 1;
}

// ---- 入口 ----
const argv = process.argv.slice(2);
await loadSpecs();

let code = 0;
if (!argv.length || argv[0] === '--list' || argv[0] === '-l') cmdList();
else if (argv[0] === '--history') cmdHistory(argv[1]);
else if (argv[0] === '--show') cmdShow(argv[1]);
else if (argv[0] === '--diff') cmdDiff(argv[1], argv[2]);
else if (argv[0] === '--rebuild-index') { const n = store.rebuildIndex(); console.log(`重建索引: ${n} 条`); }
else code = await cmdRun(argv[0], argv.slice(1));

process.exit(code);
