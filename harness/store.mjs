// store.mjs -- 内容寻址的运行记录库
//
// runId = sha256(specName | params | codeHash)[:12]
//   - 同样的参数 + 同样的代码 => 同样的 runId => 自动去重，可复现
//   - 改一个参数 => 新 runId => 两个 run 可 diff
//   - 改代码 => 新 runId => 能看出"代码变了结论也变了"
//
// 目录结构:
//   runs/<runId>/meta.json      参数、代码哈希、状态、耗时
//   runs/<runId>/result.json    数值结果
//   runs/<runId>/asserts.json   断言（pass/fail + 证据）
//   runs/<runId>/stdout.log     原始输出（永远保留）
//   runs/index.jsonl            追加式索引，一行一个 run

import { createHash } from 'node:crypto';
import { readFileSync, writeFileSync, existsSync, mkdirSync, appendFileSync, readdirSync } from 'node:fs';
import { join } from 'node:path';

export const ROOT = process.env.PH_ROOT || '/sdcard/dsh/phasefield';
export const RUNS = join(ROOT, 'runs');

export function sha(s, n = 12) {
  return createHash('sha256').update(s).digest('hex').slice(0, n);
}

// 代码哈希：把所有影响结果的源文件拼起来
export function codeHash(files) {
  const parts = [];
  for (const f of files.sort()) {
    try { parts.push(f + ':' + sha(readFileSync(join(ROOT, f), 'utf8'), 16)); }
    catch { parts.push(f + ':MISSING'); }
  }
  return sha(parts.join('|'), 12);
}

export function makeRunId(spec, params, ch) {
  // 参数规范化：按键排序，避免 {a:1,b:2} 和 {b:2,a:1} 产生不同 id
  const norm = JSON.stringify(params, Object.keys(params).sort());
  return sha(`${spec}|${norm}|${ch}`, 12);
}

export function runDir(id) { return join(RUNS, id); }

export function exists(id) { return existsSync(join(RUNS, id, 'meta.json')); }

export function saveRun(rec) {
  const d = runDir(rec.id);
  mkdirSync(d, { recursive: true });
  writeFileSync(join(d, 'meta.json'), JSON.stringify(rec.meta, null, 1));
  if (rec.result) writeFileSync(join(d, 'result.json'), JSON.stringify(rec.result, null, 1));
  writeFileSync(join(d, 'asserts.json'), JSON.stringify(rec.asserts, null, 1));
  if (rec.stdout) writeFileSync(join(d, 'stdout.log'), rec.stdout);
  // 索引（追加，可被重建）
  appendFileSync(join(RUNS, 'index.jsonl'), JSON.stringify({
    id: rec.id, spec: rec.meta.spec, status: rec.meta.status,
    at: rec.meta.startedAt, ms: rec.meta.durationMs,
    passed: rec.asserts.filter(a => a.pass).length,
    total: rec.asserts.length,
  }) + '\n');
  return d;
}

export function loadRun(id) {
  const d = runDir(id);
  if (!existsSync(join(d, 'meta.json'))) return null;
  const r = { meta: JSON.parse(readFileSync(join(d, 'meta.json'), 'utf8')) };
  for (const f of ['result', 'asserts']) {
    const p = join(d, f + '.json');
    if (existsSync(p)) r[f] = JSON.parse(readFileSync(p, 'utf8'));
  }
  return r;
}

export function listRuns({ spec, status, limit } = {}) {
  const idx = join(RUNS, 'index.jsonl');
  if (!existsSync(idx)) return [];
  let rows = readFileSync(idx, 'utf8').trim().split('\n').filter(Boolean).map(l => {
    try { return JSON.parse(l); } catch { return null; }
  }).filter(Boolean);
  if (spec) rows = rows.filter(r => r.spec === spec);
  if (status) rows = rows.filter(r => r.status === status);
  rows.sort((a, b) => (b.at || '').localeCompare(a.at || ''));
  return limit ? rows.slice(0, limit) : rows;
}

// 从磁盘重建 index（index 被删或损坏时用）
export function rebuildIndex() {
  const ids = readdirSync(RUNS).filter(d => existsSync(join(RUNS, d, 'meta.json')));
  const lines = [];
  for (const id of ids) {
    const r = loadRun(id);
    lines.push(JSON.stringify({
      id, spec: r.meta.spec, status: r.meta.status,
      at: r.meta.startedAt, ms: r.meta.durationMs,
      passed: (r.asserts || []).filter(a => a.pass).length,
      total: (r.asserts || []).length,
    }));
  }
  writeFileSync(join(RUNS, 'index.jsonl'), lines.join('\n') + '\n');
  return ids.length;
}
