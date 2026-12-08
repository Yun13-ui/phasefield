// fetch-artifacts.mjs -- 下载并解开 GitHub Actions artifact（zip）
//
// 为什么自己写：这个容器没有 unzip / python3。
// 用 Node 的中央目录（central directory）解析 —— 不能用 local header，
// 因为 LAMMPS 日志类文件常带 data descriptor，那时 local header 的
// csize 是 0，会解出空文件。
//
// 用法：GH_TOKEN=xxx node fetch-artifacts.mjs <runId> <outDir> [nameFilter]
//   nameFilter 可选，只下名字含该子串的 artifact

import { mkdirSync, writeFileSync, existsSync } from 'node:fs';
import { join } from 'node:path';
import { inflateRawSync } from 'node:zlib';

const TOK = process.env.GH_TOKEN;
if (!TOK) { console.error('set GH_TOKEN'); process.exit(2); }
const [runId, outDir, filter] = process.argv.slice(2);
if (!runId || !outDir) { console.error('用法: node fetch-artifacts.mjs <runId> <outDir> [filter]'); process.exit(2); }

const OWNER = 'Yun13-ui', REPO = 'phasefield';

async function api(path, tries = 6) {
  let last;
  for (let i = 1; i <= tries; i++) {
    try {
      const r = await fetch('https://api.github.com' + path, {
        headers: { Authorization: `Bearer ${TOK}`, 'User-Agent': 'dsh' },
        signal: AbortSignal.timeout(60000),
      });
      if (!r.ok) throw new Error(`HTTP ${r.status}`);
      return r;
    } catch (e) { last = e; if (i < tries) await new Promise(s => setTimeout(s, 2000 * i)); }
  }
  throw last;
}

// 下载 zip（artifact 下载会 302 到 S3，fetch 自动跟随，但跨域时要重新请求）
async function download(url, tries = 6) {
  let last;
  for (let i = 1; i <= tries; i++) {
    try {
      const r = await fetch(url, {
        headers: { Authorization: `Bearer ${TOK}`, 'User-Agent': 'dsh' },
        redirect: 'follow',
        signal: AbortSignal.timeout(180000),
      });
      if (!r.ok) throw new Error(`HTTP ${r.status}`);
      return Buffer.from(await r.arrayBuffer());
    } catch (e) { last = e; if (i < tries) await new Promise(s => setTimeout(s, 3000 * i)); }
  }
  throw last;
}

// 从中央目录解析 zip 条目
function zipEntries(buf) {
  // 找 End of Central Directory (0x06054b50)，从尾部往前扫
  let eocd = -1;
  for (let i = buf.length - 22; i >= Math.max(0, buf.length - 66000); i--) {
    if (buf.readUInt32LE(i) === 0x06054b50) { eocd = i; break; }
  }
  if (eocd < 0) throw new Error('找不到 EOCD，不是合法 zip');
  const nEntries = buf.readUInt16LE(eocd + 10);
  let off = buf.readUInt32LE(eocd + 16);

  const entries = [];
  for (let k = 0; k < nEntries; k++) {
    if (buf.readUInt32LE(off) !== 0x02014b50) throw new Error(`中央目录条目 ${k} 签名错`);
    const method = buf.readUInt16LE(off + 10);
    const csize = buf.readUInt32LE(off + 20);
    const nameLen = buf.readUInt16LE(off + 28);
    const extraLen = buf.readUInt16LE(off + 30);
    const cmtLen = buf.readUInt16LE(off + 32);
    const lho = buf.readUInt32LE(off + 42);
    const name = buf.slice(off + 46, off + 46 + nameLen).toString('utf8');
    entries.push({ name, method, csize, lho });
    off += 46 + nameLen + extraLen + cmtLen;
  }
  return entries;
}

// 解出单个条目（按 local header 定位数据起点）
function extract(buf, e) {
  const lho = e.lho;
  if (buf.readUInt32LE(lho) !== 0x04034b50) throw new Error(`local header 签名错: ${e.name}`);
  const nameLen = buf.readUInt16LE(lho + 26);
  const extraLen = buf.readUInt16LE(lho + 28);
  const start = lho + 30 + nameLen + extraLen;
  const data = buf.slice(start, start + e.csize);
  if (e.method === 0) return data;
  if (e.method === 8) return inflateRawSync(data);
  throw new Error(`不支持的压缩方式 ${e.method}: ${e.name}`);
}

mkdirSync(outDir, { recursive: true });

const list = await (await api(`/repos/${OWNER}/${REPO}/actions/runs/${runId}/artifacts`)).json();
let got = 0;
for (const a of list.artifacts || []) {
  if (filter && !a.name.includes(filter)) continue;
  const zip = await download(a.archive_download_url);
  let n = 0;
  for (const e of zipEntries(zip)) {
    if (e.name.endsWith('/')) continue;
    const base = e.name.split('/').pop();
    writeFileSync(join(outDir, base), extract(zip, e));
    n++;
  }
  console.log(`✅ ${a.name} → ${n} 个文件 (${a.size_in_bytes}B)`);
  got++;
}
if (!got) console.log('⚠️ 没有匹配的 artifact');
