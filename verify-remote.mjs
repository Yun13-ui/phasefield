// verify-remote.mjs -- 校验远端文件内容（防 CI 用旧 commit）
//
// 为什么必须做这一步：
//   push-gh.mjs 报 "done" 不等于文件真的推上去了。实测连续两次 CI 用的是
//   旧 commit b071625cee，因为推送在某个环节静默失败而脚本仍报成功。
//   唯一可靠的判据是：按新 commit sha 取回远端文件，解码后检查修复标记。
//
// 用法：GH_TOKEN=xxx node verify-remote.mjs <sha>
//   不带 sha 时用远端 HEAD。

const TOK = process.env.GH_TOKEN;
if (!TOK) { console.error('set GH_TOKEN'); process.exit(2); }

const OWNER = 'Yun13-ui', REPO = 'phasefield';
const API = 'https://api.github.com';

// 这个容器的网络不稳（ConnectTimeout 常见），必须重试。
async function api(path, tries = 6) {
  let lastErr;
  for (let i = 1; i <= tries; i++) {
    try {
      const r = await fetch(API + path, {
        headers: { Authorization: `Bearer ${TOK}`, 'User-Agent': 'dsh', Accept: 'application/vnd.github+json' },
        signal: AbortSignal.timeout(30000),
      });
      if (r.status === 404) return null;
      if (!r.ok) throw new Error(`HTTP ${r.status} ${await r.text()}`);
      return await r.json();
    } catch (e) {
      lastErr = e;
      if (i < tries) await new Promise(s => setTimeout(s, 1000 * i));
    }
  }
  throw lastErr;
}

const sha = process.argv[2] || (await api(`/repos/${OWNER}/${REPO}/commits/main`)).sha;
console.log(`校验 commit: ${sha}\n`);

// 每个文件 + 必须出现的标记（能证明修复确实在远端）
const CHECKS = {
  'md/inputs/sio2_amorph.in': ['displace_atoms  all random', 'PMELT       index 0.5', 'TEMP        index 5500', 'traj_melt.dump', 'thermo_style    custom step temp pe ke'],
  'md/inputs/incheck.mjs': ['指令顺序', 'pair_coeff'],
  'md/inputs/melt_scan.in': [
    'displace_atoms  all random 0.3',
    'PDAMP       index 0.5',
    'label           ramp_loop',
    'dump            dmp all custom 200 traj.dump',
    'MEAS_PS     index 20',
  ],
  'md/meltpoint_point.mjs': ['topology.mjs', 'stateFromSlope', 'growthSlope'],
  'md/meltpoint_summary.mjs': ['growthSlope', 'softening'],
  'md/analyze_md.mjs': ['siSiShellGap', 'judgeMeltFromDump', 'traj_melt.dump'],
  'md/verify_md.mjs': ['Si-Si 壳层间隙 g_min', 'judgeMeltFromDump', 'traj_melt.dump'],
  'md/hesles.mjs': ['最小Si-Si', 'HES'],
  'md/hesles_summary.mjs': ['HES / LES 判定', '全程 HES'],
  'md/inputs/hesles.in': ['traj_hl.dump', 'MELT_PS index 100'],
  '.github/workflows/md-hesles.yml': ['md-hesles', 'Judge HES vs LES'],
  'md/topology.mjs': ['judgeMeltFromDump', 'THRESHOLDS', 'PERSIST'],
  '.github/workflows/md-meltpoint.yml': ['md-meltpoint', 'meltpoint_summary'],
  'md/inputs/make_sio2.mjs': ['BOND'],
  'md/inputs/check_crystal.mjs': ['micVec'],
};

let bad = 0;
for (const [f, marks] of Object.entries(CHECKS)) {
  const j = await api(`/repos/${OWNER}/${REPO}/contents/${f}?ref=${sha}`);
  if (!j) { console.log(`❌ ${f}: 远端不存在`); bad++; continue; }
  const body = Buffer.from(j.content, 'base64').toString('utf8');
  const missing = marks.filter(m => !body.includes(m));
  if (missing.length) {
    console.log(`❌ ${f} (${body.length}B): 缺标记 ${missing.map(m => JSON.stringify(m)).join(', ')}`);
    bad++;
  } else {
    console.log(`✅ ${f} (${body.length}B)`);
  }
}

console.log('');
if (bad) { console.log(`❌ ${bad} 个文件校验失败 —— 不要触发 CI，先修推送`); process.exit(1); }
console.log('✅ 全部文件远端内容校验通过，可以触发 CI');
