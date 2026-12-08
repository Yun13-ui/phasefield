import { writeFileSync } from 'node:fs';

// p1_herit.mjs — 形状遗传力
// 判据：同基因组（不同发育噪声）的差异 vs 不同基因组之间的差异
// 关键：用**尺寸无关**的形态指标，否则"大小差异"会冒充"形状差异"
import { randomGenome, develop, describe } from './morph.mjs';

function mulberry32(a){return function(){a|=0;a=(a+0x6D2B79F5)|0;let t=Math.imul(a^(a>>>15),1|a);t=(t+Math.imul(t^(t>>>7),61|t))^t;return ((t^(t>>>14))>>>0)/4294967296;};}

const NOISE = Number(process.env.NOISE || 6);
const NG = Number(process.env.NG || 100);
const seed = Number(process.env.SEED || 3);
const B = Number(process.env.BUDGET || 700);
globalThis.__B = B;
const rnd = mulberry32(seed);

// 尺寸无关的形态描述子
function shapeVec(p) {
  return [
    p.comp,                        // 紧致度（圆盘=1，枝晶<1）
    p.elong,                       // 伸长率
    Math.min(p.lobes, 12) / 6,     // 分枝数（截断）
    p.solidity,                    // 实心度 A/凸包面积（星形/梳状 <1）
  ];
}

const groups = [];
for (let gi = 0; gi < NG; gi++) {
  const g = randomGenome(rnd);
  const ph = [];
  for (let k = 0; k < NOISE; k++) ph.push(describe(develop(g, k + 1 + gi * 97, B)));
  groups.push({ g, ph });
}

const feats = groups.flatMap(gr => gr.ph.map(shapeVec));
const mu = [0,0,0,0], sd = [0,0,0,0];
for (const f of feats) for (let i=0;i<4;i++) mu[i]+=f[i];
for (let i=0;i<4;i++) mu[i]/=feats.length;
for (const f of feats) for (let i=0;i<4;i++) sd[i]+=(f[i]-mu[i])**2;
for (let i=0;i<4;i++) sd[i]=Math.sqrt(sd[i]/feats.length)||1;
const vec = p => { const v = shapeVec(p); return v.map((x,i)=>(x-mu[i])/sd[i]); };
const dist = (a,b)=>Math.sqrt(a.reduce((s,x,i)=>s+(x-b[i])**2,0));

let within=0, wN=0;
for (const gr of groups){ const vs=gr.ph.map(vec);
  for(let i=0;i<vs.length;i++) for(let j=i+1;j<vs.length;j++){within+=dist(vs[i],vs[j]);wN++;} }
within/=wN;

const means = groups.map(gr=>{ const vs=gr.ph.map(vec); const m=[0,0,0,0];
  for(const v of vs) for(let i=0;i<4;i++) m[i]+=v[i]/vs.length; return m; });
let between=0,bN=0;
for(let i=0;i<means.length;i++) for(let j=i+1;j<means.length;j++){between+=dist(means[i],means[j]);bN++;}
between/=bN;

console.log("=== P1 shape heritability (budget-fixed DLA) ===");
console.log("genomes:", NG, "  noise reps:", NOISE, "  budget:", B);
console.log("mean shape distance WITHIN a genome (dev noise):", within.toFixed(3));
console.log("mean shape distance BETWEEN genome means (signal) :", between.toFixed(3));
console.log("signal / noise:", (between/within).toFixed(2));
console.log("");

function decompose(vals, idx){
  const n=vals.length; let gm=0; for(const v of vals) gm+=v; gm/=n;
  const ng=Math.max(...idx)+1;
  const gmG=new Array(ng).fill(0), cnt=new Array(ng).fill(0);
  for(let i=0;i<n;i++){gmG[idx[i]]+=vals[i];cnt[idx[i]]++;}
  for(let i=0;i<ng;i++) gmG[i]/=cnt[i];
  let ssb=0,ssw=0;
  for(let i=0;i<n;i++){ssb+=(gmG[idx[i]]-gm)**2;ssw+=(vals[i]-gmG[idx[i]])**2;}
  const msb=ssb/(ng-1), msw=ssw/(n-ng);
  return {h2: msb/(msb+msw), gm, sd: Math.sqrt(ssw/(n-ng))};
}
const idx=[]; groups.forEach((gr,gi)=>{for(let k=0;k<gr.ph.length;k++) idx.push(gi);});
const names=['compactness','elongation','lobes/6','solidity'];
console.log("trait           h2     mean     within-sd");
const acc=[];
for(let f=0;f<4;f++){
  const vals=[]; groups.forEach(gr=>gr.ph.forEach(p=>vals.push(shapeVec(p)[f])));
  const d=decompose(vals, idx);
  acc.push(d.h2);
  console.log(names[f].padEnd(14), d.h2.toFixed(3).padStart(6), d.gm.toFixed(3).padStart(8), d.sd.toFixed(3).padStart(9));
}
console.log("");
const gbr=groups.map(gr=>gr.g.branch), ga=groups.map(gr=>gr.g.aniso), gf=groups.map(gr=>gr.g.folds), gb=groups.map(gr=>gr.g.bias);
function corr(a,b){const n=a.length;let ma=0,mb=0;for(let i=0;i<n;i++){ma+=a[i];mb+=b[i];}ma/=n;mb/=n;
  let sab=0,saa=0,sbb=0;for(let i=0;i<n;i++){const x=a[i]-ma,y=b[i]-mb;sab+=x*y;saa+=x*x;sbb+=y*y;}
  return sab/Math.sqrt(saa*sbb||1);}
const pC=means.map(m=>m[0]),pE=means.map(m=>m[1]),pL=means.map(m=>m[2]),pP=means.map(m=>m[3]);
console.log("genome param -> phenotype (group means)");
console.log("param      compact   elong    lobes   solidity");
for(const [nm,arr] of [['branch',gbr],['aniso',ga],['folds',gf],['bias',gb]]){
  console.log(nm.padEnd(10), corr(arr,pC).toFixed(3).padStart(7), corr(arr,pE).toFixed(3).padStart(8), corr(arr,pL).toFixed(3).padStart(8), corr(arr,pP).toFixed(3).padStart(9));
}
console.log("");
const out={traits:names.map((n,i)=>({name:n,h2:acc[i],mean:0})),h2mean:acc.reduce((a,b)=>a+b,0)/4,
  ratio:between/within,
  groups:groups.map((gr,i)=>({g:gr.g,ph:means[i]})),
  corr:{branch:[corr(gbr,pC),corr(gbr,pE),corr(gbr,pL),corr(gbr,pP)],
        aniso:[corr(ga,pC),corr(ga,pE),corr(ga,pL),corr(ga,pP)],
        folds:[corr(gf,pC),corr(gf,pE),corr(gf,pL),corr(gf,pP)],
        bias:[corr(gb,pC),corr(gb,pE),corr(gb,pL),corr(gb,pP)]}};
writeFileSync('p1data.json', JSON.stringify(out));
console.log("RESULT h2_mean=" + (acc.reduce((a,b)=>a+b,0)/4).toFixed(3) + " ratio=" + (between/within).toFixed(2));