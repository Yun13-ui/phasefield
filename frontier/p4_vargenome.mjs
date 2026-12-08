import { writeFileSync } from 'node:fs';

// P4 — 可变基因组长度（第三版：固定通量 + 按表面积份额分配）
//
// 前两版的失败都不是"生物学"失败，是**记账**失败：
//   v1: gain ∝ A, cost ∝ A  ⇒ 净收益与大小无关 ⇒ 身体退化
//   v2: gain ∝ P, cost ∝ A  ⇒ 但 gain 是**绝对**的，不随种群大小变化
//       ⇒ 每个个体净收益恒正 ⇒ 所有人都在生 ⇒ 撞 carry 上限冻结
//
// 第三版改对：世界里资源通量是**固定的** R_total。
//   每个个体分到的份额 = 自己的表面积 / 全世界表面积之和
//   ⇒ 种群越大，每人分到的越少 ⇒ 容纳量**自己长出来**，不靠硬截断
//   成本 ∝ 自己的体积 A
//   ⇒ 净收益 = R_total*P_i/ΣP - gCost*A_i
//
// 现在有真实的最优尺寸：圆盘 A=πr², P=2πr
//   净 = R*2πr/(ΣP) - c*πr²   ⇒ 对 r 有内部最优。
// 而且在同一面积下，**周长越大越赚** ⇒ 压力指向褶皱/枝晶 ⇒ 需要更长的基因组。
// **这是可被否证的预测：基因组长度应该随选择压力上升。**

function mulberry32(a){return function(){a|=0;a=(a+0x6D2B79F5)|0;let t=Math.imul(a^(a>>>15),1|a);t=(t+Math.imul(t^(t>>>7),61|t))^t;return ((t^(t>>>14))>>>0)/4294967296;};}
const DX8=[1,1,0,-1,-1,-1,0,1], DY8=[0,1,1,1,0,-1,-1,-1];
const OPS=['GROW','TURN','REPEAT','IFNBR'];

const P={
  ticks:30000, seed:17, N0:120, dt:0.05,
  qmin:0.05, qsplit:1.0, walk:0.015,
  muPoint:0.03, muIns:0.035, muDel:0.020,
  maxLen:90, minLen:4, MAXC:600,
  Rtotal:3.0,        // 世界总资源通量（固定）
  gCost:0.0075,      // 每格体积的维持成本
  baseCost:0.002,    // 基础代谢
  // 关键：没有死亡就没有周转，没有周转就没有选择。
  // 第一版 n 从 132 掉到 47 后完全冻结 —— 因为所有人都停在 qmin 上方一点点，
  // 既不分裂也不死，种群静止。真实生态里选择最强的时刻恰恰是这里，
  // 但它需要**周转**：死掉的位置让给生得快的。
  mort: 0.0016,      // 每 tick 的基础死亡率（衰老/意外）
  noEvolve:0, fixedLen:0,
};
const argv={}; for(const a of process.argv.slice(2)){const [k,v]=a.split('=');argv[k]=v;}
Object.assign(P, Object.fromEntries(Object.entries(argv).map(([k,v])=>[k,Number(v)])));
const rnd=mulberry32(P.seed);

function randRule(){
  const op=OPS[(rnd()*4)|0];
  if(op==='GROW')return{op,d:(rnd()*8)|0};
  if(op==='TURN')return{op,d:((rnd()*7)|0)-3};
  if(op==='REPEAT')return{op,n:2+((rnd()*6)|0)};
  return{op:'IFNBR',k:1+((rnd()*5)|0)};
}
function newGenome(){const n=4+((rnd()*10)|0);const g=[];for(let i=0;i<n;i++)g.push(randRule());return g;}
function develop(g){
  const cells=new Set();let x=0,y=0,dir=0;cells.add('0,0');
  let i=0,guard=0;
  while(i<g.length&&guard<8000){guard++;const r=g[i];
    if(r.op==='GROW'){x+=DX8[r.d%8];y+=DY8[r.d%8];cells.add(x+','+y);if(cells.size>=P.MAXC)break;}
    else if(r.op==='TURN'){dir=((dir+r.d)%8+8)%8;}
    else if(r.op==='REPEAT'){const nx=g[i+1];
      if(nx){for(let k=0;k<r.n;k++){
        if(nx.op==='GROW'){x+=DX8[nx.d%8];y+=DY8[nx.d%8];cells.add(x+','+y);}
        else if(nx.op==='TURN'){dir=((dir+nx.d)%8+8)%8;}
        if(cells.size>=P.MAXC)break;}i++;}}
    else if(r.op==='IFNBR'){let nb=0;for(let d=0;d<8;d++)if(cells.has((x+DX8[d])+','+(y+DY8[d])))nb++;if(nb>=r.k)i++;}
    i++;}
  return cells;
}
function perim(cells){let p=0;for(const c of cells){const [a,b]=c.split(',').map(Number);
  if(!cells.has((a+1)+','+b))p++;if(!cells.has((a-1)+','+b))p++;
  if(!cells.has(a+','+(b+1)))p++;if(!cells.has(a+','+(b-1)))p++;}return p;}
function stats(cells){const A=cells.size;if(A<3)return{A,P:0,comp:0};
  const Pr=perim(cells);
  let sx=0,sy=0;const pts=[];
  for(const c of cells){const [a,b]=c.split(',').map(Number);pts.push([a,b]);sx+=a;sy+=b;}
  const cx=sx/A,cy=sy/A;let rg2=0;
  for(const [a,b] of pts){rg2+=(a-cx)**2+(b-cy)**2;}
  rg2/=A;
  return {A,P:Pr,comp:A/(2*Math.PI*rg2)};}
function mutate(g){
  if(P.noEvolve)return g.map(r=>({...r}));
  const h=g.map(r=>({...r}));
  for(const r of h)if(rnd()<P.muPoint){
    if(r.op==='GROW')r.d=(rnd()*8)|0;
    else if(r.op==='TURN')r.d=((rnd()*7)|0)-3;
    else if(r.op==='REPEAT')r.n=2+((rnd()*6)|0);
    else if(r.op==='IFNBR')r.k=1+((rnd()*5)|0);}
  if(!P.fixedLen){
    if(rnd()<P.muIns&&h.length<P.maxLen)h.splice((rnd()*(h.length+1))|0,0,randRule());
    if(rnd()<P.muDel&&h.length>P.minLen)h.splice((rnd()*h.length)|0,1);}
  return h;}

const bodies=[];
for(let i=0;i<P.N0;i++){
  const r=Math.sqrt(rnd())*0.45,a=rnd()*2*Math.PI;
  const g=newGenome();
  bodies.push({g,x:0.5+Math.cos(a)*r,y:0.5+Math.sin(a)*r,q:1,st:stats(develop(g))});
}

let t=0,births=0,deaths=0;
const hist=[];
for(let step=0;step<P.ticks;step++){
  t+=P.dt;
  // 固定通量，按表面积份额分配（这就是容纳量的来源）
  let totP=0; for(const b of bodies) totP+=b.st.P;
  const share = totP>0 ? P.Rtotal/totP : 0;
  for(const b of bodies){
    b.q += P.dt*(b.st.P*share - P.gCost*b.st.A - P.baseCost);
  }
  // 背景死亡：制造周转
  for(let i=bodies.length-1;i>=0;i--){
    if(bodies[i].q<=P.qmin || rnd()<P.mort*P.dt*20){bodies.splice(i,1);deaths++;}
  }
  const nb=[];
  for(const b of bodies){
    if(b.q>P.qsplit){
      b.q*=0.5;
      const a=rnd()*2*Math.PI,st=P.walk*Math.sqrt(2);
      let nx=(b.x+Math.cos(a)*st)%1,ny=(b.y+Math.sin(a)*st)%1;
      nx=(nx+1)%1;ny=(ny+1)%1;
      const g2=mutate(b.g);
      nb.push({g:g2,x:nx,y:ny,q:b.q*0.9,st:stats(develop(g2))});
      births++;
    }
  }
  bodies.push(...nb);
  if(step%2000===0){
    const n=bodies.length||1;
    hist.push({t,n:bodies.length,
      ml:bodies.reduce((s,b)=>s+b.g.length,0)/n,
      mA:bodies.reduce((s,b)=>s+b.st.A,0)/n,
      mP:bodies.reduce((s,b)=>s+b.st.P,0)/n,
      mC:bodies.reduce((s,b)=>s+b.st.comp,0)/n});
  }
}

const n=bodies.length||1;
const ml=bodies.reduce((s,b)=>s+b.g.length,0)/n;
const mA=bodies.reduce((s,b)=>s+b.st.A,0)/n;
const mP=bodies.reduce((s,b)=>s+b.st.P,0)/n;
const mC=bodies.reduce((s,b)=>s+b.st.comp,0)/n;
const maxA=Math.max(...bodies.map(b=>b.st.A),0);
const maxP=Math.max(...bodies.map(b=>b.st.P),0);
const maxL=Math.max(...bodies.map(b=>b.g.length),0);
let sab=0,saa=0,sbb=0;
for(const b of bodies){const x=b.g.length-ml,y=b.st.P-mP;sab+=x*y;saa+=x*x;sbb+=y*y;}
const rLP=sab/Math.sqrt(saa*sbb||1);
console.log("=== P4 variable genome (fixed flux v3) ===");
console.log("seed",P.seed,"noEvolve",P.noEvolve,"fixedLen",P.fixedLen,"Rtotal",P.Rtotal);
console.log("n:",bodies.length,"births:",births,"deaths:",deaths);
console.log("genome len: mean",ml.toFixed(2),"max",maxL);
console.log("body area : mean",mA.toFixed(1),"max",maxA);
console.log("body perim: mean",mP.toFixed(1),"max",maxP,"  compactness",mC.toFixed(3));
console.log("corr(len, perim):",rLP.toFixed(3));
console.log("");
console.log("t      n   len  area perim   comp");
for(const h of hist)console.log(String(Math.round(h.t)).padStart(6),String(h.n).padStart(4),
  h.ml.toFixed(2).padStart(6),h.mA.toFixed(1).padStart(5),h.mP.toFixed(1).padStart(6),h.mC.toFixed(3).padStart(6));
console.log("");
writeFileSync('p4data.json', JSON.stringify({hist,n:bodies.length,ml,mA,mP,mC,maxL,maxA,maxP,rLP,births,deaths,
  opts:{seed:P.seed,Rtotal:P.Rtotal,mort:P.mort,gCost:P.gCost,muIns:P.muIns,muDel:P.muDel}}));
console.log("RESULT n="+bodies.length+" len="+ml.toFixed(2)+" area="+mA.toFixed(1)+" perim="+mP.toFixed(1)+" comp="+mC.toFixed(3)+" maxL="+maxL+" rLP="+rLP.toFixed(3));