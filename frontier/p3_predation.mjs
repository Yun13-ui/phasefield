
// P3 — 电学捕食：把"抢同一份资源"换成"抢别人已经拿到手的"
//
// 这个世界里资源只有一个来源：总线电压。但取电有两种方式：
//   自养（plant）：自己接总线，摄取 ∝ (V-Vth)^2
//   异养（predator）：不接总线，靠与附近自养者的**耦合**偷取它们摄入的一部分
//
// 为什么值得做：单资源世界里，选择压力总是单向的（更快取电、更低阈值）。
// 有了捕食者，压力变成双向的——自养者要"取电快"也要"不被偷"，
// 捕食者要"偷得多"也要"别把宿主吃死"。这就是红皇后。
//
// 关键设计：
//   - 捕食者 steal = sum over neighbors( plant_intake * coupling * 1/(1+dist²) )
//   - 偷取效率不是 100%：predator 只拿到 coupling*0.6，其余耗散
//   - 捕食者自身有维持成本（比自养者高，因为它要维持耦合结构）
//   - 自养者能进化出"屏蔽"（shield）：降低被偷比例，但 shield 也降低自己的摄取
//
// 这就有了真实权衡：shield 高 = 安全但饿；shield 低 = 吃得饱但被偷。

function mulberry32(a){return function(){a|=0;a=(a+0x6D2B79F5)|0;let t=Math.imul(a^(a>>>15),1|a);t=(t+Math.imul(t^(t>>>7),61|t))^t;return ((t^(t>>>14))>>>0)/4294967296;};}

const P = {
  ticks: 30000,
  seed: 13,
  L: 1.0,
  N0plant: 200,
  N0pred: 60,
  carry: 2500,
  mu: 0.03,
  dt: 0.05,
  Vs: 1.0,
  Vth0: 0.18,
  predVth: 0.6,
  leak0: 1.00,
  V0: 0.18,
  qmin: 0.05,
  qsplit: 1.0,
  qsplitPred: 4.0,   // 捕食者分裂阈值（校准：太小则过冲崩溃，见 cal_p3c.mjs）
  walk: 0.015,
  predCost: 0.6,       // 捕食者维持成本倍率（校准：1.6 会全饿死）
  stealEff: 0.60,      // 偷取转化效率
  stealC: 1.0,         // 偷取系数（校准值）
  // Holling II 功能反应：捕食者每秒最多处理 HMAX 份资源。
  // 没有这一项时实测捕食者 t=75 冲到 442，t=300 全灭 —— 过冲后与宿主一起崩溃。
  // 真实捕食者会"吃饱就停"，这正是让捕食-被捕食变成持续振荡而不是一次爆炸的原因。
  hmax: 0.9,           // 单位时间最大处理量
  hhalf: 0.35,         // 半饱和常数
  shieldCost: 0.55,    // shield 对自身摄取的惩罚
  // 开关
  noPred: 0,           // 负控：无捕食者
  noEvolve: 0,         // 负控：关突变
};
const argv={}; for(const a of process.argv.slice(2)){const [k,v]=a.split('=');argv[k]=v;}
Object.assign(P, Object.fromEntries(Object.entries(argv).map(([k,v])=>[k,Number(v)])));

const rnd = mulberry32(P.seed);

function plantGenome(){
  return {
    drive: 1.0 + 3.0*rnd(),      // 取电能力
    vth:   0.05 + 0.30*rnd(),    // 阈值
    shield: 0.0 + 1.0*rnd(),     // 屏蔽（抗偷）
  };
}
function predGenome(){
  return {
    coup:  0.10 + 0.90*rnd(),    // 耦合强度
    reach: 0.01 + 0.06*rnd(),    // 作用半径
  };
}
const clip=(x,lo,hi)=>x<lo?lo:x>hi?hi:x;
const mut=(x,lo,hi,s)=>clip(x+(rnd()+rnd()+rnd()-1.5)*s, lo, hi);
function mutatePlant(g){ return P.noEvolve? {...g} : {
  drive: mut(g.drive,0.2,6.0,P.mu), vth: mut(g.vth,0.01,0.5,P.mu),
  shield: mut(g.shield,0,1,P.mu) }; }
function mutatePred(g){ return P.noEvolve? {...g} : {
  coup: mut(g.coup,0.01,1.2,P.mu), reach: mut(g.reach,0.005,0.09,P.mu) }; }

const bodies=[];
for(let i=0;i<P.N0plant;i++){
  const r=rnd()*0.5, a=rnd()*2*Math.PI;
  bodies.push({kind:0,g:plantGenome(),x:0.5+Math.cos(a)*r,y:0.5+Math.sin(a)*r,q:1.0});
}
for(let i=0;i<P.N0pred;i++){
  const r=0.2+rnd()*0.3, a=rnd()*2*Math.PI;
  bodies.push({kind:1,g:predGenome(),x:0.5+Math.cos(a)*r,y:0.5+Math.sin(a)*r,q:1.0});
}

let t=0, birthsP=0, birthsQ=0, deathsP=0, deathsQ=0;
const hist=[];
let maxPlant=0, maxPred=0;

for(let step=0; step<P.ticks; step++){
  t+=P.dt;
  const plants=bodies.filter(b=>b.kind===0);
  const preds =bodies.filter(b=>b.kind===1);

  // 空间哈希（1 个格足够，L=1）
  const G=32, gs=G/P.L;
  const grid=new Map();
  const key=(x,y)=>((y*G)|0)*G+((x*G)|0);
  for(const b of plants){
    const k=key(b.x,b.y); let arr=grid.get(k); if(!arr){arr=[];grid.set(k,arr);} arr.push(b);
  }

  // 1. 自养者摄取（共享总线的简化：局部密度压低有效电压）
  //    局部负载 = 附近自养者的 drive 之和
  for(const b of plants){
    const kx=(b.x*G)|0, ky=(b.y*G)|0;
    let load=0, cnt=0;
    for(let dy=-2;dy<=2;dy++)for(let dx=-2;dx<=2;dx++){
      const arr=grid.get(((ky+dy+G)%G)*G+((kx+dx+G)%G));
      if(arr) for(const o of arr){ load+=o.g.drive; cnt++; }
    }
    const V = P.Vs / (1 + 0.02*load);      // 局部压降
    const dv = Math.max(0, V - b.g.vth);
    const raw = b.g.drive * dv * dv;
    b.intake = raw * (1 - P.shieldCost*b.g.shield);
    b.q += P.dt*(b.intake - P.leak0*Math.exp(-b.g.vth/P.V0));
  }

  // 2. 捕食者偷取
  // 注意：noPred 开关必须真的跳过这一整段。第一版只在开头打印了 noPred，
  // 循环里没判 —— 所谓"负控"其实和实验组跑的是同一份代码，两次输出逐行相同。
  // 这是负控失效的典型形态：开关存在、名字对、但没接线。
  for(const pr of P.noPred ? [] : preds){
    let stolen=0;
    const R=pr.g.reach, R2=R*R;
    for(const pl of plants){
      const dx=pl.x-pr.x, dy=pl.y-pr.y, d2=dx*dx+dy*dy;
      if(d2>R2) continue;
      const w=1/(1+d2/(R2*0.25+1e-9));
      // 偷到的量 = 宿主摄取 * 耦合 * 屏蔽抗性 * 距离权重
      stolen += (pl.intake||0) * pr.g.coup * (1-pl.g.shield*0.85) * w * P.stealC;
      // 宿主损失（耗散掉，不是全给捕食者）
      pl.q -= P.dt * (pl.intake||0) * pr.g.coup * (1-pl.g.shield*0.85) * w * P.stealC * 0.5;
    }
    // Holling II：stolen 是"遇到的量"，真正吃进去的是饱和后的
    const eaten = P.hmax * stolen / (P.hhalf + stolen);
    pr.q += P.dt*(eaten*P.stealEff - P.leak0*P.predCost*Math.exp(-P.predVth/P.V0));
  }

  // 3. 死亡
  for(let i=bodies.length-1;i>=0;i--){
    const b=bodies[i];
    if(b.q<=P.qmin){ if(b.kind===0)deathsP++; else deathsQ++; bodies.splice(i,1); }
  }
  // 4. 分裂
  const nb=[];
  for(const b of bodies){
    const qs = b.kind===0 ? P.qsplit : P.qsplitPred;
    if(b.q>qs && bodies.length+nb.length<P.carry){
      b.q*=0.5;
      const ang=rnd()*2*Math.PI, st=P.walk*Math.sqrt(2);
      let nx=b.x+Math.cos(ang)*st, ny=b.y+Math.sin(ang)*st;
      if(nx<0)nx+=1; if(nx>1)nx-=1; if(ny<0)ny+=1; if(ny>1)ny-=1;
      if(b.kind===0){ nb.push({kind:0,g:mutatePlant(b.g),x:nx,y:ny,q:b.q*0.9}); birthsP++; }
      else          { nb.push({kind:1,g:mutatePred(b.g), x:nx,y:ny,q:b.q*0.9}); birthsQ++; }
    }
  }
  bodies.push(...nb);

  if(step%1500===0){
    const pl=bodies.filter(b=>b.kind===0), pq=bodies.filter(b=>b.kind===1);
    const m=(arr,f)=>arr.length?arr.reduce((s,b)=>s+f(b.g),0)/arr.length:0;
    hist.push({t, nP:pl.length, nQ:pq.length,
      drive:m(pl,g=>g.drive), vth:m(pl,g=>g.vth), shield:m(pl,g=>g.shield),
      coup:m(pq,g=>g.coup), reach:m(pq,g=>g.reach)});
    if(pl.length>maxPlant)maxPlant=pl.length;
    if(pq.length>maxPred)maxPred=pq.length;
  }
}

const pl=bodies.filter(b=>b.kind===0), pq=bodies.filter(b=>b.kind===1);
const m=(arr,f)=>arr.length?arr.reduce((s,b)=>s+f(b.g),0)/arr.length:0;
const v=(arr,f)=>{if(!arr.length)return 0;const mu=m(arr,f);return arr.reduce((s,b)=>s+(f(b.g)-mu)**2,0)/arr.length;};

console.log("=== P3 electrical predation ===");
console.log("seed",P.seed,"noPred",P.noPred,"noEvolve",P.noEvolve);
console.log("plants:",pl.length," predators:",pq.length);
console.log("births plant:",birthsP," pred:",birthsQ,"  deaths plant:",deathsP," pred:",deathsQ);
console.log("peak plants:",maxPlant," peak preds:",maxPred);
console.log("plant  drive",m(pl,g=>g.drive).toFixed(3),"var",v(pl,g=>g.drive).toFixed(4),
            " vth",m(pl,g=>g.vth).toFixed(3),"var",v(pl,g=>g.vth).toFixed(5),
            " shield",m(pl,g=>g.shield).toFixed(3),"var",v(pl,g=>g.shield).toFixed(4));
console.log("pred   coup ",m(pq,g=>g.coup).toFixed(3),"var",v(pq,g=>g.coup).toFixed(4),
            " reach",m(pq,g=>g.reach).toFixed(4),"var",v(pq,g=>g.reach).toFixed(6));
console.log("");
console.log("t      nP    nQ   drive   vth  shield   coup  reach");
for(const h of hist) console.log(
  String(h.t).padStart(5), String(h.nP).padStart(5), String(h.nQ).padStart(4),
  h.drive.toFixed(2).padStart(7), h.vth.toFixed(3).padStart(6), h.shield.toFixed(2).padStart(6),
  h.coup.toFixed(2).padStart(6), h.reach.toFixed(3).padStart(6));
console.log("");
console.log("RESULT nP="+pl.length+" nQ="+pq.length+" shield="+m(pl,g=>g.shield).toFixed(3)+
  " varShield="+v(pl,g=>g.shield).toFixed(4)+" coup="+m(pq,g=>g.coup).toFixed(3));