import { writeFileSync } from 'node:fs';

// P5 — 基底无关性（第二版：先证明最优存在，再比较基底）
//
// 第一版的错误是**我的解析推导错了**，不是基底的问题：
//   gain = supply*(1-thr), cost = c0*thr
//   net = supply - supply*thr - c0*thr  ⇒ dnet/dthr = -(supply+c0) < 0
//   ⇒ 单调递减，最优永远在 thr→0。我预测 x*=0.5 是错的。
// 三种基底都收敛到 ~0.13，是因为它们都撞到了 thr 的下界附近，
// 而且都在同一个**单调**问题里。这不是"基底无关"，这是"我的问题没有最优"。
//
// 第二版改对经济学，让内部最优**真的存在**：
//   thr 低 → 取到的份额大，但**每次取电的损耗也大**（漏电 ∝ 1/thr 之类的凸成本）
//   具体用：gain = supply*(1-thr)，cost = c0*thr + c1*thr² + c2/(thr+eps)
//   这样 thr→0 时成本发散 ⇒ 内部最优。
//   解析：d/dthr [supply(1-thr) - c0*thr - c1*thr² - c2/(thr+e)] = 0
//         -supply - c0 - 2c1*thr + c2/(thr+e)² = 0
//         ⇒ (thr+e)² = c2/(supply+c0+2c1*thr)  ⇒ 数值解
//
// 关键：**三种基底用同一个收益函数**，只让"资源竞争如何产生"不同。
// 如果三者都收敛到同一个解析解，那才是基底无关。

function mulberry32(a){return function(){a|=0;a=(a+0x6D2B79F5)|0;let t=Math.imul(a^(a>>>15),1|a);t=(t+Math.imul(t^(t>>>7),61|t))^t;return ((t^(t>>>14))>>>0)/4294967296;};}

const ECON={supply:1.0, c0:0.25, c1:1.2, c2:0.020, eps:0.02};
function netOf(thr, supply){
  const s = supply==null?ECON.supply:supply;
  return s*(1-thr) - ECON.c0*thr - ECON.c1*thr*thr - ECON.c2/(thr+ECON.eps);
}
// 数值求最优
function optimum(supply){
  let best=0.001, bv=-1e9;
  for(let i=1;i<2000;i++){
    const thr=i/2000;
    const v=netOf(thr,supply);
    if(v>bv){bv=v;best=thr;}
  }
  return best;
}
const XSTAR=optimum(ECON.supply);

function stats(arr){
  const n=arr.length||1;
  const m=arr.reduce((s,x)=>s+x,0)/n;
  const v=arr.reduce((s,x)=>s+(x-m)**2,0)/n;
  return {n:arr.length,mean:m,var:v};
}
const clip=(v,lo,hi)=>v<lo?lo:v>hi?hi:v;

// A: 阻性薄膜 + 共享总线
function runFilm(o){
  const rnd=mulberry32(o.seed);
  const P={ticks:o.ticks||15000,dt:0.05,carry:o.carry||1200,qmin:0.05,qsplit:1.0,
    walk:0.012,muEvolve:o.muEvolve==null?0.02:o.muEvolve,Vs:1.0,Rsheet:0.0016,loadK:0.02};
  const bodies=[];
  for(let i=0;i<(o.N0||250);i++){const r=Math.sqrt(rnd())*0.45,a=rnd()*2*Math.PI;
    bodies.push({x:0.5+Math.cos(a)*r,y:0.5+Math.sin(a)*r,thr:0.05+0.9*rnd(),q:1});}
  for(let s=0;s<P.ticks;s++){
    let Itot=0; for(const b of bodies) Itot += Math.max(0,1-b.thr);
    const Rtot=Itot>0?1:0;
    for(const b of bodies){
      const Vloc=P.Vs-P.Rsheet*Itot*b.x;
      const dv=Math.max(0,Vloc-b.thr);
      // 共享总线：供给 ∝ dv²，再按 (1-thr) 份额 —— 但总供给固定 ⇒ 除以 Itot 归一
      const supply = 4.0*dv*dv/Math.max(1e-6,Itot)*Rtot*ECON.supply;
      b.q += P.dt*(netOf(b.thr, supply)-0.004);
    }
    for(let i=bodies.length-1;i>=0;i--)if(bodies[i].q<=P.qmin)bodies.splice(i,1);
    const nb=[];
    for(const b of bodies){
      if(b.q>P.qsplit&&bodies.length+nb.length<P.carry){
        b.q*=0.5;const a=rnd()*2*Math.PI,st=P.walk*Math.sqrt(2);
        let nx=(b.x+Math.cos(a)*st)%1,ny=(b.y+Math.sin(a)*st)%1;nx=(nx+1)%1;ny=(ny+1)%1;
        nb.push({x:nx,y:ny,thr:clip(b.thr+(rnd()+rnd()+rnd()-1.5)*P.muEvolve,0.002,0.998),q:b.q*0.9});}}
    bodies.push(...nb);
  }
  return stats(bodies.map(b=>b.thr));
}

// B: 格点元胞自动机，离散 token
function runCA(o){
  const rnd=mulberry32(o.seed);
  const L=o.L||32,NC=L*L;
  const P={ticks:o.ticks||3000,carry:o.carry||1200,qmin:0.05,qsplit:1.0,
    muEvolve:o.muEvolve==null?0.02:o.muEvolve,src:0.020,diff:0.25};
  const res=new Int32Array(NC).fill(20);
  const occ=new Int32Array(NC).fill(-1);
  const bodies=[];
  const free=[];for(let i=0;i<NC;i++)free.push(i);
  for(let i=free.length-1;i>0;i--){const j=(rnd()*(i+1))|0;const t=free[i];free[i]=free[j];free[j]=t;}
  for(let i=0;i<(o.N0||250);i++){const c=free[i];occ[c]=bodies.length;
    bodies.push({c,thr:0.05+0.9*rnd(),q:1});}
  for(let s=0;s<P.ticks;s++){
    for(let i=0;i<NC;i++) if(rnd()<P.src)res[i]++;
    for(let m=0;m<NC*2;m++){
      const c=(rnd()*NC)|0; if(res[c]<=0)continue;
      const x=c%L,y=(c/L)|0,d=(rnd()*4)|0;
      const nx=(x+[1,-1,0,0][d]+L)%L,ny=(y+[0,0,1,-1][d]+L)%L;
      if(rnd()<P.diff){res[c]--;res[ny*L+nx]++;}
    }
    // 供给 = 格子里的 token 数；但总量固定 ⇒ 归一
    let totTok=0; for(const b of bodies) totTok+=res[b.c];
    const share = totTok>0?ECON.supply/totTok:0;
    for(const b of bodies){
      const supply = res[b.c]*share*Math.max(0.02,1-b.thr)*2.0;
      const take = Math.min(res[b.c], Math.max(1,Math.floor(res[b.c]*Math.max(0,1-b.thr))));
      if(take>0)res[b.c]-=take;
      b.q += 0.02*(netOf(b.thr,supply)-0.004);
    }
    for(let i=bodies.length-1;i>=0;i--)if(bodies[i].q<=P.qmin){occ[bodies[i].c]=-1;bodies.splice(i,1);}
    const nb=[];
    for(const b of bodies){
      if(b.q>P.qsplit&&bodies.length+nb.length<P.carry){
        const x=b.c%L,y=(b.c/L)|0,d=(rnd()*8)|0;
        const nc=((y+[0,0,1,-1,1,-1,1,-1][d]+L)%L)*L+((x+[1,-1,0,0,1,1,-1,-1][d]+L)%L);
        if(occ[nc]!==-1)continue;
        b.q*=0.5;occ[nc]=bodies.length+nb.length;
        nb.push({c:nc,thr:clip(b.thr+(rnd()+rnd()+rnd()-1.5)*P.muEvolve,0.002,0.998),q:b.q*0.9});}}
    bodies.push(...nb);
  }
  return stats(bodies.map(b=>b.thr));
}

// C: 胶体粒子，Langevin
function runColloid(o){
  const rnd=mulberry32(o.seed);
  const P={ticks:o.ticks||15000,dt:0.02,carry:o.carry||1200,qmin:0.05,qsplit:1.0,
    muEvolve:o.muEvolve==null?0.02:o.muEvolve,D:0.0004,rep:0.0016,rc:0.09};
  const bodies=[];
  for(let i=0;i<(o.N0||250);i++){const r=Math.sqrt(rnd())*0.45,a=rnd()*2*Math.PI;
    bodies.push({x:0.5+Math.cos(a)*r,y:0.5+Math.sin(a)*r,thr:0.05+0.9*rnd(),q:1});}
  const gauss=()=>{let u=0,v=0;while(!u)u=rnd();while(!v)v=rnd();return Math.sqrt(-2*Math.log(u))*Math.cos(2*Math.PI*v);};
  for(let s=0;s<P.ticks;s++){
    const G=24,grid=new Map();
    for(const b of bodies){const k=((b.y*G)|0)*G+((b.x*G)|0);let a=grid.get(k);if(!a){a=[];grid.set(k,a);}a.push(b);}
    const R2=P.rc*P.rc;
    let totField=0;
    const fields=new Float64Array(bodies.length);
    for(let bi=0;bi<bodies.length;bi++){
      const b=bodies[bi];let field=0;
      const kx=(b.x*G)|0,ky=(b.y*G)|0;
      for(let dy=-3;dy<=3;dy++)for(let dx=-3;dx<=3;dx++){
        const arr=grid.get(((ky+dy+G)%G)*G+((kx+dx+G)%G));if(!arr)continue;
        for(const o2 of arr){if(o2===b)continue;
          const ddx=o2.x-b.x,ddy=o2.y-b.y,d2=ddx*ddx+ddy*ddy;
          if(d2>R2)continue;field+=P.rep/(d2+1e-6);}}
      fields[bi]=field; totField+=field;
    }
    const share=totField>0?ECON.supply/totField:0;
    for(let bi=0;bi<bodies.length;bi++){
      const b=bodies[bi];
      const supply=fields[bi]*share*2.0;
      b.q += P.dt*(netOf(b.thr,supply)-0.002);
      b.x+=Math.sqrt(2*P.D*P.dt)*gauss(); b.y+=Math.sqrt(2*P.D*P.dt)*gauss();
      b.x=(b.x%1+1)%1;b.y=(b.y%1+1)%1;
    }
    for(let i=bodies.length-1;i>=0;i--)if(bodies[i].q<=P.qmin)bodies.splice(i,1);
    const nb=[];
    for(const b of bodies){
      if(b.q>P.qsplit&&bodies.length+nb.length<P.carry){
        b.q*=0.5;
        nb.push({x:(b.x+gauss()*0.005+1)%1,y:(b.y+gauss()*0.005+1)%1,
          thr:clip(b.thr+(rnd()+rnd()+rnd()-1.5)*P.muEvolve,0.002,0.998),q:b.q*0.9});}}
    bodies.push(...nb);
  }
  return stats(bodies.map(b=>b.thr));
}

// 先验证收益函数真的有内部最优
console.log("=== P5 substrate independence (v2) ===");
console.log("economics: supply",ECON.supply,"c0",ECON.c0,"c1",ECON.c1,"c2",ECON.c2);
console.log("net at thr = 0.02/0.1/0.2/0.3/0.5/0.8:");
for(const th of [0.02,0.1,0.2,0.3,0.5,0.8]) console.log("  thr",th.toFixed(2),"net",netOf(th).toFixed(4));
console.log("numeric optimum x* =",XSTAR.toFixed(4));
console.log("");

const SEEDS=[1,2,3];
const out=[];
console.log("substrate         seed    n     mean     var   |mean-x*|");
for(const sd of SEEDS){const a=runFilm({seed:sd});
  console.log("A film           ",String(sd).padStart(4),String(a.n).padStart(5),a.mean.toFixed(3).padStart(8),a.var.toFixed(4).padStart(8),Math.abs(a.mean-XSTAR).toFixed(3).padStart(9));
  out.push({sub:'A',sd,...a});}
for(const sd of SEEDS){const b=runCA({seed:sd});
  console.log("B cellular autom ",String(sd).padStart(4),String(b.n).padStart(5),b.mean.toFixed(3).padStart(8),b.var.toFixed(4).padStart(8),Math.abs(b.mean-XSTAR).toFixed(3).padStart(9));
  out.push({sub:'B',sd,...b});}
for(const sd of SEEDS){const c=runColloid({seed:sd});
  console.log("C colloid        ",String(sd).padStart(4),String(c.n).padStart(5),c.mean.toFixed(3).padStart(8),c.var.toFixed(4).padStart(8),Math.abs(c.mean-XSTAR).toFixed(3).padStart(9));
  out.push({sub:'C',sd,...c});}

console.log("");
const bySub={};
for(const o of out)(bySub[o.sub]||=[]).push(o.mean);
const summary={};
for(const k of ['A','B','C']){
  const arr=bySub[k];if(!arr)continue;
  const m=arr.reduce((s,x)=>s+x,0)/arr.length;
  const v=arr.reduce((s,x)=>s+(x-m)**2,0)/arr.length;
  summary[k]={mean:m,sd:Math.sqrt(v)};
  console.log("substrate",k,"mean:",m.toFixed(3),"between-seed sd:",Math.sqrt(v).toFixed(4),"error:",Math.abs(m-XSTAR).toFixed(3));
}
const means=['A','B','C'].map(k=>summary[k]?summary[k].mean:NaN).filter(x=>!isNaN(x));
const gm=means.reduce((s,x)=>s+x,0)/means.length;
const gv=means.reduce((s,x)=>s+(x-gm)**2,0)/means.length;
console.log("");
console.log("cross-substrate spread (sd of the three means):",Math.sqrt(gv).toFixed(4));
console.log("within-substrate seed sd (avg):",(['A','B','C'].map(k=>summary[k]?summary[k].sd:0).reduce((s,x)=>s+x,0)/3).toFixed(4));
console.log("");
writeFileSync('p5data.json', JSON.stringify({xstar:XSTAR,rows:out,summary,crossSD:Math.sqrt(gv),
  withinAvg:(['A','B','C'].map(k=>summary[k]?summary[k].sd:0).reduce((s,x)=>s+x,0)/3)}));
console.log("RESULT xstar="+XSTAR.toFixed(3)+" A="+(summary.A?summary.A.mean.toFixed(3):"NA")+
  " B="+(summary.B?summary.B.mean.toFixed(3):"NA")+" C="+(summary.C?summary.C.mean.toFixed(3):"NA")+
  " crossSD="+Math.sqrt(gv).toFixed(3));