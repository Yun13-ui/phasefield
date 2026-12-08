import { writeFileSync } from 'node:fs';

// P2 — 相位即信息（空间版）
//
// 上一版的教训：全局耦合（每个个体都和 Kuramoto 序参量耦合）会让**整个种群**
// 锁到同一个相位。如果那个相位恰好错过脉冲窗口，全族一起饿死（实测 n=0）。
// 这不是 bug，是"全局同步 = 全局脆弱"。但它把测量做没了。
//
// 这一版改成**空间局部耦合**：只和附近的人耦合。于是可以出现多个相位域，
// 有的域锁在窗口内（活），有的锁在窗口外（死）。域之间竞争 = 真正的群体层面选择。
//
// 这正是"相位即信息"的核心：个体把 ω 传给子代（基因），
// 但**相位本身传不下去**——子代出生时相位随机。
// 能传下去的只有"这个域锁在哪个相位"这件事，而它是**群体属性**，不是个体属性。
// 所以相位是一种**传统**，不是基因。

function mulberry32(a){return function(){a|=0;a=(a+0x6D2B79F5)|0;let t=Math.imul(a^(a>>>15),1|a);t=(t+Math.imul(t^(t>>>7),61|t))^t;return ((t^(t>>>14))>>>0)/4294967296;};}

const P={
  ticks:30000, seed:11, N0:400, carry:900, mu:0.02, dt:0.02,
  Tpulse:8.0, window:0.30, omegaPulse:2*Math.PI/8.0,
  qmin:0.05, qsplit:1.0, cost:0.022, walk:0.012,
  K0:0.9,            // 耦合强度基准（基因组 k 是倍率）
  noLock:0, noPulse:0, noEvolve:0,
};
const argv={}; for(const a of process.argv.slice(2)){const [k,v]=a.split('=');argv[k]=v;}
Object.assign(P, Object.fromEntries(Object.entries(argv).map(([k,v])=>[k,Number(v)])));
const rnd=mulberry32(P.seed);

function newGenome(){ return {
  omega: 0.4+0.9*rnd(),   // 固有频率（相对脉冲频率）
  k:     0.0+1.0*rnd(),   // 耦合倍率
  bias:  -0.5+1.0*rnd(),  // 相位偏好偏移
};}
const clip=(x,lo,hi)=>x<lo?lo:x>hi?hi:x;
function mutate(g){ if(P.noEvolve) return {...g};
  const m=(x,lo,hi)=>clip(x+(rnd()+rnd()+rnd()-1.5)*P.mu,lo,hi);
  return { omega:m(g.omega,0.1,2.5), k:m(g.k,0,2.0), bias:m(g.bias,-1.0,1.0) };
}

const bodies=[];
for(let i=0;i<P.N0;i++){
  const r=Math.sqrt(rnd())*0.45, a=rnd()*2*Math.PI;
  bodies.push({g:newGenome(), x:0.5+Math.cos(a)*r, y:0.5+Math.sin(a)*r,
               phi:rnd()*2*Math.PI, q:1.0});
}

function windowAt(phi,bias){
  let d=phi-bias; d=Math.atan2(Math.sin(d),Math.cos(d));
  const w=P.window*Math.PI;
  if(Math.abs(d)<w) return Math.cos(d/w*Math.PI/2)**2;
  return 0;
}

let t=0, births=0, deaths=0;
const hist=[];
// 相位域统计：把空间分成 4x4 块，看每块的平均相位与锁相程度
const GB=4;

for(let step=0; step<P.ticks; step++){
  t+=P.dt;

  // 空间网格，用于局部耦合
  const G=24, gs=G;
  const grid=new Map();
  for(const b of bodies){
    const k=((b.y*G)|0)*G+((b.x*G)|0);
    let arr=grid.get(k); if(!arr){arr=[];grid.set(k,arr);} arr.push(b);
  }

  const pulsePhase=(t/P.Tpulse)%1;
  const pulseOn=P.noPulse?1:(Math.abs(((pulsePhase+0.5)%1)-0.5)<0.12?1:0);

  // 局部耦合：只和半径 0.12 内的人
  const R2=0.12*0.12;
  for(const b of bodies){
    let sx=0, sy=0, cnt=0;
    const kx=(b.x*G)|0, ky=(b.y*G)|0;
    for(let dy=-3;dy<=3;dy++)for(let dx=-3;dx<=3;dx++){
      const arr=grid.get(((ky+dy+G)%G)*G+((kx+dx+G)%G));
      if(!arr)continue;
      for(const o of arr){
        if(o===b)continue;
        const ddx=o.x-b.x, ddy=o.y-b.y;
        if(ddx*ddx+ddy*ddy>R2)continue;
        sx+=Math.cos(o.phi); sy+=Math.sin(o.phi); cnt++;
      }
    }
    const Rl=cnt?Math.sqrt(sx*sx+sy*sy)/cnt:0;
    const Psil=cnt?Math.atan2(sy,sx):0;
    const kEff=P.noLock?0:b.g.k*P.K0;
    const dphi=(b.g.omega-1.0)*P.omegaPulse + kEff*Rl*Math.sin(Psil-b.phi);
    b.phi+=P.dt*dphi*4.0;
    if(b.phi>Math.PI)b.phi-=2*Math.PI;
    if(b.phi<-Math.PI)b.phi+=2*Math.PI;

    const w=P.noPulse?1:windowAt(b.phi,b.g.bias);
    b.q+=P.dt*(pulseOn*w*0.55 - P.cost);
  }

  for(let i=bodies.length-1;i>=0;i--) if(bodies[i].q<=P.qmin){bodies.splice(i,1);deaths++;}
  const nb=[];
  for(const b of bodies){
    if(b.q>P.qsplit && bodies.length+nb.length<P.carry){
      b.q*=0.5;
      const a=rnd()*2*Math.PI, st=P.walk*Math.sqrt(2);
      let nx=b.x+Math.cos(a)*st, ny=b.y+Math.sin(a)*st;
      nx=(nx%1+1)%1; ny=(ny%1+1)%1;
      nb.push({g:mutate(b.g),x:nx,y:ny,phi:rnd()*2*Math.PI,q:b.q*0.9});
      births++;
    }
  }
  bodies.push(...nb);

  if(step%2000===0){
    const n=bodies.length||1;
    const mw=bodies.reduce((s,b)=>s+b.g.omega,0)/n;
    const mk=bodies.reduce((s,b)=>s+b.g.k,0)/n;
    // 全局锁相
    let sx=0,sy=0; for(const b of bodies){sx+=Math.cos(b.phi);sy+=Math.sin(b.phi);}
    const Rg=Math.sqrt(sx*sx+sy*sy)/n;
    // 域：每块的平均相位、块内锁相、人数
    let dom=0, domGood=0;
    for(let by=0;by<GB;by++)for(let bx=0;bx<GB;bx++){
      let c=0,ax=0,ay=0;
      for(const b of bodies){
        if((b.x*GB|0)!==bx||(b.y*GB|0)!==by)continue;
        c++;ax+=Math.cos(b.phi);ay+=Math.sin(b.phi);
      }
      if(c<8)continue;
      const rr=Math.sqrt(ax*ax+ay*ay)/c;
      if(rr>0.6){ dom++; const ph=Math.atan2(ay,ax); if(Math.abs(ph)<P.window*Math.PI)domGood++; }
    }
    hist.push({t,n:n,mw,mk,Rg,dom,domGood});
  }
}

const n=bodies.length||1;
const mw=bodies.reduce((s,b)=>s+b.g.omega,0)/n;
const mk=bodies.reduce((s,b)=>s+b.g.k,0)/n;
const vw=bodies.reduce((s,b)=>s+(b.g.omega-mw)**2,0)/n;
const vk=bodies.reduce((s,b)=>s+(b.g.k-mk)**2,0)/n;
let sx=0,sy=0; for(const b of bodies){sx+=Math.cos(b.phi);sy+=Math.sin(b.phi);}
const Rf=bodies.length?Math.sqrt(sx*sx+sy*sy)/bodies.length:0;

console.log("=== P2 phase-as-information (spatial) ===");
console.log("seed",P.seed,"noLock",P.noLock,"noPulse",P.noPulse,"noEvolve",P.noEvolve);
console.log("n:",bodies.length,"births:",births,"deaths:",deaths);
console.log("omega:",mw.toFixed(3),"var:",vw.toFixed(5),"  k:",mk.toFixed(3),"var:",vk.toFixed(5));
console.log("final global R:",Rf.toFixed(3));
console.log("");
console.log("t      n   omega   k    R   dom domGood");
for(const h of hist) console.log(
  String(h.t).padStart(6), String(h.n).padStart(4),
  h.mw.toFixed(3).padStart(7), h.mk.toFixed(2).padStart(5),
  h.Rg.toFixed(3).padStart(6), String(h.dom).padStart(4), String(h.domGood).padStart(7));
console.log("");
writeFileSync('p2data.json', JSON.stringify({hist,n:bodies.length,omega:mw,varOmega:vw,k:mk,R:Rf,
  births,deaths,opts:{seed:P.seed,noLock:P.noLock,noPulse:P.noPulse,window:P.window,Tpulse:P.Tpulse}}));
console.log("RESULT n="+bodies.length+" omega="+mw.toFixed(3)+" varOmega="+vw.toFixed(5)+
  " k="+mk.toFixed(3)+" R="+Rf.toFixed(3));