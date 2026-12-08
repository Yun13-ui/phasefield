
// 扫描 P3 共存窗口：捕食者为什么必然灭绝？
// 现象：每次都是 t=75 冲到几百，t=150 掉到个位数，t=300 归零。
// 这是经典的"过冲-崩溃"：捕食者繁殖太快，把宿主吃崩，然后自己饿死。
function mulberry32(a){return function(){a|=0;a=(a+0x6D2B79F5)|0;let t=Math.imul(a^(a>>>15),1|a);t=Math.imul(t^(t>>>7),61|t);return ((t^(t>>>14))>>>0)/4294967296;};}
function run(o){
  const rnd=mulberry32(o.seed||13);
  const P={ticks:o.ticks||12000,dt:0.05,Vs:1.0,leak0:1.0,V0:0.18,
    qmin:0.05,qsplit:1.0,walk:0.015,mu:0.03,carry:2500,
    stealC:o.stealC,hmax:o.hmax,hhalf:o.hhalf,
    stealEff:o.stealEff,predCost:o.predCost,predVth:o.predVth,
    shieldCost:0.55,loadK:0.02,qsplitPred:o.qsplitPred};
  const bodies=[];
  for(let i=0;i<200;i++){const r=Math.sqrt(rnd())*0.45,a=rnd()*2*Math.PI;
    bodies.push({k:0,g:{drive:1+3*rnd(),vth:0.05+0.30*rnd(),shield:rnd()},x:0.5+Math.cos(a)*r,y:0.5+Math.sin(a)*r,q:1});}
  for(let i=0;i<60;i++){const r=Math.sqrt(rnd())*0.45,a=rnd()*2*Math.PI;
    bodies.push({k:1,g:{coup:0.1+0.9*rnd(),reach:0.02+0.05*rnd()},x:0.5+Math.cos(a)*r,y:0.5+Math.sin(a)*r,q:1});}
  const clip=(x,lo,hi)=>x<lo?lo:x>hi?hi:x;
  const mut=(x,lo,hi,s)=>clip(x+(rnd()+rnd()+rnd()-1.5)*s,lo,hi);
  let minQ=1e9, minQat=0, lastQ=0, minP=1e9;
  for(let s=0;s<P.ticks;s++){
    const plants=bodies.filter(b=>b.k===0);
    const G=32,grid=new Map();
    for(const b of plants){const k2=((b.y*G)|0)*G+((b.x*G)|0);let a2=grid.get(k2);if(!a2){a2=[];grid.set(k2,a2);}a2.push(b);}
    for(const b of plants){
      const kx=(b.x*G)|0,ky=(b.y*G)|0;let load=0;
      for(let dy=-2;dy<=2;dy++)for(let dx=-2;dx<=2;dx++){
        const arr=grid.get(((ky+dy+G)%G)*G+((kx+dx+G)%G));if(arr)for(const o2 of arr)load+=o2.g.drive;}
      const V=P.Vs/(1+P.loadK*load);
      const dv=Math.max(0,V-b.g.vth);
      b.intake=b.g.drive*dv*dv*(1-P.shieldCost*b.g.shield);
      b.q+=P.dt*(b.intake-P.leak0*Math.exp(-b.g.vth/P.V0));
    }
    for(const pr of bodies){if(pr.k!==1)continue;
      let stolen=0;const R=pr.g.reach,R2=R*R;
      for(const pl of plants){
        const dx=pl.x-pr.x,dy=pl.y-pr.y,d2=dx*dx+dy*dy;
        if(d2>R2)continue;
        const w=1/(1+d2/(R2*0.25+1e-9));
        const take=(pl.intake||0)*pr.g.coup*(1-pl.g.shield*0.85)*w*P.stealC;
        stolen+=take;pl.q-=P.dt*take*0.5;}
      const eaten=P.hmax*stolen/(P.hhalf+stolen);
      pr.q+=P.dt*(eaten*P.stealEff-P.leak0*P.predCost*Math.exp(-P.predVth/P.V0));}
    for(let i=bodies.length-1;i>=0;i--)if(bodies[i].q<=P.qmin)bodies.splice(i,1);
    const nb=[];
    for(const b of bodies){
      const qs=b.k===0?P.qsplit:P.qsplitPred;
      if(b.q>qs&&bodies.length+nb.length<P.carry){
        b.q*=0.5;const a=rnd()*2*Math.PI,st=P.walk*Math.sqrt(2);
        let nx=(b.x+Math.cos(a)*st)%1,ny=(b.y+Math.sin(a)*st)%1;nx=(nx+1)%1;ny=(ny+1)%1;
        if(b.k===0)nb.push({k:0,g:{drive:mut(b.g.drive,0.2,6,P.mu),vth:mut(b.g.vth,0.01,0.5,P.mu),shield:mut(b.g.shield,0,1,P.mu)},x:nx,y:ny,q:b.q*0.9});
        else nb.push({k:1,g:{coup:mut(b.g.coup,0.01,1.2,P.mu),reach:mut(b.g.reach,0.005,0.09,P.mu)},x:nx,y:ny,q:b.q*0.9});}}
    bodies.push(...nb);
    const nq=bodies.filter(b=>b.k===1).length;
    const np=bodies.filter(b=>b.k===0).length;
    if(np<minP)minP=np;
    if(nq<minQ){minQ=nq;minQat=s;}
    lastQ=nq;
  }
  const pl=bodies.filter(b=>b.k===0),pq=bodies.filter(b=>b.k===1);
  const m=(a,f)=>a.length?a.reduce((s,b)=>s+f(b.g),0)/a.length:0;
  return {nP:pl.length,nQ:pq.length,minQ,minP,shield:m(pl,g=>g.shield)};
}
console.log("stealEff predCost qsPred hmax | nP  nQ minQ  minP  shield");
for(const stealEff of [0.20,0.30,0.45])
 for(const predCost of [0.6,1.2])
  for(const qsplitPred of [2.0,4.0]){
    const r=run({stealC:1.0,hmax:0.9,hhalf:0.35,stealEff,predCost,predVth:0.6,qsplitPred,ticks:12000});
    console.log(String(stealEff).padStart(8),String(predCost).padStart(8),String(qsplitPred).padStart(6),String(0.9).padStart(5),"|",
      String(r.nP).padStart(4),String(r.nQ).padStart(3),String(r.minQ).padStart(4),String(r.minP).padStart(5),r.shield.toFixed(2).padStart(6));
  }
