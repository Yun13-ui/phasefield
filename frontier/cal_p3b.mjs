
// 校准 P3：让捕食者活下来
// 关键：捕食者成本不能按 exp(-0.2/V0) 那样定死，要让它能靠"偷得多"活。
// 用扫描找出捕食者能存活的参数窗。
function mulberry32(a){return function(){a|=0;a=(a+0x6D2B79F5)|0;let t=Math.imul(a^(a>>>15),1|a);t=(t+Math.imul(t^(t>>>7),61|t))^t;return ((t^(t>>>14))>>>0)/4294967296;};}
function run(o){
  const rnd=mulberry32(o.seed||13);
  const P={carry:2500,dt:0.05,Vs:1.0,leak0:1.0,V0:0.18,loadK:o.loadK||0.02,
    qmin:0.05,qsplit:1.0,walk:0.015,mu:0.03,ticks:o.ticks||8000,
    gain:o.gain||1.0,stealC:o.stealC,predLeak:o.predLeak,predVth:o.predVth,
    stealEff:0.6,shieldCost:0.55,noPred:o.noPred||0};
  const bodies=[];
  for(let i=0;i<200;i++){const r=Math.sqrt(rnd())*0.45,a=rnd()*2*Math.PI;
    bodies.push({k:0,g:{drive:1+3*rnd(),vth:0.05+0.30*rnd(),shield:rnd()},x:0.5+Math.cos(a)*r,y:0.5+Math.sin(a)*r,q:1});}
  for(let i=0;i<(o.N0Q==null?60:o.N0Q);i++){const r=Math.sqrt(rnd())*0.45,a=rnd()*2*Math.PI;
    bodies.push({k:1,g:{coup:0.1+0.9*rnd(),reach:0.02+0.05*rnd()},x:0.5+Math.cos(a)*r,y:0.5+Math.sin(a)*r,q:1});}
  const clip=(x,lo,hi)=>x<lo?lo:x>hi?hi:x;
  const mut=(x,lo,hi,s)=>clip(x+(rnd()+rnd()+rnd()-1.5)*s,lo,hi);
  let bQ=0, peakQ=0;
  for(let s=0;s<P.ticks;s++){
    const plants=bodies.filter(b=>b.k===0);
    const G=32, grid=new Map();
    for(const b of plants){const k2=((b.y*G)|0)*G+((b.x*G)|0);let a2=grid.get(k2);if(!a2){a2=[];grid.set(k2,a2);}a2.push(b);}
    for(const b of plants){
      const kx=(b.x*G)|0,ky=(b.y*G)|0;let load=0;
      for(let dy=-2;dy<=2;dy++)for(let dx=-2;dx<=2;dx++){
        const arr=grid.get(((ky+dy+G)%G)*G+((kx+dx+G)%G));if(arr)for(const o2 of arr)load+=o2.g.drive;}
      const V=P.Vs/(1+P.loadK*load);
      const dv=Math.max(0,V-b.g.vth);
      b.intake=b.g.drive*dv*dv*P.gain*(1-P.shieldCost*b.g.shield);
      b.q+=P.dt*(b.intake-P.leak0*Math.exp(-b.g.vth/P.V0));
    }
    if(!P.noPred)for(const pr of bodies){if(pr.k!==1)continue;
      let stolen=0;const R=pr.g.reach,R2=R*R;
      for(const pl of plants){
        const dx=pl.x-pr.x,dy=pl.y-pr.y,d2=dx*dx+dy*dy;
        if(d2>R2)continue;
        const w=1/(1+d2/(R2*0.25+1e-9));
        const take=(pl.intake||0)*pr.g.coup*(1-pl.g.shield*0.85)*w*P.stealC;
        stolen+=take;pl.q-=P.dt*take*0.5;}
      pr.q+=P.dt*(stolen*P.stealEff-P.leak0*P.predLeak*Math.exp(-P.predVth/P.V0));}
    for(let i=bodies.length-1;i>=0;i--)if(bodies[i].q<=P.qmin)bodies.splice(i,1);
    const nb=[];
    for(const b of bodies){
      if(b.q>P.qsplit&&bodies.length+nb.length<P.carry){
        b.q*=0.5;const a=rnd()*2*Math.PI,st=P.walk*Math.sqrt(2);
        let nx=(b.x+Math.cos(a)*st)%1,ny=(b.y+Math.sin(a)*st)%1;nx=(nx+1)%1;ny=(ny+1)%1;
        if(b.k===0)nb.push({k:0,g:{drive:mut(b.g.drive,0.2,6,P.mu),vth:mut(b.g.vth,0.01,0.5,P.mu),shield:mut(b.g.shield,0,1,P.mu)},x:nx,y:ny,q:b.q*0.9});
        else{nb.push({k:1,g:{coup:mut(b.g.coup,0.01,1.2,P.mu),reach:mut(b.g.reach,0.005,0.09,P.mu)},x:nx,y:ny,q:b.q*0.9});bQ++;}}}
    bodies.push(...nb);
    const nq=bodies.filter(b=>b.k===1).length; if(nq>peakQ)peakQ=nq;
  }
  const pl=bodies.filter(b=>b.k===0),pq=bodies.filter(b=>b.k===1);
  const m=(a,f)=>a.length?a.reduce((s,b)=>s+f(b.g),0)/a.length:0;
  return {nP:pl.length,nQ:pq.length,peakQ,bQ,shield:m(pl,g=>g.shield)};
}
console.log("stealC predLeak predVth | nP   nQ  peakQ  birthsQ shield");
for(const stealC of [1.0,2.5,5.0,10.0])
 for(const predLeak of [0.6,1.0])
  for(const predVth of [0.6]){
    const r=run({stealC,predLeak,predVth,ticks:8000});
    console.log(String(stealC).padStart(6),String(predLeak).padStart(8),String(predVth).padStart(7),"|",
      String(r.nP).padStart(4),String(r.nQ).padStart(4),String(r.peakQ).padStart(6),String(r.bQ).padStart(8),r.shield.toFixed(2).padStart(6));
  }
