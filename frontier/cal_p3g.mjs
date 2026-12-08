
// scan shieldCost: where does armour start paying for itself?
// Also scan predator pressure (N0pred) because theft rate is the benefit side.
function mulberry32(a){return function(){a|=0;a=(a+0x6D2B79F5)|0;let t=Math.imul(a^(a>>>15),1|a);t=Math.imul(t^(t>>>7),61|t);return ((t^(t>>>14))>>>0)/4294967296;};}
function run(o){
  const rnd=mulberry32(o.seed||13);
  const P={ticks:o.ticks,dt:0.05,Vs:1.0,leak0:1.0,V0:0.18,qmin:0.05,qsplit:1.0,
    qsplitPred:4.0,walk:0.015,mu:0.03,carry:2500,stealC:1.0,hmax:0.9,hhalf:0.35,
    stealEff:(o.stealEff!==undefined?o.stealEff:0.30),predCost:0.6,predVth:0.6,shieldCost:o.shieldCost,loadK:0.02};
  const bodies=[];
  for(let i=0;i<200;i++){const r=Math.sqrt(rnd())*0.45,a=rnd()*2*Math.PI;
    bodies.push({k:0,g:{drive:1+3*rnd(),vth:0.05+0.30*rnd(),shield:rnd()},x:0.5+Math.cos(a)*r,y:0.5+Math.sin(a)*r,q:1});}
  for(let i=0;i<o.N0pred;i++){const r=Math.sqrt(rnd())*0.45,a=rnd()*2*Math.PI;
    bodies.push({k:1,g:{coup:0.1+0.9*rnd(),reach:0.02+0.05*rnd()},x:0.5+Math.cos(a)*r,y:0.5+Math.sin(a)*r,q:1});}
  const clip=(x,lo,hi)=>x<lo?lo:x>hi?hi:x;
  const mut=(x,lo,hi,s)=>clip(x+(rnd()+rnd()+rnd()-1.5)*s,lo,hi);
  let theft=0;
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
      b.q+=P.dt*(b.intake-P.leak0*Math.exp(-b.g.vth/P.V0));}
    for(const pr of bodies){if(pr.k!==1)continue;
      let stolen=0;const R=pr.g.reach,R2=R*R;
      for(const pl of plants){
        const dx=pl.x-pr.x,dy=pl.y-pr.y,d2=dx*dx+dy*dy;
        if(d2>R2)continue;
        const w=1/(1+d2/(R2*0.25+1e-9));
        const take=(pl.intake||0)*pr.g.coup*(1-pl.g.shield*0.85)*w*P.stealC;
        stolen+=take;theft+=take;pl.q-=P.dt*take*0.5;}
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
    bodies.push(...nb);}
  const pl=bodies.filter(b=>b.k===0),pq=bodies.filter(b=>b.k===1);
  const m=(a,f)=>a.length?a.reduce((s,b)=>s+f(b.g),0)/a.length:0;
  const v=(a,f)=>{if(!a.length)return 0;const mu=m(a,f);return a.reduce((s,b)=>s+(f(b.g)-mu)**2,0)/a.length;};
  return {nP:pl.length,nQ:pq.length,sh:m(pl,g=>g.shield),vs:v(pl,g=>g.shield),theft};
}



// THE THRESHOLD QUESTION. p3_predation's own calibration arm (stealEff=0.30)
// gave shield 0.171 WITH predators vs 0.207 without -> armour looked useless.
// cal_p3e/f (stealEff=0.60, the file default) gave the opposite. So the sign
// depends on predation STRENGTH, and that is a testable threshold, not noise.
const SEEDS=[1,2,3,4];
const rows=[];
console.log("stealEff N0pred shieldCost | seed  nP  nQ  shield  varShield");
for(const stealEff of [0.30,0.45,0.60,0.75])
 for(const N0pred of [0,200]){
  const arr=[];
  for(const seed of SEEDS){
    const r=run({shieldCost:0.55,N0pred,ticks:15000,seed,stealEff});
    arr.push(r);
    console.log(stealEff.toFixed(2).padStart(8),String(N0pred).padStart(6),"|",
      String(seed).padStart(4),String(r.nP).padStart(4),String(r.nQ).padStart(3),
      r.sh.toFixed(3).padStart(8),r.vs.toFixed(4).padStart(11));
  }
  const mean=arr.reduce((s,r)=>s+r.sh,0)/arr.length;
  const sd=Math.sqrt(arr.reduce((s,r)=>s+(r.sh-mean)**2,0)/arr.length);
  rows.push({stealEff,N0pred,mean,sd,nP:arr.reduce((s,r)=>s+r.nP,0)/arr.length,nQ:arr.reduce((s,r)=>s+r.nQ,0)/arr.length});
  console.log("   -> mean",mean.toFixed(4),"sd",sd.toFixed(4));
 }
console.log("RESULT "+JSON.stringify(rows));
require('fs').writeFileSync('p3g.json',JSON.stringify(rows,null,1));