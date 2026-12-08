
// 诊断 P4 冻结原因：把 carry 放大 10 倍看是否还冻
function mulberry32(a){return function(){a|=0;a=(a+0x6D2B79F5)|0;let t=Math.imul(a^(a>>>15),1|a);t=(t+Math.imul(t^(t>>>7),61|t))^t;return ((t^(t>>>14))>>>0)/4294967296;};}
const DX8=[1,1,0,-1,-1,-1,0,1], DY8=[0,1,1,1,0,-1,-1,-1];
const OPS=['GROW','TURN','REPEAT','IFNBR'];
function run(o){
  const rnd=mulberry32(o.seed||17);
  const P={carry:o.carry,dt:0.05,qmin:0.05,qsplit:1.0,walk:0.015,
    muPoint:0.03,muIns:0.03,muDel:0.02,maxLen:80,minLen:4,
    gGain:o.gGain,gCost:o.gCost,MAXC:700,ticks:o.ticks||20000,metab:o.metab||0.004,
    noEvolve:0,fixedLen:0};
  function randRule(){const op=OPS[(rnd()*4)|0];
    if(op==='GROW')return{op,d:(rnd()*8)|0};
    if(op==='TURN')return{op,d:((rnd()*7)|0)-3};
    if(op==='REPEAT')return{op,n:2+((rnd()*6)|0)};
    return{op:'IFNBR',k:1+((rnd()*5)|0)};}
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
    return cells;}
  function perim(cells){let p=0;for(const c of cells){const [a,b]=c.split(',').map(Number);
    if(!cells.has((a+1)+','+b))p++;if(!cells.has((a-1)+','+b))p++;
    if(!cells.has(a+','+(b+1)))p++;if(!cells.has(a+','+(b-1)))p++;}return p;}
  function stats(cells){const A=cells.size;if(A<3)return{A,P:0,net:-1};
    const Pr=perim(cells);return{A,P:Pr,net:P.gGain*Pr-P.gCost*A};}
  function mutate(g){if(P.noEvolve)return g.map(r=>({...r}));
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
  for(let i=0;i<150;i++){const r=Math.sqrt(rnd())*0.45,a=rnd()*2*Math.PI;
    const g=newGenome();
    bodies.push({g,x:0.5+Math.cos(a)*r,y:0.5+Math.sin(a)*r,q:1,st:stats(develop(g))});}
  let t=0,peakN=0,hitCap=0;
  const marks=[];
  for(let s=0;s<P.ticks;s++){
    t+=P.dt;
    const G=24,grid=new Map();
    for(const b of bodies){const k=((b.y*G)|0)*G+((b.x*G)|0);let a=grid.get(k);if(!a){a=[];grid.set(k,a);}a.push(b);}
    const R2=0.16*0.16;
    for(const b of bodies){
      let comp=0;const kx=(b.x*G)|0,ky=(b.y*G)|0;
      for(let dy=-4;dy<=4;dy++)for(let dx=-4;dx<=4;dx++){
        const arr=grid.get(((ky+dy+G)%G)*G+((kx+dx+G)%G));if(!arr)continue;
        for(const o2 of arr){if(o2===b)continue;
          const ddx=o2.x-b.x,ddy=o2.y-b.y;if(ddx*ddx+ddy*ddy>R2)continue;
          comp+=o2.st.P*0.02;}}
      b.q+=P.dt*(b.st.net/(1+comp*0.5)-P.metab);}
    for(let i=bodies.length-1;i>=0;i--)if(bodies[i].q<=P.qmin)bodies.splice(i,1);
    const nb=[];
    for(const b of bodies){
      if(b.q>P.qsplit&&bodies.length+nb.length<P.carry){
        b.q*=0.5;const a=rnd()*2*Math.PI,st=P.walk*Math.sqrt(2);
        let nx=(b.x+Math.cos(a)*st)%1,ny=(b.y+Math.sin(a)*st)%1;nx=(nx+1)%1;ny=(ny+1)%1;
        const g2=mutate(b.g);
        nb.push({g:g2,x:nx,y:ny,q:b.q*0.9,st:stats(develop(g2))});}}
    bodies.push(...nb);
    if(bodies.length>peakN)peakN=bodies.length;
    if(bodies.length>=P.carry)hitCap++;
    if(s%2000===0){const n=bodies.length||1;
      marks.push({t:Math.round(t),n:bodies.length,
        len:(bodies.reduce((s2,b)=>s2+b.g.length,0)/n).toFixed(2),
        A:(bodies.reduce((s2,b)=>s2+b.st.A,0)/n).toFixed(1),
        net:(bodies.reduce((s2,b)=>s2+b.st.net,0)/n).toFixed(2)});}
  }
  return {marks,peakN,hitCap,carry:P.carry,ticks:P.ticks};
}
console.log("carry=900 gain=0.022 cost=0.0024");
const a=run({carry:900,gGain:0.022,gCost:0.0024,ticks:20000});
for(const m of a.marks)console.log(String(m.t).padStart(6),String(m.n).padStart(4),String(m.len).padStart(6),String(m.A).padStart(6),String(m.net).padStart(6));
console.log("peak",a.peakN,"ticks at cap",a.hitCap,"/",a.ticks);
console.log("");
console.log("carry=9000 (10x) gain=0.022 cost=0.0024");
const b=run({carry:9000,gGain:0.022,gCost:0.0024,ticks:20000});
for(const m of b.marks)console.log(String(m.t).padStart(6),String(m.n).padStart(4),String(m.len).padStart(6),String(m.A).padStart(6),String(m.net).padStart(6));
console.log("peak",b.peakN,"ticks at cap",b.hitCap,"/",b.ticks);
