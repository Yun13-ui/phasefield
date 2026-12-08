// p9_transition.mjs -- the deepest axis: can two replicators FUSE into one unit?
//
// A "major transition" in evolution is when independent replicators stop being
// independent: genes into chromosomes, cells into organisms, organisms into
// colonies. Every world so far has one kind of individual. Here there are two
// strains, and the question is whether the DEPENDENCE between them deepens.
//
// THE MODEL. Two complementary strains share the bus.
//   A-strain makes nutrient X from power, but needs Y to grow.
//   B-strain makes nutrient Y from power, but needs X to grow.
// Each also carries a "self-sufficiency" gene s in [0,1]: it can make a little
// of the OTHER nutrient itself, at a cost. s=1 means fully independent (pays a
// lot), s=0 means fully obligate (pays nothing, dies alone).
//
// THE MEASURABLE CLAIM, and this is the whole point:
//   s should DECLINE when partners are reliably nearby (specialisation pays),
//   and the population should then become FRAGILE: remove one strain and the
//   other cannot recover on its own. That fragility is the signature of a
//   major transition, and it is testable by a knockdown experiment.
//
// ARMS
//   base            both strains, partners mixed
//   soloA           only A seeded: if s is low, A must die (it cannot make Y)
//   noMutual        self-sufficiency is free (cost=0): s should go to 1
//   segregated      A and B seeded in separate halves: mixing costs, so s
//                   should stay HIGH - dependence only evolves with contact

import { writeFileSync } from 'node:fs';

const opts = {
  ticks: 15000, seed: 11, N0A: 250, N0B: 250,
  Vs: 1.0, Rsheet: 0.0008, V0: 0.18, leak0: 1.0, dt: 0.05,
  qmin: 0.05, qsplit: 1.0, c0: 0.03, walk: 0.018, GRID: 48, cellCap: 8.0,
  carry: 1600, mu: 0.02,
  selfCost: 0.85,     // intake tax at s=1
  crossLen: 0.10,     // how far a partner's nutrient reaches
  crossGain: 0.55,    // how much of the partner's nutrient you get
  s0: 0.5,
  soloA: 0, noMutual: 0, segregated: 0, droop: 1,
  tag: 'base',
};
for (const a of process.argv.slice(2)) {
  const [k,v] = a.split('=');
  if (k === 'tag') { opts.tag = v; continue; }
  for (const f of ['soloA','noMutual','segregated','droop']) if (k === f) opts[k] = +v;
  if (k in opts) opts[k] = +v;
}
let s = opts.seed >>> 0;
const rnd = () => { s ^= s<<13; s>>>=0; s ^= s>>17; s ^= s<<5; s>>>=0; return s/4294967296; };
const clip=(x,lo,hi)=>x<lo?lo:x>hi?hi:x;
const gauss=()=>(rnd()+rnd()+rnd()-1.5)/0.5;

const GN=opts.GRID, occ=new Float64Array(GN*GN), nutX=new Float64Array(GN*GN), nutY=new Float64Array(GN*GN);
let bodies=[], nextId=1, Ibus=0;
const mk=(strain)=>{
  let x=rnd(), y=rnd();
  if(opts.segregated) x = strain===0 ? rnd()*0.45 : 0.55+rnd()*0.45;
  return {id:nextId++,k:strain,x,y,q:1.0+rnd()*1.0,
    drive:0.8+rnd()*1.4, vth:0.05+0.28*rnd(),
    s:clip(opts.s0+(rnd()-0.5)*0.4,0,1), qsplit:opts.qsplit, age:0};
};
for(let i=0;i<opts.N0A;i++) bodies.push(mk(0));
for(let i=0;i<(opts.soloA?0:opts.N0B);i++) bodies.push(mk(1));
const cellOf=(b)=>{const gx=Math.min(GN-1,Math.max(0,Math.floor(b.x*GN)));const gy=Math.min(GN-1,Math.max(0,Math.floor(b.y*GN)));return gy*GN+gx;};
const RS=opts.droop?opts.Rsheet:0;

function solveBus(){
  const f=(I)=>{let sum=0;for(const b of bodies){const V=Math.max(0,opts.Vs-RS*I*b.x);const o=V-b.vth;if(o>0)sum+=b.gEff*o*o;}return sum-I;};
  let lo=0,hi=1e-6;
  while(f(hi)>0&&hi<1e6)hi*=2;
  for(let k=0;k<24;k++){const m=0.5*(lo+hi);if(f(m)>0)lo=m;else hi=m;}
  return 0.5*(lo+hi);
}
let splits=0,deaths=0;
const hist={t:[],nA:[],nB:[],s:[],varS:[],xAB:[]};

function tick(t){
  occ.fill(0); nutX.fill(0); nutY.fill(0);
  // each individual exudes the nutrient it makes; partners within crossLen
  // harvest the other one. s adds a small self-supply of the other nutrient.
  for(const b of bodies){
    const c=cellOf(b);
    occ[c]+=b.q;
    if(b.k===0) nutX[c]+=b.q; else nutY[c]+=b.q;
  }
  // blur the nutrient fields so it has a length scale
  const R=Math.max(1,Math.round(opts.crossLen*GN));
  const bx=new Float64Array(GN*GN), by=new Float64Array(GN*GN);
  for(let gy=0;gy<GN;gy++)for(let gx=0;gx<GN;gx++){
    let sx=0,sy=0,cnt=0;
    for(let dy=-R;dy<=R;dy++)for(let dx=-R;dx<=R;dx++){
      if(dx*dx+dy*dy>R*R) continue;
      const j=((gy+dy+GN)%GN)*GN+((gx+dx+GN)%GN);
      sx+=nutX[j]; sy+=nutY[j]; cnt++;
    }
    // NOT divided by cnt: cnt is the window area, so dividing turns the
    // nutrient into a mean over ~100 cells and dilutes a partner to nothing.
    // Keep it as a local DENSITY (partner mass per window) instead.
    bx[gy*GN+gx]=sx; by[gy*GN+gx]=sy;
  }
  for(const b of bodies){
    const c=cellOf(b);
    const free=Math.max(0,1-occ[c]/opts.cellCap);
    const r=Math.max(b.q,1e-6)/b.qsplit;
    const tax = opts.noMutual ? 0 : opts.selfCost*b.s;
    // the partner's nutrient: X-strain needs Y, B needs X
    const partner = b.k===0 ? by[c] : bx[c];
    const own = b.k===0 ? bx[c] : by[c];
    // normalise by ONE individual's mass so "a partner nearby" reads as ~1
    b.supply = opts.crossGain*(partner/1.5) + b.s*0.8*Math.min(1, own/1.5 + 0.02);
    b.gEff = b.drive*Math.cbrt(r*r)*free*Math.max(0.01,1-tax);
  }
  Ibus=solveBus();
  const kids=[];
  for(const b of bodies){
    const V=Math.max(0,opts.Vs-RS*Ibus*b.x);
    const o=V-b.vth;
    const i=o>0?b.gEff*o*o:0;
    const r=Math.max(b.q,1e-6)/b.qsplit;
    const leak=opts.leak0*Math.exp(-b.vth/opts.V0)*Math.cbrt(r*r);
    // growth is limited by the scarcest input: power and the partner nutrient
    const lim = Math.min(1, b.supply*2.0);
    b.q += (i*lim - leak)*opts.dt;
    b.age+=opts.dt;
    if(b.q>b.qsplit){
      const half=b.q/2-opts.c0;
      if(half<=opts.qmin){b.q=b.qsplit;continue;}
      const nx=(v)=>Math.min(0.999,Math.max(0,v));
      const spawn=()=>({id:nextId++,k:b.k,x:nx(b.x+(rnd()-0.5)*opts.walk),y:nx(b.y+(rnd()-0.5)*opts.walk),
        q:half*0.9,qsplit:opts.qsplit,
        drive:clip(b.drive+gauss()*opts.mu*3,0.2,6),
        vth:clip(b.vth+gauss()*opts.mu*0.5,0.01,0.5),
        s:clip(b.s+gauss()*opts.mu*0.5,0,1), age:0});
      kids.push(spawn()); kids.push(spawn());
      b.q=-1; splits++;
    }
  }
  bodies=bodies.filter(b=>b.q>0);
  bodies.push(...kids);
  const keep=[];
  for(const b of bodies){ if(b.q<opts.qmin){deaths++;continue;} keep.push(b); }
  bodies=keep;
  if(bodies.length>opts.carry){while(bodies.length>opts.carry)bodies.splice(Math.floor(rnd()*bodies.length),1);}
  if(t%200===0){
    const nA=bodies.filter(b=>b.k===0).length, nB=bodies.filter(b=>b.k===1).length;
    const n=bodies.length||1;
    const ms=bodies.reduce((a,b)=>a+b.s,0)/n;
    const vs=bodies.reduce((a,b)=>a+(b.s-ms)**2,0)/n;
    hist.t.push(t);hist.nA.push(nA);hist.nB.push(nB);hist.s.push(ms);hist.varS.push(vs);
    hist.xAB.push(nA+nB>0?nA/(nA+nB):0);
  }
}

for(let t=0;t<=opts.ticks;t++)tick(t);

const nA=bodies.filter(b=>b.k===0).length, nB=bodies.filter(b=>b.k===1).length;
const n=bodies.length||1;
const ms=bodies.reduce((a,b)=>a+b.s,0)/n;
const vs=bodies.reduce((a,b)=>a+(b.s-ms)**2,0)/n;
console.log('RESULT '+JSON.stringify({tag:opts.tag,seed:opts.seed,soloA:opts.soloA,segregated:opts.segregated,
  noMutual:opts.noMutual,n:nA+nB,nA,nB,meanS:+ms.toFixed(4),varS:+vs.toFixed(4),splits,deaths}));
writeFileSync('p9_'+opts.tag+'_s'+opts.seed+'.json',JSON.stringify({opts,hist}));
