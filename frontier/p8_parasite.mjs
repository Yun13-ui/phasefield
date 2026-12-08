// p8_parasite.mjs -- the axis SURVEY left for last: REPLICATION MODE.
//
// Every world so far copies by splitting: one parent -> two children, and the
// genome is copied by my code. That is the "puppet" column. The question here
// is narrower and testable:
//
//   if copying fidelity is itself a heritable, costly trait, is it maintained?
//
// THE MODEL. One population, one extra gene: fid in [0,1].
//   COST    a high-fid individual pays fidCost*fid on its intake (proofreading
//           machinery is not free - this is the real biology).
//   BENEFIT a low-fid individual copies its other genes badly. Mutation sd on
//           drive/vth is scaled by (1-fid), so its offspring scatter and mostly
//           land where they cannot make a living.
//   COMPOUNDING  fid is copied with error proportional to (1-fid) too, so a
//           sloppy copier copies its own sloppiness badly. Error begets error.
//
// THE MEASURABLE CLAIM. There is an ERROR THRESHOLD in fidCost: below it,
// fidelity is maintained and the population is dominated by accurate copiers;
// above it, fidelity collapses, mutation load rises, and the population shrinks.
// That threshold is the semiconductor analogue of Eigen's error catastrophe,
// and unlike the rest of this project it does not depend on the substrate -
// only on the two numbers cost and load.

import { writeFileSync } from 'node:fs';

const opts = {
  ticks: 15000, seed: 11, N0: 400,
  Vs: 1.0, Rsheet: 0.0008, V0: 0.18, leak0: 1.0, dt: 0.05,
  qmin: 0.05, qsplit: 1.0, c0: 0.03, walk: 0.018, GRID: 48, cellCap: 8.0,
  carry: 1500,
  fidCost: 0.60,   // intake tax per unit of fidelity
  mutBase: 0.22,   // mutation sd on drive/vth at fid=0
  fidErr: 0.30,    // fid copying error at fid=0
  fid0: 0.7,
  droop: 1, noFidBenefit: 0, noFidCost: 0,
  tag: 'base',
};
for (const a of process.argv.slice(2)) {
  const [k,v] = a.split('=');
  if (k === 'tag') { opts.tag = v; continue; }
  for (const f of ['droop','noFidBenefit','noFidCost']) if (k === f) opts[k] = +v;
  if (k in opts) opts[k] = +v;
}
let s = opts.seed >>> 0;
const rnd = () => { s ^= s<<13; s>>>=0; s ^= s>>17; s ^= s<<5; s>>>=0; return s/4294967296; };
const clip=(x,lo,hi)=>x<lo?lo:x>hi?hi:x;
const gauss=()=>{ // sum of 3 uniforms, zero mean, unit-ish sd
  return (rnd()+rnd()+rnd()-1.5)/0.5;
};

const GN=opts.GRID, occ=new Float64Array(GN*GN);
let bodies=[], nextId=1, Ibus=0;
const mk=(fid)=>({id:nextId++,x:rnd(),y:rnd(),q:1.0+rnd()*1.0,
  drive:0.6+rnd()*1.6, vth:0.05+0.30*rnd(), fid, qsplit:opts.qsplit, age:0});
for(let i=0;i<opts.N0;i++) bodies.push(mk(clip(opts.fid0+(rnd()-0.5)*0.4,0,1)));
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
const hist={t:[],n:[],fid:[],varFid:[],meanVth:[],varVth:[]};

function tick(t){
  occ.fill(0);
  for(const b of bodies) occ[cellOf(b)]+=b.q;
  for(const b of bodies){
    const free=Math.max(0,1-occ[cellOf(b)]/opts.cellCap);
    const r=Math.max(b.q,1e-6)/b.qsplit;
    const tax = opts.noFidCost ? 0 : opts.fidCost*b.fid;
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
    b.q+=(i-leak)*opts.dt;
    b.age+=opts.dt;
    if(b.q>b.qsplit){
      const half=b.q/2-opts.c0;
      if(half<=opts.qmin){b.q=b.qsplit;continue;}
      const nx=(v)=>Math.min(0.999,Math.max(0,v));
      // THE LOAD: a sloppy copier scatters its offspring's working genes.
      const sd = opts.noFidBenefit ? 0.02 : opts.mutBase*(1-b.fid);
      const spawn=()=>{
        const ef = opts.fidErr*(1-b.fid);
        return {id:nextId++,x:nx(b.x+(rnd()-0.5)*opts.walk),y:nx(b.y+(rnd()-0.5)*opts.walk),
          q:half*0.9, qsplit:opts.qsplit,
          drive:clip(b.drive+gauss()*sd*3.0,0.2,6),
          vth:clip(b.vth+gauss()*sd*0.5,0.01,0.5),
          fid:clip(b.fid+gauss()*ef,0,1), age:0};
      };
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
    const n=bodies.length||1;
    const mf=bodies.reduce((a,b)=>a+b.fid,0)/n;
    const vf=bodies.reduce((a,b)=>a+(b.fid-mf)**2,0)/n;
    const mv=bodies.reduce((a,b)=>a+b.vth,0)/n;
    const vv=bodies.reduce((a,b)=>a+(b.vth-mv)**2,0)/n;
    hist.t.push(t);hist.n.push(bodies.length);hist.fid.push(mf);hist.varFid.push(vf);hist.meanVth.push(mv);hist.varVth.push(vv);
  }
}

for(let t=0;t<=opts.ticks;t++)tick(t);

const n=bodies.length||1;
const mf=bodies.reduce((a,b)=>a+b.fid,0)/n;
const vf=bodies.reduce((a,b)=>a+(b.fid-mf)**2,0)/n;
console.log('RESULT '+JSON.stringify({tag:opts.tag,seed:opts.seed,fidCost:opts.fidCost,n:bodies.length,
  meanFid:+mf.toFixed(4),varFid:+vf.toFixed(4),splits,deaths}));
writeFileSync('p8_'+opts.tag+'_s'+opts.seed+'.json',JSON.stringify({opts,hist}));
