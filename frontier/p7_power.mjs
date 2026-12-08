// p7_power.mjs -- does the TIME STRUCTURE of the power supply become an axis?
//
// SURVEY listed "supply" as an axis whose default (constant DC) was never
// justified. A chip is not powered by a flat rail: it has clocks, duty cycles,
// sleep states, and brownouts. If the supply is pulsed, then "being ready when
// the rail is up" is a trait, and the optimal Vth is no longer a single number.
//
// THE MODEL. The bus voltage is gated by a global clock:
//     V(x,t) = Vs * duty(t) - Rs*I*x,   duty(t) = 1 during the on-window
// Income is then  gEff*(V-Vth)^2  only while duty>0, but LEAKAGE RUNS ALL THE
// TIME. So a high Vth individual sleeps cheaply and wakes late; a low Vth
// individual wakes fast and bleeds. That is a real trade-off, and the optimum
// should shift with the duty cycle.
//
// ARMS
//   duty=1.00  DC (the old world)
//   duty=0.50  half-wave
//   duty=0.20  sparse pulses
//   duty=0.05  rare pulses
// PREDICTION, WRITTEN BEFORE THE RUN, AND IT WAS WRONG.
// I predicted mean Vth would FALL as duty falls, reasoning "you must be ready
// on short notice". Measured: it RISES, 0.19 -> 0.40 -> 0.68 -> 0.78.
// Why I was wrong: leakage is UNCONDITIONAL. When the rail is down, income is
// zero but the tax keeps running, so only a high Vth individual survives the
// dark. Duty cycling therefore selects for high Vth - which is exactly why
// real low-power chips use high-Vt and sleep transistors. The axis is real; my
// sign was backwards. Prediction kept here so the record shows it.

import { writeFileSync } from 'node:fs';

const opts = {
  ticks: 20000, seed: 11, G: 32,
  N0: 500, Vs: 1.0, Rsheet: 0.0008, V0: 0.18, leak0: 1.00,
  dt: 0.05, qmin: 0.05, c0: 0.03, walk: 0.018, GRID: 48, cellCap: 8.0,
  carry: 900, mu: 0.002,
  duty: 1.0,        // fraction of the period the rail is up
  period: 2.0,      // ticks per clock cycle
  droop: 1, leak: 1, noVth: 0,
  tag: 'dc',
};
for (const a of process.argv.slice(2)) {
  const [k, v] = a.split('=');
  if (k === 'tag') { opts.tag = v; continue; }
  for (const f of ['droop','leak','noVth']) if (k === f) opts[k] = +v;
  if (k in opts) opts[k] = +v;
}
const MU = opts.mu;
let s = opts.seed >>> 0;
const rnd = () => { s ^= s << 13; s >>>= 0; s ^= s >> 17; s ^= s << 5; s >>>= 0; return s / 4294967296; };

const dec = (g,a,b) => { let v=0; for(let i=a;i<b;i++) v=v*2+g[i]; return v/(2**(b-a)-1); };
const trait = (g) => ({ drive: 0.20+1.80*dec(g,0,8), Vth: 0.05+0.85*dec(g,8,16), qsplit: 1.0+3.0*dec(g,16,24) });
const copy = (g) => { const h=g.slice(); for(let i=0;i<h.length;i++) if(rnd()<MU) h[i]^=1; return h; };

const RS = opts.droop ? opts.Rsheet : 0;
const LK = opts.leak ? opts.leak0 : 0;
const VTH = (b) => (opts.noVth ? 0.40 : b.Vth);

const GN = opts.GRID, occ = new Float64Array(GN*GN);
let bodies=[], nextId=1, Ibus=0, Vfar=opts.Vs, dutyNow=1;
for (let i=0;i<opts.N0;i++){
  const g = Array.from({length:opts.G},()=>(rnd()<0.5?0:1));
  bodies.push({id:nextId++,x:rnd(),y:rnd(),q:1.5+rnd()*1.5,g,...trait(g),age:0,gen:0});
}
const cellOf=(b)=>{const gx=Math.min(GN-1,Math.max(0,Math.floor(b.x*GN)));const gy=Math.min(GN-1,Math.max(0,Math.floor(b.y*GN)));return gy*GN+gx;};

function solveBus(duty){
  const f=(I)=>{let sum=0;for(const b of bodies){const V=Math.max(0,duty*opts.Vs-RS*I*b.x);const o=V-VTH(b);if(o>0)sum+=b.gEff*o*o;}return sum-I;};
  let lo=0,hi=1e-6;
  while(f(hi)>0&&hi<1e6) hi*=2;
  for(let k=0;k<24;k++){const m=0.5*(lo+hi);if(f(m)>0)lo=m;else hi=m;}
  return 0.5*(lo+hi);
}
function buildOcc(){occ.fill(0);for(const b of bodies)occ[cellOf(b)]+=b.q;}

let splits=0,deaths=0;
const hist={t:[],n:[],Vth:[],varVth:[],duty:[]};

function tick(t){
  const phase = (t*opts.dt) % opts.period;
  dutyNow = (phase < opts.duty*opts.period) ? 1 : 0;
  buildOcc();
  for(const b of bodies){
    const c=cellOf(b);
    const free=Math.max(0,1-occ[c]/opts.cellCap);
    const r=Math.max(b.q,1e-6)/b.qsplit;
    b.gEff=b.drive*Math.cbrt(r*r)*free;
  }
  Ibus=solveBus(dutyNow);
  Vfar=Math.max(0,dutyNow*opts.Vs-RS*Ibus);
  const kids=[];
  for(const b of bodies){
    const V=Math.max(0,dutyNow*opts.Vs-RS*Ibus*b.x);
    const o=V-VTH(b);
    const i=o>0?b.gEff*o*o:0;
    const r=Math.max(b.q,1e-6)/b.qsplit;
    // leakage is unconditional: the rail being off does not stop the tax
    const leak=LK*Math.exp(-VTH(b)/opts.V0)*Math.cbrt(r*r);
    b.q+=(i-leak)*opts.dt;
    b.age+=opts.dt;
    if(b.q>b.qsplit){
      const half=b.q/2-opts.c0;
      if(half<=opts.qmin){b.q=b.qsplit;continue;}
      const g1=copy(b.g),g2=copy(b.g),t1=trait(g1),t2=trait(g2);
      const nx=(v)=>Math.min(0.999,Math.max(0,v));
      kids.push({id:nextId++,x:nx(b.x+(rnd()-0.5)*opts.walk),y:nx(b.y+(rnd()-0.5)*opts.walk),q:half,g:g1,...t1,age:0,gen:b.gen+1});
      kids.push({id:nextId++,x:nx(b.x+(rnd()-0.5)*opts.walk),y:nx(b.y+(rnd()-0.5)*opts.walk),q:half,g:g2,...t2,age:0,gen:b.gen+1});
      b.q=-1;splits++;
    }
  }
  bodies=bodies.filter(b=>b.q>0);
  bodies.push(...kids);
  const keep=[];
  for(const b of bodies){if(b.q<opts.qmin){deaths++;continue;}keep.push(b);}
  bodies=keep;
  if(bodies.length>opts.carry){while(bodies.length>opts.carry)bodies.splice(Math.floor(rnd()*bodies.length),1);}
  if(t%200===0){
    const n=bodies.length||1;
    const m=bodies.reduce((a,b)=>a+VTH(b),0)/n;
    const v=bodies.reduce((a,b)=>a+(VTH(b)-m)**2,0)/n;
    hist.t.push(t);hist.n.push(bodies.length);hist.Vth.push(m);hist.varVth.push(v);hist.duty.push(dutyNow);
  }
}

for(let t=0;t<=opts.ticks;t++)tick(t);

const n=bodies.length||1;
const m=bodies.reduce((a,b)=>a+VTH(b),0)/n;
const v=bodies.reduce((a,b)=>a+(VTH(b)-m)**2,0)/n;
const dr=bodies.reduce((a,b)=>a+b.drive,0)/n;
console.log('RESULT '+JSON.stringify({tag:opts.tag,seed:opts.seed,duty:opts.duty,n:bodies.length,meanVth:+m.toFixed(4),varVth:+v.toFixed(5),meanDrive:+dr.toFixed(3),splits,deaths}));
writeFileSync('p7_'+opts.tag+'_s'+opts.seed+'.json',JSON.stringify({opts,hist}));
