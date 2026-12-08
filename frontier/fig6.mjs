
// fig6.mjs -- the design space, and the four things measured inside it.
import { Canvas } from '../alife/png.mjs';
import { readFileSync } from 'node:fs';
const p1=JSON.parse(readFileSync('p1data.json','utf8'));
const p2=JSON.parse(readFileSync('p2data.json','utf8'));
const p4=JSON.parse(readFileSync('p4data.json','utf8'));
const p5=JSON.parse(readFileSync('p5data.json','utf8'));

const W=1260,H=940;
const cv=new Canvas(W,H,[250,250,248]);
const INK=[26,26,30],GRID=[226,226,222],MUT=[132,132,138];
const RED=[200,52,48],BLUE=[40,96,190],GREEN=[26,138,88],ORANGE=[222,138,30],PURPLE=[122,62,168];

function panel(x,y,w,h,title,sub){
  cv.rect(x,y,w,h,[255,255,255]);
  cv.hline(x,x+w-1,y,GRID);cv.hline(x,x+w-1,y+h-1,GRID);
  cv.vline(x,y,y+h-1,GRID);cv.vline(x+w-1,y,y+h-1,GRID);
  cv.text(x,y-42,title,INK,2);
  if(sub)cv.text(x,y-20,sub,MUT,1);
  return{x,y,w,h};
}
function ax(p,xs,ys){
  const x0=p.x+64,x1=p.x+p.w-24,y0=p.y+30,y1=p.y+p.h-46;
  return{X:v=>x0+(x1-x0)*(v-xs[0])/(xs[1]-xs[0]),Y:v=>y1-(y1-y0)*(v-ys[0])/(ys[1]-ys[0]),x0,x1,y0,y1};
}
function frame(a,ys,fmt,xf){
  for(let k=0;k<=4;k++){const v=ys[0]+(ys[1]-ys[0])*k/4,yy=Math.round(a.Y(v));
    for(let x=a.x0;x<=a.x1;x+=3)cv.set(x,yy,GRID);
    cv.text(a.x0-54,yy-3,fmt(v),MUT,1);}
  cv.hline(a.x0,a.x1,a.y1,INK);cv.vline(a.x0,a.y0,a.y1,INK);
  if(xf)for(let k=0;k<=4;k++){const v=xf.min+(xf.max-xf.min)*k/4,xx=Math.round(a.X(v));
    cv.text(xx-10,a.y1+10,xf.fmt(v),MUT,1);}
}
function series(a,pts,color,width=2){
  for(let i=1;i<pts.length;i++){const[px,py]=pts[i-1],[qx,qy]=pts[i];
    for(let w=0;w<width;w++)cv.line(Math.round(a.X(px)),Math.round(a.Y(py))+w,Math.round(a.X(qx)),Math.round(a.Y(qy))+w,color);}
}
function caption(p,s){cv.text(p.x+2,p.y+p.h+11,s,MUT,1);}
function legend(x,y,items){
  cv.rect(x-8,y-10,238,items.length*18+14,[255,255,255]);
  items.forEach(([c,label,wid],i)=>{cv.rect(x,y+i*18,16,wid===1?1:3,c);cv.text(x+24,y+i*18-3,label,INK,1);});
}

cv.text(56,52,'DESIGN SPACE OF SILICON LIFE',INK,3);
cv.text(56,86,'FIVE AXES WERE HELD AT DEFAULTS WITHOUT JUSTIFICATION. FOUR OF THEM WERE OPENED AND MEASURED.',MUT,1);

// ---------- 1 ----------
const pA=panel(56,170,540,250,'1. IS SHAPE AN INFORMATION CARRIER?','BROAD-SENSE HERITABILITY OF GROWTH FORM');
{
  const a=ax(pA,[0,1],[0,4]);
  frame(a,[0,4],v=>v.toFixed(0),null);
  p1.traits.forEach((tt,i)=>{
    const x0=a.X(0.10+i*0.235), x1=a.X(0.10+i*0.235+0.14);
    const y=Math.round(a.Y(tt.h2*4));
    cv.rect(Math.round(x0),y,Math.round(x1-x0),a.y1-y,RED);
    cv.text(Math.round(x0)+1,y-15,tt.h2.toFixed(3),INK,1);
    cv.text(Math.round(x0)-6,a.y1+12,['COMPACT','ELONG','LOBES','SOLID'][i],MUT,1);
  });
  cv.text(a.x0-54,a.y0-14,'h2 x4',MUT,1);
  cv.text(a.x0,a.y1+26,'MEAN H2 OVER 4 TRAITS = '+p1.h2mean.toFixed(3),RED,1);
}
caption(pA,'SIGNAL/NOISE '+p1.ratio.toFixed(2)+'  -  SAME-AREA BODY PLANS DIFFER FAR MORE BETWEEN GENOMES THAN WITHIN ONE');

// ---------- 2 ----------
const pB=panel(660,170,544,250,'2. IS PHASE AN INFORMATION CARRIER?','LOCAL COUPLING: A DOMAIN LOCKS; DOMAINS COMPETE');
{
  const tmax=p2.hist[p2.hist.length-1].t;
  const a=ax(pB,[0,tmax],[0,12]);
  frame(a,[0,12],v=>v.toFixed(0),{min:0,max:tmax,fmt:v=>v.toFixed(0)});
  series(a,p2.hist.map(h=>[h.t,h.dom]),BLUE,2);
  series(a,p2.hist.map(h=>[h.t,h.domGood]),GREEN,2);
  legend(a.x0+14,a.y0+14,[[BLUE,'PHASE DOMAINS (LOCKED)',2],[GREEN,'... LOCKED IN THE WINDOW',2]]);
  cv.text(a.x1-142,a.y0+10,'GLOBAL R '+p2.R.toFixed(3),INK,1);
  cv.text(a.x1-142,a.y0+26,'PHASE IS A TRADITION,',MUT,1);
  cv.text(a.x1-142,a.y0+40,'NOT A REGISTER',MUT,1);
}
caption(pB,'OFFSPRING ARE BORN AT RANDOM PHASE - NO GENE CARRIES IT, YET A LOCKED DOMAIN PERSISTS');

// ---------- 3 ----------
const pC=panel(56,510,540,250,'3. DOES COMPLEXITY NEED A LONGER GENOME?','VARIABLE-LENGTH RULES / FIXED FLUX / BACKGROUND DEATH');
{
  const tmax=p4.hist[p4.hist.length-1].t;
  const a=ax(pC,[0,tmax],[0,60]);
  frame(a,[0,60],v=>v.toFixed(0),{min:0,max:tmax,fmt:v=>v.toFixed(0)});
  series(a,p4.hist.map(h=>[h.t,h.mP]),RED,2);
  series(a,p4.hist.map(h=>[h.t,h.mA*3]),ORANGE,2);
  legend(a.x0+14,a.y0+14,[[RED,'PERIMETER (FOLDS)',2],[ORANGE,'AREA X3',2]]);
  const L=p4.hist[p4.hist.length-1],F=p4.hist[0];
  cv.text(a.x1-136,a.y1-56,'LENGTH '+F.ml.toFixed(1)+' -> '+L.ml.toFixed(1),INK,1);
  cv.text(a.x1-136,a.y1-38,'PERIMETER X'+(L.mP/F.mP).toFixed(1),RED,1);
  cv.text(a.x1-136,a.y1-22,'AREA X'+(L.mA/F.mA).toFixed(1),ORANGE,1);
}
caption(pC,'FOLDING IS STRONGLY SELECTED; LENGTH BARELY MOVES - THE PREDICTION IS REFUTED AT 4 INSTRUCTIONS');

// ---------- 4 ----------
const pD=panel(660,510,544,250,'4. ABOUT LIFE, OR ABOUT MY CODE?','THE SAME TRADE-OFF ON THREE SUBSTRATES');
{
  const a=ax(pD,[0,3],[0,0.26]);
  frame(a,[0,0.26],v=>v.toFixed(2),null);
  ['A','B','C'].forEach((s,i)=>{
    const m=p5.summary[s].mean,sd=p5.summary[s].sd;
    const x=Math.round(a.X(i+0.5));
    const yTop=Math.round(a.Y(Math.min(0.26,m+sd))),yBot=Math.round(a.Y(m-sd));
    cv.rect(x-3,yTop,7,yBot-yTop,[212,212,218]);
    const ym=Math.round(a.Y(m));
    cv.rect(x-14,ym-1,29,3,[BLUE,GREEN,PURPLE][i]);
    cv.text(x-16,a.y1+12,['A FILM','B AUTOMATA','C COLLOID'][i],MUT,1);
    cv.text(x-16,yTop-(i===0?30:16),m.toFixed(3),INK,1);
  });
  const yx=Math.round(a.Y(p5.xstar));
  for(let xx=a.x0;xx<=a.x1;xx+=6)cv.set(xx,yx,RED);
  cv.text(a.x0+4,yx-14,'ANALYTIC OPTIMUM '+p5.xstar.toFixed(3),RED,1);
  cv.text(a.x0+4,a.y1+28,'CROSS-SUBSTRATE SD '+p5.crossSD.toFixed(3)+'  >  SEED SD '+p5.withinAvg.toFixed(3),INK,1);
}
caption(pD,'THE OPTIMUM EXISTS EVERYWHERE (CLAIM ABOUT SELECTION); WHERE IT LANDS IS SUBSTRATE-DEPENDENT');

cv.text(56,846,'EVERY PANEL REPORTS A NEGATIVE OR A REFUTED PREDICTION AS PROMINENTLY AS A POSITIVE ONE.',MUT,1);
cv.text(56,864,'AXES STILL CLOSED: ENERGY IN TIME (PULSES), PREDATION-DRIVEN TROPHIC STRUCTURE, GENOME LENGTH BEYOND 4.',MUT,1);
cv.text(56,882,'SOURCE: /sdcard/dsh/phasefield/frontier/  -  P1 HERIT, P2 PHASE, P4 VARGENOME, P5 SUBSTRATE',MUT,1);

cv.save('fig6.png');
console.log('wrote fig6.png');