// fig7.mjs -- the four new cells of the design space, on one page.
import { Canvas } from '../alife/png.mjs';

const W = 1280, H = 1020;
const cv = new Canvas(W, H);
cv.clear([250,250,248]);

const INK=[26,26,32], MUT=[110,110,120], RED=[176,42,38], BLU=[32,74,150], GRN=[34,110,72], AMB=[186,120,20];

cv.text(44, 46, 'FOUR MORE CELLS OF THE DESIGN SPACE', INK, 2);
cv.text(44, 72, 'SURVEY2 - space as a real axis, duty-cycled power, a fidelity threshold, and a major transition.', MUT, 1);

function panel(x, y, w, h, n, title, sub) {
  cv.rect(x, y, w, h, [255,255,255]);
  cv.rect(x, y, w, 1, [222,222,228]); cv.rect(x, y+h-1, w, 1, [222,222,228]);
  cv.rect(x, y, 1, h, [222,222,228]); cv.rect(x+w-1, y, 1, h, [222,222,228]);
  cv.text(x+18, y+32, n + '. ' + title, INK, 2);
  cv.text(x+18, y+52, sub, MUT, 1);
}
function yaxis(x, y, w, h, ylo, yhi) {
  cv.line(x, y+h, x+w, y+h, MUT); cv.line(x, y, x, y+h, MUT);
  for (let i = 0; i <= 4; i++) {
    const v = ylo + (yhi-ylo)*i/4, py = y+h - h*i/4;
    cv.text(x-8-cv.textWidth(v.toFixed(2),1), py-3, v.toFixed(2), MUT, 1);
    cv.rect(x-3, py, 3, 1, MUT);
  }
}
const sx=(v,x,w,lo,hi)=>x+(v-lo)/(hi-lo)*w;
const sy=(v,y,h,lo,hi)=>y+h-(v-lo)/(hi-lo)*h;

// ---- 1. space
{
  const px=96, py=174, pw=440, ph=240;
  panel(44, 100, 588, 410, '1', 'IS SPACE A REAL AXIS', 'Hard carrying capacity vs a resource field that regrows.');
  yaxis(px,py,pw,ph,0,0.9);
  const arms=[
    {k:'HARD CAP (old)',q:[0.004,0.037,0.089],v:0.3077,col:RED},
    {k:'RESOURCE + SAG',q:[0.041,0.170,0.563],v:0.5358,col:BLU},
    {k:'RESOURCE, NO SAG',q:[0.133,0.534,0.937],v:0.6123,col:GRN},
  ];
  for(const a of arms){
    const Y=sy(a.v,py,ph,0,0.9);
    const x1=sx(a.q[0],px,pw,0,1), x2=sx(a.q[2],px,pw,0,1);
    cv.rect(x1,Y-4,Math.max(4,x2-x1),8,a.col);
    cv.rect(sx(a.q[1],px,pw,0,1)-2,Y-8,4,16,INK);
  }
  cv.text(px, py+ph+20, 'position x along the bus  (bar = p10..p90 of x, tick = median)', MUT, 1);
  const lg=py+ph+44;
  for(let i=0;i<arms.length;i++){
    const a=arms[i];
    cv.rect(px, lg+i*17-6, 14, 6, a.col);
    cv.text(px+22, lg+i*17-9, a.k+'  ->  mean Vth '+a.v.toFixed(3), MUT, 1);
  }
  cv.text(px, lg+3*17+10, 'with sag: spearman(x,Vth) = -0.210  (Vth falls as x rises)', INK, 1);
}

// ---- 2. duty
{
  const px=752, py=178, pw=440, ph=250;
  panel(700, 104, 588, 390, '2', 'DUTY-CYCLED POWER', 'Leakage is unconditional. Dark periods select high Vth.');
  yaxis(px,py,pw,ph,0,0.95);
  const pts=[[1.0,0.182],[0.5,0.351],[0.2,0.646],[0.05,0.846]];
  for(let i=0;i<pts.length-1;i++)
    cv.line(sx(pts[i][0],px,pw,0,1), sy(pts[i][1],py,ph,0,0.95),
            sx(pts[i+1][0],px,pw,0,1), sy(pts[i+1][1],py,ph,0,0.95), BLU);
  for(const [d,v] of pts){
    const X=sx(d,px,pw,0,1), Y=sy(v,py,ph,0,0.95);
    cv.rect(X-4,Y-4,8,8,BLU);
    cv.text(X+10,Y+10,v.toFixed(2),INK,1);
  }
  cv.text(px, py+ph+20, 'duty cycle  (1.0 = DC, 0.05 = rare pulses)', MUT, 1);
  cv.text(px, py+ph+44, 'PREDICTED before the run: falls.', RED, 1);
  cv.text(px, py+ph+62, 'MEASURED: rises 0.18 -> 0.85. My sign was backwards.', MUT, 1);
}

// ---- 3. fidelity
{
  const px=96, py=608, pw=440, ph=250;
  panel(44, 534, 588, 390, '3', 'THE ERROR THRESHOLD', 'Cost of proofreading vs the load of not proofreading.');
  yaxis(px,py,pw,ph,0,1.05);
  const pts=[[0,1.0],[0.15,1.0],[0.30,0.9935],[0.45,0.504],[0.60,0.374],[0.75,0.341]];
  for(let i=0;i<pts.length-1;i++)
    cv.line(sx(pts[i][0],px,pw,0,1), sy(pts[i][1],py,ph,0,1.05),
            sx(pts[i+1][0],px,pw,0,1), sy(pts[i+1][1],py,ph,0,1.05), GRN);
  for(const [c,v] of pts){
    const X=sx(c,px,pw,0,1), Y=sy(v,py,ph,0,1.05);
    cv.rect(X-4,Y-4,8,8,GRN);
  }
  const tx=sx(0.375,px,pw,0,1);
  cv.rect(tx,py,1,ph,[196,196,204]);
  cv.text(tx+8,py+16,'threshold',MUT,1);
  cv.text(tx+8,py+34,'0.30 - 0.45',INK,1);
  cv.text(px, py+ph+20, 'fidelity cost per unit of accuracy', MUT, 1);
  cv.text(px, py+ph+44, 'below it: fidelity stays at 1.0. above it: collapses to ~0.35.', MUT, 1);
}

// ---- 4. transition
{
  const px=752, py=608, pw=440, ph=250;
  panel(700, 534, 588, 390, '4', 'DEPENDENCE THEN FRAGILITY', 'Self-sufficiency gene s: 0 = obligate, 1 = survives alone.');
  yaxis(px,py,pw,ph,0,0.7);
  const bars=[['MIXED',0.041,BLU],['NO PARTNER',0.556,RED],['SELF-SUFF FREE',0.596,AMB]];
  const slot=pw/3, bw=slot*0.56;
  for(let i=0;i<bars.length;i++){
    const [lab,v,col]=bars[i];
    const bx2=px+slot*i+(slot-bw)/2, bh=(v/0.7)*ph;
    cv.rect(bx2, py+ph-bh, bw, bh, col);
    cv.text(bx2+bw/2-cv.textWidth(v.toFixed(3),1)/2, py+ph-bh-18, v.toFixed(3), INK, 1);
    const lw=cv.textWidth(lab,1);
    cv.text(bx2+bw/2-lw/2, py+ph+20, lab, MUT, 1);
  }
  cv.text(px, py+ph+44, 'remove the partner and s doubles: dependence is real, and it is fragile.', MUT, 1);
}

cv.text(44, H-52, 'E  with sag spearman(x,Vth) = -0.210, without sag +0.141, Vth never read -> variance exactly 0.000.', MUT, 1);
cv.text(44, H-34, 'F  0.18 -> 0.85 across duty 1.0 -> 0.05, three seeds, seed spread 0.003.    G  collapse between 0.30 and 0.45.', MUT, 1);
cv.text(44, H-16, 'H  s = 0.041 with partners, 0.556 without, 0.596 when self-sufficiency is free.', MUT, 1);
cv.save('/sdcard/dsh/phasefield/frontier/fig7.png');
console.log('ok');