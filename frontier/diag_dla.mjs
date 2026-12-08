
// instrument: why does DLA stall before using its budget?
function mulberry32(a){return function(){a|=0;a=(a+0x6D2B79F5)|0;let t=Math.imul(a^(a>>>15),1|a);t=(t+Math.imul(t^(t>>>7),61|t))^t;return ((t^(t>>>14))>>>0)/4294967296;};}
const N=72, s=N+2, B=700;
function run(ps, seed){
  const rnd=mulberry32(seed);
  const phi=new Uint8Array(s*s);
  const ctr=(N+1)/2, ic=Math.round(ctr);
  phi[ic*s+ic]=1;
  let filled=1, rmax=1;
  let launches=0, hitOK=0, exitedBox=0, killed=0, walkedOut=0;
  let guard=0;
  while(filled<B && guard<B*600){
    guard++; launches++;
    const Rl=rmax+3, Rkill=Rl*2.4+8;
    let ang=rnd()*Math.PI*2;
    let x=ctr+Math.cos(ang)*Rl, y=ctr+Math.sin(ang)*Rl;
    let ok=false, hit=null, why='walk';
    for(let step=0;step<40000;step++){
      const d=(rnd()*8)|0;
      const dx=[1,-1,0,0,1,1,-1,-1][d], dy=[0,0,1,-1,1,-1,1,-1][d];
      x+=dx; y+=dy;
      const ix=Math.round(x), iy=Math.round(y);
      if(ix<1||ix>N||iy<1||iy>N){why='box';break;}
      if(phi[iy*s+ix]===1){x-=dx;y-=dy;hit=[Math.round(x),Math.round(y)];ok=true;why='hit';break;}
      const ddx=x-ctr,ddy=y-ctr;
      if(ddx*ddx+ddy*ddy>Rkill*Rkill){why='kill';break;}
    }
    if(why==='box')exitedBox++; else if(why==='kill')killed++; else if(why==='walk')walkedOut++;
    if(!ok) continue;
    hitOK++;
    const [hx,hy]=hit; const hi=hy*s+hx;
    if(phi[hi]===1) continue;
    const pStick=Math.min(1, ps*(0.5+0.5*3/8)*2.0);
    if(rnd()<pStick){phi[hi]=1;filled++;const ddx=hx-ctr,ddy=hy-ctr;const rr=Math.sqrt(ddx*ddx+ddy*ddy);if(rr>rmax)rmax=rr;}
  }
  return {ps, seed, filled, rmax, launches, hitOK, exitedBox, killed, walkedOut, guard};
}
for (const ps of [0.1,0.5,0.9]) for (const sd of [1,2]) {
  const r=run(ps,sd);
  console.log("ps="+ps, "seed="+sd, "filled="+r.filled, "rmax="+r.rmax.toFixed(1), "launch="+r.launches, "hit="+r.hitOK, "box="+r.exitedBox, "kill="+r.killed, "walk="+r.walkedOut);
}
