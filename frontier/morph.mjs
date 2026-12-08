
// 形状即信息 —— 定预算 Eden 生长
//
// 为什么不用 DLA：DLA 的团簇半径会一路涨到盒子边（rmax 实测 49.5，盒子半宽 35.5），
// 之后 99.9% 的粒子在盒外就被判死（diag_dla 实测 box=414633 / launch=420000），
// 预算用不完 → 面积从 362 到 800 乱跳 → "形状差异"里混进了"大小差异"。
//
// Eden 生长：从 1 个格开始，每次从周长里按权重挑一个空格加入。
//   权重 = exp(-branch*(nb-2)) * dirWeight
//   nb = 该空格的已占据邻居数（0..8）
//   branch=0 → 偏好 nb 大的位置 → 致密、平滑
//   branch=1 → 偏好 nb 小的位置 → 尖端先长 → 枝晶
//   dirWeight = 1 + aniso*bias*(cos(folds*(a-theta)) - 0.5)  → 分瓣
// 面积恒等于 B，盒子永远够大。

const N = 72;

function mulberry32(a){return function(){a|=0;a=(a+0x6D2B79F5)|0;let t=Math.imul(a^(a>>>15),1|a);t=(t+Math.imul(t^(t>>>7),61|t))^t;return ((t^(t>>>14))>>>0)/4294967296;};}

export function randomGenome(rnd){
  return {
    branch: rnd(),                          // 0 平滑 .. 1 枝晶
    aniso:  rnd(),                          // 各向异性强度
    folds:  2 + Math.floor(rnd()*5),        // 瓣数 2..6
    theta:  rnd()*Math.PI,
    bias:   0.30 + 1.70*rnd(),              // 方向偏置倍率
  };
}

export function develop(g, noiseSeed, budget){
  const B = budget || 700;
  const s = N + 2;
  const phi = new Uint8Array(s*s);
  const rnd = mulberry32(noiseSeed*7919 + 101);
  const ctr = (N+1)/2;
  const ic = Math.round(ctr);
  phi[ic*s+ic] = 1;

  let per = [];
  const push = (x,y) => {
    if (x<1||x>N||y<1||y>N) return;
    const i = y*s+x;
    if (phi[i]) return;
    per.push(i);
  };
  for (let k=-1;k<=1;k++) for (let m=-1;m<=1;m++) if (k||m) push(ic+m, ic+k);

  // 权重的上界，用于拒绝采样
  const wCap = Math.exp(g.branch*2) * (1 + g.aniso*g.bias*0.5);

  let filled = 1;
  let guard = 0;
  while (filled < B && guard < B*4000){
    guard++;
    if (per.length === 0) break;
    // 定期压缩周长表（被占掉的格子越来越多）
    if (per.length > 6*B + 4000){
      const np = [];
      for (const i of per) if (!phi[i]) np.push(i);
      per = np;
      continue;
    }
    const i = per[(rnd()*per.length)|0];
    if (phi[i]) continue;
    const y = (i/s)|0, x = i - y*s;

    let nb = 0;
    for (let k=-1;k<=1;k++) for (let m=-1;m<=1;m++){
      if (!k && !m) continue;
      const j = (y+k)*s + (x+m);
      if (j>=0 && j<s*s && phi[j]) nb++;
    }
    let dw = 1;
    if (g.aniso > 0){
      const a = Math.atan2(y-ctr, x-ctr);
      const c2 = Math.cos(g.folds*(a-g.theta));
      dw = 1 + g.aniso*g.bias*(c2 - 0.5);
      if (dw < 0.02) dw = 0.02;
    }
    const w = Math.exp(-g.branch*(nb-2)) * dw;
    if (rnd() > w/wCap) continue;

    phi[i] = 1;
    filled++;
    for (let k=-1;k<=1;k++) for (let m=-1;m<=1;m++) if (k||m) push(x+m, y+k);
  }
  return { phi, s, filled };
}

export function describe({phi, s, filled}){
  let A=0, sumx=0, sumy=0;
  for (let y=1;y<=N;y++) for (let x=1;x<=N;x++) if (phi[y*s+x]){A++;sumx+=x;sumy+=y;}
  if (A<4) return {A,P:0,lobes:0,elong:0,rg:0,comp:0};
  const cx=sumx/A, cy=sumy/A;
  let P=0;
  for (let y=1;y<=N;y++) for (let x=1;x<=N;x++){
    const i=y*s+x; if(!phi[i])continue;
    if(!phi[i-1])P++; if(!phi[i+1])P++; if(!phi[i-s])P++; if(!phi[i+s])P++;
  }
  let rg2=0;
  for (let y=1;y<=N;y++) for (let x=1;x<=N;x++){
    if(!phi[y*s+x])continue; rg2+=(x-cx)**2+(y-cy)**2;
  }
  const rg=Math.sqrt(rg2/A);
  const comp=A/(2*Math.PI*rg*rg);   // 1.0 = perfect disk (for a uniform disk rg^2=R^2/2)
  const B=48; const rp=new Float64Array(B);
  for (let y=1;y<=N;y++) for (let x=1;x<=N;x++){
    if(!phi[y*s+x])continue;
    const dx=x-cx, dy=y-cy; const r=Math.sqrt(dx*dx+dy*dy);
    let b=Math.floor((Math.atan2(dy,dx)+Math.PI)/(2*Math.PI)*B);
    if(b<0)b=0; if(b>=B)b=B-1;
    if(r>rp[b])rp[b]=r;
  }
  const sm=new Float64Array(B);
  for(let i=0;i<B;i++) sm[i]=(rp[(i-1+B)%B]+2*rp[i]+rp[(i+1)%B])/4;
  let mx=0; for(let i=0;i<B;i++) if(sm[i]>mx)mx=sm[i];
  let lobes=0;
  for(let i=0;i<B;i++){const a=sm[(i-1+B)%B],b2=sm[i],cc=sm[(i+1)%B];if(b2>a&&b2>=cc&&b2>0.45*mx)lobes++;}
  let sxx=0,syy=0,sxy=0;
  for(let y=1;y<=N;y++)for(let x=1;x<=N;x++){
    if(!phi[y*s+x])continue; const dx=x-cx,dy=y-cy; sxx+=dx*dx;syy+=dy*dy;sxy+=dx*dy;
  }
  sxx/=A;syy/=A;sxy/=A;
  const tr=sxx+syy, det=sxx*syy-sxy*sxy;
  const disc=Math.sqrt(Math.max(0,tr*tr/4-det));
  const l1=tr/2+disc,l2=tr/2-disc;
  const elong=l2>1e-9?Math.sqrt(l1/l2):9;
  // solidity: A / area of the convex hull (Andrew monotone chain on occupied cells)
  const pts=[];
  for(let y=1;y<=N;y++)for(let x=1;x<=N;x++) if(phi[y*s+x]) pts.push([x,y]);
  pts.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
  const cross=(o,a,b)=>(a[0]-o[0])*(b[1]-o[1])-(a[1]-o[1])*(b[0]-o[0]);
  const lower=[];
  for(const p of pts){while(lower.length>=2&&cross(lower[lower.length-2],lower[lower.length-1],p)<=0)lower.pop();lower.push(p);}
  const upper=[];
  for(let i=pts.length-1;i>=0;i--){const p=pts[i];while(upper.length>=2&&cross(upper[upper.length-2],upper[upper.length-1],p)<=0)upper.pop();upper.push(p);}
  const hull=lower.slice(0,-1).concat(upper.slice(0,-1));
  let ha=0;
  for(let i=0;i<hull.length;i++){const a=hull[i],b=hull[(i+1)%hull.length];ha+=a[0]*b[1]-b[0]*a[1];}
  ha=Math.abs(ha)/2;
  const solidity=ha>1e-9?Math.min(1.2,A/ha):0;
  return {A,P,lobes,elong,rg,comp,solidity};
}