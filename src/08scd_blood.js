// HbSS in section. Each site keeps its cut and orientation across zooms.
// Long profiles range from almost straight boat shapes to deep crescents.
// The dense body follows a bent axis, narrowing into two pointed ends.
function scdCrescent(u,v,px,k){
  const half=5.18+1.62*((k>>>8)&255)/255,t=u/half,
    bend=(k&1?1:-1)*(0.95+3.18*((k>>>16)&255)/255),
    across=v-bend*(t*t-0.32),thick=1.43+0.75*(k>>>24)/255,
    edge=mn(half-abs(u),thick*(1-t*t)*(1+0.31*t*((k&2)?1:-1))-abs(across));
  redSection.edge=edge;
  redSection.mask=aa(edge,px+0.16);
  return redSection.mask*(0.96+0.08*((k>>>2)&63)/63-0.18*sstep(0.9,0,hyp(t,across/thick))+
    0.094*speck(u*0.92,v*0.92)*det(px,0.42,1.3))
}

// Large vessels and chambers of the heart. Some profiles still have a
// pale centre. A target cell has a central patch of haemoglobin, while a
// Howell–Jolly body is a much smaller, eccentric basophilic inclusion.
const scdLabel='Sickle cell disease · ';
function scdBlood(x,y,px){
  gLab=scdLabel+'blood';
  const step=7.37,u=(0.8*x+0.6*y)/step,v=(0.8*y-0.6*x)/step,
    fine=det(px,1.55,4.7),farR=0.51,farE=0.093,farH=0.014;
  let mean=farR;
  if(px>1.55&&px<38)mean+=det(px,5,38)*(0.21*speck(x/6.2,y/6.2)+0.083*speck(u/2.6,v/2.6));
  if(!fine){oH+=farH;oE+=farE;oR+=mean;return}
  const lim=7.65+0.55*px,reach=lim/step-0.12,i1=floor(u+reach),j1=floor(v+reach);
  let first=-1e6,second=-1e6,r=0,kind=0,body=0;
  for(let j=floor(v-reach);j<=j1;j++)for(let i=floor(u-reach);i<=i1;i++){
    const h=hi(i,j,12800),z=h>>>24;
    if(z>=207)continue;
    const dx=(u-i-0.5-((h&4095)/4096-0.5)*0.76)*step,
      dy=(v-j-0.5-(((h>>>12)&4095)/4096-0.5)*0.76)*step,
      sickle=z<38,range=sickle?lim:4.62+0.6*px;
    if(dx*dx+dy*dy>range*range)continue;
    // Leave room for the occasional white cell.
    const cx=x-0.8*dx+0.6*dy,cy=y-0.6*dx-0.8*dy;
    if(scdWhite(cx,cy,0))continue;
    const k=hi(i,j,12801),a=(k>>>2)&63,c=redAngles[a+32],s=redAngles[a],
      p=dx*c+dy*s,q=dy*c-dx*s;
    let f,d,b=0;
    if(sickle){
      f=scdCrescent(p,q,px,k);d=redSection.edge
    }else if(z<53){
      const radius=3.32+0.81*(k>>>24)/255,t=hyp(p,(1+0.19*(k&255)/255)*q)/radius,
        core=hyp(p+0.86*(((k>>>8)&255)/255-0.5),q)/radius;
      d=radius*(1-t);
      f=aa(d,px+0.16)*(0.27+0.62*sstep(0.49,0.87,t)+0.7*sstep(0.39+0.1*((k>>>16)&255)/255,0.18,core))
    }else if(z<55){
      d=3.61-hyp(p,1.04*q);
      f=aa(d,px+0.14)*(0.93-0.43*sstep(2.72,0.3,hyp(p,q)));
      b=aa(0.74-hyp(p-1.97,q),px+0.1)*det(px,0.58,1.7)
    }else if(z<65){
      d=1.23-hyp(p,1.28*q);
      f=0;b=aa(d,px)*det(px,0.6,2.3)
    }else{
      f=redFree(dx,dy,px,3.14+0.86*(k>>>24)/255,k);d=redSection.edge
    }
    if(d>first){second=first;first=d;r=f;kind=z;body=b}
    else if(d>second)second=d
  }
  if(second> -0.45)r*=1-0.45*sstep(0.68,0,first-second)*det(px,0.5,1.75);
  if(first>0&&px<2.6)gLab=scdLabel+(kind<38?'sickled erythrocyte':kind<53?'target cell':
    kind<55&&body>0.5?'Howell–Jolly body':kind>=55&&kind<65?'platelet':'erythrocyte');
  const leuk=scdWhite(x,y,px);
  oH+=mix(farH,body*(kind<55?3.55:0.96),fine)*(1-leuk);
  oE+=mix(farE,0.118,fine)*(1-leuk);
  oR+=mix(mean,0.13-Math.log(1-0.73*c01(r))/0.82,fine)*(1-leuk)*(1-0.7*body);
  oY+=0.044*r*fine*(1-leuk)
}
function scdWhite(x,y,px){
  const i=floor(x/58),j=floor(y/58),h=hi(i,j,12802);
  if((h>>>24)>57)return 0;
  const u=x-58*(i+0.21+0.58*(h&4095)/4096),v=y-58*(j+0.21+0.58*((h>>>12)&4095)/4096);
  if(u*u+v*v>114)return 0;
  if(!px)return 1;
  const w=leuko(u,v,hyp(u,v),px,h2(i,j,12803));
  if(w>0.5)gLab=scdLabel+gLab.toLowerCase();
  return w
}
