// Red cells only, adapted from scdBlood and scdCrescent in 08scd_blood.js.
// Keep the grid anchored at the guided finding as its spacing changes.
function bloodField(p,equation){
  const step=p.spacing,threshold=207*p.sickled/100;
  const cx=-14975.3,cy=548080.8,u0=(0.8*cx+0.6*cy)/7.37,v0=(0.8*cy-0.6*cx)/7.37;
  // One byte of the cell's hash selects its bend. Evaluate the editable
  // expression once for each possible value, outside the pixel loop.
  const bends=Float64Array.from({length:256},(_,i)=>mx(0,mn(6,equation(p.bend,i/255))));

  function crescent(u,v,px,k){
    const half=5.18+1.62*((k>>>8)&255)/255,t=u/half;
    const bend=(k&1?1:-1)*bends[(k>>>16)&255],across=v-bend*(t*t-0.32);
    const thick=1.43+0.75*(k>>>24)/255;
    redSection.edge=mn(half-abs(u),thick*(1-t*t)*(1+0.31*t*((k&2)?1:-1))-abs(across));
    redSection.mask=aa(redSection.edge,px+0.16);
    return redSection.mask*(0.96+0.08*((k>>>2)&63)/63-0.18*sstep(0.9,0,hyp(t,across/thick))+
      0.094*speck(u*0.92,v*0.92)*det(px,0.42,1.3))
  }

  return function(x,y,px,stage){
    const u=u0+(0.8*x+0.6*y)/step,v=v0+(0.8*y-0.6*x)/step;
    // Leave enough room for the tips even at the maximum bend.
    const reach=stage===1?0:(8.2+px)/step,i1=floor(u+reach),j1=floor(v+reach);
    let first=-1e6,second=-1e6,r=0;
    gLab='Plasma';
    for(let j=floor(v-reach);j<=j1;j++)for(let i=floor(u-reach);i<=i1;i++){
      const h=hi(i,j,12800),z=h>>>24;
      if(z>=207)continue;
      const dx=(u-i-0.5-((h&4095)/4096-0.5)*0.76)*step,
        dy=(v-j-0.5-(((h>>>12)&4095)/4096-0.5)*0.76)*step;
      if(stage===1){r=aa(0.5-hyp(dx,dy),px);continue}
      const sickle=stage>=3&&z<threshold,limit=(sickle?8.2:4.9)+px;
      if(dx*dx+dy*dy>limit*limit)continue;
      const k=hi(i,j,12801),a=(k>>>2)&63,c=redAngles[a+32],s=redAngles[a];
      const shade=sickle?crescent(dx*c+dy*s,dy*c-dx*s,px,k):redFree(dx,dy,px,3.14+0.86*(k>>>24)/255,k);
      // The deeper profile wins an overlap. Lighten the seam between two cells.
      const d=redSection.edge;
      if(d>first){
        second=first;first=d;
        r=stage===4?shade:0.79*redSection.mask;
        if(d>0)gLab=sickle?'Sickled erythrocyte':'Erythrocyte'
      }else if(d>second)second=d
    }
    if(stage===1){
      const grid=mn(abs(u-Math.round(u)),abs(v-Math.round(v)))*step;
      oH=1.8*r+0.22*line(grid,0.055,px);
      gLab=r>0.5?'Cell centre':'Grid';
      return
    }
    if(second> -0.45)r*=1-0.45*sstep(0.68,0,first-second);
    if(stage===4){oE=0.118;oR=0.13-Math.log(1-0.73*c01(r))/0.82;oY=0.044*r}
    else oR=r
  }
}
