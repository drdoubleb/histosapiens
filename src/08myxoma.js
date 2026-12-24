// The medial wall of the left atrium between pulmonary vein and mitral
// inlet. This projection does not include a distinct fossa ovalis.
function addMyxoma(wall){
  const sh=mkShape(crSpline([[30.35,430.22],[31.64,428.83],[33.32,427.86],[33.85,426.69],
    [33.32,425.46],[33.48,424.58],[32.73,423.13],[32.94,421.81],[34.14,420.69],
    [34.22,418.72],[35.16,417.96],[36.97,418.15],[37.22,417.12],[38.54,416.31],
    [40.94,416.42],[42.26,417.22],[43.1,417.14],[44.42,417.83],[44.42,419.41],
    [45.68,419.93],[46.55,421.56],[46.53,422.8],[47.33,424.39],[47.16,425.88],
    [46.12,426.44],[46.15,427.89],[45.6,429.31],[44.04,429.97],[43.41,430.74],
    [41.35,431.03],[39.7,430.67],[38.37,430.84],[36.96,430.07],[36.46,429.28],
    [35.18,428.95],[33.87,429.76],[32.6,431.74],[31.51,432.01]],true,0.22),0.61,0.18,true);
  NEW(add('Left atrium',sh,0.34,myxoma,{path:'myxoma',atrium:{sh:wall,left:true}}))
}
const MYX='Cardiac myxoma · ';
function myxRich(x,y){
  return sstep(0.28,0.78,0.62*vnoise(x/948,y/976,17601)+0.38*vnoise(x/249,y/342,17602))
}
// Foci of fresh blood and iron-laden macrophages in the surrounding stroma.
function myxBleed(x,y){
  const u=x-42900,v=y-426400;
  return 0.496-0.000142*hyp(u-0.68*v,0.87*v)+0.3*vnoise(x/879,y/532,17604)
    +0.21*vnoise(x/244,y/348,17605)+0.17*vnoise(x/74,y/56,17606)
}
// Cross sections through thin vessels, with an occasional longer, bent
// profile. Fit the entire vessel within its own site and under the surface.
// Return the distance outside the lumen, and the tangent at the nearest wall.
const myxV={axis:0,fill:0,layers:0};
function myxGap(x,y,o){
  voro(x,y,132,0.92,17608);
  const i=vI,j=vJ,dx=vDx,dy=vDy,cx=x-dx,cy=y-dy;
  if(vF>83||h2(i,j,17609)>0.1+0.67*myxRich(cx,cy))return 1e3;
  const a=3.6*vnoise(cx/494,cy/471,17610)+1.67*h2(i,j,17611),c=cos(a),s=sin(a),
    r=4.7+10*h2(i,j,17612),f=1.05+2.36*h2(i,j,17613),
    room=mn(cellInr(i,j,132,0.92,17608),-1000*sdf(o.sh,cx/1000,cy/1000));
  if(room<(r+3.9)*f||(cx-31800)*0.781-(cy-430400)*0.625<3370)return 1e3;
  const u=(dx*c+dy*s)/f,bend=0.62*(h2(i,j,17614)-0.5),
    v=dy*c-dx*s+bend*u*u/r;
  myxV.axis=a+atan2(u/f,-v);
  myxV.fill=h2(i,j,17616);
  myxV.layers=h2(i,j,17617);
  return hyp(u,v)-r+(vnoise(x/13,y/15,17615)-0.5)*2.5
}
// Dispersed and clustered lepidic cells share one population. Determine
// vessel proximity and the cell axis at the centre of each cell only.
const myxSites=Array.from({length:128},()=>({i:-1}));
function myxSite(i,j,o){
  const p=myxSites[(i&31)+32*(j&3)];
  if(p.i===i&&p.j===j)return p;
  p.i=i;p.j=j;p.r=0;
  const h=hi(i,j,17618),x=11.6*(i+0.5+((h&65535)/65536-0.5)*0.79),
    y=11.6*(j+0.5+((h>>>16)/65536-0.5)*0.79);
  p.x=x;p.y=y;
  if(sdf(o.sh,x/1000,y/1000)>-0.013)return p;
  const d=myxGap(x,y,o);
  if(d<5.12)return p;
  const rich=myxRich(x,y),b=myxBleed(x,y),
    cuff=d<39?sstep(10+22*myxV.layers+8*vnoise(x/30,y/30,17637),7,d):0,
    iron=sstep(0.635,0.754,b)*sstep(0.89,0.81,b),t=h2(i,j,17619);
  p.iron=t<0.293*iron;
  if(!p.iron&&t>0.041+0.126*rich+0.94*cuff+0.293*iron)return p;
  const k=h2(i,j,17620),v=h2(i,j,17621),
    a=(cuff>0.2?myxV.axis:5.8*vnoise(x/115,y/102,17610))+(k-0.5)*(2.16-1.17*cuff);
  p.c=cos(a);p.s=sin(a);p.v=v;p.k=k;p.cuff=cuff;
  p.r=mn(3.85+1.99*v,mn(cellInr(i,j,11.6,0.79,17618)-0.21,d-2.68));
  return p
}
function myxCell(dx,dy,p,x,y,px){
  const u=dx*p.c+dy*p.s,v=dy*p.c-dx*p.s,k=p.k,
    q=v+(k-0.5)*0.065*(u*u-6),r=p.r,
    z=r*(0.41+0.23*k+0.17*p.cuff),grain=speck(x/1.3,y/1.3);
  let body=aa(z+2.66+0.54*grain-hyp(u*0.38,q*(1+0.076*abs(u))),px+2.11);
  if(p.iron)body=aa(6.17+1.96*p.v-hyp(u*0.84,v)+0.87*grain,px+1.26);
  else if(p.v>0.44&&p.cuff<0.38){
    const l=q*(p.v>0.75?-1:1);
    body=mx(body,aa(3.92+0.53*grain-hyp((u+q*(k-0.52)*2.34)*(1+0.17*abs(q)),(l-2.1)*0.43),px+1.82))
  }
  body*=sstep(12.7,8,hyp(dx,dy));
  if(!body)return 0;
  const n=nucl(u,q,r,z,1,0,px,1.92+0.62*p.v,0.51+0.29*k);
  oE+=body*(0.173+0.127*k+0.115*grain);
  oH+=body*0.084;
  if(body>0.51)gLab=MYX+(p.iron?'siderophage':p.cuff>0.2?'perivascular cuff':'lepidic cell');
  if(p.iron){
    const pig=body*(1-nM)*sstep(-0.15,0.38,grain+0.58*speck(x*1.72,y*1.72));
    oY+=(0.56+1.25*p.k)*pig;oK+=0.11*pig;
    if(pig>0.24)gLab=MYX+'hemosiderin'
  }
  return n
}
function myxRed(x,y,px,dx,dy,i,j,occ,o){
  if(h2(i,j,17632)>occ||myxGap(x-dx,y-dy,o)>-3.17)return 0;
  return redFree(dx,dy,px,3.24,hi(i,j,17631))
}
function myxTissue(x,y,px,o){
  const rich=myxRich(x,y),b=myxBleed(x,y),red=sstep(0.764,0.89,b),
    iron=sstep(0.635,0.754,b)*sstep(0.89,0.81,b),
    warp=0.57*x+0.82*y+776*vnoise(x/968,y/894,17622)+113*vnoise(x/137,y/189,17623),
    pink=sstep(0.35,0.79,0.58*vnoise((x-0.67*y)/407,warp/123,17624)+0.42*vnoise(x/1196,y/871,17625)),
    cell=det(px,1.32,6.3),detail=detL(px,3.7,47);
  gLab=MYX+(red>0.4?'hemorrhage':'myxoid matrix');
  oE=0.104+0.181*pink;oH=0.152-0.094*pink+0.035*rich;
  if(px<7){
    const fibers=det(px,1.25,7)*(fibTex(x,y)-0.5);
    oE+=fibers*(0.109+0.18*pink);
    oH+=0.108*fibers;
  }
  if(px>2&&px<390){
    const grain=lowGrain(x,y);
    oH+=0.076*grain;oE+=0.074*grain
  }
  const d=detail?myxGap(x,y,o):1e3,fill=d<1e3?myxV.fill:0,cuff=sstep(29,5,d)*detail;
  oE+=0.143*cuff;oH+=0.072*cuff;
  const baseE=oE,baseH=oH;
  if(cell){
    // Fine clear spaces in loose, pale blue myxoid material.
    voro(x*0.88,y,7.7,0.88,17626);
    const vac=sstep(0.43,0.76,vnoise(x/30,y/28,17627))*(1-pink);
    oH+=vac*(0.1-0.18*sstep(4.6,2.8,vF));oE*=1-0.36*vac;
    // Include the tips of long processes beyond the neighbour's centre.
    const a=floor(x/11.6),b0=floor(y/11.6);
    let n=0;
    for(let j=b0-1;j<=b0+1;j++)for(let i=a-1;i<=a+1;i++){
      const p=myxSite(i,j,o);
      if(p.r<2.13)continue;
      const dx=x-p.x,dy=y-p.y;
      if(dx*dx+dy*dy<169)n=mx(n,myxCell(dx,dy,p,x,y,px))
    }
    if(red){
      const m=rbcM(x,y,px,17628,red*0.95);
      oR=1.91*m*(1-0.231*sstep(0.37,2.36,px));if(m>0.31)gLab=MYX+'hemorrhage'
    }
    oH+=n*(0.82+0.18*det(px,0.33,2.45))
  }
  oE=mix(baseE+0.008+0.019*rich+0.071*cuff+0.048*iron+0.018*rich*(1-detail),oE,cell);
  oH=mix(baseH+0.008+0.039*rich+0.122*cuff+0.075*iron+0.021*rich*(1-detail),oH,cell);
  oY=mix(0.131*iron,oY,cell);oK*=cell;
  oR=mix(0.506*red,oR,cell);
  if(detail&&d<3.3+px*0.5){
    const lumen=aa(-d,px+0.2),wall=aa(2.75-d,px+0.54)*detail;
    let n=0,rbc=0;
    const occ=0.42+0.57*fill;
    if(cell){
      voro(x,y,11.6,0.8,17630);
      if(h2(vI,vJ,17639)<0.69)n=cell*nucl(vF,d-1.31,5.1,1.31,1,0,px,2.03,0.3);
      if(lumen){
        voro2(x,y,6.65,0.7,17631);
        const dx=wDx,dy=wDy,i=wI,j=wJ,r=vF2;
        rbc=myxRed(x,y,px,vDx,vDy,vI,vJ,occ,o);
        if(r<5)rbc=mx(rbc,myxRed(x,y,px,dx,dy,i,j,occ,o))
      }
    }
    oH=mix(oH,mix(0.064,0.017,lumen),wall)+n;
    oE=mix(oE,mix(0.42,0.09,lumen),wall);
    oR=mix(oR,lumen*mix(0.39*occ,1.93*rbc,cell),wall);
    if(wall>0.45)gLab=MYX+(lumen>0.5?'vascular lumen':'endothelium')
  }
}
function myxStalkGap(u,v,cut){
  const q=v+157*sin(u/465)+63*sin(u/167)-89+55*vnoise(u/98,0,17638);
  return abs(q)-(24+55*vnoise(u/177,0,17636))*cut
}
// Keep whole red cells where atrial blood meets the mass and inside
// the stalk vessel. The same lattice as packedRed continues past the edge.
function myxFits(x,y,rank,o){
  const a=(x-31800)*0.781-(y-430400)*0.625;
  if(o){
    const d=sdf(o.sh,x/1000,y/1000);
    return (a<850?sMin(d,-sdf(o.atrium.sh,x/1000,y/1000),0.326):d)>=0.0044
  }
  const b=(x-31800)*0.625+(y-430400)*0.781;
  return myxStalkGap(a,b,sstep(200,686,a)*sstep(4360,3230,a))<= -5.4
}
function myxBlood(x,y,px,g,o){
  blood(x,y,px);
  if(g< -14||px>=4)return;
  const red=cardiacRed(x,y,px,myxFits,o,g);
  const w=sstep(-14,-8,g)*det(px,1.35,4);
  oR=mix(oR,0.28-Math.log(1-0.71*mn(1,red))/0.82,w);
  oH*=1-w;oE=mix(oE,0.16,w);oY=mix(oY,0.044*red,w);
  if(w>0.5)gLab='Blood'
}
function myxoma(x,y,px,d,o){
  const X=x/1000,Y=y/1000,u=(x-31800)*0.781-(y-430400)*0.625,v=(x-31800)*0.625+(y-430400)*0.781;
  // At the foot of the stalk the endocardial collagen turns onto the
  // mass. Replace only the superficial lining and leave the muscle intact.
  const root=u<850,wall=root?1000*sdf(o.atrium.sh,X,Y):-1e4;
  if(wall>57||d>0&&(root?d*1000+wall>=326:d>0.014))return false;
  const g=root?-sMin(1000*d,-wall,326):-d*1000;
  if(g<=0){
    if(g< -14||px>=4)return false;
    return myxBlood(x,y,px,g,o)
  }
  if(g<3&&px<3.5){
    gLab=MYX+'surface endothelium';
    heartEndothelium(root?v-u*(v>0?1:-1):1000*sarc(o.sh,X,Y),g,px);return
  }
  const stalk=sstep(5200,1640,u+640*(vnoise(x/647,y/674,17633)-0.5)),
    shell=sstep(72,8,g),fib=mx(stalk,shell);
  if(fib<1)myxTissue(x,y,px,o);
  if(fib>0){
    const h=oH,e=oE;
    oH=0;oE=0;
    if(shell>stalk)fibroL(1000*sarc(o.sh,X,Y),g,px,0.43);
    else fibroL(u,v+73*vnoise(u/434,v/572,17634),px,0.52+0.083*vnoise(x/221,y/177,17635));
    if(wall>4){
      const he=oH,ee=oE,w=mx(sstep(4,57,wall),sstep(87,326,1000*d+wall));
      oE=0;oH=0;
      atrialWall(x,y,px,o.atrium,null,wall/1000,2);
      oH=mix(he,oH,w);oE=mix(ee,oE,w)
    }
    oH=mix(h,oH,fib);oE=mix(e,oE,fib);
    oR*=1-fib;oY*=1-fib;oK*=1-fib;
    if(fib>0.55)gLab=MYX+(stalk>shell?'fibrous stalk':'surface collagen')
  }
  // An oblique length of a blood vessel in the pedicle.
  if(u>200&&u<4360&&abs(v)<622){
    const cut=sstep(200,686,u)*sstep(4360,3230,u),f=myxStalkGap(u,v,cut);
    if(f<14*cut){
      oE=0;oH=0;oY=0;oK=0;oR=0;
      if(f<0){myxBlood(x,y,px,f,null);gLab=MYX+'stalk vessel'}
      else{gLab=MYX+'vessel wall';fibroL(u,f,px,0.65)}
    }
  }
}
