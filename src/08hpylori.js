// Chronic active gastritis with Helicobacter pylori, over the whole antrum
// in the coronal section. t runs along the folded lining and g down from
// its surface, in µm, already bent as mucStomach bends them. Three normal
// pits (92 µm apart) make room for two, so that the lamina propria between
// them can widen. Both counts share a midline every 276 µm, and an
// inflamed block meets a normal one there, between two glands.
const HYL='H. pylori gastritis · ',HPP=138,HPK=276;
let hpC=0,hpM=0; // the last block asked about, and its share
function hpLoad(t){ // share of the full infiltrate, the same for a whole block
  const c=(floor(t/HPK)+0.5)*HPK,d=c<207000?mn(c-168000,201000-c):mn(c-217000,241000-c);
  if(d<0)return 0;
  if(c!==hpC){hpC=c;hpM=sstep(0,2600,d)*(0.72+0.28*vnoise(c/2100,0,8900))}
  return hpM
}
// The bend that mucStomach gives the glands, for a point above the surface.
function hpBend(t,g){return gastricZone(t)*5*sin(g/52+t/112)}
// Lymphoid follicles with germinal centers, at the base of the mucosa.
let hfT=0,hfG=0,hfR=0;
const hfS=Array.from({length:8},()=>({n:1e9,t:0,r:0}));
function hpFollicle(t,tm){
  const n=floor(t/2208),f=hfS[n&7];
  if(f.n!==n){
    const a=(n+0.3+0.4*h2(n,0,8901))*2208;
    f.n=n;f.t=a;
    f.r=h2(n,1,8901)<0.76&&hpLoad(a)>0.55&&hpLoad(a-560)>0.4&&hpLoad(a+560)>0.4?166+62*h2(n,2,8901):0
  }
  hfR=f.r;hfT=f.t;hfG=tm-54-1.02*f.r
}
function hpFolIn(t,g){return hfR?hfR*lyO(t,g)-hyp(0.86*(t-hfT),g-hfG):-1e4}
// From far off a follicle stays a dark ring round a pale center, until it is only a few pixels wide. (Called by gastricTone, over the tone it has found.)
function hpFar(t,g,px,tm){
  hpFollicle(t,tm);const f=hpFolIn(t,g),r=px/2;
  if(f< -30-r)return;
  const k=sstep(-30-r,r,f)*det(px,110,420),c=sstep(0.38*hfR-15-r,0.38*hfR+15+r,f);
  gtH=mix(gtH,mix(0.515,0.27,c),k);gtE=mix(gtE,mix(0.239,0.263,c),k);gtY=mix(gtY,mix(0.06,0.014,c),k)
}
// One pit and the two mucous tubules that open into it. Returns µm outside
// the lumen: the epithelium is hpTh tall. hpQ counts along the nuclear
// row from the midline between two pits, down one wall, round the blind
// end and up the other side to the fork.
let hpQ=0,hpTh=0,hpD=0,hpA=0,hpI=0,hpPus=0,hpFlat=0;
function hpWall(t,g,tm){
  const k=floor(t/HPP),c=(k+0.5)*HPP,u=t-c,h=h2(k,0,8902),l=hpLoad(c);
  // Above a follicle the glands are short.
  let roof=1e4;
  hpFollicle(c,tm);
  if(hfR){
    const R=1.2*hfR+22,e=mx(0,abs(c-hfT)-36);
    if(e<R)roof=hfG-sqrt(R*R-e*e)
  }
  const D=mn(tm*(0.47+0.13*(h-0.5)),roof-150),a=sstep(D-34,D+42,g),off=(h-0.5)*20,dx=u-off*(1-a),
    i=2*k+(dx>0?1:0),b=h2(i,0,8903),end=mn(tm-76-96*b*b,roof-8-30*b),
    pus=l>0.5&&h2(k,1,8904)<0.17?1:0,
    du=abs(dx)-a*(34+5*(h-0.5)),
    r=mix(8.2+2.5*h+pus*9*sstep(0.3*D,0.62*D,g)+2.2*sin(g/47+6*h),4.1+1.5*h,a),th=mix(20.5,14,a),v=mx(0,g-end),
    lip=40,side=dx>0?off:-off,mouth=8.2+2.5*h+lip,flat=69-side-mouth,
    y=lip+pitDrop(3*k+(dx>0?3:0),86);   // (the ridges are as uneven as in the normal antrum)
  let d;
  hpTh=th;hpD=D;hpA=a;hpI=i;hpPus=pus;hpFlat=flat;
  if(g<y){
    const m=mx(0,mouth-abs(dx));
    d=lip-hyp(m,y-g);
    hpQ=m>0?flat+25*atan2(m,y-g):flat+mouth-abs(dx)
  }else{
    d=hyp(du,v)-r;
    const L=flat+25*PI/2+end-y;
    hpQ=v?L+12*atan2(v,du):du>=0?L+g-end:L+12*PI+end-g
  }
  return d
}
// Curved and S-shaped rods in the mucus. Each belongs to one site of a
// lattice and is drawn whole from wherever it is seen.
function hpRod(dx,dy,i,j,px){
  const a=TAU*h2(i,j,8906),z=h2(i,j,8907),c=cos(a),s=sin(a),u=dx*c+dy*s,
    l=1.05+0.85*z,k=2.1+0.8*h2(i,j,8908),
    v=dy*c-dx*s-(h2(i,j,8909)<0.45?0.34*sin(k*u):0.17*u*u-0.2);
  return line(hyp(mx(0,abs(u)-l),v),0.27,px+0.07)
}
function hpBugs(t,g,px,tm,load){
  const w=det(px,0.45,1.7);
  if(!w)return 0;
  voro2(t,g,4.6,0.74,8905);
  const I=wI,J=wJ,X=wDx,Y=wDy,F=vF2;
  let m=0;
  for(let n=0;n<2;n++){
    const i=n?I:vI,j=n?J:vJ,dx=n?X:vDx,dy=n?Y:vDy;
    if((n?F:vF)>2.6)continue;
    const T=t-dx,G=g-dy,q=h2(i,j,8910),
      heavy=0.10+0.86*sstep(0.36,0.68,vnoise(T/61,G/83,8911));
    if(q>load*heavy)continue;
    const d=hpWall(T,G,tm);
    // Most lie within the mucus just above the epithelium.
    if(d> -1.1||d< -26*q-7||G>hpD+90)continue;
    m=mx(m,hpRod(dx,dy,i,j,px))
  }
  return m*w
}
function hpLumen(t,g,px,tm,d,load,pus){
  const film=sstep(-30,-9,d)*(0.55+0.45*vnoise(t/19,g/27,8912)),D=hpD;
  gLab=d> -30&&g<D+90?'Mucus':'Lumen';
  if(g>0&&gLab==='Lumen')gLab='Gland lumen';
  if(g<D+90){
    // The mucus thins out in the upper part of the glands.
    const f=film*sstep(D+90,D+5,g);
    oE+=f*(0.055+0.05*secDetail*speck(t/3,g/7));oH+=0.035*f
  }
  if(pus&&g>0.36*D&&g<D+20){
    // A pit abscess: neutrophils and nuclear debris in a dilated pit.
    const fill=sstep(0.36*D,0.36*D+24,g+7*speck(t/14,g/19)),w=det(px,1.5,6);
    gLab=HYL+'pit abscess';
    oE+=fill*(0.2+0.12*speck(t/2,g/2)*secDetail);oH+=fill*(0.05+0.2*(1-w));
    if(w){
      voro(t,g,8.5,0.56,8913);
      const X=vDx,Y=vDy,F=vF,i=vI,j=vJ,z=h2(i,j,8914);
      if(z<0.86){
        const room=-hpWall(t-X,g-Y,tm);
        if(room>3&&g-Y>0.36*D+6){
          const f=6.3/mn(4.7,room),h=oH,e=oE,m=leuko(f*X,f*Y,f*F,f*px,0.59*z/0.86);
          oH=mix(h,oH-m*h,w);oE=mix(e,oE-m*e,w);gLab=HYL+'pit abscess'
        }
      }
    }
  }
  const b=hpBugs(t,g,px,tm,load);
  if(b>0){
    oH=mix(oH,0.62,b);oE=mix(oE,0.34,b);
    if(stainMode==='hpylori'||stainMode==='giemsa'||stainMode==='warthin-starry')oMarker=mx(oMarker,b);
    if(b>0.4)gLab='Helicobacter pylori'
  }
}
// Room for a cell in the lamina propria at this point.
function hpRoom(t,g,tm){
  const d=hpWall(t,g,tm)-hpTh;
  hpFollicle(t,tm);
  return mn(mn(d,tm-46-g),-40-hpFolIn(t,g))
}
function hpLamina(x,y,px,t,g,tm,load){
  const deep=sstep(330,800,g),dense=load*(1-0.34*deep),w=det(px,1.35,5.5);
  gLab=HYL+'inflamed lamina propria';
  oE+=0.27+secDetail*0.12*speck(gX/9,gY/4);
  let n=0;
  if(w){
    // Congested capillaries, most of them just under the surface.
    voro(t,g,74,0.74,8915);
    const X=vDx,Y=vDy,F=vF,R=4.6+2.3*h2(vI,vJ,8916);
    if(F<R+7&&h2(vI,vJ,8917)<0.74&&hpRoom(t-X,g-Y,tm)>R+1.6){
      if(F<R){
        const l=gLab;gLab='Capillary';
        const e=oE,h=oH;oE=oH=0;
        vesselRing(x,y,px,X,Y,F,R,1.7,vI+31*vJ);
        oE=mix(e,oE,w);oH=mix(h+0.1,oH,w);oR*=w;
        if(w<0.5)gLab=l;
        return
      }
    }
    const cap=F<R+7?R:0,cx=t-X,cy=g-Y;
    voro(0.8*t-0.6*g,0.6*t+0.8*g,9.3,0.58,8918);
    const p=t-0.8*vDx-0.6*vDy,q=g+0.6*vDx-0.8*vDy,z=h2(vI,vJ,8919),i=vI,j=vJ,ex=vDx,ey=vDy,f=vF;
    if(f<5+0.5*px&&h2(i,j,8920)<0.5+0.48*dense){
      let room=hpRoom(p,q,tm);
      if(cap)room=mn(room,hyp(p-cx,q-cy)-cap);
      const fit=mn(cellInr(i,j,9.3,0.58,8918),room);
      vDx=ex;vDy=ey;vF=f;vI=i;vJ=j;
      if(fit>3.1&&z<0.62*dense){
        n=plasmaCell(ex,ey,px,w,fit,h2(i,j,8921)*TAU);
        if(gLab==='Plasma cell')gLab=HYL+'plasma cell'
      }else if(fit>3.3&&z>1-0.10*dense*(1-0.7*deep)){
        const h=oH,e=oE,s=6.3/mn(4.8,fit),c=leuko(s*ex,s*ey,s*f,s*px,0.59*h2(i,j,8922));
        n=oH-h;oH=h;oE=e-0.02*w*c
      }else if(fit>2.2&&z<0.86){
        const r=mn(fit-0.1,2.3+0.4*h2(i,j,8921));
        n=nucl(ex,ey,r,r,1,0,px,2.5,0.1);
        if(nM>0.5)gLab='Lymphocyte'
      }else if(fit>1.4)n=mucosalCell(px,w,room,fit,true)
    }
  }
  oH+=0.03+mix(0.06+0.205*dense,n,w)
}
function hpEpithelium(px,t,g,tm,d,load){
  // Mucin is depleted, the nuclei are large and crowd at several levels.
  // Neutrophils gather at the neck, where the pit narrows into the glands.
  const w=det(px,1.5,5),basal=hpTh-d,surface=hpA<0.5,cell=floor(hpQ/14),
    at=(cell+0.5)*14-hpFlat+1,neck=exp(-(at-hpD)*(at-hpD)/21000),
    c=floor(hpQ/7),f=hpQ-(c+0.5)*7,z=h2(c,hpI,8923),y=h2(c,hpI,8924),
    lost=surface?load*(0.45+0.55*y):0;
  gLab=surface?HYL+(g<40?'surface epithelium':'pit epithelium'):'Pyloric mucous cell';
  // A cell beside a neutrophil keeps its nucleus against the base.
  const guest=w&&h2(cell,hpI,8925)<load*(surface?0.035+0.30*neck:0)&&hpTh>18,
    row=surface?guest?3.9:4.4+6*z*z*load:3.8,lean=(y-0.5)*0.5,ca=1/hyp(1,lean),
    n=w?nucl(basal-row,f-0.5*(z-0.5),surface?3.3+0.6*y:2,surface?2.35+0.4*z:2.45,ca,lean*ca,px,surface?1.5+0.5*z:1.95,surface?0.55:0.3):0;
  // What mucin is left fills the apex above the nucleus of each cell.
  const cup=sstep(-2.5,3.5,basal-row-4.5+1.4*speck(gX/3,gY/3)*secDetail);
  oE+=mix(0.47+0.06*speck(gX/2,gY/2)*secDetail,mix(0.12,0.40,lost),cup)+0.09*w*line(abs(f)-3.5,0.3,px)*lost;
  oH+=0.05+0.05*lost+mix(mix(0.40,0.29,hpA)*sstep(11,5,basal)+0.05*lost,n,w);
  if(guest){
    const X=hpQ-(cell+0.5)*14,Y=d-6.4-1.2*(h2(cell,hpI,8926)-0.5),
      halo=aa(5.1-hyp(X,Y)+0.7*speck(gX/2,gY/2),px+0.6);
    oE=mix(oE,0.17,halo*w);oH=mix(oH,0.03,halo*w);
    const h1=oH,e1=oE,m=leuko(X*1.45,Y*1.45,hyp(X,Y)*1.45,px*1.45,0.59*h2(cell,hpI,8927));
    oH=mix(h1,oH-h1*m,w);oE=mix(e1,oE-e1*m,w);
    if(m>0.5)gLab=HYL+'neutrophil in the epithelium'
  }
}
// Called by mucStomach. Returns false where the lining is normal.
function hpMucosa(x,y,px,t,g,tm){
  const load=hpLoad(t);
  if(!load)return false;
  if(g< -34){gLab='Lumen';return true}
  let d=hpWall(t,g,tm);
  // The free ends of the cells bulge a little into the lumen.
  if(px<4&&abs(d)<4&&hpA<0.5){const f=hpQ/7-floor(hpQ/7)-0.5;d+=(0.5-3.2*f*f)*load*det(px,1,4)}
  if(d<0){hpLumen(t,g,px,tm,d,load,hpPus);return true}
  if(d<hpTh){hpEpithelium(px,t,g,tm,d,load);return true}
  hpFollicle(t,tm);
  const f=hpFolIn(t,g);
  if(f< -52){hpLamina(x,y,px,t,g,tm,load);return true}
  // The two kinds of tissue interlock cell by cell. Each cell of the
  // follicle and each of the lamina propria is on one side as a whole.
  const R=hfR,X=0.86*(t-hfT),Y=g-hfG,k=sstep(-52,-12,f);
  if(k<1)hpLamina(x,y,px,t,g,tm,load);else oE+=0.27;
  const h=oH,e=oE,l=gLab,red=oR,w=det(px,1.5,5);
  // Along the muscularis mucosae too.
  oH=0;lwTon=false;lwRp=45;lwEnd=px<5?tm-48:1e9;LY.sq=0.86;
  lymphWall(t,g,px,f,R*0.4,R,X,Y,mx(31,f+40));lwEnd=1e9;LY.sq=1;
  oH=mix(mix(h,oH,k),k<1?h+oH:oH,w);oE=e;oR=red;
  gLab=f>0.4*R?HYL+'germinal center':k===1?HYL+'lymphoid follicle':l;
  return true
}
