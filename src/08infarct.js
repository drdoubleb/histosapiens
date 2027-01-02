// An infarct in the territory of a branch of the left middle cerebral artery after two days (isMode 2), three weeks (3) and some years (4), and what led
// to it: a clot on the ruptured plaque of the left carotid bulb, and an embolus in the artery on the insula. The neurons that die, the vessels and
// the pia are those of the normal slide.
function addInfarcts(artery){
  // (a frame for culling: the territory and the brain that responds around it lie well inside)
  const frame=mkShape(ellP(61,75.2,25.8,24.2,0),2,0.6);
  S.m2=artery.sh;
  for(const id of ['acute-infarct','subacute-infarct','old-infarct']){
    NEW(add('Middle cerebral artery',artery.sh,0.0024,embolus,{path:id,artery}));
    ORG.splice(ORG.indexOf(artery),0,ORG.pop());
    NEW(add('Cerebrum',frame,0,id==='acute-infarct'?infarctAcute:infarctLate,{path:id}))
  }
}
// ---- swelling ----
// After two days the dead tissue is swollen. Its gyri are about 0.7 mm broader on every side, so the sulci between them are slits and the space over their crowns is
// narrower. Only the pia is redrawn, from the same grooves, and on a finer grid that a slit can be read from. The layers of the cortex, the strands and
// all vessels take their places from it, so they move with it. SWG: the step of that grid, SWB: how far its distances reach.
// The diffuse gliomas of the frontal lobe and the xanthoastrocytoma move the pia in the same way (08glioma.js, 08pxa.js). Each has an entry: the case, the
// part of the section that is redrawn (x, y in mm), by how much the gyri grow (by), where (how: 0 to 1), the grooves of that side, where a point of a groove
// goes (to), and the grid once it is made.
const SWG=0.08,SWB=4,SW_INFARCT={id:'acute-infarct',x:[34.4,67.8],y:[46.6,104.2],by:0.74,how:swellHow,side:1,grid:null};
let swOn=false,swCase=null;
function swellHow(X,Y){return sstep(-4200,2300,infarctIn(1000*X,1000*Y))}   // how much of the swelling there is at a place, 0 to 1
function swollenPia(sw){
  const SWX=sw.x,SWY=sw.y,grooves=sw.side>0?S.grooves:S.groovesR;
  // Every second point of the grid is one of the normal pia's, so that where nothing swells the two are the same.
  const p=S.cortex.pia,ox=p.x0+Math.ceil((SWX[0]-p.x0)/p.h)*p.h,y0=p.y0+Math.ceil((SWY[0]-p.y0)/p.h)*p.h,
    nx=floor((SWX[1]-ox)/SWG)+1,ny=floor((SWY[1]-y0)/SWG)+1,N=nx*ny,d=new Float32Array(N),how=new Float32Array(N),q=new Float32Array(N),reach=Math.ceil(SWB/SWG)+1,
    from=new Int32Array(ny).fill(nx),to=new Int32Array(ny).fill(-1);   // (from, to: where each row begins and ceases to swell)
  for(let j=0,k=0;j<ny;j++)for(let i=0;i<nx;i++,k++){
    const X=ox+i*SWG,Y=y0+j*SWG,h=how[k]=sw.how(X,Y);d[k]=sdf(S.cortex.sh,X,Y)+0.45-sw.by*h;if(h>0){from[j]=mn(from[j],i);to[j]=i}
  }
  for(const [P0,R] of grooves){
    const P=sw.to?P0.map(sw.to):P0;
    // The groove keeps its course. What is left of it is an uneven slit, about a fifth of a millimeter wide, and a little more at its mouth. q: mm outside it.
    const c=crSpline(P,false,0.3),n=c.length/2,half=i=>{const X=c[2*i],Y=c[2*i+1],r=R(i/(n-1));return mix(r,mn(r,mx(0.083,(0.075+0.09*r)*(0.72+0.66*vnoise(X/1.9,Y/1.7,8927)))),sw.how(X,Y))};
    let i0=nx,i1=-1,j0=ny,j1=-1;q.fill(SWB);
    for(let m=0;m<n-1;m++){
      const ax=c[2*m],ay=c[2*m+1],bx=c[2*m+2],by=c[2*m+3],ex=bx-ax,ey=by-ay,l=ex*ex+ey*ey||1e-12,ra=half(m),rb=half(m+1),
        u0=mx(0,floor((mn(ax,bx)-ox)/SWG)-reach),u1=mn(nx-1,Math.ceil((mx(ax,bx)-ox)/SWG)+reach),v0=mx(0,floor((mn(ay,by)-y0)/SWG)-reach),v1=mn(ny-1,Math.ceil((mx(ay,by)-y0)/SWG)+reach);
      if(u0>u1||v0>v1)continue;
      i0=mn(i0,u0);i1=mx(i1,u1);j0=mn(j0,v0);j1=mx(j1,v1);
      for(let v=v0;v<=v1;v++){const y=y0+v*SWG-ay,w0=mx(u0,from[v]),w1=mn(u1,to[v]);
        for(let u=w0,k=v*nx+w0;u<=w1;u++,k++){const x=ox+u*SWG-ax,t=c01((x*ex+y*ey)/l),a=x-t*ex,b=y-t*ey,f=sqrt(a*a+b*b)-ra-t*(rb-ra);if(f<q[k])q[k]=f}}
    }
    for(let v=j0;v<=j1;v++)for(let u=mx(i0,from[v]),k=v*nx+u,e=mn(i1,to[v]);u<=e;u++,k++){   // (as in foldedPia)
      const a=d[k],b=-q[k],r=mx(1.35,mn(3.6,3.25+0.4*(a+b))),t=mx(0,r-abs(a-b));
      d[k]=mx(a,b)+t*t/(4*r)
    }
  }
  for(let j=0,k=0;j<ny;j++)for(let i=0;i<nx;i++,k++){
    const X=ox+i*SWG,Y=y0+j*SWG,f=sw.side>0?hyp(X-45.95,Y-78.84)-0.82:9;
    if(f<4){   // The artery on the insula keeps its room. (Its own distances end 1.2 mm away, so farther out they are counted from its middle.)
      const b=0.185+0.13-mix(sdf(S.m2,X,Y),f,sstep(0.4,1.1,f)),t=mx(0,0.5-abs(d[k]-b));d[k]=mx(d[k],b)+t*t/2}
    if(how[k]<0.12)d[k]=mix(sdf(p,X,Y),d[k],sstep(0,0.12,how[k]))
  }
  return {hx:SWG,h:SWG,ox,y0,nx,ny,band:SWB,d}
}
function swollenAway(X,Y){
  const c=swCase;
  if(!c.grid){c.grid=swollenPia(c);retainGeometry(c.id,()=>{c.grid=null})}
  return sdf(X>c.x[0]+0.2&&X<c.x[1]-0.2&&Y>c.y[0]+0.2&&Y<c.y[1]-0.2?c.grid:S.cortex.pia,X,Y)
}
function swellSelect(){
  const next=isMode===2?SW_INFARCT:glio?SW_GLIOMA:xaOn?SW_PXA:null;
  if(next===swCase)return;
  swCase=next;swOn=!!next;
  // Everything that was placed from the old pia is placed again.
  LM.fill(1e9);LB.fill(1e9);PV.fill(1e9);PBI.fill(1e9);pbA=1e9
}
// ---- where ----
// um inside the tissue that has died. The molecular layer survives, as it lives on the blood and the fluid of the meninges. dc: mm below the pia.
function infarctDead(x,y,dc){
  const a=infarctIn(x,y);
  if(a<-3000)return a;
  return sMin(a,dc*1000-236-76*(vnoise(x/560,y/520,8920)-0.5)-34*(vnoise(x/97,y/88,8921)-0.5),110)
}
function infarctAt(X,Y){return infarctDead(X,Y,cerDepth(X/1000,Y/1000,S.cortex))}   // the same for the middle of a cell
function reaction(x,y,n,far,full){return sstep(-far,-full,n)*sstep(30,640,1000*sdf(S.claustrum,x/1000,y/1000))}   // how strongly the brain around it responds
// ---- two days ----
// Everything in the territory is dying at once. The tissue is pale and full of holes, the neurons are red, and neutrophils leave the vessels.
function acuteNeutrophil(X,Y){
  const dc=cerDepth(X/1000,Y/1000,S.cortex);
  if(dc<0.025||infarctIn(X,Y)<60||!nativeClear(X,Y,5,dc))return 0;   // (whole beneath the pia)
  return (0.03+0.62*sstep(120,14,pvFind(X,Y)))*(0.25+1.5*vnoise(X/900,Y/800,8922))
}
function infarctAcute(x,y,px){
  const X=x/1000,Y=y/1000,a=infarctIn(x,y);
  const dc=a<-900?0:cerDepth(X,Y,S.cortex);
  if(a<-900||dc<0&&sdf(S.cortex.sh,X,Y)>=0)return false;   // (the swollen gyri reach beyond the outline that the cerebrum has in Normal)
  gOrg='Cerebrum';cerebrum(x,y,px,0,S.cortex);
  if(dc<0.018)return;
  const pale=sstep(-130,210,a)*(0.3+0.7*sstep(0.10,0.36,dc)),white=sstep(2.2,3.5,dc),cell=c01(cxCov);
  if(!pale)return;
  oE*=1-pale*mix(0.17,0.30,white)*(1-cell);
  if(px>=3&&white<1)oH*=1-0.30*pale*(1-det(px,3,14))*(1-white);
  if(cell<1)oH*=1-0.22*pale*(1-cell);
  const v=vacuoles(x,y,px,pale*sstep(0.018,0.034,dc)*mix(0.50,0.88,white))*(1-cell);
  oE=mix(oE,0.05,v);oH*=1-v;
  const w=det(px,1.4,5.5);
  if(w&&a>40)strayNeutrophils(x,y,px,w,13,8930,acuteNeutrophil);
  if(white>0.5&&w)axonBulb(x,y,px,w,a);
  if(pale>0.5&&(gLab.startsWith('Layer')||gLab.startsWith('White')))gLab=ISL[2]+(gLab.startsWith('White')?'pale, swollen white matter':'pale cortex')
}
// Axons cut off at the edge of an infarct swell into smooth pink bulbs.
function axonBulb(x,y,px,w,a){
  if(a<-420||a>900)return;
  voro(x,y,27,0.7,8932);
  const i=vI,j=vJ,dx=vDx,dy=vDy,k=h2(i,j,8933);
  if(vF>12||!cellOnce(i,j,8932,x-dx,y-dy,(X,Y)=>h2(i,j,8934)<0.34*bump(infarctIn(X,Y),240,560)*(0.2+1.6*vnoise(X/260,Y/230,8935))&&nativeClear(X,Y,8,cerDepth(X/1000,Y/1000,S.cortex))))return;
  const t=PI*h2(i,j,8936),u=dx*cos(t)+dy*sin(t),v=dy*cos(t)-dx*sin(t),r=2.6+3.6*k,q=hyp(u*(0.62+0.3*h2(j,i,8936)),v),c=aa(r-q-0.4*secDetail*speck(x/3,y/3),px+0.2)*w;
  if(c<=0)return;
  oE=mix(oE,0.74+0.07*sstep(0.7*r,0,q),c);oH=mix(oH,0.05,c);if(c>0.5)gLab=ISL[2]+'swollen axon'
}
// ---- three weeks, and years ----
// The dead tissue goes cell by cell, macrophages take it up, new capillaries grow in, and astrocytes enlarge around it. In time only a cavity with a few
// strands is left, behind a wall of glial fibers.
function infarctLate(x,y,px){
  const X=x/1000,Y=y/1000,a=infarctIn(x,y);
  if(a<-2400||sdf(S.cortex.sh,X,Y)>=0)return false;
  gOrg='Cerebrum';cerebrumV(x,y,px,0,S.cortex,isMode===3?subacuteTissue:oldTissue)
}
// The native tissue as it thins out towards the dead. Returns its share of the pixel.
function survivors(x,y,px,d,o,keep){
  if(keep<=0){cxCov=0;return 0}
  if(keep>=1){cerebrumT(x,y,px,d,o);return 1}
  natGround(px,keep);cerebrumT(x,y,px,d,o);return natShare(px,keep)
}
// Where some of the dead tissue still holds together, 0 to 1. n: um inside it.
function subDebris(x,y,n){
  const u=0.8*x+0.6*y,v=0.8*y-0.6*x;
  return sstep(0.50,0.60,0.56*vnoise(u/310,v/270,8943)+0.30*vnoise(x/121,y/108,8944)+0.14*vnoise(v/43,u/39,8945)+0.07*sstep(1200,4200,n)-0.10*sstep(1500,200,n))
}
function subFoam(X,Y){
  const n=infarctAt(X,Y);
  if(n+46*speck(X/90,Y/90)<-70||pvFind(X,Y)<11||spFind(X,Y,74,8940,subSprout)<9.5)return 0;
  return mix(0.95,0.20,subDebris(X,Y,n))*(0.80+0.20*sstep(5200,900,n))
}
function subSprout(X,Y){
  const n=infarctAt(X,Y);
  return n<-330||pvFind(X,Y)<36?0:(n<0?sstep(-330,-20,n)*(nativeClear(X,Y,10,cerDepth(X/1000,Y/1000,S.cortex))?1:0):1)*(0.24+0.46*sstep(3600,300,n))
}
function subGemistocyte(X,Y){
  const n=infarctAt(X,Y),dc=cerDepth(X/1000,Y/1000,S.cortex);
  return n+46*speck(X/90,Y/90)>-112||n<-1900||dc<0.034||pvFind(X,Y)<17||spFind(X,Y,74,8940,subSprout)<14||!nativeClear(X,Y,10,dc)?0:0.96*reaction(X,Y,n,1900,380)
}
function subacuteTissue(x,y,px,d,o){
  const dc=cerDepth(x/1000,y/1000,o);
  if(dc<0.018){cerebrumT(x,y,px,d,o);return}
  const n=infarctDead(x,y,dc),n1=n+46*speck(x/90,y/90),left=survivors(x,y,px,d,o,1-sstep(-128,-12,n1)),e=oE,h=oH,r=oR,lab=gLab,near=n<0?reaction(x,y,n,1500,150):1;
  if(left<1){
    // Between the macrophages lies fluid with a few threads, and here and there soft debris that they have not reached.
    const f=det(px,2.5,12),b=subDebris(x,y,n),fine=f?0.15*(vnoise(x/4.6,y/4.1,8942)-0.5)+0.07*secDetail*speck(x/1.7,y/1.7):0,
      E=mix(mix(0.112,0.250,b),mix(0.085+0.4*mx(0,fine),0.285+fine,b),f),H=mix(mix(0.066,0.044,b),0.004+0.022*b,f);   // (from far off: the mean of what the cells add up to)
    oE=mix(E,e,left);oH=mix(H,h,left);oR=mix(mix(0.026,0.009,b)*(1-f),r,left);
    gLab=left>0.5?lab:ISL[3]+(b>0.5?'debris':'fluid')
  }
  if(near&&left)oE*=1-0.24*sstep(-1100,-60,n)*near*left*(1-c01(cxCov));
  if(near&&left){const v=vacuoles(x,y,px,0.42*near)*(1-c01(cxCov))*left;oE=mix(oE,0.05,v);oH*=1-v;if(px>=6){const k=1-det(px,6,14);oE+=0.012*near*left*k;oH+=0.010*near*left*k}}
  const w=det(px,2.5,12);
  if(!w){if(left<0.5)gLab=ISL[3]+'macrophages'}
  if(stainMode==='cd163'&&w<1)oMarker+=(1-w)*(1-left)*mix(0.155,0.042,subDebris(x,y,n));
  if(!w)return;
  if(n1>-95){
    voro(x,y,17.2,0.62,8946);
    const i=vI,j=vJ,dx=vDx,dy=vDy;
    if(vF<11&&cellOnce(i,j,8946,x-dx,y-dy,(X,Y)=>h2(i,j,8947)<subFoam(X,Y))){
      const c=foamCell(dx,dy,i,j,mn(9.6,cellInr(i,j,17.2,0.62,8946)+0.1)*(0.88+0.12*h2(i,j,8948)),px,w,h2(i,j,8949)<0.03?0.5:0,8950);
      if(c>0.5)gLab=ISL[3]+'foamy macrophage'
    }
  }
  if(near&&n1<-75)gemistocytes(x,y,px,w,subGemistocyte,8955,ISL[3]);
  if(n>-420){const g=spFind(x,y,74,8940,subSprout);if(g<1+px){const l=gLab,a=oE,b=oH,q=oR;spDraw(px,g,8940,ISL[3]+'new capillary');if(w<1){oE=mix(a,oE,w);oH=mix(b,oH,w);oR=mix(q,oR,w);if(w<0.5)gLab=l}}}
}
// Reactive astrocytes, on places clear of every other cell.
function gemistocytes(x,y,px,w,rule,seed,name){
  voro(x,y,33,0.78,seed);
  const i=vI,j=vJ,dx=vDx,dy=vDy;
  if(vF>21||!cellOnce(i,j,seed,x-dx,y-dy,(X,Y)=>h2(i,j,seed+1)<rule(X,Y)))return;
  const c=gemistocyte(dx,dy,i,j,mn(10.4,cellInr(i,j,33,0.78,seed)/1.45)*(0.78+0.22*h2(i,j,seed+2)),px,w,seed+3);
  if(c>0.5)gLab=name+'reactive astrocyte'
}
// ---- the scar ----
// The strands that cross the cavity: how much of the pixel they cover. Each is the border between two cells of a lattice, as in the meninges, but keeps
// its width where several meet. There are many in some places and few in others. wbD: um from the middle, wbW: half the width.
function cavStrand(x,y,px,size,seed,wide,most){
  const k=1.1/size,f=5.1/size,X=x+0.34*size*speck(x*k,y*k)+0.07*size*speck(x*f+19,y*f),Y=y+0.34*size*speck(x*k+57,y*k+31)+0.07*size*speck(x*f,y*f+43);
  lmCells(size>1000?0:1,X,Y,size,seed);
  const a=vDx-wDx,b=vDy-wDy,l=hyp(a,b)||1,d=(vF2*vF2-vF*vF)/(2*l);
  if(d>wide*1.3+px)return 0;
  const P=Math.round((2*X-vDx-wDx)*4),Q=Math.round((2*Y-vDy-wDy)*4),z=hi(P,Q,seed+1),q=((z>>>10)&255)/256;
  if((z&1023)/1024>=most*(0.12+1.5*vnoise(P/19000,Q/17000,seed+2)))return 0;
  wbX=a/l;wbY=b/l;wbD=d;wbW=wide*(0.26+0.74*q*q)*(0.62+0.38*sstep(0,0.16*size,vF3-vF2))*(1+0.34*speck(X/29,Y/29)+0.14*secDetail*speck(X/6,Y/6));
  return line(d,wbW,px)
}
function oldStrand(x,y,px){
  const a=cavStrand(x,y,px,1650,8960,50,0.92),d=wbD,w=wbW,c=wbX,s=wbY,b=cavStrand(x,y,px,470,8963,6.5,0.52);
  if(a>=b){wbD=d;wbW=w;wbX=c;wbY=s;return a}
  return b
}
function oldAlong(X,Y){return oldStrand(X,Y,0.5)>0.9&&wbD<wbW-2.6?atan2(wbX,-wbY)+10:-1}   // the direction of the strand on which a nucleus lies
function oldWall(X,Y){return infarctAt(X,Y)+60*(vnoise(X/190,Y/170,8966)-0.5)}
function oldFoam(X,Y){
  const n=oldWall(X,Y);
  return n<12||n>1500||pvFind(X,Y)<12?0:0.62*sstep(520,40,n)*sstep(0.45,0.75,vnoise(X/330,Y/300,8967))+0.03
}
function oldGemistocyte(X,Y){
  const n=infarctAt(X,Y),dc=cerDepth(X/1000,Y/1000,S.cortex);
  return n>-22||n<-1400||dc<0.032||pvFind(X,Y)<16||!nativeClear(X,Y,9,dc)?0:0.34*reaction(X,Y,n,1400,300)
}
function oldTissue(x,y,px,d,o){
  const dc=cerDepth(x/1000,y/1000,o);
  if(dc<0.018){cerebrumT(x,y,px,d,o);return}
  const n0=infarctDead(x,y,dc),n=n0+60*(vnoise(x/190,y/170,8966)-0.5)+(px<9?det(px,2,9)*(13*speck(x/23,y/23)+5*secDetail*speck(x/6,y/6)):0),left=survivors(x,y,px,d,o,1-sstep(-620,-190,n0+70*speck(x/110,y/110))),
    e=oE,h=oH,r=oR,lab=gLab,f=det(px,1.1,6),m=det(px,4,18);
  // Glial fibers, most of them along the wall, with few cells.
  const scar=n0<0?reaction(x,y,n0,1500,260):1,b=n0+9*speck(x/77,y/77)+3*speck(x/23,y/23),t=(x+y)/24,
    E=0.46+0.15*f*speck(b/1.9,t)+0.06*f*speck(x/2.8,y/2.8)+m*0.09*(vnoise(b/13,t/6,8965)-0.5),H=0.030;
  if(left<1){
    oE=mix(E,e,left);oH=mix(H,h,left);oR=r*left;gLab=left>0.5?lab:ISL[4]+'glial scar'
  }
  if(scar&&left){oE=mix(oE,E-0.03,0.5*scar*left*(1-c01(cxCov)));if(px>=6)oH+=0.010*scar*(1-det(px,6,14))}
  const w=det(px,1.8,9);
  // The cavity.
  const open=aa(n,px);
  if(open>0){
    const s=oldStrand(x,y,px),D=wbD,W=wbW,cuff=px<PVX?pvFind(x,y):1e9,t=mx(s,cuff<40?aa((16+13*vnoise(x/61,y/57,8968))*(PV[pvN+4]===1?sstep(PV[pvN+10]-8,PV[pvN+10]-190,pvT):1)-cuff,px):0),k=open*(1-t);
    oE=mix(oE,0.012,k);oH*=1-k;oR*=1-k;
    if(k>0.5)gLab=ISL[4]+'cavity';
    else{
      gLab=ISL[4]+'strand';
      if(s>0.5&&W>19&&D<6&&w){ // the wider ones carry a small vessel
        const q=D-5.2,z=vnoise(x/210,y/190,8969);
        if(z>0.40&&q<0){oE=mix(oE,q<-1.7?0.12:0.55,w);oH=mix(oH,q<-1.7?0:0.10,w);if(q<-1.7)oR=mix(oR,0.62*sstep(0.25,0.5,vnoise(x/9,y/9,8970)),w)}
      }
      if(w){
        voro(x,y,25,0.8,8982);
        const i=vI,j=vJ,dx=vDx,dy=vDy;
        if(vF<8&&h2(i,j,8983)<0.62){
          const a=unitOnce(i,j,8982,x-dx,y-dy,oldAlong);
          if(a>0){oH=mix(oH,mx(oH,nucl(dx,dy,4.6*(0.7+0.6*h2(j,i,8983)),1.35,cos(a-10),sin(a-10),px,1.75,0.28)),w);if(nM>0.5&&px<2)gLab='Fibrous astrocyte'}
        }
      }
    }
  }
  if(!w)return;
  if(n0<-15)gemistocytes(x,y,px,w,oldGemistocyte,8972,ISL[4]);
  if(scar&&open<1)scarGlia(x,y,px,w);
  if(n>0){
    voro(x,y,20,0.72,8976);
    const i=vI,j=vJ,dx=vDx,dy=vDy;
    if(vF<11&&cellOnce(i,j,8976,x-dx,y-dy,(X,Y)=>h2(i,j,8977)<oldFoam(X,Y))){
      const c=foamCell(dx,dy,i,j,mn(9.4,cellInr(i,j,20,0.72,8976)-0.1)*(0.8+0.2*h2(i,j,8978)),px,w,h2(i,j,8979)<0.42?0.35+0.65*h2(j,i,8979):0,8980);
      if(c>0.5)gLab=ISL[4]+(oY>0.4?'hemosiderin in a macrophage':'foamy macrophage')
    }
  }
}
// The nuclei of the scar: fibrous astrocytes, oval and pale, where no native cell is left.
function scarGlia(x,y,px,w){
  voro(x,y,23,0.8,8984);
  const i=vI,j=vJ,dx=vDx,dy=vDy;
  if(vF>6||!cellOnce(i,j,8984,x-dx,y-dy,(X,Y)=>{
    const q=infarctAt(X,Y);
    return oldWall(X,Y)<-6&&h2(i,j,8985)<0.52*reaction(X,Y,q,1300,280)&&nativeClear(X,Y,4,cerDepth(X/1000,Y/1000,S.cortex))}))return;
  const t=PI*h2(i,j,8987),a=3.0+1.6*h2(i,j,8988),m=nucl(dx,dy,a,2.3+0.4*h2(j,i,8988),cos(t),sin(t),px,1.5,0.5);
  oH=mix(oH,mx(oH,m),w);if(nM>0.5&&px<2)gLab='Fibrous astrocyte'
}
// ---- the carotid plaque ----
// The cap of the plaque in the left carotid bulb has torn. Clot fills the gap and builds up on the plaque in layers. Its tail points downstream, which is
// up on the slide. Atherosclerosis supplies the plaque (see carotidPlaque).
function clotRoom(y,base){ // um inside the clot; base: um from the old lining of the artery
  const t=y-222600,z=base-carotidRise(t);
  if(t>1100||t< -4000)return -500;
  if(z>=0){
    const g=1010*sstep(820,150,t)*mn(1,mx(0,(t+3700)/3300))**0.8*(1+0.24*(vnoise(t/410,3,8996)-0.5)+0.09*(vnoise(t/97,5,8997)-0.5))-16;
    return mn(g-z,z>40||abs(t+130)<150?1e3:z+9)
  }
  const gap=150-0.10*z+80*(vnoise(z/75,t<-130?2:7,8998)-0.5)-abs(t+130),deep=z+350+190*(vnoise(t/125,1,8999)-0.5)+60*(vnoise(t/33,4,8999)-0.5);
  return mn(gap,deep)
}
// um from the lining of the outer bank. The grid of the outline ends short of the middle of the artery, so continue in a straight line from there.
function carotidBank(x,y,sh){const X=mx(x,42700);return X-x-1000*sdf(sh,X/1000,y/1000)}
function carotidClot(x,y,px,d,o){
  if(x<40200||y<218400||y>223800||d>=0)return false;
  const base=carotidBank(x,y,o.sh),e=clotRoom(y,base);
  if(e<=0)return false;
  if(o.nameAt)gOrg=o.nameAt(x/1000,y/1000);
  clotTissue(x,y,px,(X,Y)=>{
    const b=carotidBank(X,Y,o.sh),z=b-carotidRise(Y-222600),e=clotRoom(Y,b);
    clS=Y+0.3*z;clT=z*1.15+120*(vnoise(Y/900,z/500,8996)-0.5);clP=0.44+0.16*sstep(260,20,z)+0.40*sstep(130,12,e);clE=e
  },'Carotid thrombus')
}
// ---- the embolus ----
// In the lumen of the artery on the insula. After two days it is the clot that broke off the carotid plaque, after three weeks fibroblasts and capillaries grow
// into it, and in the end it is scar with a few new channels.
const EMX=45950,EMY=78840;
function embolus(x,y,px,d,o){
  const base=-d*1000;
  if(base<=0&&(isMode===2||px>=3.5))return false;
  // Keep the scallops of the native elastic lamina, and while the clot is fresh the endothelium on it.
  if(base<8&&px<4&&3.2*(1+sin(vsS(o.artery,x/1000,y/1000)/2.1+1.6*vnoise(vsS(o.artery,x/1000,y/1000)/37,0.5,953)))*det(px,2,4)-base>=(isMode===2?0:2.4))return false;
  const u=x-EMX,v=y-EMY,t=atan2(v,u);
  gOrg=o.name;
  if(px<CELL_PX)cellEdge=true;
  if(isMode===4){
    const g=channelAt(x,y);
    if(g<-0.2){   // (cells keep off the wall, which leaves a paler rim)
      blood(x,y,px,0,g>-17?channelFits:0);if(g>-9&&px>1.35)oR*=1-0.47*sstep(-9,-2,g)*(1-det(px,1.35,4));return}
    if(g<1.15*chW+CHO+9){channelWall(x,y,px);return}
    gLab='Recanalized embolus · fibrous tissue';fibro(x,y,px,0.60,0);
    const w=det(px,1.8,9);
    if(w){
      voro(x,y,19,0.7,8990);
      if(vF<9&&h2(vI,vJ,8991)<0.5*sstep(0.62,0.80,vnoise((x-vDx)/170,(y-vDy)/150,8992))){
        const X=u-vDx,Y=v-vDy;let g=1e9;for(let i=0;i<EMC.length;i+=3)g=mn(g,hyp(X-EMC[i],Y-EMC[i+1])-1.2*EMC[i+2]);
        if(g>40&&hyp(X,Y)<760){const c=foamCell(vDx,vDy,vI,vJ,6.4,px,w,0.9,8993);if(c>0.5)gLab='Recanalized embolus · hemosiderin'}
      }
    }
    return
  }
  // A crescent of blood is left beside the clot.
  const slit=emSlit(x,y,base);
  if(slit<0){blood(x,y,px);return}
  if(isMode===2){clotTissue(x,y,px,emLay,'Embolus');return}
  const inn=slit-210-190*(vnoise(2.2*cos(t)+5,2.2*sin(t)+5,8995))-50*speck(x/70,y/70),k=sstep(-40,60,inn);
  if(k>0){clotTissue(x,y,px,emLay,'Embolus');oR*=0.55}
  if(k<1){
    const e=oE,h=oH,r=oR,l=gLab;oE=oH=oR=0;
    organizing(x,y,px);
    oE=mix(oE,e,k);oH=mix(oH,h,k);oR=mix(oR,r,k);if(k>0.5)gLab=l
  }
}
// ---- the new channels ----
// Each is lined by endothelium. The muscle cells round it have come in from the old wall. They lie along the channel, singly and at any depth, a few of them
// cut across, in a coat that is thick on one side, thin or missing on another. The scar beside it follows the channel too, and over CHO um turns back to
// its own direction.
//   EMC: x, y and size of each, um. chD: um outside the lumen of the nearest one, chK: its place in EMC, chT: the angle round it, (chC, chS): the direction along
// its wall, chW: um of muscle there.
const EMC=[-255,-130,196,215,-215,128,60,300,158,-330,330,74,405,190,63],CHS=10.2,CHJ=0.8,CHO=40;
let chD=1e9,chK=0,chT=0,chC=1,chS=0,chW=0;
function channelRim(k,t){return EMC[k+2]*(1+0.13*sin(2*t+k*4/3)+0.07*sin(3*t+k*8/3))-26}
function channelAt(x,y){
  const u=x-EMX,v=y-EMY;chD=1e9;chW=0;
  for(let k=0;k<EMC.length;k+=3){
    const a=u-EMC[k],b=v-EMC[k+1],r=hyp(a,b)+1e-6;
    if(r-1.2*EMC[k+2]+26>mn(90,chD))continue;
    const t=atan2(b,a),s=EMC[k+2]*(0.26*cos(2*t+k*4/3)+0.21*cos(3*t+k*8/3))/mx(r,20),l=sqrt(1+s*s),d=(r-channelRim(k,t))/l;
    if(d<chD){chD=d;chK=k;chT=t;chC=(s*a-b)/r/l;chS=(s*b+a)/r/l}
  }
  if(chD<90)chW=(7+0.085*EMC[chK+2])*(0.10+1.8*vnoise(0.72*cos(chT)+chK+1.5,0.72*sin(chT)+1.5,17640));
  return chD
}
function channelFits(X,Y,r){return channelAt(X,Y)<-r}
// The direction of the muscle nucleus at a site of the lattice (from 10 on), or 0 if none stands there.
function channelCell(X,Y,i,j){
  const d=channelAt(X,Y),w=chW,c=chC,s=chS;
  if(d<4.6||h2(i,j,17642)>0.95*sstep(1.15*w+3,0.6*w,d))return 0;
  const z=hi(i,j,17641)>>>0;
  for(let b=-2;b<=2;b++)for(let a=-2;a<=2;a++){   // (of two that would touch one yields)
    const h=hi(i+a,j+b,17641)>>>0;
    if(h<=z)continue;
    const p=(i+a+0.5+((h&65535)/65536-0.5)*CHJ)*CHS-X,q=(j+b+0.5+((h>>>16)/65536-0.5)*CHJ)*CHS-Y;
    if(abs(p*c+q*s)<15.6&&abs(q*c-p*s)<3)return 0
  }
  return 10+atan2(s,c)+(h2(j,i,17643)-0.5)*0.16
}
// The same for a fibroblast of the scar beside a channel.
function channelScar(X,Y,i,j){
  const d=channelAt(X,Y)-1.15*chW,a=atan2(chS,chC);
  if(d<8||d>CHO+2||h2(i,j,17659)>0.56||cellInr(i,j,27,0.8,17648)<7.4)return 0;
  fibDir(X,Y);
  const b=atan2(fbS,fbC),k=sstep(0.3*CHO,CHO,d);   // (a direction and its opposite are the same)
  return 10+0.5*atan2((1-k)*sin(2*a)+k*sin(2*b),(1-k)*cos(2*a)+k*cos(2*b))+(h2(j,i,17649)-0.5)*0.2
}
function channelWall(x,y,px){ // at the place channelAt has just found
  const d=chD,w=chW,t=chT,k=chK,out=d-1.15*w,f=det(px,1.1,3.7),q=sstep(w+3,w-6,d),lined=d<1.5;
  let m=0;
  if(f&&d<4){ // the endothelium: long flat nuclei, unevenly spaced
    const n=mx(5,Math.round(TAU*(0.97*EMC[k+2]-26)/18)),b=(t/TAU+0.5)*n,j=floor(b);
    for(let e=-1;e<=1;e++){
      const i=((j+e)%n+n)%n,h=hi(i,k,17644);
      if((h&255)>204)continue;
      const z=(h>>>24)/256,T=((i+0.5+(0.88-(8.4+5.2*z)/18)*(((h>>>8)&255)/256-0.5))/n-0.5)*TAU,R=channelRim(k,T),s=EMC[k+2]*(0.26*cos(2*T+k*4/3)+0.21*cos(3*T+k*8/3))/R,l=sqrt(1+s*s),
        c=cos(T),g=sin(T),u=(s*c-g)/l,v=(s*g+c)/l;   // (u, v: along the wall)
      m=mx(m,nucl(x-EMX-EMC[k]-R*c-1.25*v,y-EMY-EMC[k+1]-R*g+1.25*u,4.2+2.6*z,0.94+0.2*(((h>>>16)&255)/256),u,v,px,1.9,0.2))
    }
  }
  if(f&&d>1.5&&out<12){ // the muscle
    const I=floor(x/CHS),J=floor(y/CHS);
    for(let b=-1;b<=1;b++)for(let a=-1;a<=1;a++){
      const i=I+a,j=J+b,h=hi(i,j,17641)>>>0,X=(i+0.5+((h&65535)/65536-0.5)*CHJ)*CHS,Y=(j+0.5+((h>>>16)/65536-0.5)*CHJ)*CHS;
      if((x-X)*(x-X)+(y-Y)*(y-Y)>(8.4+px)*(8.4+px))continue;
      const o=unitOnce(i,j,17641,X,Y,channelCell);
      if(!o)continue;
      const z=h2(i,j,17645),v=h2(j,i,17645),across=z<0.10;
      m=mx(m,nucl(x-X,y-Y,across?2.3+8*z:4.3+3.1*v,across?1.5+0.5*v:1.12+0.42*z,cos(o-10),sin(o-10),px,across?1.6:1.78,across?0.42:0.28))
    }
    channelAt(x,y)
  }
  let E=0,H=0;
  if(lined){E=0.48;H=0.05}
  else{
    if(q<0.97){   // the scar: its own fibroblasts farther out, and near the channel some that lie along it
      const few=fibFew;if(out<CHO)fibFew=0;
      fibro(x,y,px,0.60,0);fibFew=few;
      const n=f?fibNuclei(px):0;E=oE;H=oH-n;m=mx(m,n);oE=oH=0;
      if(px<20&&out<CHO){
        const p=d+0.5*fibPw(x,y),a=3*vnoise(x/70,y/70,904),b=0.6*vnoise(p/5,a,905)+0.4*vnoise(p/3.1+17.3,9.1-a,906),c=det(px,4,20);
        E=mix(E,(px>4?fibFar(px,0.60,0.0288,0.0073,0.0174):0.60)*(1+c*((b-0.5)*0.62+(vnoise(x/11,y/11,908)-0.5)*0.25))*(1-c*0.55*sstep(0.22,0.12,b)),sstep(CHO,0.35*CHO,out))
      }
      if(f&&out>0){
        voro(x,y,27,0.8,17648);const i=vI,j=vJ,u=vDx,v=vDy;
        if(vF<8.4+px){const o=unitOnce(i,j,17648,x-u,y-v,channelScar);if(o)m=mx(m,nucl(u,v,5.2+2*h2(i,j,17660),1.22,cos(o-10),sin(o-10),px,1.85,0.18));channelAt(x,y)}
      }
    }
    const s=EMC[k+2]*abs(t);
    E=mix(E,0.75+0.21*det(px,1.4,6)*(vnoise(d/2.5+2.4*vnoise(x/33,y/31,17646),s/39,17647)-0.5),q);H=mix(H,0.05,q)
  }
  gLab='Recanalized embolus · '+(out>4?'fibrous tissue':'channel');
  oE+=E;oH+=H+mix(lined?0.18:0.092*q,m,f)
}
function emSlit(x,y,base){ // um inside the edge of the clot
  const c=cos(atan2(y-EMY,x-EMX)-2.3),t=atan2(y-EMY,x-EMX),n=vnoise(8*cos(t),8*sin(t),8994)-0.5;
  return base-(isMode===2?9+120*sstep(0.15,1,c)+20*n:mx(0,46*sstep(0.35,1,c+0.2*n)-7))
}
function emLay(X,Y){ // folded on itself: the layers bend round and meet
  const u=X-EMX,v=Y-EMY,a=0.86*u+0.51*v,b=0.86*v-0.51*u+190*sin(a/330);
  clE=emSlit(X,Y,-1000*sdf(S.m2,X/1000,Y/1000));clS=a;clT=abs(b+70)+60*sin(a/210);clP=isMode===2?0.44+0.18*sstep(260,20,clE):0.80;
  if(isMode===3)clE-=330   // (white cells only in what is left of it)
}
function emSprout(X,Y){const b=-1000*sdf(S.m2,X/1000,Y/1000);return b<44?0:0.66*sstep(470,300,b)}
function organizing(x,y,px){
  const w=det(px,1.8,9),g=w?spFind(x,y,58,8996,emSprout):1e9;
  // (where a capillary lies no fibroblast is asked for, so that one that would reach under it is left out)
  if(g>-0.3||w<1)fibro(x,y,px,0.42,0);
  gLab='Embolus · granulation tissue';
  if(g<1+px)spDraw(px,g,8996,'Embolus · new capillary')
}
