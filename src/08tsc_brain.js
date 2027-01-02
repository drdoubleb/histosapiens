// Tuberous sclerosis complex, coronal brain. Follow the folded pia and
// each ventricular wall already present in this section.
function addTscBrain(){
  NEW(add('Cerebrum',EL(-17,16,8,6,0,0.5),0,tscTuber,{path:'cortical-tuber'}));
  function nodule(x,y,r){
    const side=name=>ORG.find(o=>o.name===name&&!o.path&&!o.lum&&x*o.sh.bx0>0),
      vent=side('Lateral ventricle');
    NEW(add('Lateral ventricle',EL(x,y,r+0.95,r+0.95,0,0.45),0,tscNodule,
      {path:'subependymal-nodule',vent,caudate:side('Caudate nucleus'),thal:side('Thalamus'),
        x:x*1000,y:y*1000,r:r*1000}));
    ORG.splice(ORG.indexOf(vent),0,ORG.pop())
  }
  nodule(-13.35,64.16,1.61);
  nodule(14.25,63.11,0.91)
}
const tuberLab='Cortical tuber · ',senLab='Subependymal nodule · ';
function tuberLift(x,y){return 865*sstep(5370,0,abs(x+17000))*sstep(18200,14300,y)}
function tscTuber(x,y,px){
  const u=x+17000,lift=tuberLift(x,y),
    dist=hyp(u/4830,(y-15400)/4390)+0.13*(vnoise(x/920,y/680,13070)-0.5),
    load=sstep(1.16,0.56,dist);
  if(!load&&!lift)return false;
  // Broaden the crest into the subarachnoid space. Carry the pia and
  // residual superficial cortex with it, sparing the facing sulcal bank.
  const shifted=y+lift,depth=1000*cerDepth(x/1000,shifted/1000,S.cortex);
  if(depth<0)return false;
  const f=load*sstep(15,125,depth);
  if(f<1){
    cerebrum(x,shifted,px,0,S.cortex);
    if(!f)return
  }
  const e=oE,h=oH,r=oR,part=gLab;
  tscGlia(x,y,px,null,depth);
  oE=mix(e,oE,f);oH=mix(h,oH,f);oR=r*(1-f);
  if(f<0.42)gLab=part
}
// A broad base in the caudate wall. Round the two shoulders into
// the native ventricular contour and take the ependyma over the dome.
function tscNodule(x,y,px,d,o){
  const X=x/1000,Y=y/1000,edge=senEdge(x,y,o);
  if(edge< -324)return false;
  const floorD=1000*sdf(o.vent.sh,X,Y),wall=sMax(floorD,edge,307);
  if(wall<0||(wall===floorD&&wall<12))return false;
  if(wall<12){
    // Keep the layer intact over the dome. Locate one row of nuclei by
    // angle and depth, returning to the native lining at the shoulders.
    if(floorD> -35)return ventricle(x,y,px,wall/1000,o.vent);
    gLab=senLab+'displaced ependyma';
    const n=Math.round(TAU*o.r/7.42),v=y-o.y,
      t=n*(0.5+atan2(1.08*v,x-o.x+0.12*v)/TAU),i=floor(t),h=h2(i,n,13089),
      arc=(t-i-0.5+0.22*(h-0.5))*TAU*o.r/n;
    oE=0.47+0.16*line(abs(wall-1.3),0.82,px);
    oH=0.1+mix(0.213,nucl(arc,wall-4.7-3*h,2.35+0.4*h,2.93,1,0,px,1.98,0.36),det(px,1.6,6));
    return
  }
  const base=edge+200*sstep(303,0,floorD),f=sstep(-115,70,base);
  if(!f)return false;
  if(f<1){
    const cd=sdf(o.caudate.sh,X,Y),td=sdf(o.thal.sh,X,Y);
    if(cd<0)deepGrey(x,y,px,cd,o.caudate);
    else if(td<0)deepGrey(x,y,px,td,o.thal);
    else whiteM(x,y,px)
  }
  const e=oE,h=oH,part=gLab;
  // Coarse mineral deposits break into smaller granules at their edges.
  const mineral=senCa(x,y)-0.38*sstep(280,0,mn(wall,base));
  if(mineral>0){
    gLab=senLab+'calcification';
    const grain=det(px,0.6,3.8)*speck(x/1.5,y/1.5);
    oH=1.06+3.17*mineral+0.47*grain;oE=0.25+0.13*grain
  }else tscGlia(x,y,px,o,wall);
  oE=mix(e,oE,f);oH=mix(h,oH,f);oR*=1-f;
  if(f<0.35)gLab=part
}
function senEdge(x,y,o){
  const u=x-o.x,v=y-o.y;
  return o.r-hyp(u+0.12*v,1.08*v)+108*(vnoise(x/539,y/738,13071)-0.5)
}
function senFits(x,y,node,r){
  if(sMax(senEdge(x,y,node),1000*sdf(node.vent.sh,x/1000,y/1000),307)<r+12)return false;
  const k=senCa(x,y);
  if(k>0)return false;
  if(k< -0.2)return true;
  return mx(mx(senCa(x+r,y),senCa(x-r,y)),mx(senCa(x,y-r),senCa(x,y+r)))< -0.012
}
function senCa(x,y){
  return 0.68*vnoise(x/296,y/248,13072)+0.29*vnoise(x/66,y/54,13073)
    +0.22*vnoise(x/21,y/23,13074)+0.16*vnoise(x/8,y/8,13075)-0.86
}
// A patchy fibrillary background with clusters of small glial nuclei.
// Giant cells concentrate in the deeper cortex and at the indistinct
// grey-white junction. The nodule has a denser population of large cells.
function tscPatch(x,y){return 0.62*vnoise(x/329,y/174,13076)+0.38*vnoise(x/83,y/107,13077)}
function tscGlia(x,y,px,node,depth){
  const z=tscPatch(x,y),w=det(px,2,11);
  gLab=node?senLab+'glial cells':tuberLab+(depth>2640?'subcortical gliosis':'disorganized cortex');
  const fine=det(px,1,5),grain=fine?(vnoise((x+0.5*y)/3,y/27,13078)
    +vnoise((y+0.35*x)/2.8,x/17,13079)-1)*fine:0;
  oE=(node?0.48:0.335)+0.11*(z-0.5)+0.17*grain+(1-w)*0.077*lowGrain(x,y);
  oH=0.025+0.036*z;
  const balloon=node?1:sstep(780,2750,depth),fineN=det(px,1.5,6),occ=0.2+0.73*z;
  // Fit the smaller nuclei between the large cells. Test the centres
  // so a soma, deposit or the ventricular lining cannot bisect a nucleus.
  if(fineN){
    const size=node?12.8:17.4;
    voro(x,y,size,0.75,13080);
    const i=vI,j=vJ,k=h2(i,j,13081);
    if(vF<7&&k<0.2+0.73*tscPatch(x-vDx,y-vDy)){
      const a=x-vDx,b=y-vDy,theta=3.56*vnoise(a/110,b/80,13088)+1.5*k,
        room=cellInr(i,j,size,0.75,13080),
        long=mn(room,node?3.04+1.67*k:2.43+1.47*k),short=mn(room,node?3.1-1.15*k:2.4+0.38*k),
        n=nucl(vDx,vDy,long,short,cos(theta),sin(theta),px,2.04,0.13+0.39*k);
      if(n&&(!node||senFits(a,b,node,long))&&
        !tscCell(a,b,px,node,w,long+0.52))oH+=fineN*n
    }
  }
  if(w)tscCell(x,y,px,node,w,0);
  // Match the transmitted light of the cell populations as details recede.
  oE-=0.021*fineN*(1-fineN);
  oH+=(1-w)*(node?0.037:0.032-0.012*balloon)+(1-fineN)*occ*(node?0.080:0.062)
    -(node?0.056:0.026)*w*(1-w)
}
// A haphazard axis for each dysmorphic neuron. Its Nissl substance
// extends into tapering processes. The balloon cells are rounder with
// glassy eosinophilic cytoplasm and one or two off-centre nuclei.
function tscCell(x,y,px,node,w,probe){
  const size=node?39:66;
  voro(x,y,size,0.73,13083);
  const i=vI,j=vJ,k=h2(i,j,13084);
  if(k>(node?0.78:0.68))return;
  const X=x-vDx,Y=y-vDy,q=h2(i,j,13085),z=h2(i,j,13086),
    giant=node||q<0.07+0.49*sstep(0.78,2.75,cerDepth(X/1000,(Y+tuberLift(X,Y))/1000,S.cortex)),
    room=cellInr(i,j,size,0.73,13083)-0.55,
    r=mn(room,(node?6.9:giant?12.6:10.3)+(node?9:11)*z);
  if(r<6.2||vF>room+px*0.5+probe)return;
  if(node&&!senFits(X,Y,node,r+2))return;
  const theta=TAU*h2(i,j,13087),c=cos(theta),s=sin(theta),
    u=(vDx*c+vDy*s)/r,v=(vDy*c-vDx*s)/r,
    a=u-0.23*(q-0.1)*v*v,tip=room/r-vF/r;
  let d;
  if(giant)d=1-hyp(a/(0.69+0.28*k+0.12*q),v*(0.93+0.12*q));
  else{
    d=1-hyp(a/mx(0.22,0.68-0.19*v),v*(v<0?1.2:0.77));
    if(v>0)d=cxJoin(d,0.224-0.094*v-abs(u-0.119*sin(3*v+q)));
    else d=cxJoin(d,0.21-0.18*abs(u)-abs(v+abs(u)*(u<0?0.5+k:0.92-k)))
  }
  if(probe)return r*mn(d,tip)> -probe;
  const grain=det(px,0.6,3),cover=aa(r*mn(d,tip)+grain*1.18*speck(x/5,y/5),px+0.72);
  if(cover<=0)return;
  const m=grain?speck(x/1.47,y/1.47)*grain:0,
    pair=giant&&z>0.72&&k<0.32&&r>14,
    n=mn(giant?5.5+1.13*q:6.76,r*(pair?0.273:0.34+0.07*k)),
    ny=(v+0.24*k)*r,second=pair&&ny<0,
    nx=(u+(giant?0.16+0.21*k:0.03))*r-(second?0.48*n:0),
    dy=pair?(abs(ny)-1.18*n)*(second?1.13:1):ny,
    dist=hyp(nx,dy*(0.88+0.22*k)),nuc=aa(n-dist+0.42*m,px+0.24),
    dot=aa((0.12+0.2*q)*n-hyp(nx-0.47*(k-0.4)*n,dy+(second?-0.31:0.52)*(z-0.4)*n),px);
  const e=giant?0.51+0.43*k+0.12*m+0.15*z:0.57+0.13*m,
    h=giant?0.053+0.17*q+0.09*m:(0.26+0.25*q+0.19*m+0.57*sstep(0.12,0.68,m))*sstep(2.2,0.63,vF/r);
  oE=mix(oE,mix(e,0.24,nuc),w*cover);
  oH=mix(oH,mix(h,0.28+0.28*k+0.32*m+0.58*sstep(0.73,1,dist/n)+1.94*dot,nuc),w*cover);
  if(cover>0.5)gLab=node?senLab+'large cell':tuberLab+(giant?'giant cell':'dysmorphic neuron')
}
