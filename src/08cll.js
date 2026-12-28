// CLL/SLL in the iliac marrow. Rounded aggregates expand between
// trabeculae. Smaller groups extend among residual blood-forming cells.
function cllBoneNodules(x,y){
  return mx(mx(213-hyp(x-123700,1.15*(y-857625)),166-hyp(x-125241,0.83*(y-858181))),
    mx(184-hyp(x-124656,1.22*(y-858970)),125-hyp(x-122797,0.88*(y-857634))))
}
function cllFront(x,y,d){
  const a=vnoise(x/197,y/163,14651),b=vnoise(x/64,y/79,14652)-0.5;
  return mn(-1000*d+110*(a-0.5),mx(cllBoneNodules(x,y)+59*b,170*(a-0.65)+94*b))+
    25*(vnoise(x/27,y/22,14653)-0.5)
}
// Use the same cells as in the node, but test each center against
// preserved adipocytes, marrow precursors and the lining of the bone.
function cllBoneType(x,y,i,j,o){
  if(!o.cllSites){
    o.cllSites=new Array(256);
    retainFields(o,'cllSites')
  }
  const k=(i+29*j)&255,last=o.cllSites[k];
  if(last&&last.i===i&&last.j===j)return last.kind;
  const b=flBoneRoom(x,y,o,undefined,cllFront,true);
  let kind='';
  if(b>4||b>=0&&flBoneRoom(x-3,y,o,undefined,cllFront)>=0&&flBoneRoom(x+3,y,o,undefined,cllFront)>=0&&
    flBoneRoom(x,y-3,o,undefined,cllFront)>=0&&flBoneRoom(x,y+3,o,undefined,cllFront)>=0){
    if(h2(i,j,14528)<0.81+0.13*sstep(-51,38,cllBoneNodules(x,y)))kind=h2(i,j,14529)<0.092?'T':'sll'
  }
  o.cllSites[k]={i,j,kind};
  return kind
}
const cllBoneZone={pc:0,gc:0,mesh:0,mantle:0,tumor:1,outer:1};
function cllMarrow(x,y,px,d,o){
  const room=flBoneRoom(x,y,o,d,cllFront,px<3?2:0),rim=flRim;
  if(room<0)return false;
  if(px<5){
    ocNear=0;
    if(trabN(x,y)<0.155&&osteoclast(x,y,px,0.07,null,1.5,4,o.red))return;
    if(ocNear&&ocClear(x,y)<3.6)return false
  }
  const z=sstep(-51,38,cllBoneNodules(x,y)),w=det(px,1.15,6.5);
  gLab=z>0.5?'CLL/SLL · marrow nodule':'CLL/SLL · interstitial infiltrate';
  let h=0;
  oE=0.24;
  if(w){
    voro2(x,y,5.88,0.81,14526);
    const a=vDx,b=vDy,i=vI,j=vJ,u=wDx,v=wDy,k=wI,l=wJ,f=vF2,border=0.5*(f-vF);
    h=sbSmall(x,y,a,b,i,j,border,px,o,room,5.88,cllBoneType(x-a,y-b,i,j,o));
    if(f<5+px*0.5)h=mx(h,sbSmall(x,y,u,v,k,l,-border,px,o,room,5.88,cllBoneType(x-u,y-v,k,l,o)));
    if(nodeStain&&!nuclearStain&&!lnDabProjection())oMarker*=1-sstep(0.17,1.31,h);
    h*=1-0.15*sstep(0.38,1.4,px)-0.073*sstep(1.4,3.4,px);
    oE+=0.071*speck(x/4,y/4)
  }
  oH=mix(0.551+0.086*z,h+0.038,w)+0.118*lowGrain(x,y);
  oE*=0.871+0.129*w;
  oY=0.046*(1-w);
  if(nodeStain){
    const mean=sbMean(o,cllBoneZone)*(0.87+0.13*z);
    oMarker=mix(mean,oMarker,w);
    if(nuclearStain)oH*=1-mean*((1-w)*(1.59+2.46*w)+0.21*w*sstep(0.46,1.48,px));
    else oMarker*=1+0.19*det(px,2.34,6.5)*sstep(0.41,1.96,px)
  }
  flRim=rim;flMarrowRim(px,0.24)
}
