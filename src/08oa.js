// Left knee, medial tibiofemoral osteoarthritis. Keep both shafts,
// ligament insertions, menisci and the lateral compartment in place.
// Only one extra entry in the drawing order, before femur and tibia.
const oaLabel='Osteoarthritis · ';
function oaContact(x){return 1265998+41*sin((x-81000)/1630)+5*sin((x-81000)/225)}
// bone() uses the outline 70 µm above the cortex when accepting whole
// Haversian canals and orienting osteocytes in the superficial lamellae.
function oaPlate(side){
  const p=[];
  for(let x=77000;x<=85000;x+=100)p.push(x/1000,(oaContact(x)+side*38)/1000);
  p.push(85,1266-side,77,1266-side);
  return mkShape(p,0.24,0.072,false)
}
function addOA(K){
  const spur=mkShape(crSpline([[65.86,1268.73],[65.92,1267.04],[65.71,1265.86],[65.8,1265.56],
    [65.94,1265.354],[66.18,1265.215],[66.41,1265.2],[66.68,1265.29],[66.96,1265.54],[67.21,1265.95],[67.56,1267.16],[68.52,1268.19],
    [69.15,1269.78],[67,1271.6],[66.03,1270.8]],true,0.055),1.2,0.05,false);
  NEW(add('Knee joint',EL(79,1266,19,15,0,1),0,oaKnee,{path:'oa',K,spur,fem:oaPlate(1),tib:oaPlate(-1)}))
}

// Distance below the worn surface. Irregular clefts open into the
// synovial space. The fine splits between fibrils are shallower and
// narrower than the branching fissures. Surface coordinates in µm.
function oaEdge(a,b){
  const t=a+0.21*b+24*sin(a/183+b/99)+39*vnoise(a/165,b/83,8200),
    j=floor(t/286),h=h2(j,1,8201),u=t-(j+0.29+0.42*h2(j,1,8202))*286,
    depth=186+1080*h*h,d=abs(u)-(9+33*h)*(1-b/depth),
    side=h>0.56?mx(abs(u+0.37*b-80)-13+0.017*b,b-711*h):1e3,
    i=floor(t/43),fine=abs(t-(i+0.26+0.48*h2(i,2,8203))*43),
    fringe=mx(fine-7.9+0.031*b,b-90-125*h2(i,3,8204)),
    face=b-27-76*vnoise(a/92,1,8205)-26*vnoise(a/21,1,8206);
  return mn(face,mn(fringe,mn(mx(d,b-depth),side)))
}
// Broad contacts on opposite sides of the same load-bearing surface.
// Near the rim the native osteochondral boundary remains in place.
function oaWear(a,fem){return sstep(9820,1430,abs(a-(fem?256:3080920)))}
function oaThickness(a,w,fem){
  const f=1-sstep(0,0.975,w);
  return f*((fem?KFT:KTT)*1000+(1-f)*(615*(vnoise(a/920,0,8224)-0.5)+91*sin(a/137)))
}
function oaMark(a){return 157+23*sin(a/111+vnoise(a/117,2,8207)*4)+7*sin(a/47)}

function oaChondrocyte(u,v,q,px,w){
  const r=5.8+1.6*q,f=aa(r-hyp(u,v*1.18),px)*w;
  if(f<=0)return;
  const cyto=aa(r*0.79-hyp(u-0.26,v*1.16),px);
  oH=mix(oH,0.03+0.11*cyto+nucl(u-0.8,v+0.39,2.68+0.56*q,2.27+0.33*q,1,0,px,2.35,0.28),f);
  oE=mix(oE,0.041+0.33*cyto,f)
}
function oaCart(a,b,t,fem,px){
  const edge=oaEdge(a,b),z=t-b,mark=oaMark(a),calc=z<mark,rough=sstep(460,0,mn(edge*3,b)),
    fine=det(px,2,10),d=det(px,9,43),wv=det(px,1.9,7.4);
  if(edge<0){
    gLab=oaLabel+(b<143?'fibrillated surface':'cartilage fissure');
    oE=0.015;return
  }
  const grain=d?d*(0.065*sin(a/5.2+sin(b/39)*1.2+5*vnoise(a/27,b/93,8208))+
    0.17*(vnoise(a/11,b/54,8209)-0.5)):0;
  oE=calc?0.36:0.271+0.126*rough+0.13*sstep(9,0,edge)+(0.17+rough)*grain;
  oH=calc?0.53:0.245-0.132*rough+0.11*vnoise(a/211,b/307,8210);
  gLab=oaLabel+(calc?'calcified cartilage':rough>0.58?'fibrillation':'depleted cartilage matrix');
  if(z<249){
    const dm=mn(abs(z-mark),abs(z-mark+51+7*sin(a/69)));
    oH+=fine*0.78*line(dm,2.16,px);
    if(dm<2.16)gLab=oaLabel+'duplicated tidemark'
  }
  if(!d)return;
  // One retained site gives a single lacuna, an adjacent pair or a
  // proliferating group. Test the entire group against the nearest
  // split, the bone front and the two tidemarks at its own center.
  voro(a,b,73,0.72,8211);
  if(vF>43)return;
  const i=vI,j=vJ,q=h2(i,j,8212),f=h2(i,j,8213),
    ac=a-vDx,bc=b-vDy,zc=oaThickness(ac,oaWear(ac,fem),fem)-bc,
    dc=abs(zc-oaMark(ac)),deep=zc<oaMark(ac),
    cluster=!deep&&q<0.37,pair=!deep&&q>0.64,
    r=cluster?27:pair?15:7;
  if(deep&&q<0.55||zc<2*r||dc<2*r||deep&&abs(dc-51)<r+9||oaEdge(ac,bc)<2.1*r)return;
  const lim=cellInr(i,j,73,0.72,8211);
  if(lim<r)return;
  const u=vDx,v=vDy,tint=sstep(mn(lim,r+13),r*0.71,vF)*d;
  oH+=tint*(cluster?0.26:0.15);
  if(cluster){
    if(vF<r+4)gLab=oaLabel+'chondrocyte cluster';
    if(!wv)return;
    const n=3+floor(f*4),angle=TAU/6;
    for(let k=0;k<n;k++){
      const g=h2(i,j+k,8214),a0=k*angle+q*16+0.167*(g-0.5),rr=13.7+5.4*g;
      oaChondrocyte(u-rr*cos(a0),v-rr*sin(a0),g,px,wv)
    }
    oaChondrocyte(u-2*q,v-1,f,px,wv)
  }else if(wv){
    const dx=pair?7.26*cos(q*11):0,dy=pair?7.26*sin(q*11):0;
    oaChondrocyte(u-dx,v-dy,f,px,wv);
    if(pair)oaChondrocyte(u+dx,v+dy,q,px,wv)
  }
}

// An irregular fluid and debris-filled cavity without an epithelial
// lining. Fibrous tissue and a rim of reactive bone surround it.
function oaGeodeDepth(x,y){
  const u=x-82100,v=y-1271840,r=hyp(u+0.16*v,v*1.17);
  return 2175-r+462*(vnoise(x/675,y/597,8215)-0.5)+95*(vnoise(x/127,y/117,8216)-0.5);
}
function oaGeode(x,y,px){
  const z=oaGeodeDepth(x,y);
  if(z< -840)return false;
  // Where the reactive rim meets the marrow keep fat cells intact.
  if(z< -460){
    voro(x,y,78,0.9,36);
    if(oaGeodeDepth(x-vDx,y-vDy)< -650)return false
  }
  gOrg='Tibia';
  const wall=z+52*(vnoise(x/89,y/132,8217)-0.5);
  if(wall>0){
    const w=sstep(426,13,z)*(0.24+0.76*vnoise(x/340,y/245,8218));
    oE=0.049+0.246*w+0.048*vnoise(x/273,y/193,8219);
    oH=0.018+0.047*w;
    if(w>0.02)cellsN(x,y,px,16,0.22*w,3.38,2.14,0.32,8220);
    gLab=oaLabel+'subchondral cyst'
  }else if(z> -210-212*vnoise(x/523,y/491,8221)){
    fibro(x,y,px,0.63,8223);
    gLab=oaLabel+'fibrous cyst wall'
  }else{
    boneM(x,y,px);gLab=oaLabel+'sclerotic rim'
  }
  return true
}

// A marginal osteophyte below the medial meniscus. Unite the base
// with the native plateau, leaving a cartilage cap over the free tip.
function oaSpur(x,y,px,X,Y,o){
  const t=o.K.dT(X,Y),d=-sdf(o.spur,X,Y);
  if(d< -0.7||d-t< -0.8)return false;
  const plate=sMax(d,t,0.78),cap=sMax(d+0.46,t+KTT*kneeCart(o.K,X,Y,false),0.55);
  if(cap<0)return false;
  if(plate<0){
    const a=atan2(X-66.47,1267.29-Y)*1310;
    artCart(a,cap*1000,(cap-plate)*1000,px);
    gLab=oaLabel+'osteophyte cartilage cap'
  }else{
    gOrg='Tibia';
    bone(x,y,px,plate+0.07,mix(0.32,1,sstep(1267.4,1269.35,Y)),0.1,1);
    gLab=oaLabel+'marginal osteophyte'
  }
  return true
}

function oaKnee(x,y,px,d,o){
  const X=x/1000,Y=y/1000;
  if(X<70)return Y>1264.4&&Y<1272&&oaSpur(x,y,px,X,Y,o);
  if(X>92||Y<1251||Y>1281)return false;
  if(Y>1268.4&&Y<1275.3&&X>78.4&&X<85.8&&oaGeode(x,y,px))return;
  // Choose the nearer deformed surface, including around the two
  // sloping shoulders. The native joint line is not horizontal there.
  const af=atan2(X-81,Y-1240)*24000,at=3e6+x,wf=oaWear(af,true),wt=oaWear(at,false);
  if(!wf&&!wt)return false;
  const df=o.K.dF(X,Y),dt=o.K.dT(X,Y),bf=1000*df+2300,bt=1000*dt+2400,
    contact=oaContact(x),
    f=mix(bf,contact-y-32,sstep(0.52,0.975,wf)),
    u=mix(bt,y-contact-32,sstep(0.52,0.975,wt)),
    fem=f>=u,a=fem?af:at,w=fem?wf:wt,dep=fem?df:dt,
    b=fem?f:u,t=oaThickness(a,w,fem),z=b-t;
  if(!w)return false;
  if(dep>7.5)return false;
  if(b<0){
    if(bf<0&&bt<0&&w<0.9)return false;
    gLab=oaLabel+'narrowed joint space';oE=0.015;return
  }
  if(z>=0){
    gOrg=fem?'Femur':'Tibia';
    const shell=1+w*(1.84+0.76*(vnoise(x/539,y/674,8222)-0.5)),
      tr=1+1.28*w*sstep(7.2,1,dep);
    bone(x,y,px,z/1000+0.07,shell,fem?0.3:0.1,tr,t<1&&z<165?(fem?o.fem:o.tib):null);
    if(z<94&&t<1){
      // A fine lamellar surface seals the mouths of canals exposed by wear.
      const f=sstep(94,42,z)*det(px,3,14);
      oE+=0.097*f;
      gLab=oaLabel+'eburnation'
    }
    else if(gLab==='Cortical bone')gLab=oaLabel+'subchondral sclerosis';
    else if(gLab==='Trabecular bone')gLab=oaLabel+'thickened trabecula';
    return
  }
  const damage=sstep(0,0.22,w);
  oaCart(a,b,t,fem,px);
  if(damage<1){
    const h=oH,e=oE,lab=gLab;
    oH=oE=0;
    artCart(a,b,t,px);
    oH=mix(oH,h,damage);oE=mix(oE,e,damage);
    if(damage>=0.5)gLab=lab
  }
}
