// Soft tissue and skin in the three histiocytic neoplasms.
function hxFibrous(x,y,px,amt,seed,o){ // collagen without its own nuclei inside a lesion
  fibro(x,y,px,amt,seed);
  if(px<5&&oH>FIBH&&o.room(x-vDx,y-vDy,o)> -7)oH=FIBH
}

// ----- skin of the left shoulder -----
// The same strip in all three, between two hair follicles. Epidermis,
// collagen and small vessels are those of the normal skin at this place.
function addHistioSkin(){
  const sh=mkShape([103.6,289.6,107.9,289.6,107.9,294.8,103.6,294.8],1,0.25);
  for(const [path,max,extra] of [['lch',760,{giants:0.1}],['ecd',1560,{foam:0.66,giants:0.42}],['rdd',1640,{pale:0.6,plasma:0.7,emper:112}]])
    hxSite(add('Skin',sh,0,hxSkin,Object.assign({path,open:true,max,room:hxSkinRoom},extra)))
}
// dep: µm below the surface. j: depth of the epidermis at this place.
function hxSkinDepth(x,y,dep,j,o){
  const e=mn(x-103850,107650-x),side=e+230*(vnoise(y/310,3,8400)-0.5),
    floor0=o.max*(0.8+0.42*(vnoise(x/690,2,8401)-0.5)+0.16*(vnoise(x/210,y/233,8402)-0.5))*sstep(-200,950,side);
  if(o.path==='lch'){
    // The infiltrate hugs the epidermis and rises into it in small groups.
    if(dep<j){
      if(dep<skSC+13||j-dep<1.5)return -9;
      return side>300&&vnoise(x/43,dep/39,8403)>0.64?7:-9
    }
    return mn(side,mn(floor0-dep,dep-j+1.5))
  }
  // A narrow zone of collagen remains between the other two and the epidermis.
  const grenz=o.path==='ecd'?88:66;
  return mn(side,mn(floor0-dep,dep-j-grenz-30*vnoise(x/120,4,8404)))
}
function hxSkinRoom(x,y,o){
  const X=x/1000,Y=y/1000,dep=-1000*sdf(S.body,X,Y);
  if(dep<20||dep>1800)return -9;
  const j=dep<460?skinProfile(sarc(S.body,X,Y)*1000,Y,0,false,1):110;
  return hxSkinDepth(x,y,dep,j,o)
}
// Would a normal nucleus of radius r reach into one of the cells?
function lchCovers(x,y,r,o){
  const u=(12*x+5*y)/13,v=(12*y-5*x)/13;
  voro3(u,v,LCS,LCJ,8001);
  const g=hxGap(u,v,LCS,0.01),a=vI,b=vJ,X=u-wDx,Y=v-wDy;
  if(lchSites[lchSite(a,b,o)+3])return true;
  if(g>=r)return false;
  voro(X,Y,LCS,LCJ,8001);
  const c=vI,e=vJ;
  return !!lchSites[lchSite(c,e,o)+3]
}
function hxSkin(x,y,px,d,o){
  const dep=-1000*gDb,X=x/1000,Y=y/1000;
  if(dep>1800)return false;
  const near=dep<490+px*0.5,s=near?sarc(S.body,X,Y)*1000:0,j=near?skinProfile(s,Y,0,false,px,dep):110,lch=o.path==='lch',
    z=hxSkinDepth(x,y,dep,j,o);
  if(!lch&&z< -20-px)return dep<246||z< -400?skinBase(x,y,px,dep,X,Y):hxDermis(x,y,px,dep,j,o,z);
  if(dep<246){
    skinBase(x,y,px,dep,X,Y);
    if(gLab==='Capillary'&&z> -11){oR=0;gLab='Papillary dermis'}
    if(lch&&px<5&&oH>0.28&&z> -14){
      // Leave out the whole nucleus of a keratinocyte or endothelial cell
      // that a Langerhans cell displaces. See melSkin().
      const l=gLab;
      if(l==='Stratum spinosum'){
        const h=dep-skSC,u=h+24*(1-1/(1+h/24))-vDy,dc=(u-48+hyp(u,48))*0.5;
        hxSurface(X,Y);
        if(lchCovers(x-(dc-h)*sgX+vDx*sgY,y-(dc-h)*sgY-vDx*sgX,3.3,o))oH=0.12
      }else if(l==='Stratum basale'||l==='Melanocyte'){
        const r=(j-dep)/hyp(1,skSlope),q=skRow-r*abs(skSlope)/6.5,v=r-3.85,t=(q-floor(q)-0.5)*6.5;
        hxSurface(X,Y);
        if(lchCovers(x-v*sgX+t*sgY,y-v*sgY-t*sgX,3.4,o))oH=0.18
      }
    }
  }
  const l=gLab;
  if(!(dep<246)||l==='Papillary dermis'||l==='Reticular dermis'||l==='Dermis')hxDermis(x,y,px,dep,j,o,z);
  if(lch)lchCells(x,y,px,z,o);
  else if(o.path==='ecd')ecdCells(x,y,px,z,o);
  else rddCells(x,y,px,z,o);
  if(lch&&dep<j&&gLab!==l&&gLab.startsWith(LCHN))gLab=LCHN+'epidermal involvement'
}
function skinBase(x,y,px,dep,X,Y){skin(x,y,px,dep,X,Y,0,S.body,400)}
function hxSurface(X,Y){ // unit vector out of the skin, in sgX and sgY
  sdfD(S.body,X,Y,gDb);const l=hyp(sgX,sgY)||1;sgX/=l;sgY/=l
}
function hxDermis(x,y,px,dep,j,o,z){
  gOrg='Skin';oH=0;oE=0;oR=0;oY=0;
  const dd=dep-j,amt=(px>4?1-0.047*sstep(4,22,px):1)*mix(0.46,0.74,sstep(50,260,dd));
  gLab=dd<140?'Papillary dermis':'Reticular dermis';
  if(o.path==='ecd')ecdStroma(x,y,px,amt,219,o);
  else hxFibrous(x,y,px,o.path==='rdd'?mix(amt,0.40,sstep(-10,150,z)):amt,219,o)
}

// ----- retroperitoneum in Erdheim–Chester disease -----
// A rind of foamy histiocytes and collagen round each kidney, with strands
// that run out into the fat, and a coat round the abdominal aorta. Both
// give way to the native fat one whole adipocyte at a time.
function hxFatRoom(x,y,z,o){
  if(z>165)return z;
  if(z< -135)return -1;
  const own=fatLobule(x,y),sb=vBS;
  if(sb<155)fatBank(x,y,own,mx(0,sb-13.5));else fatSeed(x,y,5);
  const u=fcX,v=fcY,inside=fcD;
  fcS=0;
  if(sb<13.5)return z>0?0.1:-1;
  return o.infil(u,v,o)>0?mx(0.1,mx(inside-0.8,z-120)):-1
}
// Room within a replaced fat cell bounds single cells only. The even tone
// of the far view follows the edge of the infiltrate itself.
function hxFar(room,z,px){return room<0||px<5?room:mx(room,mn(z,60)*sstep(5,9,px))}
function ecdSoftRoom(x,y,o){
  const z=o.infil(x,y,o);
  return hxFatRoom(x,y,z,o)
}
function ecdIslands(x,y,z){ // small groups of adipocytes stay behind in the thicker parts
  if(z<60)return z;
  const u=0.77*x-0.64*y,v=0.64*x+0.77*y;
  return mn(z,1700*(0.70-0.66*vnoise(u/520,v/430,8420)-0.34*vnoise(v/173,u/161,8421))+60)
}
function rindLevel(x,y,o){
  const X=x/1000,Y=y/1000,d=1000*sdf(o.sh,X,Y),s=o.side;
  if(d>9100)return -500;
  if(d<1400)return ecdIslands(x,y,1e3);
  const a=atan2(Y-o.cy,X-o.cx),t=a*52000,
    T=4100*(0.66+0.92*(vnoise(s*t/13800+40,s*3,8422)-0.12)+0.30*(vnoise(x/2900,y/3300,8423)-0.5));
  let z=T-d;
  // Tapering strands run out into the fat, each on its own bearing.
  if(z> -4600&&z<740){
    const q=t/5300,k=floor(q);
    for(let i=k-1;i<=k+1;i++){
      const h=h2(i,s+2,8424);
      if(h>0.8)continue;
      const len=1300+3100*h2(i,s+2,8425),e=(d-T)/len;
      if(e>=1)continue;
      const u=t-(i+0.5+0.9*(h-0.4))*5300+(h2(i,s+2,8428)-0.5)*1.9*(d-T)+640*(vnoise(d/1500,i,8426)-0.5);
      z=sMax(z,(1-mx(0,e))*(190+280*h)-abs(u),260)
    }
  }
  if(z> -900&&z<900)z+=210*(vnoise(x/470,y/510,8427)-0.5);
  return z<=60?z:ecdIslands(x,y,z)
}
function coatLevel(x,y,o){
  const X=x/1000,Y=y/1000,d=1000*sdf(o.sh,X,Y)-1470;
  if(d>6900)return -500;
  if(d<1500&&Y>610)return ecdIslands(x,y,1e3);
  const T=4900*sstep(582,610,Y)*(0.80+0.62*(vnoise(y/9800,x>8500?2:5,8430)-0.45)+0.24*(vnoise(x/2300,y/2700,8431)-0.5));
  return ecdIslands(x,y,T-d+210*(vnoise(x/430,y/480,8432)-0.5))
}
function addEcdRind(kR,kL){
  for(const [k,side,cx,cy] of [[kR,-1,-79,752],[kL,1,80,740]])
    hxSite(add('Perirenal fat',k.sh,9.2,ecdSoft,{path:'ecd',side,cx,cy,infil:rindLevel,room:ecdSoftRoom,foam:0.62,part:'perirenal fibrosis'}))
}
function addEcdCoat(){
  const sh=ST([[8,552],[9,650],[8,792]],8.5,9);
  hxSite(add('Periaortic fat',sh,8.4,ecdSoft,{path:'ecd',infil:coatLevel,room:ecdSoftRoom,foam:0.60,part:'periaortic fibrosis'}))
}
function ecdSoft(x,y,px,d,o){
  const z=o.infil(x,y,o);
  let room=z;
  if(px>=30){if(z<=0)return false}
  else{room=hxFar(hxFatRoom(x,y,z,o),z,px);if(room<0)return false}
  gLab=ECDN+o.part;
  ecdCells(x,y,px,room,o,0.66,8433)
}

// ----- dura in Rosai–Dorfman disease -----
// A plaque on the inner surface of the dura over the right convexity. The
// cortex below it is pushed in, not invaded: it is drawn from where it lay
// before, by a shift that fades to nothing at a depth of 17 mm.
function addRddDura(){
  const sh=SP([[-20.5,10.8],[-30,11],[-42,14.5],[-52,22.5],[-60,37],[-49,46],[-38,38],[-28,31],[-20.5,29]],1,false,0.4);
  hxSite(add('Dura mater',sh,0,rddDura,{path:'rdd',room:rddDuraRoom,tcl:duraDeep,pale:0.52,plasma:0.85,emper:105,lymph:0.7}))
}
// The distance grid of the cranial cavity is too shallow for the shift.
// Make a coarse, deep one the first time the plaque is drawn.
function duraDeep(o){if(!o.deep)o.deep=SP(S.cavPts,20,false,0.8)}
function duraBulge(X){ // 0 at the ends of the plaque, 1 over most of it
  return sstep(-55.5,-46,X)*sstep(-22.5,-31,X)
}
function duraPlaque(X,D){ // µm inside the plaque, from its deep surface and its ends
  const b=duraBulge(X),T=3.5*(1-(1-b)*(1-b*0.62))*(0.86+0.3*vnoise(X/4.2,3,8440))+0.1*vnoise(X/0.6,2,8441)-0.35*(1-sstep(0,0.3,b));
  return b?1000*(T+D):-9
}
function rddDuraRoom(x,y){
  const X=x/1000,D=sdf(S.cav,X,y/1000);
  return duraRoom(x,y,D,duraPlaque(X,D))
}
function duraRoom(x,y,D,t){
  // The outer dura stays. Bands of collagen divide the sheets of cells.
  // Room beyond 300 µm is not asked about, so its noise is left out there.
  const q=(0.25+0.51*sstep(0,0.3,duraBulge(x/1000))-D)*1000,
    b=1080*abs(vnoise((0.93*x+0.37*y)/930,(0.93*y-0.37*x)/415,8443)-0.5)-58;
  return mn(mn(t-46,q>400?q:q-90*vnoise(x/310,y/330,8442)),b>300?b:b+250*sstep(0.42,0.16,vnoise(x/1370,y/1250,8444)))
}
function rddDura(x,y,px,d,o){
  const X=x/1000,Y=y/1000,D=sdf(S.cav,X,Y),b=duraBulge(X);
  if(!b||D>=0.81)return false;
  const t=duraPlaque(X,D);
  if(t>0&&D<0.3+0.51*sstep(0,0.3,b)){
    gLab=RDDN+'dural fibrosis';
    rddCells(x,y,px,duraRoom(x,y,D,t),o,undefined,D>0.25?0.78:0.68,301);return
  }
  if(D>=0.25)return false;
  const E=sdf(o.deep,X,Y),e=-E,shift=2.35*b;
  if(e>17||shift<0.004)return false;
  // Depth before the shift. The cortex keeps its own order of layers.
  const T=e+t/1000,f=mn(1,(17-e)/(17-T)),m=shift*f*f*(3-2*f);
  if(m<1e-4)return false;
  displacedCortex(x,y,px,o,X,Y,E,m)
}
function displacedCortex(x,y,px,o,X,Y,E,m){
  sdfD(o.deep,X,Y,E);
  const l=hyp(sgX,sgY)||1,u=X+m*sgX/l,v=Y+m*sgY/l,c=S.cortex,q=sdf(c.sh,u,v);
  if(q<0){gOrg='Cerebrum';gLab='';if(c.fn(u*1000,v*1000,px,q,c)!==false)return}
  gOrg='Meninges';csf(x,y,px)
}
