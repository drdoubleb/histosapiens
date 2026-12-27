// Invasive carcinoma of the upper urinary tract on the left. In the ureter
// it fills the lumen, widens the wall around itself and dams back the urine
// above. Its cords cross a wall only 1.5 mm thick into the fat outside.
// Widening of each wall, in µm. The outer side has more room to give.
function ucUreterWide(y,outer){
  const back=560*sstep(769100,781500,y);
  return y<803000?mix(back,outer?1750:620,sstep(786000,795500,y)):(outer?1750:620)*sstep(819500,810500,y)
}
// Place in the native tissue of a point pushed aside by the tumor. The wall
// moves as a whole. The fat beyond it is squeezed and comes to rest.
let ucNX=0,ucNY=0,ucNG=0;
function ucUreterNative(o,x,y){
  const X=x/1000,Y=y/1000,e=o.wall.sh.h,d=ucUreterGap(o,X,Y),
    p=(ucUreterGap(o,X+e,Y)-d)/e,q=(ucUreterGap(o,X,Y+e)-d)/e,
    g=1000*d,outer=p>0,W=ucUreterWide(y,outer),
    push=W*(1-sstep(1200+W,1300+4.1*W,g));
  ucNX=x-push*p;ucNY=y-push*q;ucNG=g-push
}
// Distance from the native ureter in mm. Its own field ends at 4 mm. A
// second one reaches as far as the fat is displaced.
function ucUreterGap(o,X,Y){
  const d=sdf(o.wall.sh,X,Y);
  return d<2.6?d:mix(d,sdf(o.wide,X,Y),sstep(2.6,3.4,d))
}
// The stretched mucosa is thinner and has lost its folds.
const ucUreterZone={tm:0,tsm:0,tmp:0,tad:0,fA:0,muc:mucUro,cut:20,mH:0.05,mE:0.48,name:'Ureter',sub:null,wf:ureterMuscle};
function ucUreterReg(X,Y){
  const o=ucUreterZone,k=mx(sstep(783500,793500,1000*Y)*sstep(821300,812500,1000*Y),0.55*sstep(769100,781500,1000*Y)*sstep(821300,812500,1000*Y));
  o.tm=mix(380,330,k);o.tmp=mix(900,780,k);o.tad=mix(300,270,k);o.fA=330*(1-k);
  return o
}
const ucUreterEnd=6300,ucUreterBrunn=[[-640,166,63,-575,196,52],[-330,190,76,-240,215,60],[-20,150,50,-20,150,50],[260,176,66,330,214,71],[610,196,58,560,168,49]];
// The two surfaces of the widened lumen in the frame of the tumor.
function ucUreterLumen(o){
  const a=new Float64Array(97),b=new Float64Array(97);
  o.wide=mkShape(o.wall.sh.poly,9,0.7);
  for(let i=0;i<97;i++){
    const u=(i-48)*250;
    for(const s of [1,-1]){
      let lo=0,hi0=5200*s;
      for(let k=0;k<22;k++){
        const v=(lo+hi0)/2,X=ucX(o,u,v),Y=ucY(o,u,v);
        if(1000*sdf(o.wall.sh,X,Y)<ucUreterWide(1000*Y,s>0))lo=v;else hi0=v
      }
      (s>0?a:b)[i]=lo
    }
  }
  o.near=a;o.far=b;
  // Where the tumor's ends fall on the native outline.
  for(const s of [1,-1]){
    const u=s*ucUreterEnd,v=ucAlong(a,u),x=1000*ucX(o,u,v),y=1000*ucY(o,u,v);
    ucUreterNative(o,x,y);
    o[s>0?'s0':'s1']=1000*sarc(o.wall.sh,ucNX/1000,ucNY/1000)
  }
}
function ucAlong(a,u){const t=mx(0,mn(95.99,u/250+48)),i=t|0;return a[i]+(a[i+1]-a[i])*(t-i)}
function ucUreterDepth(o,u,v){
  const g=v-ucAlong(o.near,u);
  if(g<0)return g;
  const X=ucX(o,u,v),Y=ucY(o,u,v);
  return 1000*ucUreterGap(o,X,Y)-ucUreterWide(1000*Y,true)
}
function ucUreterFront(u){return 330+3650*exp(-(((u+250)/3500)**4))*(0.85+0.3*vnoise(u/760,1,9700))}
function ucUreterGrow(o){
  const room=u=>ucAlong(o.near,u)-ucAlong(o.far,u),
    top=u=>(room(u)-330)*sqrt(mx(0,1-(abs(u)/8300)**3)),
    fronds=ucBranches(330,-8600,8600,-3300,4200,9701,(u,v,a,b)=>{
      const t=-ucUreterDepth(o,u,v),low=t<470;
      if(t<140||t>top(u)-130||abs(u)>5650+0.9*mx(0,t-700))return null;
      return {u,v,rank:low?0:1000+hyp(u*0.62,t+1500),kin:t>1000?(u< -2600?1:u<900?2:u<3700?3:4):0,
        r:low?24+34*a:8+17*a*a+(b>0.86?22:0),root:{u:u*0.97,v:v+t+70,r:40+36*b},alone:!low&&a<0.15}
    }),
    share=(u,v)=>ucUreterDepth(o,u,v)/ucUreterFront(u+ucDrift(v,9708)),
    nests=ucBranches(280,-5400,5400,300,7200,9702,(u,v,a,b)=>{
      const g=ucUreterDepth(o,u,v),q=share(u,v);
      if(g<110||q>0.98||abs(u)>5000||b>0.95-0.3*sstep(0.35,1,q))return null;
      return {u,v,rank:g+520*(vnoise(u/600,v/520,9703)-0.5),r:mix(128,48,sstep(0.05,0.95,q))*(0.5+0.8*a),
        alone:b<0.5*sstep(0.2,0.8,q),neck:mix(60,19,sstep(0.05,0.8,q)),root:g<380&&a>0.3?{u,v:v-g+40,r:62}:null}
    }),
    cords=ucBranches(124,-5400,5400,300,7400,9704,(u,v,a,b)=>{
      const g=ucUreterDepth(o,u,v),q=share(u,v);
      if(g<180||q>1.07||b>0.15+0.42*sstep(0.35,0.95,q)*vnoise(u/480,v/450,9705))return null;
      return {u,v,rank:g+460*(vnoise(u/310,v/270,9706)-0.5),r:7+25*a*a,neck:6+9*b,alone:a>0.62}
    });
  o.fronds=sccNestGrid(fronds,-8900,8900,4300,14,-3500,250);
  o.nests=sccNestGrid(nests.concat(cords),-5700,5700,7800,9,300,300)
}
function ucUreterThick(y){ucUreterReg(0,y/1000);return ucUreterZone.tm+ucUreterZone.tmp+ucUreterZone.tad}
// Tumor beyond the wall takes the name of the fat it has reached.
function ucUreterFat(o){return sdf(o.kid.sh,ucNX/1000,ucNY/1000)<6?'Perirenal fat':'Periureteral fat'}
function ucUreterWall(x,y,px,o,g){
  // From here on, everything is drawn at its native place.
  const tot=ucUreterThick(y),X=ucNX,Y=ucNY,G=ucNG;
  if(g<tot)return tube(X,Y,px,G/1000,o.lined);
  gOrg=ucUreterFat(o);
  if(abs((x-o.ox)*o.ux+(y-o.oy)*o.uy)>ucUreterEnd+300)fatLob(X,Y,px);
  else if(!ucFatBeside(o,X,Y,px,G-tot)){gOrg='Ureter';fibro(X,Y,px,0.45,165)}
}
function ucUreter(x,y,px,d,o){
  if(!o.near)ucUreterLumen(o);
  ucUreterNative(o,x,y);
  const g=ucNG;
  ucFrame(o,x,y);
  const u=ucU,v=ucV,q=ucUreterEnd-abs(u),outer=v>ucAlong(o.near,u)-60;
  gOrg='Ureter';
  if(v>ucAlong(o.far,u)&&v<ucAlong(o.near,u)+7000&&abs(u)<8800){
    const h=outer?ucNG:v-ucAlong(o.near,u);
    if(!(q<0&&h>=0)){
      if(h>=0&&h<64&&q<420){
        const t=1000*sarc(o.wall.sh,ucNX/1000,ucNY/1000);
        if(ucNormalCell(t,h,s=>mn(s-o.s0,o.s1-s)-330))return ucUreterWall(x,y,px,o,h)
      }
      const e=ucPaint(o,u,v,px,h,q);
      if(e>0){if(h>1000&&h>ucUreterThick(y))gOrg=ucUreterFat(o);return}
      if(e<=0){
        if(ucTakes(o,u,v,px,e,h,q)<1||h>900)ucUreterWall(x,y,px,o,mx(h,66));
        ucReact(o,u,v,px,e,h,h-ucUreterThick(y));
        return
      }
      if(h<0&&v>ucAlong(o.far,u)+20){gOrg='Ureter';gLab='Lumen';return}
    }
  }
  // Beyond the reach of the tumor every organ keeps its own place.
  if(g>1700&&ucNX===x&&ucNY===y)return false;
  if(!outer&&g>40&&g<330&&y>798000&&y<802000){
    // Von Brunn nests in the wall opposite. They stay within the mucosa.
    const k=1000*sarc(o.wall.sh,ucNX/1000,ucNY/1000)-51570,n=ucBrunn(ucUreterBrunn,k,g);
    if(n>0){ucQuietCells(ucUreterBrunn,k,g,px,n);return}
  }
  return ucUreterWall(x,y,px,o,g)
}
function addUreterUC(wall,kid){
  const o=NEW({name:'Ureter',path:'uc-ureter',ext:0,wall,kid,fn:ucUreter,sex:1,near:null,far:null,wide:null,s0:0,s1:0,
    ox:48960,oy:802400,ux:-0.294,uy:0.9558,side:1,uc:1,bed:()=>46,fronds:null,nests:null,grow:ucUreterGrow,
    lined:Object.assign({},wall,{reg:ucUreterReg,mrg:null}),
    depth:(u,v)=>ucUreterDepth(o,u,v),
    native:(x,y)=>ucUreterNative(o,x,y),
    outside:(x,y)=>1000*ucUreterGap(o,x/1000,y/1000)-ucUreterThick(y),
    edge:u=>ucUreterEnd-abs(u),
    base:()=>64,also:null,
    reach:(u,v,g,q)=>(g<330?150+ucBase(g):g<1380?46+95*vnoise(u/310,v/270,9707):118)*sstep(60,700,q),
    lining:(u,v,g)=>mix(64,ucThick(u,v,sstep(0.5,0.95,-g/3600)),ucFull(ucUreterEnd-abs(u),g)),
    sh:mkShape([56.5,768.2,63.2,769,64,782,62.1,797,58.2,810,52.5,821.5,38.6,821.5,38.4,812,41.6,800,45.6,786,50.8,770],0.6,0.2)});
  ORG.splice(ORG.indexOf(wall),0,o)
}
// Carcinoma of the renal pelvis on the left. The base lies on the lateral
// wall below a calyx. The wall is thin there, and only a little fat parts it
// from the kidney. The lining of the calyx, the papilla and some of its
// ducts is replaced as well, which is not invasion.
const ucPelvisA=38880,ucPelvisB=58600,ucPelvisClefts=[-3300,-1650,-300,1450,2700,4000],
  // Strips of the papilla whose ducts carry the tumor. Each gives the place
  // of its far end, its widening and whether it opens in this section.
  ucDucts=[[1,49300,22,1],[-9,46750,33,0],[8,47700,38,0],[17,49050,46,0],[26,46950,35,0],[33,48300,42,1],[43,47450,37,0],[52,48500,31,0]];
let ucShift=0,ucDuctD=0,ucTip=false;
// Clearance within the nearest of these ducts. Wall cells of the normal duct
// beyond are kept whole. ucShift is the displacement of the tissue between,
// in addition to that around the normal opening. ucTip is true in the papilla.
function ucPapillaDucts(o,u,v,g){
  ucShift=0;ucDuctD=-1e3;ucTip=false;
  if(g< -130||g>5400||u> -5200)return -1e3;
  const kid=o.kid,x=1000*ucX(o,u,v),y=1000*ucY(o,u,v),a=x/1000-kid.sx,b=y/1000-kid.sy,
    p=a*kid.pc[0]+b*kid.ps[0],q=b*kid.pc[0]-a*kid.ps[0];
  if(p<4||abs(q)>2.8||g>=0&&(papillaDepth(p,q)>=0.024||p>11&&sdf(kid.sin,x/1000,y/1000)>=3))return -1e3;
  ucTip=true;
  pyramid(kid,x,y);
  const t=pyU,sc=pyS;
  let best=-1e3,slit=1e3,z=medOffset(x,y,t,pyV,0);
  for(const [k,end,wide,open] of ucDucts){
    const mid=34*k+17,flare=k===1?65*sstep(48200,44800,t):0;
    if(k===1||abs(z-mid)<330&&t<end+20){
      const l=medEdge(k,t,0),r=medEdge(k+1,t,0),
        side=z-l<r-z?k*2:k*2+1,phase=h2(side,2,124),
        grow=t<end?wide*sstep(end,end-1300,t)*(0.72+0.56*vnoise(t/260,k,9710)):0,
        last=(floor(t/10.8+phase)+0.5-phase)*10.8<end-10;
      let d=(mn(z-l,r-z)+grow+flare)*sc;
      if(d>0){
        if(!last)continue;
        d=mn(d,end-t);
        const wall=(k===1?41:31)+13*vnoise(t/95,k,9711)+7*vnoise(t/23,k+z/40,9712)+(open?0:44*sstep(560,150,g));
        if(d>best){best=d;slit=wall-d}
        continue
      }
      if(d>best&&t<end+20){best=d;slit=1e3}
      if(flare){
        // Follow the normal displacement around the widest duct. Close to it,
        // keep the edge of the next tubule exactly on its border.
        const far=abs(z-mid),s=(z<mid?-1:1)*flare*sstep(1400,200,far),near=z-s;
        pyV-=s;z=medOffset(x,y,t,pyV,0);
        const fit=(z-near)*sstep(17+flare+grow+190,17+flare+grow,far);
        ucShift+=fit;z-=fit
      }
      const push=(z<mid?-1:1)*grow*sstep(17+grow+210,17+grow,abs(z-mid));
      ucShift+=push;z-=push
    }
  }
  ucDuctD=best;ucSlit=best>0?slit:1e3;
  // The border keeps within its duct, clear of the tubules beside it.
  return best>0?mn(best-1.6,slit):best-1.6
}
function ucPelvisFront(u){return 420+5250*exp(-(((u+800)/3450)**4))*(0.86+0.28*vnoise(u/760,1,9713))}
// Height of the papillary part. The opposite wall is about 1 cm away.
function ucPelvisTop(u,t){
  const cleft=ucCleft(u,t,ucPelvisClefts,9714);
  return mn(6900,8400-0.5*mx(0,u))*sqrt(mx(0,1-((u-300)/6300)**2))*(0.8+0.27*vnoise(ucLobe,4,9715))-0.00018*mx(0,1500-cleft)**2
}
// Glomeruli resist invasion. Nests and cords pass around them.
function ucGlomerulus(o,u,v,r){
  const x=1000*ucX(o,u,v),y=1000*ucY(o,u,v);
  voro(x,y,650,0.85,80);
  return vF<r&&h2(vI,vJ,81)<0.72&&ucHasGlomerulus(o.kid,x-vDx,y-vDy,vI,vJ)
}
// Whether the normal kidney has a glomerulus at (x,y), the site (i,j) of its lattice.
function ucHasGlomerulus(kid,x,y,i,j){
  const r=mn(86+24*h2(i,j,82)-20*sstep(0.35,0,h2(i,j,85)),cellInr(i,j,650,0.85,80)-14);
  return r>=62&&renalInner(kid,x,y)>=r+62&&kjQ(kid,x,y)>=r+40
}
function ucPelvisGrow(o){
  const fronds=ucBranches(345,-6600,6900,-7600,0,9716,(u,v,a,b)=>{
      const t=-v-ucPelvisWall(u),low=t<470;
      if(t<150||o.depth(u,v)> -140||t>ucPelvisTop(u,t)-150||abs(u-300)>4150+0.3*t||t>1100&&ucCleft(u,t,ucPelvisClefts,9714)<140)return null;
      return {u,v,rank:low?0:1000+hyp((u-300)*0.85,t+3300),kin:t>1100?ucLobe:0,r:low?26+38*a:8+17*a*a+(b>0.86?22:0),
        root:{u:300+(u-300)*0.97,v:v+t+70,r:44+40*b},alone:!low&&a<0.15}
    }),
    share=(u,v)=>o.depth(u,v)/ucPelvisFront(u+ucDrift(v,9717)),
    // Clearance from the nearer flank, which is uneven too.
    flank=(u,v,g)=>4250-abs(u-250+0.6*ucDrift(v,9717)*sstep(500,2000,g)),
    nests=ucBranches(300,-5000,5000,-900,7300,9718,(u,v,a,b)=>{
      const g=o.depth(u,v),q=share(u,v);
      if(g<120||q>0.97||flank(u,v,g)<0||b>0.95-0.3*sstep(0.35,1,q)||ucGlomerulus(o,u,v,215))return null;
      return {u,v,rank:g+560*(vnoise(u/640,v/560,9719)-0.5),r:mix(138,46,sstep(0.05,0.95,q))*(0.5+0.8*a),
        alone:b<0.45*sstep(0.2,0.8,q),neck:mix(66,19,sstep(0.05,0.8,q)),root:g<400&&a>0.3?{u,v:v-g+30,r:66}:null}
    }),
    cords=ucBranches(126,-4900,4900,-900,7500,9720,(u,v,a,b)=>{
      const g=o.depth(u,v),q=share(u,v);
      if(g<190||q>1.08||flank(u,v,g)< -100||b>0.15+0.42*sstep(0.35,0.95,q)*vnoise(u/500,v/460,9721)||ucGlomerulus(o,u,v,165))return null;
      return {u,v,rank:g+480*(vnoise(u/320,v/280,9722)-0.5),r:7+25*a*a,neck:6+9*b,alone:a>0.62}
    }),
    free=p=>p[3]&&ucGlomerulus(o,p[3],p[4],170)?p.slice(6):p;
  o.fronds=sccNestGrid(fronds,-6900,7200,400,14,-7700,250);
  o.nests=sccNestGrid(nests.map(free).concat(cords.map(free)),-5100,5200,7900,9,-1000,300)
}
// The wall beneath the base is nearly straight. This is its height in the
// frame, positive towards the lumen.
function ucPelvisWall(u){return u<0?mn(260,0.1*mx(0,-u-300))-1900*sstep(-3700,-5200,u):0.0000185*u*u}
// The reaction in the kidney. Tubules near the tumor are lost in whole
// pieces, each decided at its own center. What survives bends a little in the
// scar, narrows towards a cut end and closes there. ucKidneyLost returns 1
// where the tubule at a point is gone. Otherwise (ucSX, ucSY) is the place in
// the normal kidney that supplies the point, and ucTipIn the depth within a
// rounded tip.
let ucBentX=0,ucBentY=0,ucSX=0,ucSY=0,ucTipIn=1e3,ucTipA=0,ucTipB=0,ucTipL=0,ucTube=0,ucLo=-1e9,ucHi=1e9;
const ucPieceK=new Float64Array(1024).fill(-1),ucPieceV=new Float32Array(1024);
// The bend fades out beyond the front and towards the wall.
function ucKidneyBend(o,x,y){
  ucFrame(o,x,y);
  const u=ucU,v=ucV,w=u< -4200||u>3800||v>8300?0:sstep(-4200,-3300,u)*sstep(3800,3050,u)*sstep(8300,7600,v)*
    sstep(930,1250,1000*sdf(o.kid.pel,x/1000,y/1000));
  ucBentX=w&&w*(64*(vnoise(u/410,v/410,9749)-0.5)+11*(vnoise(u/115,v/115,9750)-0.5));
  ucBentY=w&&w*(64*(vnoise(u/410,v/410,9751)-0.5)+11*(vnoise(u/115,v/115,9752)-0.5))
}
// Distance from the tumor to a point of the normal kidney after bending.
function ucKidneyNear(o,x,y){
  ucKidneyBend(o,x,y);
  ucKidneyBend(o,x-ucBentX,y-ucBentY);
  ucFrame(o,x-ucBentX,y-ucBentY);
  return -ucRoom(o,ucU,ucV)
}
// The point at radius t and transverse position v of a pyramid.
function ucPyramidAt(kid,p,t,v){
  const a=v/58000,c=t*cos(a),q=t*sin(a),dx=kid.pc[p],dy=kid.ps[p];
  ucSX=dx*c-dy*q+1000*(kid.sx-38*dx);ucSY=dy*c+dx*q+1000*(kid.sy-38*dy)
}
function ucPiece(o,i,j,k,phase){
  const key=k+16*(j+4096+8192*(i+16)),n=(i*13+j*37+k*211)&1023;
  if(ucPieceK[n]===key)return ucPieceV[n];
  const m=k*131,t=(i+0.5-phase)*27,z=(medEdge(j,t,m)+medEdge(j+1,t,m))/2;
  let v=z;
  for(let l=0;l<5;l++)v+=z-medOffset(0,0,t,v,m);
  ucPyramidAt(o.kid,k,t,v);
  ucPieceK[n]=key;
  return ucPieceV[n]=ucKidneyNear(o,ucSX,ucSY)
}
// Likewise for a tubule of the cortex and for a glomerulus: 1 where it is lost.
// 2 marks a place without a glomerulus.
const ucUnitK=new Float64Array(1024).fill(-1),ucUnitV=new Uint8Array(1024);
function ucUnitLost(o,i,j,x,y,glomerulus){
  const key=2*(i+32768+65536*(j+32768))+glomerulus,n=(i*13+j*37+glomerulus*511)&1023;
  if(ucUnitK[n]!==key){
    const near=ucKidneyNear(o,x,y);
    ucUnitK[n]=key;
    ucUnitV[n]=glomerulus?ucHasGlomerulus(o.kid,x,y,i,j)?near<96?1:0:2:near<41||h2(i,j,9723)>sstep(30,225,near)?1:0
  }
  return ucUnitV[n]
}
function ucPieceLimit(j,m){return 22+215*h2(j,m,9724)**1.4}
function ucKidneyLost(o,x,y,only){
  const kid=o.kid;
  ucKidneyBend(o,x,y);x+=ucBentX;y+=ucBentY;
  const q=kjQ(kid,x,y),k=(90&15)*80;
  let cortex=q>0;
  ucTipIn=1e3;ucLo=-1e9;ucHi=1e9;
  if(q>=-180){
    profileUnit(x,y,90);
    if(q<180)cortex=kjQ(kid,sides[k+78],sides[k+79])>=0
  }
  if(cortex){
    const i=vI,j=vJ;
    ucSX=x;ucSY=y;
    voro(x,y,650,0.85,80);
    if(vF<116&&h2(vI,vJ,81)<0.72){const c=ucUnitLost(o,vI,vJ,x-vDx,y-vDy,1);if(c<2)return c}
    return ucUnitLost(o,i,j,sides[k+78],sides[k+79],0)
  }
  pyramid(kid,x,y);
  const t=pyU,v=pyV,p=pyK,m=p*131,sc=pyS,z=medOffset(x,y,t,v,m);
  let j=floor(z/34);
  if(z<medEdge(j,t,m))j--;else if(z>=medEdge(j+1,t,m))j++;
  const phase=h2(j,m,9728),n=floor(t/27+phase),limit=ucPieceLimit(j,m),gone=i=>ucPiece(o,i,j,p,phase)<limit;
  if(gone(n))return 1;
  // How many pieces lie between this one and a cut end on each side.
  const less=gone(n-1)?0:gone(n-2)?1:9,more=gone(n+1)?0:gone(n+2)?1:9;
  if(!less&&!more)return 1;
  ucTube=h2(j,m+1,100);
  const thin=ucTube>=0.35&&ucTube<0.75,L=medEdge(j,t,m),R=medEdge(j+1,t,m),half=(R-L)*sc/2,b=(z-(L+R)/2)*sc,
    lo=(n-less-phase)*27,hi1=(n+1+more-phase)*27,e0=less<9?t-lo:1e3,e1=more<9?hi1-t:1e3,end=mn(e0,e1);
  let wide=abs(b);
  if(end<54){
    const s=h2(j,n+(e0<e1?-less:more+1),9753),f=mn(1-0.52*sstep(50,3,e0),1-0.52*sstep(50,3,e1));
    wide/=f;
    if(wide>half)return 1;
    // The end itself is half an ellipse.
    const w=half-(thin?4.9:0.4),l=(0.62+0.5*s)*w,room=0.6*l+(thin?5.4:3.4);
    if(less<9)ucLo=lo+room;
    if(more<9)ucHi=hi1-room;
    if(end<l){
      const c=hyp(1-end/l,wide/w);
      if(c>1)return 1;
      ucTipIn=(1-c)*w;ucTipA=end;ucTipB=b;ucTipL=s>0.3&&!thin?0.4*l:0
    }
  }
  // Scar reaches the wall of a thin vessel where its neighbor is gone.
  if(half-wide<(thin?4.9:0.4)){
    if(end<40)return 1;
    if(thin){
      const i=b<0?j-1:j+1,h=h2(i,m,9728);
      if(ucPiece(o,floor(t/27+h),i,p,h)<ucPieceLimit(i,m))return 1
    }
  }
  if(only)return 0;
  ucSX=x;ucSY=y;
  if(wide!==abs(b)){
    const to=z+(wide-abs(b))*(b<0?-1:1)/sc;
    for(let l=0,at=z,w=v;l<3;l++){w+=to-at;ucPyramidAt(kid,p,t,w);at=medOffset(ucSX,ucSY,t,w,m)}
  }
  return 0
}
// The place in the normal kidney that supplies a point beyond the wall.
function ucKidneyNative(o,x,y){ucKidneyBend(o,x,y);ucNX=x+ucBentX;ucNY=y+ucBentY}
// Clearance of a point of the scar from the parenchyma: 99 where the tubule is
// gone, -99 where one survives and 0 outside the parenchyma.
function ucKidneyClear(o,u,v){
  const x=1000*ucX(o,u,v),y=1000*ucY(o,u,v);
  ucKidneyNative(o,x,y);
  return renalOwn(o.kid,ucNX,ucNY)?ucKidneyLost(o,x,y,true)<1?-99:99:0
}
// Nuclei between surviving tubules run beside them.
function ucKidneyRun(o,u,v){
  if(!ucKidneyClear(o,u,v))return false;
  const a=ucX(o,u,v)-o.kid.sx,b=ucY(o,u,v)-o.kid.sy,l=hyp(a,b);
  ucRunC=(a*o.ux+b*o.uy)/l;ucRunS=(a*o.uy-b*o.ux)*o.side/l;
  return true
}
// Distance of a point of the sinus from the wall, in µm.
function ucSinusWall(kid,x,y){
  const X=x/1000,Y=y/1000;
  return pelvicRoom(sdf(kid.pel,X,Y),Y-kid.sy>7?sdf(kid.ureter.sh,X,Y):4)
}
function ucKidneyReact(x,y,px,o,near){
  const kid=o.kid,d=sdf(kid.sh,x/1000,y/1000);
  if(near>290){ucKidneyBend(o,x,y);return kid.fn(x+ucBentX,y+ucBentY,px,d,kid)}
  const lost=px<24?ucKidneyLost(o,x,y):kjQ(kid,x,y)>0?sstep(225,30,near):1-c01((near-22)/215)**0.714;
  if(lost<1){
    const depth=ucTipIn,a=ucTipA,b=ucTipB,l=ucTipL,ty=ucTube;
    if(px<24){medLo=ucLo;medHi=ucHi;kid.fn(ucSX,ucSY,px,d,kid);medLo=-1e9;medHi=1e9}
    else kid.fn(x,y,px,d,kid);
    if(px<24&&depth<1e3){
      // The wall continues round the tip, which often holds a nucleus.
      const wall=ty<0.35?9:ty<0.6?2.4:ty<0.75?1.8:8.7,w=aa(wall-depth,px+0.7)*det(px,3,12),
        n=l?nucl(a-l,b,2.1,2.8,1,0,px,1.8,0.4)*det(px,1.75,5):0;
      if(ductStain&&ty<0.35)oMarker=mix(oMarker,mx(oMarker,renalTubuleDAB(x,y,px,false,true,1,n,0.7)),w*sstep(0.3,0.12,oH));
      oE=mix(oE,ty<0.35?0.45:ty<0.75?0.43:0.83,w);oH=mix(oH,mx(oH,0.07+n),w);oR*=1-w
    }
    if(!lost)return
  }
  const E=oE,H=oH,R=oR,l=gLab;
  oE=oH=oR=0;oMarker*=1-lost;
  ucFrame(o,x,y);
  ucTight=true;
  ucStroma(o,ucU,ucV,px,near,1e3);
  ucTight=false;
  gOrg='Kidney';
  if(lost<1){oE=mix(E,oE,lost);oH=mix(H,oH,lost);oR=mix(R,oR,lost);if(lost<0.5)gLab=l}
}
function ucPelvis(x,y,px,d,o){
  const kid=o.kid,X=x/1000,Y=y/1000,dp=sdf(kid.pel,X,Y),g=1000*dp;
  if(g>8000)return false;
  ucFrame(o,x,y);
  const u=ucU,v=ucV,t=1000*sarc(kid.pel,X,Y),q=mn(t-ucPelvisA,ucPelvisB-t);
  gOrg='Kidney';
  // Whole normal cells mark both ends: one row on the papilla, several on
  // the wall of the pelvis.
  if(q<0&&g>=0&&g<44)return false;
  if(q<420&&g>=0&&g<44&&(t<48000?(floor(t/9)+0.5)*9<ucPelvisA+330:ucNormalCell(t,g/0.68,s=>ucPelvisB-s-330)))return false;
  if(g>=44&&t>ucPelvisB+900&&u>5300)return false;
  const calyx=t<48600&&(u< -4600||g>0),e=ucPaint(o,u,v,px,g,q,calyx&&(g<400||u< -5200)?'Urothelial carcinoma in situ':'');
  if(e!==e)return q<0&&g<0?false:undefined;
  if(e>0)return;
  ucPapillaDucts(o,u,v,g);
  if(ucTip){
    // The tissue between the involved ducts is crowded but does not react.
    if(ucDuctD>0){gLab='Medullary interstitium';oE=0.44;oH=0.035;return}
    renalMedulla(x,y,px,kid,true,0,ucShift);
    if(gLab==='Renal medulla')gLab='Renal papilla';
    return
  }
  const plain=calyx&&u< -4300,w=ucSinusWall(kid,x,y),scar=ucTakes(o,u,v,px,e,g,q);
  if(w> -40){
    // The kidney and the fat of its sinus bend together. Each tubule and each
    // fat cell belongs to one side of the border between them.
    ucKidneyNative(o,x,y);
    const a=ucNX,b=ucNY;
    if(px<40?renalOwn(kid,a,b):renalInner(kid,a,b)>0)return ucKidneyReact(x,y,px,o,-e);
    if(w>0){
      kid.fn(a,b,px,sdf(kid.sh,a/1000,b/1000),kid);
      gOrg='Kidney';
      if(!plain)ucReact(o,u,v,px,e,g,sinusGap(kid,a,b,ucSinusWall(kid,a,b)));
      return
    }
  }
  if(scar===1&&!plain)gLab='';
  else if(g<66)pelvicWall(x,y,px,kid,mx(dp,0.0447),4,calyx);
  else if(kid.fn(x,y,px,sdf(kid.sh,X,Y),kid)===false)return false;
  gOrg='Kidney';
  if(!plain)ucReact(o,u,v,px,e,g,w)
}
function addPelvisUC(kid){
  const o=NEW({name:'Kidney',path:'uc-pelvis',ext:0,kid,fn:ucPelvis,sex:1,
    ox:73200,oy:746580,ux:-0.3677,uy:0.92994,side:1,uc:2,bed:u=>50*sstep(-4900,-4100,u),fronds:null,nests:null,grow:ucPelvisGrow,
    depth:(u,v)=>1000*sdf(kid.pel,ucX(o,u,v),ucY(o,u,v)),
    edge:(u,v)=>{const t=1000*sarc(kid.pel,ucX(o,u,v),ucY(o,u,v));return mn(t-ucPelvisA,ucPelvisB-t)},
    base:(u,v)=>{
      if(u> -5000)return 43.5;
      const a=ucX(o,u,v)-kid.sx,b=ucY(o,u,v)-kid.sy,p=a*kid.pc[0]+b*kid.ps[0],q=b*kid.pc[0]-a*kid.ps[0];
      return mix(14,43.5,sstep(0.024,0.09,papillaDepth(p,q)))
    },
    also:ucPapillaDucts,
    native:(x,y)=>ucKidneyNative(o,x,y),
    outside(x,y){const w=ucSinusWall(kid,x,y);return w>0?sinusGap(kid,x,y,w):w},
    keeps:()=>sinusKeeps(kid)>0,
    lost:(u,v)=>ucKidneyClear(o,u,v),
    run:(u,v)=>ucKidneyRun(o,u,v),
    reach:(u,v,g,q)=>(g<380?150+ucBase(g):g<900?46+95*vnoise(u/310,v/270,9725):118)*sstep(60,700,q),
    lining:(u,v,g)=>{
      const near=o.edge(u,v),flat=74+34*vnoise(u/230,v/210,9726)+18*(vnoise(u/57,v/49,9727)-0.5),
        thick=mix(flat,ucThick(u,v,sstep(0.45,0.9,-g/6000)),sstep(-4700,-3900,u-0.6*mx(0,-g-250)));
      return u< -5000?mix(14,flat,sstep(330,520,near)):mix(43.5,thick,ucFull(near,g))
    },
    sh:mkShape([62.4,742.5,66.5,738,74.6,737.2,78.5,737,82.8,737.6,83.8,744,81.4,751,80,753.4,75,756.5,67.2,755,63.4,750],0.6,0.2)});
  ORG.splice(ORG.indexOf(kid),0,o)
}
