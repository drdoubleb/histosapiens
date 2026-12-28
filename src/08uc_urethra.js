// Carcinoma of the prostatic urethra. It grows from the front wall and pushes
// that wall ahead of it. The lamina propria is thin here, and the glands of
// the prostate begin just behind it, so the nests soon lie between them.
// Half the length of the base, and of the stretch where the wall gives way.
const ucProHalf=4300,ucProSpan=5900;
function ucProWide(u){return 1500*sstep(-5800,-1500,u)*sstep(5900,1400,u)}
// In the frame of the tumor, every 250 µm: the front wall in its new place
// (near), the back wall (far), the front wall in its old place (old), and the
// breadth of tissue behind it that can yield (room), as far as the capsule of
// the prostate or the neck of the bladder.
function ucProLumen(o){
  const a=new Float64Array(97),b=new Float64Array(97),c=new Float64Array(97),r=new Float64Array(97),sh=o.wall.sh;
  for(let i=0;i<97;i++){
    const u=(i-48)*250,edge=(lo,hi0,d)=>{
      for(let k=0;k<24;k++){const v=(lo+hi0)/2;if(1000*sdf(sh,ucX(o,u,v),ucY(o,u,v))<d)lo=v;else hi0=v}
      return lo};
    a[i]=edge(-700,3800,ucProWide(u));b[i]=edge(-700,-2600,0);c[i]=edge(-700,1500,0);
    let v=c[i]+260;
    while(v<9500&&ucProYields(o,ucX(o,u,v),ucY(o,u,v)))v+=20;
    r[i]=mx(300,v-c[i]-260)
  }
  o.near=a;o.far=b;o.old=c;o.room=r;
  // Where the tumor's ends fall on the old outline of the lumen.
  for(const s of [-1,1]){
    const u=s*ucProHalf,v=ucAlong(c,u);
    o[s<0?'s0':'s1']=1000*sarc(sh,ucX(o,u,v),ucY(o,u,v))
  }
  o.acini=ucProAcini(o)
}
function ucProYields(o,X,Y){return sdf(o.gland.sh,X,Y)< -0.15&&sdf(o.neck,X,Y)>6.05}
function ucProDepth(o,u,v){
  const g=v-ucAlong(o.near,u);
  return g<0?g:1000*sdf(o.wall.sh,ucX(o,u,v),ucY(o,u,v))-ucProWide(u)
}
function ucProFront(u){return 330+2950*exp(-(((u+150)/2750)**4))*(0.84+0.32*vnoise(u/640,1,9732))}
function ucProShare(o,u,v){return ucProDepth(o,u,v)/ucProFront(u+0.7*ucDrift(v,9734))}
// The acini in front of the urethra. Each moves as a whole, by less the
// farther it lies from the wall, and is flattened as the tissue closes up.
// Those in the path of the tumor are lost or survive in one piece. A grid of
// 300 µm squares lists the ones near each place.
function ucProAcini(o){
  const pr=o.gland,grid=[];
  prDucts(pr);
  for(let j=2050;j<2100;j++)for(let i= -120;i< -80;i++){
    const h=hi(i,j,351),x=(i+0.5+((h&65535)/65536-0.5)*0.85)*430,y=(j+0.5+((h>>>16)/65536-0.5)*0.85)*430;
    ucFrame(o,x,y);
    const u=ucU,v=ucV,old=ucAlong(o.old,u);
    if(abs(u)>ucProSpan+400||v<old||sdf(pr.sh,x/1000,y/1000)>0.2||prTaken(pr,i,j))continue;
    const room=ucAlong(o.room,u),t=1-c01((v-old-260)/room),W=ucProWide(u),V=v+W*t**1.6,
      a={i,j,inr:cellInr(i,j,430,0.85,351),u,v:V,x:1000*ucX(o,u,V),y:1000*ucY(o,u,V),flat:1-1.2*1.6*W/room*t**0.6,out:null},
      q=ucProShare(o,u,V);
    if(q<1.1&&abs(u)<ucProHalf&&h2(i,j,9730)>0.8*sstep(0.22,0.9,q))continue;
    const r=a.inr+110;
    for(let k=floor((V-r)/300);k<=floor((V+r)/300);k++)for(let l=floor((u-r)/300);l<=floor((u+r)/300);l++)
      (grid[l+32+64*k]||(grid[l+32+64*k]=[])).push(a)
  }
  return grid
}
// Distance of a point from the nearest surviving acinus in µm, negative within
// the outline round the tips of its folds. ucAcinus is that acinus.
let ucAcinus=null;
function ucProSpare(o,u,v){
  const near=v<0?null:o.acini[floor(u/300)+32+64*floor(v/300)];
  let best=1e3;
  ucAcinus=null;
  if(near)for(const a of near){
    const p=u-a.u,q=v-a.v,r=hyp(p,q);
    if(r-a.inr>best)continue;
    if(!a.out)a.out=ucProOutline(o,a);
    const t=(atan2(q,p)/TAU+1)*24,k=floor(t),d=r-mix(a.out[k%24],a.out[(k+1)%24],t-k);
    if(d<best){best=d;ucAcinus=a}
  }
  return best
}
function ucProFlat(o,a){prFlat=a.flat;prFlatC=o.uy*o.side;prFlatS=-o.ux*o.side}
// Radii of that outline at 24 angles in the frame of the tumor.
function ucProOutline(o,a){
  const out=new Float32Array(24),t0=atan2(o.uy,o.ux);
  ucProFlat(o,a);
  for(let k=0;k<24;k++)for(let l=-4;l<=4;l++)
    out[k]=mx(out[k],prRadius(a.i,a.j,a.inr,t0+o.side*(k/24*TAU+l*0.0873)));
  prFlat=1;
  return out
}
function ucProGrow(o){
  const top=u=>(ucAlong(o.near,u)-ucAlong(o.far,u)-300)*sqrt(mx(0,1-(abs(u)/5500)**3)),
    fronds=ucBranches(315,-5600,5600,-2600,2000,9733,(u,v,a,b)=>{
      const t=ucAlong(o.near,u)-v,low=t<450;
      if(t<135||t>top(u)-125||abs(u)>3650+0.8*mx(0,t-600))return null;
      return {u,v,rank:low?0:1000+hyp(u*0.7,t+1200),kin:t>1000?(u< -2100?1:u<150?2:u<2300?3:4):0,
        r:low?24+33*a:8+17*a*a+(b>0.85?21:0),root:{u:u*0.97,v:v+t+70,r:40+35*b},alone:!low&&a<0.15}
    }),
    nests=ucBranches(262,-4200,4200,0,6400,9735,(u,v,a,b)=>{
      const g=ucProDepth(o,u,v),q=ucProShare(o,u,v),r=mix(112,43,sstep(0.05,0.95,q))*(0.5+0.8*a);
      if(g<110||q>0.98||abs(u)>3850||b>0.95-0.3*sstep(0.35,1,q)||ucProSpare(o,u,v)<0.7*r+12)return null;
      return {u,v,rank:g+480*(vnoise(u/560,v/490,9736)-0.5),r,
        alone:b<0.5*sstep(0.2,0.8,q),neck:mix(54,18,sstep(0.05,0.8,q)),root:g<370&&a>0.3?{u,v:v-g+38,r:56}:null}
    }),
    cords=ucBranches(118,-4200,4200,0,6600,9737,(u,v,a,b)=>{
      const g=ucProDepth(o,u,v),q=ucProShare(o,u,v);
      if(g<175||q>1.07||abs(u)>3900||b>0.16+0.42*sstep(0.35,0.95,q)*vnoise(u/450,v/420,9738)||ucProSpare(o,u,v)<22)return null;
      return {u,v,rank:g+420*(vnoise(u/300,v/260,9739)-0.5),r:7+24*a*a,neck:6+8*b,alone:a>0.62}
    });
  o.fronds=sccNestGrid(fronds,-5900,5900,2300,14,-2700,250);
  o.nests=sccNestGrid(nests.concat(cords),-4600,4600,7000,9,0,300)
}
// Clearance of a point of the scar from the acini, or -99 beyond the scar.
function ucProClear(o,u,v){
  const s=ucProSpare(o,u,v);
  return s<60?s||-1:ucWithin(o,u,v,-ucRoom(o,u,v))?99:-99
}
// The front wall and the prostate behind it, g from the lumen. The mucosa
// moves as a whole. The stroma stays, and the acini move through it.
function ucProWall(x,y,px,o,u,v,g){
  const W=ucProWide(u);
  gOrg='Prostatic urethra';
  if(g<64){
    sdfD(o.wall.sh,x/1000,y/1000,(g+W)/1000);
    o.wall.fn(x-W*sgX,y-W*sgY,px,g/1000,o.wall);return
  }
  if(g<260&&W>0){prostaticLamina(x,y,px,g-260,1,o.past);return}
  if(g<430&&!W&&o.wall.fn(x,y,px,g/1000,o.wall)!==false)return;
  gOrg='Prostate';gLab='Fibromuscular stroma';
  if(g<400){prostateStroma(x,y,px);return}
  if(px>120){oE+=PRE;oH+=PRH;return}
  const wl=detL(px,30,120);
  if(ucProSpare(o,u,v)<90){
    const a=ucAcinus,dx=x-a.x,dy=y-a.y;
    ucProFlat(o,a);
    prAcinus(o.kept,x,y,px,a.i,a.j,a.inr,dx,dy,hyp(dx,dy),wl);
    prFlat=1;
    return
  }
  const E=oE,H=oH;prostateStroma(x,y,px);
  if(wl<1){oE=E+mix(PRE,oE-E,wl);oH=H+mix(PRH,oH-H,wl)}
}
function ucProstate(x,y,px,d,o){
  if(!o.near)ucProLumen(o);
  ucFrame(o,x,y);
  const u=ucU,v=ucV;
  // The back wall keeps its place.
  if(abs(u)>ucProSpan||v<ucAlong(o.far,u)+250)return false;
  const g=ucProDepth(o,u,v),q=ucProHalf-abs(u);
  if(g>300&&!ucProYields(o,x/1000,y/1000))return false;
  gOrg='Prostatic urethra';
  if(g<4400&&(q>=0||g<0)){
    let own=true;
    if(g>=0&&g<64&&q<420){
      const W=ucProWide(u),X=x/1000,Y=y/1000;
      sdfD(o.wall.sh,X,Y,(g+W)/1000);
      own=!ucNormalCell(1000*sarc(o.wall.sh,X-W*sgX/1000,Y-W*sgY/1000),g,s=>mn(s-o.s0,o.s1-s)-330)
    }
    if(own){
      const e=ucPaint(o,u,v,px,g,q);
      if(e>0&&g>260)gOrg='Prostate';
      if(!(e<=0))return;
      const near=g>300?ucProSpare(o,u,v):1e3;
      if(ucTakes(o,u,v,px,e,g,q)===1&&near>0){gOrg=g>260?'Prostate':'Prostatic urethra';gLab=''}
      else ucProWall(x,y,px,o,u,v,g);
      if(gLab==='Glandular epithelium'||gLab==='Gland lumen'||gLab==='Corpus amylaceum')return;
      if(near<60)ucHug=mx(0,near);
      ucReact(o,u,v,px,e,g,-near);
      ucHug=1e3;
      return
    }
  }
  if(g<0){gLab='Lumen';return}
  ucProWall(x,y,px,o,u,v,g)
}
// Carcinoma in situ of the prostatic urethra. It turns into one duct and
// runs down it, within the duct's own outline, to a sharp border with the
// normal epithelium. The stroma around it is unchanged.
const ucProA=117050,ucProB=120850;
// Beyond the fork it reaches farther into the upper branch than the lower.
function ucProEnd(y){return -37760+290*sstep(896530,896390,y)}
let ucPrG=0,ucPrBase=0,ucPrT=0,ucPrQ=0,ucPrDuct=false;
// Depth from the lumen, depth of the basement membrane, thickness of the
// tumor and distance from its nearest end. This follows prostaticDuct().
function ucProPlace(o,x,y){
  const X=x/1000,Y=y/1000,b=o.tree,u=1000*sdf(o.wall.sh,X,Y),
    f=X<b.x0+0.3||X>-37.2?9:ductDistance(b,X,Y);
  ucPrDuct=false;ucPrG=u;ucPrBase=64;
  if(abs(f)<=0.27){
    let g=1000*f,delta=u-g,uro=0;
    if(abs(X-b.x)<0.66&&abs(Y-b.y)<0.66){
      if(delta>= -160){
        g=sMin(g,u,160);
        if(g>0)g/=sqrt(0.5+0.5*c01(abs(delta)/160)**2);
        uro=sstep(410,120,delta)
      }else{g=u;delta=-1e3;uro=1}
    }
    ucPrDuct=delta>0;ucPrG=g;ucPrBase=24+40*uro
  }
  ucPrT=82+42*vnoise(x/210,y/190,9741)+16*(vnoise(x/53,y/57,9742)-0.5);
  if(ucPrDuct){ucPrQ=ucProEnd(y)-x;ucPrT=mix(24,ucPrT,sstep(-20,330,ucPrQ+70*(vnoise(y/47,2,9744)-0.5)))}
  else{const t=1000*sarc(o.wall.sh,X,Y);ucPrQ=mn(t-ucProA,ucProB-t);ucPrT=mix(64,ucPrT,sstep(0,420,ucPrQ))}
  return ucPrBase-ucPrG
}
function ucProRoom(o,x,y){
  const m=ucProPlace(o,x,y);
  return mn(mn(m,ucPrT-m),0.9*(ucPrQ-(ucPrDuct?7:ucPrG<16?15:9)))
}
// The normal cells of the duct are kept whole. A point belongs to the cell
// with the nearest center.
function ucProNormal(o,x,y){
  const b=o.tree;prDuctNuclei(x,y,1,b);
  let best=1e9,at=0;
  for(const c of b.rows[(floor((y/1000-b.y0)/b.step)*b.cols+floor((x/1000-b.x0)/b.step))&63].cells){
    const q=hyp(x-c.x,y-c.y);if(q<best){best=q;at=c.x}
  }
  return (best<14?at:x)>ucProEnd(y)
}
function ucProstatic(x,y,px,d,o){
  if(!o.tree){
    o.tree=prDucts(o.gland).grid[floor(-41.75*4)+floor((897.13-880)*4)*300][0]
  }
  if(1000*sdf(o.wall.sh,x/1000,y/1000)< -260)return false;
  const m=ucProPlace(o,x,y),g=ucPrG,q=ucPrQ,T=ucPrT,duct=ucPrDuct,base=ucPrBase;
  if(q< -14||m< -400)return false;
  gOrg=duct?'Prostatic duct':'Prostatic urethra';
  if(m>=T){
    if(q<0)return false;
    // Dead cells collect in the middle of the duct and crumble at the ends.
    const w=mn(x+41010,-38140-x)+110*(vnoise(x/47,y/41,9743)-0.5)+34*(vnoise(x/13,y/12,9745)-0.5);
    if(duct&&w>0&&m-T>7*vnoise(x/64,y/57,9746)-2+34*sstep(130,0,w)){
      geographicNecrosis(x,y,px,T-m,'Urothelial carcinoma in situ · necrotic debris');
      return
    }
    const X=x/1000,Y=y/1000,b=o.tree;
    gLab='Lumen';
    oE+=0.04*(duct&&mx(abs(X-b.x),abs(Y-b.y))>=0.66?1:sstep(0,260,1000*sdf(o.wall.sh,X,Y)));
    return
  }
  if(m>0&&(q>14||!(duct?ucProNormal(o,x,y):ucNormalCell(1000*sarc(o.wall.sh,x/1000,y/1000),g,s=>mn(s-ucProA,ucProB-s))))){
    const e=ucScallop(x,y,mn(m,T-m),0.25);
    ucCells(o,x,y,px,mx(0.5,mn(e,q-10)),ucProRoom,'Urothelial carcinoma in situ'+(duct&&base<50?' · prostatic duct':''),0);
    return
  }
  if(m>0||duct||g>430)return false;
  // Engorged vessels and lymphocytes lie under the surface.
  if(o.wall.fn(x,y,px,g/1000,o.wall)===false)return false;
  gOrg='Prostatic urethra';
  const t=1000*sarc(o.wall.sh,x/1000,y/1000);
  if(px<CELL_PX){cellEdge=true;sdfD(o.wall.sh,x/1000,y/1000,sdf(o.wall.sh,x/1000,y/1000))}
  ucInflamed(t,g,px,k=>0.8*sstep(-14,500,mn(k-ucProA,ucProB-k)),(k,z)=>ucProPlace(o,x+0.5*(k-t)+0.87*(z-g),y-0.87*(k-t)+0.5*(z-g)),px<CELL_PX?sgX:0,sgY)
}
function addProstaticUC(wall,gland,neck){
  const o=NEW({name:'Prostatic urethra',path:'uc-urethra',ext:0,wall,gland,neck,kept:{sh:gland.sh,cuff:true,rows:null},fn:ucProstate,sex:1,
    near:null,far:null,old:null,room:null,acini:null,s0:0,s1:0,
    ox:-40280,oy:891000,ux:-0.4544,uy:0.8908,side:-1,uc:3,bed:u=>34+150*vnoise(u/160,7,9747),fronds:null,nests:null,grow:ucProGrow,
    depth:(u,v)=>ucProDepth(o,u,v),
    edge:u=>ucProHalf-abs(u),
    base:()=>64,also:null,spared:(u,v)=>ucProSpare(o,u,v)-13,
    lost:(u,v)=>ucProClear(o,u,v),
    past:(x,y)=>ucProDepth(o,((x-o.ox)*o.ux+(y-o.oy)*o.uy),((x-o.ox)*o.uy-(y-o.oy)*o.ux)*o.side),
    reach:(u,v,g,q)=>(g<260?140+ucBase(g):50+82*vnoise(u/270,v/240,9740))*sstep(60,650,q),
    lining:(u,v,g)=>mix(64,ucThick(u,v,sstep(0.5,0.95,-g/2500)),ucFull(ucProHalf-abs(u),g)),
    sh:mkShape([-36.2,886.3,-41.7,897.1,-51.1,892.3,-45.6,881.5],0.6,0.2)});
  ORG.splice(ORG.indexOf(wall),0,o)
}
function addProstaticCIS(wall,gland){
  const o=NEW({name:'Prostatic urethra',path:'uc-urethra',ext:0,uc:5,wall,gland,tree:null,fn:ucProstatic,sex:1,
    sh:mkShape([-43.6,899.3,-42.2,894.6,-40.6,894.8,-40.8,896.5,-39,896,-37.4,895,-36.6,895.6,-36.6,897.6,-38.4,897.6,-40.6,898.1,-41.8,897.9,-42.6,899.6],0.6,0.2)});
  ORG.splice(ORG.indexOf(wall),0,o)
}
