// ===== the front of the abdomen: rectus abdominis in its sheath =====
// The sagittal section passes just beside the midline here, through one rectus and not through the linea alba. The muscle runs from the xiphoid process
// to the pubis. In front of it the sheath is complete. Behind it the sheath ends at the arcuate line, and from there down only the transversalis fascia
// parts the muscle from the fat under the peritoneum. Two tendinous intersections cross it, both fused with the front of the sheath.
// All positions follow from two surfaces: the deep edge of the subcutis and the edge of the abdominal cavity (abwCav).
const ABW0=478,ABW1=886,ABWN=817,ABW_ARC=782;   // mm: where this wall begins and ends (a table entry every half millimetre), and the arcuate line
// Where the fibers end in collagen: the middle (mm), half the height of the band in front and behind (um), and how deep it reaches.
// The first is the attachment beside the xiphoid, the last the tendon to the pubis.
const ABWB=[[486,1500,1200,1],[612,1900,650,1],[728,2300,500,0.8],[868,13500,8200,1]];
const ABWK=[1000,1100,1215,1330,1440],ABWM=[60,70,98,86,60];   // for the muscle between two bands: the first of its fibers, and how many lie side by side
let abwCav=null,abwA=null,abwP=null;        // the cavity, and the tables: x (um) of the front and the back of the muscle
let abwG=0;                                 // um below the deep edge of the subcutis (sagWall sets it)
// The fat is thinner over the upper abdomen and just above the pubis, where the cavity comes near the skin.
function abwThin(Y){return 1-0.57*sstep(476,520,Y)*sstep(646,548,Y)-0.5*sstep(786,836,Y)*sstep(884,850,Y)}
function abwFat(X,Y){return mix(6500,5500,sstep(870,920,Y))*abwThin(Y)*(0.8+0.4*vnoise(X/30,Y/30,541))}
function abwFront(Y){return mix(110,330,sstep(ABW0,494,Y)*sstep(ABW1,874,Y))+70*(vnoise(Y/2.7,0.5,41301)-0.5)}
// The layers behind the muscle, um from the cavity: fat under the peritoneum, where the peritoneum lies on the wall, then the transversalis fascia and
// the sheath. The epigastric vessels run in that fat below the arcuate line and dent the muscle.
function abwPre(Y){
  const lined=sstep(646,654,Y)*sstep(846,840,Y);
  return lined*(40+330*sstep(0.42,0.74,vnoise(Y/8.3,0.5,41302))+260*sstep(ABW_ARC-4,ABW_ARC+10,Y))+820*bump(Y,ABWV,4.6)
}
function abwPost(Y){return 265*sstep(508,520,Y)*sstep(ABW_ARC+1.6,ABW_ARC-1.6,Y)*(0.86+0.28*vnoise(Y/3.3,0.5,41303))}
const ABW_TF=46,ABWV=798.2;                 // the transversalis fascia, um, and the level of the epigastric vessels, mm
let abwVes=null;                            // those vessels
function abwTables(body,cav){
  const v=(name,y,r,q,w,art)=>NEW(add(name,EL(-84.72,y,r,q,0.12,1.2,true),w/1000,vessel,{w,art,xs:true}));
  abwVes=[v('Inferior epigastric artery',ABWV-0.72,0.27,0.3,150,true),v('Inferior epigastric vein',ABWV+0.62,0.27,0.46,60,false)];
  abwCav=cav;abwA=new Float64Array(ABWN);abwP=new Float64Array(ABWN);
  const root=(f,a,b)=>{for(let i=0;i<34;i++){const m=(a+b)/2;if(f(m)<0)b=m;else a=m}return (a+b)/2};
  for(let i=0;i<ABWN;i++){
    const Y=ABW0+i/2,x0=root(X=>sdf(body,X,Y),-106,-80);
    abwA[i]=1000*root(X=>2300+abwFat(X,Y)+1000*sdf(body,X,Y),x0,x0+13)+abwFront(Y);
    // Above the costal margin the cavity falls back behind the diaphragm. The muscle goes on in front of the xiphoid.
    const back=root(X=>sdf(cav,X,Y),-94,-70);
    abwP[i]=1000*mn(back,-80.35+0.14*mx(0,516-Y))-abwPre(Y)-ABW_TF-abwPost(Y)
  }
}
function abwAt(T,Y){const p=mx(0,mn(ABWN-1.001,(Y-ABW0)*2)),i=floor(p);return T[i]+(T[i+1]-T[i])*(p-i)}
// The muscle is laid out between its two surfaces: v counts across it so that a whole number of fibers fits. abwT: the share of the way from front to back.
let abwT=0,abwV=0,abwS=0,abwW=1,abwRim=0;   // also the stretch between two bands, um of v to one of the slide, and um to the nearer surface
function abwPlace(x,y){
  const a=abwAt(abwA,y/1000),b=abwAt(abwP,y/1000);
  abwLane((x-a)/(b-a),y,b-a)
}
function abwLane(t,y,thick,still=0){   // still: 1 where the fibers do not wander
  let s=0;
  while(s<ABWB.length&&y>1000*ABWB[s][0])s++;
  const v0=muscleEdge(ABWK[s]),v1=muscleEdge(ABWK[s]+ABWM[s]);
  abwT=t;abwS=s;abwW=(v1-v0)/thick;abwRim=mn(t,1-t)*thick;
  // Fibers wander within the muscle but keep to its surfaces.
  const v=v0+abwT*(v1-v0),f=1-(1-still)*sstep(0,0.14,abwT)*sstep(1,0.86,abwT);
  abwV=f?v-f*(44*(muscleBend(0,y/700,v/260,23)-0.5)+260*(muscleBend(1,y/4400,v/3300,1435)-0.5)):v
}
// The fiber at such a place: which one (abwI), um across it from its axis (abwO) and half its width (abwH), in units of v.
let abwI=0,abwO=0,abwH=27;
function abwFiber(y,v){
  const w=muscleRow(y,v,true,false),W=MSW,k=floor(w/W);let a=muscleEdge(k),b=muscleEdge(k+1);abwI=k;
  if(w<a){b=a;a=muscleEdge(k-1);abwI=k-1}else if(w>b){a=b;b=muscleEdge(k+2);abwI=k+1}
  abwO=w-(a+b)/2;abwH=(b-a)/2
}
// How far (um) the fiber i goes on beyond the nearest band, negative in the band. Each fiber ends at a level of its own, and neighbors end near one
// another. Deep to an intersection that does not reach the back, the fibers pass without a break.
let abwN=0,abwU=0;                          // which band that is, and on which side of it (-1 above)
function abwEnd(y,i){
  let e=1e9;abwN=-1;
  for(let b=0;b<ABWB.length;b++){
    const B=ABWB[b],d=y-1000*B[0];
    if(abs(d)>B[1]+3000)continue;
    const s=d<0?-1:1,w=B[3]<1?sstep(B[3]+0.04,B[3]-0.12,abwT+0.07*(h2(i,b,41306)-0.5)):1;
    if(w<=0)continue;
    const z=abs(d)-w*mx(90,mix(B[1],B[2],mn(1,abwT/B[3]))+420*(h2(i,2*b+s,41304)-0.5)+1300*(vnoise(i/9.3,2*b+s+0.5,41305)-0.5));
    if(z<e){e=z;abwN=b;abwU=s}
  }
  return e
}
// Collagen of a band. It runs on from the fibers, straight in the tendon to the pubis and weaving to and fro in an intersection.
// tip: um to the end of the fiber in this lane. No fibroblast crosses it, or the border to the next lane.
function abwBand(x,y,px,tip){
  const b=abwN;
  gOrg='Rectus abdominis';gLab=b===1||b===2?'Tendinous intersection':'Tendon';
  if(px<5&&tip>-900){cgOn=1;cgR=-tip-9;cgA=-abwU;cgB=0;if(px<CELL_PX){cgUp=(abwH+abwO)/abwW;cgLow=(abwH-abwO)/abwW}}
  fibAlong(1,0,1);
  if(b===3||b===0)fibroL(y,x,px,0.8);
  else fibroL(y,x+330*(vnoise(x/870,y/640,41307)-0.5)+80*(vnoise(x/230,y/170,41308)-0.5),px,0.68);
  fibN=cgOn=0;cgUp=cgLow=1e9
}
// A fiber narrows to a point over its last stretch (um), where the collagen reaches in beside it.
function abwTaper(i){return 95+150*h2(i,abwN,41309)}
// A few nuclei lie under its surface there. e: um from the point.
function abwTip(e,L,px){
  let h=0;
  for(let k=0;k<3;k++){
    const u=L*(0.2+0.29*k+0.16*(h2(abwI,k+4*abwN,41310)-0.5)),z=u/L,r=abwH*sqrt(z*(2-z)),m=abwH*(1-z)/(L*sqrt(z*(2-z))),l=hyp(1,m);
    h=mx(h,nucl(e-u,(h2(abwI,k,41311)<0.5?-1:1)*abwO-(r-2.8),6.6,1.45,1/l,m/l,px,1.8,0.25))}
  return h
}
function abwMuscle(x,y,px){abwPlace(x,y);abwDraw(x,y,px)}
function abwDraw(x,y,px){   // (after abwPlace)
  if(px<CELL_PX&&abwRim<20)musAsk=1/abwW;   // (the outermost fibers partly lie under the sheath)
  abwFibers(x,y,px);musAsk=0
}
function abwFibers(x,y,px){
  const Y=y/1000;
  const name=Y<ABWB[0][0]||Y>ABWB[3][0]?'Skeletal muscle':'Rectus abdominis',v=abwV;
  let near=false;
  if(px<400)for(let b=0;b<ABWB.length;b++)if(abs(y-1000*ABWB[b][0])<ABWB[b][1]+2600)near=true;
  gOrg=name;
  if(!near){muscle(-v,y,px,0,1);return}
  if(px<25)abwFiber(y,v);else{abwI=floor(v/MSW);abwO=0;abwH=27}
  const e=abwEnd(y,abwI);
  if(e<=-px){abwBand(x,y,px,e);return}
  if(e>300+px){muscle(-v,y,px,0,1);return}
  const L=abwTaper(abwI),z=mx(0.0004,mn(1,e/L)),q=sqrt(z*(2-z)),O=abwO,H=abwH,s=abwU,b=abwN,
    c=px<25?mn(aa((abwH*q-abs(O))/hyp(1,z<1?H*(1-z)/(L*q):0),px),aa(e,px)):aa(e-0.21*L,px);
  if(c<1){
    abwBand(x,y,px,e);
    const e1=oE,h1=oH,lab=gLab;
    if(c<=0)return;
    oE=oH=0;abwAlong(-v,y,px,s,e,L);
    if(px<4){abwO=O;abwH=H;abwN=b;oH+=abwTip(e,L,px)}
    if(c>0.5){gOrg=name;gLab='Skeletal muscle'}else gLab=lab;
    oE=mix(e1,oE,c);oH=mix(h1,oH,c);return
  }
  abwAlong(-v,y,px,s,e,L);
  if(px<4&&e<L){abwO=O;abwH=H;abwN=b;oH+=abwTip(e,L,px)}
}
// The muscle, without its usual nuclei where the fiber at hand narrows.
function abwAlong(v,y,px,s,e,L){
  if(s<0)musHi=y+e-L;else musLo=y-e+L;
  muscle(v,y,px,0,1);musLo=-1e9;musHi=1e9
}
// The layers behind the muscle, from the cavity cav outward. q: um from it. pre, post: how thick the fat and the sheath are. False beyond them.
function abwBack(x,y,px,cav,q,pre,post){
  if(q>=pre+mx(66,ABW_TF+post)||q>=1960)return false;
  const Y=y/1000,layer=pre>=70;
  if(q<pre+66){
    if(px>=30){if(layer&&q<pre-24){gOrg='Preperitoneal fat';fatLob(x,y,px);return true}}
    else{
      // Every fat cell belongs to the wall or to the cavity as a whole. Those under the peritoneum lie clear of the sheath and the vessels.
      fatLobuleAt(x,y);
      if(vBS<=13.5){
        if(layer&&q>14&&q<pre-14){gOrg='Preperitoneal fat';fibN=1;fatLob(x,y,px);fibN=0;return true}   // (elsewhere a septum ends at the wall)
      }else{
        fatPatch(x,y);
        const d=1000*sdf(cav,fcX/1000,fcY/1000);let mine=layer?d>46&&d<pre-22:(Y<650||Y>abwFold())&&d<0;
        if(mine&&layer&&abs(fcY/1000-ABWV)<4)for(const o of abwVes)if(1000*sdf(o.sh,fcX/1000,fcY/1000)<o.w+58)mine=false;
        if(mine){
          gOrg=layer?'Preperitoneal fat':Y<650?'Falciform ligament':'Extraperitoneal fat';
          if(px<CELL_PX)cellEdge=true;
          fatLob(x,y,px,layer?q:undefined);return true}   // (it rounds the cells beside a septum)
        fcS=0}
    }
  }
  if(q>=pre+ABW_TF+post)return false;
  // (between the fat and the peritoneum is a little loose tissue too)
  fibAlong(-1,0,1);
  if(q<pre+ABW_TF){gOrg=layer&&q<0.5*pre?'Preperitoneal fat':'Transversalis fascia';gLab='Connective tissue';fibroL(y,q,px,0.5)}
  else{gOrg='Rectus sheath';gLab='Posterior layer';fibroL(y,q,px,0.82)}
  fibN=0;return true
}
// All that lies behind the subcutis.
function abwDeep(x,y,px){
  const X=x/1000,Y=y/1000;
  // Well inside the muscle there is no need to look for the layers on either side.
  if(Y>ABW0+1&&Y<ABW1-1&&x>abwAt(abwA,Y)+400&&x<abwAt(abwP,Y)-500){abwMuscle(x,y,px);return}
  if(abwG<abwFront(Y)){
    const s=Y>ABWB[0][0]&&Y<ABWB[3][0]+8;
    gOrg=s?'Rectus sheath':'Deep fascia';gLab=s?'Anterior layer':'Dense connective tissue';
    fibAlong(1,0,1);fibroD(x,y,px,0.85,PL[1].body,-gDb*1000);fibN=0;return}
  if(X>-88&&Y>500&&abwBack(x,y,px,abwCav,1000*sdf(abwCav,X,Y),abwPre(Y),abwPost(Y)))return;
  abwMuscle(x,y,px)
}
// The level (mm) at which the peritoneum leaves the wall for the uterus or the bladder.
function abwFold(){return gSex?844.8:848.6}
// Seen from the cavity, where fat lies right behind the wall: a cell whose middle lies in the wall is left out as a whole.
function abwOut(x,y,px,q){
  if(y<505000||y>884000)return false;
  fatLobuleAt(x,y);if(vBS<=13.5)return false;
  fatPatch(x,y);
  const out=sdf(abwCav,fcX/1000,fcY/1000)>=0;fcS=0;
  if(!out)return false;
  gOrg='Transversalis fascia';gLab='Connective tissue';fibAlong(-1,0,1);fibroL(y,q,px,0.5);fibN=0;
  return true
}
