// ===== reproductive organs (both sexes), oesophagus, gallbladder, salivary gland, nerve =====
let esoK=1;   // how thick the squamous epithelium is, as a share of its full thickness (it thins towards an opening on the skin)
let sqJ=0,sqG=1;   // for a caller with an epithelium of its own measures (see lipCover): its line for the base, um below the surface (0: the usual one), and how pale its upper cells are (1: as usual, 0: not at all)
const SQH=0.204,SQE=0.045;   // once its cells are too small to draw: the haematoxylin their nuclei come to, and the eosin their pale borders take away (measured)
// Syndecan-1 in selected squamous linings of the upper digestive tract.
// Use the cell borders already drawn in H&E. The intermediate layers
// stain most strongly, with less labeling as cells mature and flatten.
function sqCD138(f,b,px,w,basal){
  if(px>=30||(gOrg!=='Esophagus'&&gOrg!=='Pharynx'&&gOrg!=='Oral cavity'))return;
  const load=sstep(0,0.33,f)*(0.93-0.5*sstep(0.75,1,f)),
    rim=line(b,0.60+0.17*speck(gX/2,gY/2),px+0.44),
    grain=0.8+0.2*vnoise(gX/28,gY/28,4961);
  oMarker=det(px,15,30)*load*grain*mix(basal?0.224:0.267,(0.091+0.909*rim)*(1-nM),w)
}
// The cells above the basal row lie on a grid (t, v), v being the depth they would have if they did not flatten toward the surface. A nucleus
// stands at the seed of its cell. Where it would cross a border of the cell, the basal row or the surface it moves off it, and draws in if there
// is still no room. sqU, sqV: how far it has moved. sqS: its size, 0 if it is left out. Found once for each cell.
const SQN=1024,sqI=new Int32Array(SQN),sqK=new Int32Array(SQN),sqD=new Int32Array(SQN),sqP=new Float64Array(SQN).fill(-1),sqB=new Float64Array(SQN),
  sqX=new Float64Array(SQN),sqY=new Float64Array(SQN),sqZ=new Float64Array(SQN),sqN=new Float64Array(78);
let sqU=0,sqV=0,sqS=1,sqA=0,sqC=0;   // (with sqJ: how much of the wave of the base is in it, and of the wave under the red margin of the lip)
function sqWave(t){return 60*sin(TAU*t/260+3*vnoise(t/700,1,391))}
// The papillae of the esophagus are tall or low, and near or far from one another. Where one leans out of the plane, the section meets its tip as an island
// inside the epithelium. Each has a slot of its own. sqE: 1 in the esophagus. ewW: the wave of the base there; ewP: its slope; ewI: the record of the slot; ewO: whether there is an island in it.
// The record: the left edge of the slot, its width, how far the papilla rises, and how many basal cells line it; the middle of the island along the lining and above
// the base, half its width and height (0: none), and its lean; then the length along the base up to each sixteenth of the slot.
const EWP=205,EWN=64,EWF=26,ewK=new Int32Array(EWN).fill(-1e9),ewR=new Float64Array(EWN*EWF);
let sqE=0,ewW=0,ewP=0,ewI=0,ewO=0;
function esoEdge(k){return (k+0.52*(h2(k,0,1991)-0.5))*EWP}
function esoSlot(k){
  const i=(k&(EWN-1))*EWF,R=ewR;
  if(ewK[i/EWF]===k)return i;
  ewK[i/EWF]=k;
  const b=esoEdge(k),w=esoEdge(k+1)-b,h=h2(k,1,1991),low=h2(k,2,1991)<0.3&&w>150;
  let a=mn(0.56*w,18+122*h),l=0;
  R[i+6]=R[i+7]=0;
  if(low){
    a=mn(a,42);R[i+6]=9+6*h2(k,3,1991);R[i+7]=R[i+6]*(1.3+1.1*h2(k,4,1991));
    R[i+4]=b+w*(0.42+0.16*h2(k,5,1991));R[i+5]=a+R[i+7]+26+50*h2(k,6,1991);R[i+8]=0.5*(h2(k,7,1991)-0.5)}
  R[i]=b;R[i+1]=w;R[i+2]=a;R[i+9]=0;
  for(let q=0;q<16;q++){const s=sin(PI*(q+0.5)/16);l+=w/16*hyp(1,3*PI*a/w*s*s*cos(PI*(q+0.5)/16));R[i+10+q]=l}
  R[i+3]=Math.round(l/6.3);
  return i
}
// In the sagittal plane the lining of the pharynx passes into that of the esophagus on its back and front walls. How far beyond that
// border a point is along the lining, and how much of the way it has gone.
function esoPast(t){return gPl?t<6.8e5?t-271900:1088660-t:1e5}
function esoShare(t){return sstep(0,1500,esoPast(t))}
// Over its last 300 um, on either wall, it thins to meet the stomach. An island would have no room there. a, b: from where to where along the lining.
function esoThins(a,b){const p=gPl?583004:340032,q=gPl?770500:401856;return b>p-310&&a<p+310||b>q-310&&a<q+310}
function esoAt(t){
  let k=floor(t/EWP);
  if(t<esoEdge(k))k--;else if(t>=esoEdge(k+1))k++;
  const i=ewI=esoSlot(k),a=PI*(t-ewR[i])/ewR[i+1],s=sin(a),q=3*PI*ewR[i+2]/ewR[i+1],e=esoShare(t);
  ewW=10+40*vnoise(t/900,5,391)-ewR[i+2]*s*s*s;ewP=-q*s*s*cos(a);
  if(e<1){ewW=mix(sqWave(t),ewW,e);ewP=mix((sqWave(t+1)-sqWave(t-1))/2,ewP,e)}
  ewO=ewR[i+6]>0&&(!gPl||esoShare(ewR[i])===1&&esoShare(ewR[i]+ewR[i+1])===1)&&!esoThins(ewR[i],ewR[i]+ewR[i+1])?1:0
}
function esoWave(t){esoAt(t);return ewW}
// The row of basal cells follows the base round every papilla. For a point q um above the base at t (after esoAt): how far it lies from it, the shortest way. Leaves the
// cell of the row in efC, how far along the row the point lies from its middle in efF, and with find where along the lining that middle is, in efT.
let efC=0,efF=0,efT=0;
function esoFoot(t,q,find){
  const R=ewR,i=ewI,p=ewP*esoK,l=sqrt(1+p*p),n=R[i+3],L=R[i+25],f=mn(15.999,mx(0,16*(t-p*q/(l*l)-R[i])/R[i+1])),k=floor(f),
    s=R[i+9+k]+(f-k)*(R[i+10+k]-R[i+9+k]);
  efC=mn(n-1,floor(s/L*n));efF=s-(efC+0.5)*L/n;
  if(find){const m=(efC+0.5)*L/n;let j=0;while(R[i+10+j]<m)j++;efT=R[i]+R[i+1]/16*(j+(m-R[i+9+j])/(R[i+10+j]-R[i+9+j]))}
  return q/l
}
// An island: a core of lamina propria with its capillary, in a row of basal cells of its own. Its border is a slanting line widened to half its breadth all round, a
// little uneven. u, v: from its middle. Returns how far a point lies outside that row.
function esoOut(u,v){const r=ewR[ewI+6];return hyp(u-ewR[ewI+8]*v,mx(0,abs(v)-ewR[ewI+7]+r))-r-8+5*(vnoise((u+ewR[ewI])/17,v/17,1993)-0.5)}
function esoIsland(t,gm,px){
  const R=ewR,i=ewI,r=R[i+6],u=t-R[i+4],v=(330+ewW+R[i+2]*sin(PI*(t-R[i])/R[i+1])**3-R[i+5])*esoK-gm,d=esoOut(u,v);
  if(d>=0)return false;
  const x=u-R[i+8]*v,y=abs(v),h=R[i+7]-r,b=hi(floor(R[i]),3,1992);
  if(d>-8){
    const c=r+4.5,Q=h+c*PI/2,q=y<h?y:h+c*atan2(y-h,abs(x)),m=Math.round(4*Q/6.2),f=((v>0?x>0?q:2*Q-q:x>0?4*Q-q:2*Q+q)/(4*Q)+(b&255)/256)*m;
    gLab='Basal layer';oE+=0.5;oH+=0.25+mix(0.8,nucl(d+3.8+0.7*(h2(floor(f)%m,b&1023,1992)-0.5),(f-floor(f)-0.5)*4*Q/m,3.3,2.1,1,0,px,2,0.3),det(px,1.5,5));
    return true}
  gLab='Lamina propria';oE+=0.4+0.12*speck(gX/5,gY/5)*secDetail;oH+=0.03;
  // The capillary runs along the core. A flat nucleus of its wall lies on one side of it and a fibroblast on the other.
  const w=det(px,1.35,5.5),k=mn(4.6,0.4*r),l=0.8*h+1,a=x+0.9*sin(v/7+(b>>>8&7)),e=hyp(a,mx(0,y-l))-k,z=b&256?1:-1;
  if(e<0){
    if(w>0.5)gLab='Papillary capillary';
    const f=mn(1,-e/0.9),j=Math.round(v/5.7);
    oE+=w*(0.12-0.42*f);oR+=0.35*(1-w);
    if(abs(j)*5.7<=l+0.4)oR+=w*1.25*redFree(a+0.9*((b>>>9+3*(j&3)&7)/3.5-1),v-5.7*j,px,mn(2.8,0.8*k),b+j*7919)}
  else if(w&&d<-9)oH+=w*(nucl(z*a-k-1.2,v-0.3*l,1.05,3.6,1,0,px,1.8,0.2)+nucl(-z*a-k-1.9,v+0.45*l,1.2,3.1,1,0,px,1.8,0.2));
  oH+=0.05*(1-w);
  return true
}
// A cell of the epithelium that would reach into the island keeps no nucleus. T, V: its middle, as in squamous.
function esoClear(T,V){
  esoAt(T);
  if(!ewO)return;
  const R=ewR,i=ewI;
  const a=(330+ewW)*esoK,v=(330+ewW+R[i+2]*sin(PI*(T-R[i])/R[i+1])**3-R[i+5])*esoK-sqDepth(V,a);
  if(esoOut(T+sqU-R[i+4],v)<3.6)sqS=0
}
function sqBase(T,t){ // the depth of the base at T, near t
  if(!(sqJ>0))return (330+(sqE?esoWave(T):sqWave(T)))*esoK;
  return sqJ+(sqA?sqA*(sqWave(T)-sqWave(t)):0)+(sqC?sqC*(lipWave(T)-lipWave(t)):0)
}
// The depth at which a cell lies, from its v. j: how deep the epithelium is there.
function sqDepth(v,j){let g=v/3.2;for(let k=0;k<5;k++){const q=1-g/j;g+=(v-g-2.2*j*(1-q*q*q)/3)/(1+2.2*q*q)}return g}
// a: half the width of the nucleus. b: half its height, before it is flattened. seed 392 for the lining. low: v of the top of the basal row at this
// cell, or 1e9 far from it. T, t: where the cell and the point that asks lie along the surface, for the slope of that row.
function sqFit(i,j,seed,a,b,low=1e9,T=0,t=0){
  const k=(i*59+j*1013+seed)&(SQN-1);
  if(sqI[k]===i&&sqK[k]===j&&sqD[k]===seed&&sqP[k]===a&&sqB[k]===low){sqU=sqX[k];sqV=sqY[k];sqS=sqZ[k];return}
  const h0=hi(i,j,seed),sx=((h0&65535)/65536-0.5)*0.85,sy=((h0>>>16)/65536-0.5)*0.85,V=(j+0.5+sy)*12.5;
  let n=0;
  for(let q=-2;q<=2;q++)for(let p=-2;p<=2;p++){
    if(!p&&!q)continue;
    const h=hi(i+p,j+q,seed),x=p+((h&65535)/65536-0.5)*0.85-sx,y=q+((h>>>16)/65536-0.5)*0.85-sy,l=hyp(x,y);
    if(l<2.6){sqN[n]=x/l;sqN[n+1]=y/l;sqN[n+2]=6.25*l;n+=3}}
  if(seed===392){
    const q=1-mn(390,sqDepth(V,390))/390;b*=sqrt(1+2.2*q*q);
    sqN[n]=0;sqN[n+1]=-1;sqN[n+2]=V;n+=3;
    if(low<1e8){const tilt=1.733*(sqBase(T+2,t)-sqBase(T-2,t))/4,l=hyp(1,tilt);sqN[n]=-tilt/l;sqN[n+1]=1/l;sqN[n+2]=(low-V)/l;n+=3}}
  let u=0,v=0,s=1;
  for(let m=0;m<=14;m++){
    let w=1e9,at=0;s=1;
    for(let q=0;q<n;q+=3){
      const x=sqN[q],y=sqN[q+1],r=hyp(a*x,b*y),d=sqN[q+2]-u*x-v*y-0.3,f=d/r;
      if(d-r<w){w=d-r;at=q}
      if(f<s)s=f}
    if(w>=0||m===14)break;
    u+=0.7*w*sqN[at];v+=0.7*w*sqN[at+1]}
  if(s<0.6)s=0;
  sqI[k]=i;sqK[k]=j;sqD[k]=seed;sqP[k]=a;sqB[k]=low;sqU=sqX[k]=u;sqV=sqY[k]=v;sqS=sqZ[k]=s
}
// The same for the cell that voro() or voroB() has just found in the lining. t: where along it the point lies. room: how far above the base.
function sqNucleus(t,room,a=3,b=2.5){
  const T=t-vDx;let low=1e9;
  if(room<26||sqE&&!(sqJ>0)&&room<70){const J=sqBase(T,t),q=9*(sqE&&!(sqJ>0)?hyp(1,ewP*esoK):1)/J;low=Math.round(64*(J*(1-q)+2.2*J*(1-q*q*q)/3))/64}   // (rounded, so that all points of a cell find the same)
  sqFit(vI,vJ,392,a,b,low,T,t)
}
function squamous(t,gm,px){ // stratified squamous epithelium, non-keratinised, down to its basal layer: false below it
  const eso=sqE&&!(sqJ>0),j=sqJ>0?sqJ:(330+(eso?esoWave(t):sqWave(t)))*esoK;
  if(gm>=j){if(gm<j+7*(eso?hyp(1,ewP*esoK):1)&&px<CELL_PX)cellEdge=true;return false}   // (no cell of the stroma is cut by the basal row)
  const f=gm/j,z=eso?esoFoot(t,j-gm,false):j-gm;
  if(z<9){
    gLab='Basal layer';oE+=0.5;oH+=0.25;
    const k=floor(t/6.2),ff=eso?efF:t-(k+0.5)*6.2,w=det(px,1.5,5);
    oH+=mix(0.8,nucl(z-4.5,ff,3.4,2.1,1,0,px,2,0.3),w);
    if(stainMode==='cd138')sqCD138(f,3.1-abs(ff),px,w,true);
    return true
  }
  const isle=eso&&ewO;
  if(isle&&esoIsland(t,gm,px))return true;
  gLab='Stratified squamous epithelium';
  const fl=1+2.2*(1-f)*(1-f),v=gm+2.2*j*(1-(1-f)*(1-f)*(1-f))/3,w=det(px,2,7);
  voroB(t,v,12.5,0.85,392);
  if(px<2.5){sqNucleus(t,j-gm);if(isle&&sqS)esoClear(t-vDx,v-vDy)}else{sqU=sqV=0;sqS=1}
  const n=sqS?nucl(vDx-sqU,(vDy-sqV)/fl,3*sqS,2.5*sqS/sqrt(fl),1,0,px,1.7,0.5):nM=0;
  oE+=mix(0.62,sqG<1?mix(0.62,0.3,sqG):0.3,sstep(0.75,0.3,f))-0.2*line(vB,0.45,px)*w-SQE*(1-w);oH+=0.08+mix(SQH,n,w);
  if(stainMode==='cd138')sqCD138(f,vB,px,w,false);
  return true;
}
function esoMuscle(t){return 70*sqrt(mn(1,mx(0,esoPast(t)/2600)))}   // the muscularis mucosae begins as a thin edge below the pharynx
function mucEso(t,gm,px,x,y,tm){
  sqE=gOrg==='Esophagus'?1:0;esoLining(t,gm,px,x,y,tm);
  sqE=0   // (the throat and the mouth share squamous, and have papillae of their own)
}
function esoLining(t,gm,px,x,y,tm){
  if(activeDisease&&!gPl&&pathOn('hsv')&&hvEsophagus(t,gm,px,x,y,tm))return;
  if(gm<0){gLab='Lumen';return}
  if(squamous(t,gm,px))return;
  const mm=sqE?esoMuscle(t):70;
  if(gm>tm-mm){gLab='Muscularis mucosae';smusCoat(t,gm,px,gm-tm+mm,tm-gm);return}
  if(gm>tm-mm-6&&px<CELL_PX)cellEdge=true;
  gLab='Lamina propria';lamina(x,y,px);
}
// In a lengthwise section the inner circular fibres are cut across.
// The cervical muscle coat is skeletal. The two kinds of bundle
// intermingle through the middle third and only smooth muscle remains
// below. The muscularis mucosae in mucEso remains smooth throughout.
function esophagealWall(x,y,px,z,t,o,g0,s){
  const inner=z<t*0.55,g=z+g0;
  // A narrow connective plane carries the intermuscular plexus.
  if(px<CELL_PX&&abs(z-t*0.55)<14)cellEdge=true;
  if(abs(z-t*0.55)<9){gLab='Connective tissue';fibro(x,y,px,0.47,1216);return}
  let striated=y<365000;
  if(y>=365000&&y<475000){
    const q=(475000-y)/110000-0.7*vnoise(s/1750,g/290,1214)-0.3*vnoise(s/590,g/140,1215);
    striated=q>0;
    if(abs(q)<0.012){gLab='Connective tissue';fibro(x,y,px,0.47,1216);return}
  }
  if(striated){
    if(inner){
      muscleX(x,y,px);
      // The peripheral nuclei and endomysium occupy only a small share
      // of a cross-cut bundle. Match the transmitted light at 0.5 µm.
      oE-=0.052*(1-det(px,0.5,5))+0.071*(1-det(px,5,23));
      oH-=0.037*(1-det(px,2,6))
    }else muscle(s,g,px,1,0);
    if(gLab!=='Perimysium')gLab=inner?'Circular skeletal muscle':'Longitudinal skeletal muscle'
  }else{
    if(inner)smusX(x,y,px);else smusCoat(s,g,px,z-t*0.55-9,t-z);
    gLab=inner?'Circular smooth muscle':'Longitudinal smooth muscle'
  }
}
// Distance along a gland at the level of the nuclear row. Follow it round
// the blind end and down the other side, keeping the cells their own width.
function uterineQ(g,dx,end,r,k){
  return (g>=end?atan2(dx,g-end)*r:(dx>0?1:-1)*(end-g+PI*r/2))+k*977.3
}
// At the internal os the loose cellular stroma blends into the more
// fibrous cervical stroma. The two epithelial types remain distinct.
// The deepest stroma is the most cellular. How far a place takes part in that (0 to 1), gm um below the surface of a lining tm thick.
function basalShare(x,y,gm,tm){return sstep(tm-1230,tm-270,gm+390*(vnoise(x/810,y/810,525)-0.5))}
function uterineStroma(x,y,px,basal,cervical){   // (basal: see basalShare)
  const w=gPl?sstep(-1,1,cervical?-arcD:arcD):1;
  gLab=cervical?'Cervical stroma':basal>0.5?'Stratum basalis':'Endometrial stroma';
  if(w===0){fibro(x,y,px,0.62,523);return}
  if(w===1){oE+=0.22;cellsN(x,y,px,8.2,0.76+0.12*basal,2.5,1.75,0.3,362);return}
  // At the internal os the fibers blend, but the cells of the one stroma thin out as those of the other come in.
  if(px<CELL_PX)cellEdge=true;
  const h=oH,e=oE;
  fibFew=1-w;fibro(x,y,px,0.62,523);fibFew=1;
  oE=mix(oE,e+0.22,w);oH-=w*FIBH*(1-det(px,2,5));cellsN(x,y,px,8.2,(0.76+0.12*basal)*w,2.5,1.75,0.3,362)
}
let endoRoom=0;   // um from the point to the nearest epithelium, once endoGland has answered false
function endoGland(t,gm,px,x,y,tm,room){
  // Around the narrow end of the cavity the glands fan out. Count them by
  // angle around the rounded tip, then measure each width at its own depth.
  // A distance along the polygon alone would give broad, folded lumens
  // where the nearest point stays on one corner for a whole sector.
  const mid=gPl?60470:40420;
  let spread=1;
  if(abs(t-mid)<3400){
    const a=x+44000,b=y-846000,u=gPl?-0.957*a-0.29*b:y-847750,v=gPl?-0.29*a+0.957*b:-x,
      r=gPl?900:1100,w=sstep(3400,2000,abs(t-mid));
    t=mix(t,mid+(u>=0?r*atan2(v,u):(v<0?-1:1)*(PI*r/2-u)),w);
    spread+=w*sstep(-320,320,u)*gm/r
  }
  const P=210,k=floor((t+170)/P),hk=h2(k,0,361),centre=(k+0.5)*P-170;
  // No truncated glands at either cornu or on either side of the internal
  // os. As in the cervix, these distances are measured along the lumen.
  const clear=gPl?centre>21580&&centre<98200:centre>1450&&centre<61300&&abs(centre-18000)>1850;
  const wave=40*(vnoise(x/850,y/850,360)-0.5),dx=(t-centre-(hk-0.5)*46)*spread+24*sin(gm/190+hk*9)+wave,
    rl=11+5*hk,end=tm-170-370*h2(k,1,361)-rl,dcap=hyp(dx,mx(0,gm-end))-rl,
    inG=clear&&dcap<gm,turn=clear&&gm<SHR&&dcap<SHR;
  if(turn)shoulder(dcap,gm,SHR,4);
  const dl=turn?shD:inG?dcap:gm;
  if(room)return dl-19;
  if(dl<0){gLab='Gland lumen';return true}
  if(dl<19){
    // Closely packed, elongated nuclei at staggered heights in the
    // proliferating glands. The surface keeps a single regular row.
    if(!inG&&!turn){
      gLab='Surface epithelium';
      if(secDetail){
        const s=dx>0?1:-1,n=k+s,hn=h2(n,0,361),to=centre+s*P,open=gPl?to>21580&&to<98200:to>1450&&to<61300&&abs(to-18000)>1850,
          a=clear?rl+SHR:0,b=open?11+5*hn+SHR:0,e=abs(dx)-a,u=abs((t-to-(hn-0.5)*46)*spread+24*sin(gm/190+hn*9)+wave)-b;
        levelCell(s>0?e:u,s>0?u:e,P+s*((hn-hk)*46-24*(sin(hn*9)-sin(hk*9)))-a-b,5.6);
        shC+=64*(s>0?k:n)}
      colCell(shC,shF,dl,19,px,mn(shW,6),0,0,0.5,0,dl);return true}
    gLab=turn?'Surface epithelium':'Endometrial gland';
    let c,f,d=dl,h;
    if(turn){c=4*(2*k+(dx>0?1:0))+shC;f=shF;d=shA;h=0.62-0.55*(shC&1)+0.28*h2(c,k,358)}
    else{const r=rl+12,l=end-SHR+PI*r/2,n=Math.round(2*l/5.3),q=(uterineQ(gm,dx,end,r,0)/l+1)*0.5*n;
      c=floor(q);f=(q-c-0.5)*5.3;h=h2(c,k,359)}
    oE+=0.46+0.08*h+0.17*line(dl,1.3,px);
    oH+=0.07+mix(0.20,nucl(d-9-5.4*h,f,4.1,1.74,1,0,px,2,0.32),det(px,1.5,5));return true}
  endoRoom=dl-19;return false
}
function mucEndo(t,gm,px,x,y,tm,sh){ // proliferative-phase endometrium
  if(gm<0){gLab='Uterine cavity';return}
  if(endoGland(t,gm,px,x,y,tm,false))return;
  if(px<CELL_PX&&(endoRoom<8||gm>tm-6))cellEdge=true;
  if(px<16){
    voro(x,y,340,0.9,363);
    if(vF<21&&px<CELL_PX)cellEdge=true;
    if(vF<15&&h2(vI,vJ,364)<0.3){
      // Test the centre of the vessel so neither a gland nor the muscle
      // coat takes a bite out of its wall.
      const X=x-vDx,Y=y-vDy,G=1000*sdf(sh,X/1000,Y/1000);
      if(G>40&&G<tm-60&&endoGland(1000*sarc(sh,X/1000,Y/1000),G,px,X,Y,tm,true)>24){
        const w=det(px,4,16),h=oH,e=oE,r=oR;
        vesselRing(x,y,px,vDx,vDy,vF,15,7,vI*5+vJ);
        oH=mix(h+0.20,oH,w);oE=mix(e+0.22,oE,w);oR=mix(r,oR,w);
        gLab='Spiral arteriole';return}}}
  uterineStroma(x,y,px,basalShare(x,y,gm,tm),false)
}
// The cumulus joins the membrana granulosa through a rounded shoulder.
function granulosaEdge(r,ox,oy,ro){
  const ca=ro-(218+44*(vn1p((atan2(oy,ox)/TAU+0.5)*6,6,391)-0.5)),cb=2170-r;
  return sMin(ca,cb,70)
}
// At both edges of the granulosa layer, judge each nucleus by its centre.
function granulosaN(dx,dy,u,v,i,j,sg,px,near){
  if(h2(i,j,383)>=0.9)return 0;
  const a=2.5*(0.85+0.3*h2(i,j,384));
  if(near){
    const x=dx-sg*u,y=dy-v,r=hyp(x,y),ro=hyp(x-1830,y-720);
    if(ro<85+a||r>2290-a||granulosaEdge(r,x-1830,y-720,ro)>-a)return 0}
  return nucl(u,v,a,a*0.88,1,0,px,1.9,0.25)
}
function graaf(x,y,px,r,dx,dy){ // antral follicle, radius 2.5 mm
  if(r>2390){gLab='Theca externa';fibro(x,y,px,0.59+0.03*det(px,0.5,5),379);return}
  if(r>2290){gLab='Theca interna';oE+=0.46+0.04*det(px,0.5,6);const n=cellsN(x,y,px,10,0.7,2.6,1.6,0.5,380);
    if(stainMode==='inhibin')oMarker=sexCordDAB(x,y,px,0.4,n);
    return}
  const ox=dx-1830,oy=dy-720,ro=hyp(ox,oy);
  if(ro<62){
    gLab='Oocyte';oE+=(0.435+0.025*det(px,0.5,6))*(1+0.12*(vnoise(x/2,y/2,381)-0.5)*det(px,0.6,3));
    oH+=nucl(ox-10,oy+7,13.5,13,1,0,px,0.62,1);
    if(px<6)oH+=1.72*aa(2.55-hyp(ox-7.5,oy+5),px)*det(px,2,6);
    return}
  if(ro<73){gLab='Zona pellucida';oE+=0.94+0.06*det(px,0.5,6);return}
  if(ro<85){ // the innermost row of the cumulus is radially arranged
    gLab='Corona radiata';oE+=0.332+0.038*det(px,0.5,6);
    const w=det(px,1.5,5);
    oH+=w?mix(0.286,ringN(atan2(oy,ox),ro,ro,79,74,3.65,2.04,px,1.85,0.32,384),w):0.286;
    if(stainMode==='inhibin')oMarker=sexCordDAB(x,y,px,0.59,w?nM:0);
    return}
  const edge=granulosaEdge(r,ox,oy,ro);
  if(edge<0){
    gLab=ro<280?'Cumulus oophorus':'Membrana granulosa';
    // From 6 µm/px the measured transmitted light of the nuclear field.
    const w=det(px,1.5,6),fine=det(px,0.5,4);
    oE+=0.27+0.03*fine;
    if(!w){oH+=0.25;if(stainMode==='inhibin')oMarker=0.45;return}
    const near=edge> -12||ro<97||r>2278,sg=x>0?1:-1;
    voro2(x,y,7.6,0.9,382);
    let h=granulosaN(dx,dy,vDx,vDy,vI,vJ,sg,px,near);
    if(vF2<3+px)h=mx(h,granulosaN(dx,dy,wDx,wDy,wI,wJ,sg,px,near));
    oH+=mix(0.25,h*(0.78+0.22*fine),w);
    if(stainMode==='inhibin')oMarker=mix(0.45,sexCordDAB(x,y,px,0.64,c01(h)),w);
    return}
  gLab='Antrum (follicular fluid)';oE+=0.13+0.06*vnoise(x/70,y/70,383);
}
// Smaller, darker theca lutein cells cluster at the periphery and along
// the vessels entering the folds. Keep distances to the nearest interface
// for whole nuclei and capillaries, and the offset along each septum.
let luteClear=0,luteOff=0;
function luteRegion(x,y,r,angle,rim){
  const inner=r-(720+100*sin(2*angle)+82*sin(5*angle+0.25)+244*(vnoise(x/235,y/235,384)-0.5));
  if(inner<0)return 'Central coagulum';
  const turn=angle/TAU+0.5,t=turn*11+0.22*sin(3*angle)+0.28*sin(2*angle+1)+0.33*(vnoise(x/510,y/510,386)-0.5),k=floor(t);
  const depth=365+1410*h2((k+11)%11,0,387);
  luteOff=(t-k-0.5)*TAU*r/11;
  const branch=hyp(luteOff,mx(0,rim-depth)),gap=branch-(29+55*sstep(1300,0,rim));
  if(gap<0)return branch<10?'Septal vessel':'Vascular septum';
  const layer=sMin(gap,rim,175)-(210*vnoise(x/240,y/220,394)-40+58*sstep(300,0,gap))*sstep(1470,620,rim);
  luteClear=mn(mn(rim,inner),mn(gap,abs(layer)));
  return layer<0?'Theca lutein cells':'Granulosa lutein cells'
}
function luteum(x,y,px,r,angle,rim,dx,dy,sg){
  const region=gLab=luteRegion(x,y,r,angle,rim);
  if(region==='Central coagulum'){
    fibro(x,y,px,0.34,385);const w=det(px,2,7),blood=0.27+0.92*vnoise(x/170,y/170,385);
    oR+=blood*(w?mix(0.295,(0.92+0.24*det(px,0.5,2))*rbcM(x,y,px,1385,0.78),w):0.295);return}
  if(region==='Vascular septum'){fibroL(r,luteOff,px,0.46+0.02*det(px,0.5,5));return}
  if(region==='Septal vessel'){
    const w=det(px,2,6);oE+=0.12;
    oR+=w?mix(0.22,1.36*rbcOn(r,luteOff,px,luteOff,0,-1,6.4,388,0.92),w):0.22;
    return}
  const theca=region==='Theca lutein cells',size=theca?14.5:24,w=det(px,1.6,8);
  const E=(theca?0.645:0.515)+0.042*(vnoise(x/124,y/124,1384)-0.5),H=theca?0.173:0.087;
  if(!w){oE+=E;oH+=H;if(stainMode==='inhibin')oMarker=theca?0.49:0.68;return}
  unitBorder(x,y,size,0.72,389);
  const i=vI,j=vJ,u=vDx,v=vDy,b=vB,f=vF;
  let cap=!theca&&f<7.4&&h2(i,j,391)<0.22&&cellInr(i,j,size,0.72,389)>7.4,show=true;
  if(f<8&&luteClear<48){
    const cx=dx-sg*u,cy=dy-v,a=atan2(cy,cx),d=hyp(cx,cy),z=2650+185.5*sin(7*a)-d;
    show=z>5&&luteRegion(x-u,y-v,d,a,z)===region&&luteClear>5;
    cap=cap&&show&&luteClear>13}
  // Cross sections of capillaries, with room for a red cell and a flattened endothelial nucleus.
  if(cap){
    const a=TAU*h2(i,j,392),c=cos(a),s=sin(a),p=u*c+v*s,q=v*c-u*s;
    const d=hyp(p,q*1.18),R=6.1+1.3*h2(i,j,393);
    if(d<R){
      gLab='Capillary';
      if(d<R-1.7){
        oE+=mix(E,0.09,w);oH+=H*(1-w);
        if(h2(i,j,394)<0.83)oR+=1.38*w*redFree(u,v,px,3.38,hi(i,j,395))}
      else{
        oE+=mix(E,0.55,w);
        oH+=mix(H,h2(i,j,396)<0.58?nucl(p-R+0.95,q,0.9,2.65,1,0,px,1.86,0.22):0.05,w)}
      return}}
  const tone=0.89+0.22*h2(i,j,395),a=theca?2.85:3.75;
  oE+=mix(E,((E+0.012+0.042*det(px,0.5,4))*tone-0.12*line(b,0.46,px))*(1+0.22*(vnoise(x/2.2,y/2.2,394)-0.5)*det(px,0.6,3)),w);
  oH+=mix(H,(theca?0.085:0.05)+(show?nucl(u,v,a,a*0.96,1,0,px,1.29+0.26*det(px,0.5,4),theca?0.38:0.8):0),w);
  if(stainMode==='inhibin')oMarker=mix(theca?0.49:0.68,sexCordDAB(x,y,px,(theca?0.57:0.75)*tone,show?nM:0),w);
}
// Flattened pregranulosa cells give way to one, then several, cuboidal rows.
// A growing oocyte acquires a zona pellucida. Keep every profile inside its own patch.
function corticalFollicle(x,y,px,o){
  voro(x,y,150,0.9,373);const i=vI,j=vJ,h=h2(i,j,374);
  if(h>=0.42)return false;
  const R=h<0.3?17:h<0.39?34:62,r=vF;
  if(r>=R||cellInr(i,j,150,0.9,373)<R+1)return false;
  const dc=-sdf(o.sh,(x-vDx)/1000,(y-vDy)/1000)*1000;
  if(dc<=95+R||dc>=1555-R)return false;
  const rad=R===17?11:R===34?21:36;
  if(r<rad){gLab='Oocyte';oE+=0.42;oH+=nucl(vDx-1.5,vDy+1,rad*0.47,rad*0.46,1,0,px,0.8,1);return true}
  if(R>17&&r<rad+(R===34?3.5:6)){gLab='Zona pellucida';oE+=0.89;return true}
  gLab=R===17?'Primordial follicle':R===34?'Primary follicle':'Preantral follicle';oE+=0.46;
  const layer=R===17?14:R===34?29:r<52?47:57,n=Math.round(TAU*layer/(R===17?12:8.6));
  oH+=0.06+mix(0.34,ringN(atan2(vDy,vDx),r,r,layer,n,R===17?1.3:2.7,R===17?3.35:2.55,px,1.8,0.3,i*7+j+layer),det(px,1.5,5));
  if(stainMode==='inhibin'&&R>17)oMarker=sexCordDAB(x,y,px,R===34?0.26:0.47,c01(oH));
  return true
}
// A vessel must clear the antral follicle, the corpus luteum and its scar
// by the full radius at its own centre. Include the slopes of the folded rims.
function ovarianClear(x,y,R){
  if(hyp(x+3.6,y-0.2)<2.5+R)return false;
  if(hyp(x-3.4,y+0.5)<2.65+0.1855*sin(7*atan2(y+0.5,x-3.4))+1.2*R)return false;
  return hyp(x-0.3,y-3.7)>1+0.2*sin(5*atan2(y-3.7,x-0.3))+1.65*R
}
const OVV=[0.013,-0.012,0.03];   // what the medulla's vessels add to its colour from far off (haematoxylin, eosin, red: measured)
function ovary(x,y,px,d,o){
  const dep=-d*1000,lx=(x/1000-o.cx)*o.sg,ly=y/1000-o.cy;
  if(dep<12){
    gLab='Surface epithelium';oE+=0.46+0.04*det(px,0.5,6);
    // A single low cuboidal row following the tilted ellipse, with a
    // whole number of cells so the first and last meet at the pole.
    const w=det(px,1.5,5);
    if(w){const th=atan2(0.98007*ly+0.19867*lx,(0.98007*lx-0.19867*ly)*6.5/9.5);
      oH+=mix(0.29,0.05+ringN(th,8000,dep,6.5,4600,3.02,3.28,px,1.83,0.3,368),w)}
    else oH+=0.29;
    return}
  if(dep<90){gLab='Tunica albuginea';fibroD(x,y,px,0.76+0.04*det(px,0.5,8),o,dep);return}
  let dx=lx+3.6,dy=ly-0.2,r=hyp(dx,dy)*1000;
  if(r<2500){graaf(x,y,px,r,dx*1000,dy*1000);return}
  dx=lx-3.4;dy=ly+0.5;r=hyp(dx,dy)*1000;
  if(r<2836){
    const a=atan2(dy,dx),rim=2650+185.5*sin(7*a)-r;
    if(rim>0){gOrg='Ovary · corpus luteum';luteum(x,y,px,r,a,rim,dx*1000,dy*1000,o.sg);return}}
  dx=lx-0.3;dy=ly-3.7;r=hyp(dx,dy)*1000;
  if(r<1000*(1+0.2*sin(5*atan2(dy,dx)))){gLab='Corpus albicans';fibro(x,y,px,0.36,372);return}
  if(dep<1700&&px<30&&corticalFollicle(x,y,px,o))return;
  // vessels of the medulla: whole or absent
  // (They do not vanish at one magnification: between 30 and 90 um a pixel each fades into the stroma, which takes up what they add to its colour.)
  const vw=det(px,30,90);
  if(dep>1800&&px<90){voro(x,y,380,0.9,376);const h=h2(vI,vJ,377),dx=vDx,dy=vDy,r=vF,vi=vI,vj=vJ;
    if(h<0.6){const R=mn(40+70*h2(vi,vj,378),cellInr(vi,vj,380,0.9,376)-8);
      if(R>14&&r<R&&-sdf(o.sh,(x-dx)/1000,(y-dy)/1000)*1000>1800+R+12
        &&ovarianClear(lx-o.sg*dx/1000,ly-dy/1000,R/1000)){gLab='Medullary vessel';
        if(vw>=1){vesselRing(x,y,px,dx,dy,r,R,R*0.36,vi*5+vj);return}
        const e0=oE,h0=oH,r0=oR;fibro(x,y,px,0.475+0.025*det(px,0.5,6),396);const e1=oE+OVV[1]*(1-vw),h1=oH+OVV[0]*(1-vw),r1=r0+OVV[2]*(1-vw);oE=e0;oH=h0;vesselRing(x,y,px,dx,dy,r,R,R*0.36,vi*5+vj);
        oE=mix(e1,oE,vw);oH=mix(h1,oH,vw);oR=mix(r1,oR,vw);return}}}
  if(dep>1800&&vw<1){oH+=OVV[0]*(1-vw);oE+=OVV[1]*(1-vw);oR+=OVV[2]*(1-vw)}
  // stroma: cellular whorls in the cortex easing into the looser collagen of the medulla
  const w=sstep(1560,1800,dep);gLab=w<0.5?'Cortical stroma':'Ovarian medulla';
  if(w<=0){smusF(x,y,px,1);oE-=0.041*(1-det(px,0.5,5));return}
  if(w>=1){fibro(x,y,px,0.475+0.025*det(px,0.5,6),396);return}
  const e0=oE,h0=oH;smusF(x,y,px,1);const e1=oE-e0-0.041*(1-det(px,0.5,5)),h1=oH-h0;oE=e0;oH=h0;fibro(x,y,px,0.475+0.025*det(px,0.5,6),396);
  oE=e0+mix(e1,oE-e0,w);oH=h0+mix(h1,oH-h0,w);
}
// Area means from the fields of tubules, then the individual compartments.
// Unresolved dark nuclei need a small blue-channel correction (oY).
const TSE=0.297,TSH=0.131,TSY=0.016,TGH=0.23,TIE=0.377,TIH=0.066;
// Rounded cross sections. Reuse the tubule's bisectors to measure a cell at
// its centre, even where two sides come together. Distances are in microns.
function ductUnit(x,y,size,seed){
  voro(x,y,size,0.8,seed);
  const k=(seed&15)*80;
  if(!sides)sides=new Float64Array(16*80);
  if(sides[k+2]!==seed||sides[k+3]!==vI||sides[k+4]!==vJ)unitSides(k,vI,vJ,size,0.8,seed);
  // The same eight neighbour distances as cellInr are already here.
  let m=sides[k+8];
  for(let p=k+11;p<k+30;p+=3)if(sides[p]<m)m=sides[p];
  return m}
function ductDepth(x,y,inr,seed){
  const k=(seed&15)*80,r=hyp(x,y),ov=mx(0,r-inr),soft=mn(seed===332?42:74,inr*0.6);
  let b=1e9;
  for(let p=k+6;p<k+78;p+=3){
    if(p===k+30&&sides[k+5]-r>b+soft)break;
    const q=sides[p+2]-sides[p]*x-sides[p+1]*y;
    if(q<b+soft)b=sMin(b,q,soft)}
  return b-0.58*ov*ov/inr}
function semRb(x,y){const inr=ductUnit(x,y,205,332);return ductDepth(vDx,vDy,inr,332)}
// The mean light by distance from a profile's centre: pale in the middle
// of a seminiferous tubule, darkest in the wall of the epididymal duct.
// Keep only this broad variation as the actual profiles fade.
function tubuleTint(x,y,px,size,seed,r){
  if(px<=25||px>=240)return 0;
  const q=(px>90?voro(x,y,size,0.8,seed):r)/size;
  return det(px,90,240)*(seed===332?0.15*(0.19-sstep(0.45,0,q)):
    0.098*(sstep(0.19,0.40,q)*sstep(0.65,0.44,q)-0.48))}
function testis(x,y,px,d,o){
  if(d>=0)return testisSerosa(x,y,px,d*1000,o.junction);
  const dep=-d*1000;
  if(dep<420){gLab='Tunica albuginea';fibroD(x,y,px,0.85,o,dep);return}
  gLab='Seminiferous tubules';
  const inh=stainMode==='inhibin',kit=stainMode==='cd117';
  if(px>90){
    oE+=TSE+tubuleTint(x,y,px,205,332,0);oH+=TSH;oY+=TSY;
    if(inh||kit)oMarker=inh?0.036:0.012;
    return
  }
  const inr=ductUnit(x,y,205,332),X=vDx,Y=vDy,r=vF,wl=det(px,25,90)*det(px,25,160);
  const edge=dep<680||y<o.junction.head[1]*1000+4500;
  let rb=ductDepth(X,Y,inr,332);
  if(rb>0&&edge)rb=sMin(rb,profileRoom(o,x,y),42);
  const te=mn(64,inr*0.62),g=rb-4;let E,H=0,Ys=0;
  if(rb<4){ // interstitium, with Leydig cells as whole polygonal cells in the gaps where three tubules meet
    gLab='Interstitium';E=0.28;H=0.03;
    if(px>=12){E=TIE;H=TIH}
    if(rb>2.2){
      gLab='Peritubular myoid layer';E=0.585+0.035*secDetail;
      // Flattened myoid nuclei follow the basement membrane, including
      // where a profile curves away from the testicular capsule.
      H=0.16;
      if(px<3)H=mix(H,ringN(atan2(Y,X),r,rb,3.1,Math.round(TAU*inr/36),0.56,4.7,px,1.87,0.16,vI+vJ*31),det(px,0.7,3))}
    else if(px<12){voroB(x,y,13.5,0.8,333);const lb=vB,lx=vDx,ly=vDy,li=vI,lj=vJ;
      if(vnoise((x-lx)/48,(y-ly)/48,334)>0.52&&semRb(x-lx,y-ly)<-0.8){gLab='Leydig cell';E=0.6+0.08*vnoise(x/1.7,y/1.7,338)*det(px,0.6,2)-0.16*line(lb,0.4,px)*det(px,0.8,3);H+=nucl(lx,ly,2.7,2.6,1,0,px,1.6,0.75);
        if(inh)oMarker=sstep(0,1.6,lb+0.48)*sexCordDAB(x,y,px,0.67+0.19*h2(li,lj,16527),nM)}
      if(px>2){const w=det(px,2,12);H=mix(TIH,H,w);E=mix(TIE,E,w)}}}
  else{
    const f=g/te,z=g-te;
    if(z>0){gLab='Tubule lumen';H=0.02}
    else gLab='Germinal epithelium';
    E=mix(mix(0.44,0.3,c01(f)),0.08,sstep(-3,4,z));
    // A hint of bundled tails near late spermatids, fading into the lumen.
    // Use an angle local to the tubule, with no seam or focus at its axis.
    if(z> -7&&z<26){
      const late=sstep(0.32,0.64,vnoise(x/56,y/56,335));
      const w=sstep(-7,2,z)*sstep(26,3,z)*sstep(5,30,r)*late;
      let fibre=0.5;
      if(px<2.5&&w>0){
        const t=atan2(Y,X)*192/TAU+1.3*sin(r/6+Y/24)+1.6*speck(x/19,y/19);
        fibre+=det(px,0.45,2.5)*(vn1p(t,192,vI+37*vJ)-0.5)}
      E+=w*(0.024+0.24*fibre)}
    if(px<9&&z<9){
      voro(x,y,8.9,0.59,336);
      let hn=0;
      if(vF<4.6+px*0.5){
        const cx=X-vDx,cy=Y-vDy;
        let b=ductDepth(cx,cy,inr,332);
        if(edge)b=sMin(b,profileRoom(o,x-vDx,y-vDy),42);
        hn=germN(cx,cy,b-4,te,inr,px);
        if(nM>0.5&&gnT)gLab=GERM[gnT];
        if((inh||kit)&&gnT&&vF<4.61){
          const c=h2(vI,vJ,16528),coverage=sstep(4.58,3.47,vF)*(1-0.89*nM);
          if(inh&&gnT===1)oMarker=coverage*sexCordDAB(x,y,px,0.44+0.27*c,0);
          if(kit&&gnT===2&&c<0.53)oMarker=coverage*(0.23+0.42*c)
        }
      }
      const w=det(px,2.5,9);
      // A nucleus spread over several pixels obscures more light. Ease in
      // its area mean late so the wall does not darken halfway through.
      H+=w*hn*(1-0.19*sstep(0.37,2.6,px));
      if(z<=0)H+=TGH*(1-w)*(1-w)}
    else if(z<=0)H=TGH;
    if(z<=0){
      const flat=1-det(px,2.5,9);
      Ys=0.022*flat;E-=flat*(0.028+0.016*(1-secDetail))}}
  if(inh||kit){
    const base=rb<4?(inh?0.147:0):(inh?0.086:0.052)*sstep(0.28,0.13,g/te);
    oMarker=mix(inh?0.036:0.012,mix(base,oMarker,det(px,2.5,9)),wl)
  }
  oE+=mix(TSE+tubuleTint(x,y,px,205,332,r),E,wl);oH+=mix(TSH,H,wl);oY+=mix(TSY,Ys,wl);
}
function epidLevel(y,sag){return sag?sstep(938,960,y/1000):sstep(942,973,y/1000)}
function epididymis(x,y,px,d,o){
  const dep=-d*1000;
  if(dep<60){gLab='Capsule';fibroD(x,y,px,0.7,o,dep);return}
  // One level per profile. The coiled duct runs from the upper pole to
  // the tail in both planes. Principal cells and their stereocilia shorten,
  // the muscle coat builds up and more sperm accumulate in the lumen.
  const sag=o.junction.sag,cauda=epidLevel(y,sag);
  const farE=mix(0.321,0.385,cauda),farH=mix(0.112,0.159,cauda),farY=0.014+0.005*cauda;
  gLab='Epididymal duct';
  if(px>90){oE+=farE+tubuleTint(x,y,px,330,341,0);oH+=farH;oY+=farY;return}
  const inr=ductUnit(x,y,330,341),X=vDx,Y=vDy,r=vF||1e-3,sd=vI*9+vJ,wl=det(px,25,90)*det(px,25,160);
  const tail=epidLevel(y-Y,sag);
  const muscle=10+21*tail,te=mn(58-31*tail,inr*0.47),fringe=mn(11-6*tail,te*0.22);
  const b=ductDepth(X,Y,inr,341),room=profileRoom(o,x,y);
  const rb=sMin(b,room,42),g=rb-6-muscle;
  let E,H=0.01,Ys=0;
  if(rb<6){gLab='Loose stroma';if(wl>=1){fibro(x,y,px,0.32,0);return}E=0.3}
  else if(g<0){
    gLab='Smooth muscle coat';E=0.72+0.035*secDetail+0.025*det(px,1,4);H=0.119;
    if(px<5){
      const n=Math.round(muscle/10),row=floor((rb-6)*n/muscle);
      const h=ringN(atan2(Y,X)+row*1.2,r,rb,6+muscle*(row+0.5)/n,Math.round(TAU*inr/29)-row,1.32,6,px,1.8,0.3,sd+row*123);
      H=mix(H,0.05+h*(1-0.2*sstep(0.4,2,px)),det(px,1.5,5))}}
  else if(g<te-fringe){
    gLab='Pseudostratified epithelium';
    const w=det(px,2,8),mean=0.187;
    E=0.495+0.018*secDetail+0.027*det(px,1,4);
    H=0.06+(mean-0.06)*(1-w)*(1-w);Ys=0.011*(1-w);
    if(w){
      voro(x,y,7.35,0.48,343);
      H+=w*epidN(o,X,Y,inr,room-b,muscle,te-fringe,px)*(1-0.17*sstep(0.35,2.4,px))}}
  else if(g<te){
    gLab='Stereocilia';E=0.27+0.02*secDetail;H=0.048;
    if(px<3){
      const t=atan2(Y,X)/TAU,f=det(px,0.35,3),w=vn1p(t*59,59,sd),z=(te-g)/fringe;
      E+=f*(0.1*(w-0.5)+0.17*(z-0.5)+0.28*(vn1p(t*572+z*(w-0.5)*7,572,sd+13)-0.5))}}
  else{
    gLab='Spermatozoa in the lumen';
    E=H=0;spermLumen(x,y,px,g-te,tail,wl)}
  oE+=mix(farE+tubuleTint(x,y,px,330,341,r),E,wl);oH+=mix(farH,H,wl);oY+=mix(farY,Ys,wl);
}
// Apply the same outline at the centres of the basal and principal cells.
function epidN(o,X,Y,inr,roomGap,muscle,height,px){
  const dx=vDx,dy=vDy,u=X-dx,v=Y-dy,r=hyp(u,v)||1;
  let b=ductDepth(u,v,inr,341);
  if(roomGap<64)b=sMin(b,profileRoom(o,gX-dx,gY-dy),42);
  const g=b-6-muscle,c=h2(vI,vJ,344);
  const fit=mn(cellInr(vI,vJ,7.35,0.48,343)*0.99,mn(g,height-g)/(1+1.16*mx(0,(r+4.4)/inr-1)));
  if(fit<1.95)return 0;
  const basal=g>2.7&&g<7.6&&c<0.66;
  if(!basal&&(g<9.1||g>0.5*height+5.4||c>0.94))return 0;
  const h=basal?nucl(dx,dy,mn(fit,2.28),mn(fit,2.12),1,0,px,1.97,0.28):nucl(dx,dy,mn(4.38,fit),1.77,u/r,v/r,px,1.72,0.42);
  if(nM>0.5)gLab=basal?'Basal cell':'Principal cell';
  return h}
// Thin out the contents towards the stereocilia. Use the centre of each
// head for the occupancy test, so patchiness never shears a nucleus.
function spermHead(dx,dy,i,j,px,density){
  const c=h2(i,j,347);
  if(c>density*(0.42+1.18*vnoise((gX-dx)/41,(gY-dy)/41,346)))return 0;
  const a=TAU*h2(i,j,348);
  return nucl(dx,dy,2.3,0.95,cos(a),sin(a),px,2.3,0)}
// Same contents in profiles cut across the duct and along it. The weight
// fades into the rete, the vas or the mean colour of the unresolved coils.
function spermLumen(x,y,px,depth,tail,weight){
  const w=det(px,1.5,6),mean=0.18+0.12*tail;
  let h=0,e=0.14+0.04*tail+0.01*secDetail+(0.01+0.02*tail)*det(px,1,4);
  if(w&&depth>0){
    voro2(x,y,5.2,0.74,345);
    const density=0.49+0.56*tail;
    h=spermHead(vDx,vDy,vI,vJ,px,density);
    if(vF2<2.6+px*0.5)h=mx(h,spermHead(wDx,wDy,wI,wJ,px,density));
    h*=sstep(0,12,depth)*(1-0.19*sstep(0.36,1.4,px));
    if(px<2.5)e+=0.11*det(px,0.5,2.5)*(vnoise(x*0.43+4*sin(y/26+x/45),y/12,349)-0.5)}
  oE+=weight*e;
  oH+=weight*(0.04+(mean-0.04)*(1-w)*(1-w)+w*h);
  oY+=weight*(0.018+0.013*tail)*(1-w)}
const PRE=0.572,PRH=0.05;   // the prostate from far off: the mean colour of its glands and stroma
function prostateStroma(x,y,px){
  const t=1.02-0.6*vnoise(x/150,y/150,352)-0.4*vnoise(x/61+7,y/61+3,358);
  fibMus(x,y,px,t,0.66);return t}
// Where a mass squeezes the tissue, the outline is flattened to prFlat of its
// width along the direction (prFlatC, prFlatS).
let prFlat=1,prFlatC=1,prFlatS=0;
function prRadius(i,j,inr,t){
  let k=1;
  if(prFlat<1){
    const c=cos(t),s=sin(t),a=(c*prFlatC+s*prFlatS)/prFlat,b=s*prFlatC-c*prFlatS;
    k=1/hyp(a,b);t=atan2(a*prFlatS+b*prFlatC,a*prFlatC-b*prFlatS)}
  return k*inr*0.9*(0.7+0.32*vnoise(cos(t)*3+i*1.3,sin(t)*3+j*1.7,357)+0.055*sin(9*t+j))}
// Test just outside an entire nucleus against the folded outer surface and, for the
// epithelium, the lumen. The same nucleus gets the same answer at every sample.
function prFits(i,j,inr,X,Y,nx,ny,a,b,inside){
  for(let p=0;p<12;p++){
    const t=p*TAU/12,du=(a+0.35)*cos(t),dv=(b+0.35)*sin(t),qx=X+nx*du-ny*dv,qy=Y+ny*du+nx*dv;
    const g=prRadius(i,j,inr,atan2(qy,qx))-hyp(qx,qy);
    if(inside?g<0||g>24:g>=0)return false}
  return true}
// A spindle in the stroma can cross the basement membrane even if its centre is
// outside. Retain the ordinary fibres, and check the nuclei contributing stain
// here against the gland, using the same two lattices as fibro and smusF.
function prSpindle(x,y,px,dx,dy,i,j,inr,X,Y,mus,duct){
  fibDir(x-dx,y-dy);
  const a=mus?7.5:6.5,b=mus?1.4:1.25,h=nucl(dx,dy,a,b,fbC,fbS,px,mus?1.75:1.9,mus?0.3:0.15);
  return h&&(duct?ductDistance(duct,(X-dx)/1000,(Y-dy)/1000)>0.032:prFits(i,j,inr,X-dx,Y-dy,fbC,fbS,a,b,false))?h:0}
function prRim(x,y,px,i,j,inr,X,Y,h0,t,duct){
  const w=sstep(0.44,0.56,t),f=det(px,2,5);
  if(oH-h0<=(1-f)*mix(FIBH,0.05,w)+1e-8)return;
  let c=0,m=0;
  if(w<1){voro(x,y,36,0.9,909);
    if(vF<8.5&&h2(vI,vJ,910)<0.45)c=prSpindle(x,y,px,vDx,vDy,i,j,inr,X,Y,false,duct)}
  if(w>0){voro2(x,y,19,0.9,52);
    if(vF<9&&h2(vI,vJ,53)<0.5)m=prSpindle(x,y,px,vDx,vDy,i,j,inr,X,Y,true,duct);
    if(vF2<9&&h2(wI,wJ,53)<0.5)m=mx(m,prSpindle(x,y,px,wDx,wDy,i,j,inr,X,Y,true,duct))}
  oH=h0+mix(mix(FIBH,c,f),mix(0.05,m,f),w)}
// The wall is folded. A count based on its radius at the sample changed in the
// middle of a nucleus. Space both rows once along their own closed curves, in µm.
const PR_BIN=13;   // wider than the longest semi-axis even with pixel smoothing
function prRows(o,i,j,inr){
  const n=mx(96,Math.ceil(TAU*inr/2)),x=new Float64Array(n),y=new Float64Array(n),
    u=new Float64Array(n),v=new Float64Array(n),s=new Float64Array(n+1);
  for(let k=0;k<n;k++){const t=TAU*k/n,r=prRadius(i,j,inr,t);x[k]=r*cos(t);y[k]=r*sin(t)}
  for(let k=0;k<n;k++){
    const l=(k+n-1)%n,r=(k+1)%n,dx=x[r]-x[l],dy=y[r]-y[l],d=hyp(dx,dy);
    u[k]=dy/d;v[k]=-dx/d}
  // Spatial bins also find neighbours across the closing seam and on the other row.
  const m=Math.ceil(inr/PR_BIN)+1,w=2*m,bins=new Array(w*w).fill(null),h=hi(i,j,351);
  const cx=(i+0.5+((h&65535)/65536-0.5)*0.85)*430,cy=(j+0.5+((h>>>16)/65536-0.5)*0.85)*430;
  function place(X,Y,nx,ny,a,b,basal){
    // Leave room for the whole nucleus at the capsule and the coronal urethral cuff.
    const xx=cx+X,yy=cy+Y;
    if(sdf(o.sh,xx/1000,yy/1000)>-0.154)return;
    if(!o.cuff){const dx=xx/1000-o.cx,dy=yy/1000-o.cy;if(hyp(dx/2.3,(dy-0.25*dx*dx)/0.45)<1.62)return}
    if(!prFits(i,j,inr,X,Y,nx,ny,a,b,true))return;
    // The extents of the ellipses projected onto the line joining their centres must leave a gap.
    const bin=(m+floor(Y/PR_BIN))*w+m+floor(X/PR_BIN);
    for(let l=bin-w;l<=bin+w;l+=w)for(let k=l-1;k<=l+1;k++)for(let q=bins[k];q;q=q.next){
      const dx=q.x-X,dy=q.y-Y,d2=dx*dx+dy*dy;
      if(d2<64&&d2<=hyp(a*(dx*nx+dy*ny),b*(dy*nx-dx*ny))+hyp(q.a*(dx*q.u+dy*q.v),q.b*(dy*q.u-dx*q.v))+0.35*sqrt(d2))return}
    bins[bin]={x:X,y:Y,u:nx,v:ny,a,b,basal,next:bins[bin]}}
  for(let row=0;row<2;row++){
    const depth=row?2.05:7.6,sd=h+row;
    for(let k=0;k<n;k++){
      const l=(k+1)%n;
      s[k+1]=s[k]+hyp(x[l]-x[k]-depth*(u[l]-u[k]),y[l]-y[k]-depth*(v[l]-v[k]))}
    const count=Math.round(s[n]/(row?11.5:6.7));let k=0;
    for(let p=0;p<count;p++){
      const t=(p+0.4+0.2*h2(p,sd,91))*s[n]/count;
      while(k<n-1&&s[k+1]<t)k++;
      const l=(k+1)%n,f=(t-s[k])/(s[k+1]-s[k]),nx=mix(u[k],u[l],f),ny=mix(v[k],v[l],f);
      const d=depth+(h2(p,sd,92)-0.5)*(row?0.48:1.35),tilt=(h2(p,sd,93)-0.5)*(row?0.14:0.36);
      const ax=nx-tilt*ny,ay=ny+tilt*nx,len=hyp(ax,ay);
      place(mix(x[k],x[l],f)-d*nx,mix(y[k],y[l],f)-d*ny,ax/len,ay/len,
        (row?1.05:2.95)*(0.9+0.2*h2(p,sd,94)),(row?3.05:2.35)*(0.9+0.2*h2(p,sd,95)),row)}}
  return {i,j,m,w,bins}}
function prNuclei(o,i,j,inr,x,y,px){
  // Keep only the last few acini, and only in a worker that has seen them at high power.
  const cache=o.rows||(o.rows=[]),k=(i&3)+4*(j&3);
  let a=cache[k];if(!a||a.i!==i||a.j!==j)a=cache[k]=prRows(o,i,j,inr);
  // Include the antialiased margin, largest relative to the thin basal nuclei.
  const reach=3.36+1.78*px,x0=a.m+floor((x-reach)/PR_BIN),x1=a.m+floor((x+reach)/PR_BIN);
  const y0=a.m+floor((y-reach)/PR_BIN),y1=a.m+floor((y+reach)/PR_BIN);
  let h=0;
  prBasal=0;
  for(let l=y0;l<=y1;l++)for(let p=x0;p<=x1;p++)for(let q=a.bins[l*a.w+p];q;q=q.next){
    const dx=x-q.x,dy=y-q.y;
    h=mx(h,nucl(dx,dy,q.a,q.b,q.u,q.v,px,q.basal?1.9:1.8,q.basal?0.2:0.4));
    if(q.basal&&ductStain)prBasalNucleus(q.x+31*i,q.y+37*j)}
  return h}
// The flat basal cells of benign glands and ducts contain CK7, more in some
// glands than in others. Here and there a basal nucleus stains weakly for
// GATA3. g is the distance from the basement membrane and k the strength.
let prBasal=0;
function prBasalNucleus(X,Y){if(nM&&h2(Math.round(X*8),Math.round(Y*8),1832)<0.12)prBasal=mx(prBasal,nM)}
function prMark(x,y,px,g,k,w){
  if(stainMode==='gata3')oMarker=mix(0.003,0.4*prBasal,w);
  else oMarker=k*mix(0.098,sstep(4.9,3.1,g)*(0.42+0.34*vnoise(x/13,y/13,1833)),det(px,1.2,6))
}
function prostate(x,y,px,d,o){
  const dep=-d*1000;
  if(dep<150){gLab='Prostatic capsule';fibroD(x,y,px,0.75,o,dep);return}
  if(prostaticDuct(x,y,px,o))return;
  const X=x/1000-o.cx,Y=y/1000-o.cy,cuff=o.cuff||o.paired,uq=o.cuff?9:hyp(X/2.3,(Y-0.25*X*X)/0.45);   // (in the sagittal section the urethra is drawn along its length, as an organ of its own)
  if(uq<1){gOrg='Prostatic urethra';gLab='Lumen';return}
  if(uq<1.22){gOrg='Prostatic urethra';uroOblique(x,y,px);return}
  gLab='Fibromuscular stroma';
  // No glands in the cuff. Keep the stroma's own colour as the glands around it fade from view.
  if(cuff&&cuff(x/1000,y/1000,0)){prostateStroma(x,y,px);return}
  if(px>120){oE+=PRE;oH+=PRH;return}
  voro(x,y,430,0.85,351);
  const wl=detL(px,30,120);
  if(prTaken(o,vI,vJ)||uq<1.6){
    const e=oE,h=oH;prostateStroma(x,y,px);
    if(wl<1&&uq>=1.6){oE=e+mix(PRE,oE-e,wl);oH=h+mix(PRH,oH-h,wl)}return}
  prAcinus(o,x,y,px,vI,vJ,cellInr(vI,vJ,430,0.85,351),vDx,vDy,vF,wl)
}
// Whether the place of an acinus is taken by a duct or by the cuff. The test
// at its center is the same for all of it. Remember it alongside the duct
// exclusions (0 unknown, 1 excluded, 2 clear).
function prTaken(o,i,j){
  const cells=o.ducts.excluded,id=prCell(i,j),cuff=o.cuff||o.paired;
  if(!cells[id]){
    const h=hi(i,j,351),X=(i+0.5+((h&65535)/65536-0.5)*0.85)*0.43,Y=(j+0.5+((h>>>16)/65536-0.5)*0.85)*0.43;
    cells[id]=cuff&&cuff(X,Y,cellInr(i,j,430,0.85,351)/1000)?1:2}
  return cells[id]===1}
// An acinus and the stroma around it, (dx,dy) from its center and r away.
function prAcinus(o,x,y,px,i,j,inr,dx,dy,r,wl){
  // Even the tip of a fold is inside the inradius. Only spindle nuclei
  // need the exact surface beyond it, within the 80 µm rim at high power.
  const g=r>=inr+(px<5?80:0)?-80:prRadius(i,j,inr,atan2(dy,dx))-r;
  if(g<0){const e0=oE,h0=oH,t=prostateStroma(x,y,px);
    if(px<5&&g>-80&&oH>h0)
      prRim(x,y,px,i,j,inr,dx,dy,h0,t);
    if(wl<1){oE=e0+mix(PRE,oE-e0,wl);oH=h0+mix(PRH,oH-h0,wl)}return}   // the stroma comes into view at the same rate as the glands in it
  let E,H=0;
  if(g<24){gLab='Glandular epithelium';E=mix(0.52,0.3,sstep(9,14,g));const w=det(px,1.5,5);
    H=0.05+mix(0.13,w?prNuclei(o,i,j,inr,dx,dy,px):0,w);
    if(ductStain){prMark(x,y,px,g,0.4+0.6*h2(i,j,1834),w);oMarker*=wl}}
  else{gLab='Gland lumen';E=0.04;
    if(h2(i,j,354)<0.5){const a=i*1.7,rc=hyp(dx-inr*0.15*cos(a),dy-inr*0.15*sin(a)),Rc=13+15*h2(i,j,355);
      if(rc<Rc&&Rc<inr*0.3){gLab='Corpus amylaceum';E=0.78+0.16*sin(rc*TAU/5)*det(px,0.8,3);H=0.06}}}
  oE+=mix(PRE,E,wl);oH+=mix(PRH,H,wl);
}
// Small bundles under the skin of the scrotum and of the penis. The dermis runs in between them.
function dartosWeave(size,part,more,sh){
  const b=weave(size,15,0.42,0.33,part,more,sh);
  b.rim=(x,y,px)=>{gLab='Reticular dermis';fibro(x,y,px,0.7,219)};
  return b}
function scrotalWall(x,y,px,dS,a){
  const dep=-dS*1000;
  if(dep<1150){skin(x,y,px,dep,x/1000,y/1000,false,a.sh,1150);return}
  gOrg='Scrotum';
  if(dep<1800){detrusor(x,y,px,'Dartos muscle',a.weave||(a.weave=dartosWeave(165,0.365,3.2,a.sh)),dep-1150,1800-dep);return}
  // The dartos continues into the midline fibromuscular septum. The
  // sagittal cut passes through a testis, to one side of that partition.
  if(!gPl&&abs(x)<400){
    const w=(48+210*sstep(955000,941000,y)+244*sstep(961000,976000,y))*sstep(924000,933000,y);
    const u=x-w*(0.17*sin(y/1430)+0.09*sin(y/596));
    if(abs(u)<w){
      gLab='Scrotal septum';
      fibMus(x,y,px,vnoise(u/175,y/580,1575)-0.45*sstep(0.6,1,abs(u)/w),0.63);return}}
  gLab='Loose connective tissue';fibro(x,y,px,0.36,421);
}
// The smaller intercalated ducts have a narrow opening and a single row
// of low cuboidal cells. Fit the whole profile inside the lobular unit.
function salIntercalated(px,r){
  const a=r-0.7,u=vF-a;
  if(u>0){gLab='Intralobular stroma';oE+=0.39;oH+=0.065;return}
  const w=det(px,1.3,4),wall=aa(u+6.4,px);
  oE+=0.035+0.45*wall+0.2*line(u+0.62,0.56,px)*w;
  oH+=0.057*wall+mix(0.21*wall,w?ringN(atan2(vDy,vDx),vF,-u,3.15,mx(5,Math.round(TAU*(a-3.15)/7)),1.94,2.2,px,1.76,0.36,vI*31+vJ):0,w);
  gLab='Intercalated duct'
}
function parotid(x,y,px,d,o){
  const dep=-d*1000;
  if(dep<60){gLab='Capsule';fibroD(x,y,px,0.65,o,dep);return}
  if(px<400){voroB(x,y,2400,0.85,402);if(vB<24){gLab='Interlobular septum';if(px<60){fibro(x,y,px,0.5,403);return}oE+=0.4;return}}
  const group=o.sal===2?'Mixed acini':o.sal===3?'Predominantly mucous acini':'Serous acini';gLab=group;
  // o.muc: the share of acini that are mucous (none in the parotid); o.fat: the share of the lobule that is fat cells. E0,H0: what they come to from far off
  const mf=o.muc||0,ff=o.fat===undefined?0.2:o.fat,E0=(0.59-0.5*mf+0.13*mf*mf)*(1-1.12*ff),H0=(0.375-0.27*mf)*(1-1.2*ff);
  if(px>160){oE+=E0;oH+=H0;return}
  const wl=det(px,40,160);
  voro(x,y,78,0.9,404);let rb=-1;
  if(h2(vI,vJ,405)<ff*1.2){voroB(x,y,78,0.9,404,10);rb=vBS}   // (the patch of a fat cell with its corners well rounded: the acini fill the space the corners leave)
  if(rb>0.9){gLab='Fat cell';let e=0.03,h=0;   // a fat cell: empty but for its membrane and a nucleus flattened against it (1.2: rounded, a fat cell is that much smaller than its patch, and their share of the lobule is to be ff)
    if(px<12){e+=0.55*line(rb-1.7,0.6,px);
      if(px<4){const ang=h2(vI,vJ,412)*TAU,da=abs(wrapA(atan2(vDy,vDx)-ang));h=1.9*aa((1-hyp((rb-3.4)/1.5,da*vF/6.5))*1.5,px)*det(px,2,4)}}
    oE+=mix(E0,e,wl);oH+=mix(H0,h,wl);return}
  if(secDetail)profileUnit(x,y,406);else voroB(x,y,36,0.85,406);
  // Intercalated ducts are most conspicuous in the parotid, striated
  // ducts in the submandibular. Both are scant in the sublingual.
  const dh=h2(vI,vJ,407),inr=dh<0.095?cellInr(vI,vJ,36,0.85,406):0;
  const duct=dh<(o.sal===2?0.095:o.sal===3?0.015:0.07)&&inr>13;
  const small=o.sal&&inr>=9.2&&inr<=13&&dh<(o.sal===1?0.061:o.sal===2?0.025:0.009);
  const muc=mf&&h2(vI,vJ,409)<mf,cap=muc&&o.sal&&h2(vI,vJ,1143)<0.39;
  if(secDetail){
    if(small){salIntercalated(px,inr);return}
    if(o.sal&&vBS<=0.65)gLab='Intralobular stroma'
    acinarSection(x,y,px,vBS,406,duct,cap?2:muc,o);return
  }
  // Low power shows the different stains of the ducts and acini without individual nuclei.
  const b=vB,r=vF;let E,H;
  if(small){gLab='Intercalated duct';E=0.405;H=0.104}
  else if(duct){gLab='Striated duct';const rl=inr*0.35;
    if(r<rl){E=0.03;H=0}else if(b>1){E=0.88;H=0.05+0.14}else{E=0.4;H=0.05}}
  else if(b<0.8){if(o.sal)gLab='Intralobular stroma';E=0.35;H=0.05}
  else if(muc){gLab='Mucous acinus';E=cap?0.236:0.17;H=cap?0.144:0.1;if(r<1.8){E=0.05;H=0}}
  else{gLab='Serous acinus';E=0.62;H=0.3+0.13;if(r<1.8){E=0.1;H=0}}
  if(o.sal&&px>=32)gLab=group;
  oE+=mix(E0,E,wl);oH+=mix(H0,H,wl);
}
// The dorsal root's central bundles continue through the ganglion. The
// probability of a neuronal profile rises away from their axis.
function drgDensity(o,x,y){
  if(!curveAt(o.cv,x/1000,y/1000))return 1;
  return sstep(0.25,0.61,abs(cvN)+0.15*(vnoise(x/370,y/230,438)-0.5))
}
function ganglion(x,y,px,d,o){
  const dep=-d*1000,dr=o.drg;
  if(dep<45&&!(dr&&inAny(o.roots,x/1000,y/1000,-0.045))){gLab='Capsule';fibroD(x,y,px,0.7,o,dep);return}
  const wl=detL(px,14,64);
  let fe=0,fh=0;
  if(wl<1){
    if(dr){const pop=drgDensity(o,x,y);fe=0.373+0.034*pop;fh=0.014+0.093*pop}
    else{fe=0.464;fh=0.078}
    if(wl<=0){oE+=fe;oH+=fh;gLab=dr&&fh<0.05?'Nerve fibres':'Ganglion cells';return}}
  const L=dr?86:58,rn0=dr?7.4:5.6;
  voro(x,y,L,0.8,431);
  const r=vF,dx=vDx,dy=vDy,h=h2(vI,vJ,432),inr=cellInr(vI,vJ,L,0.8,431),sd=vI*13+vJ;
  const R=mn(inr-3.5,dr?24+16*h2(vI,vJ,433):17+10*h2(vI,vJ,433)),sx=x-dx,sy=y-dy;
  // Test the full cell and its satellites against the capsule before
  // drawing any of it. Sympathetic somata are less round and the glia
  // leave intervals around them. The sensory soma has a close cuff.
  if(h<0.84&&R>11&&r<R+3&&(dep>135||-sdf(o.sh,sx/1000,sy/1000)*1000>R+48)&&
    (!dr||h<0.84*drgDensity(o,sx,sy))){
    const th=atan2(dy,dx),rad=dr?R:R*(0.89+0.065*cos(3*th+h*24)+0.04*sin(4*th-h*13));
    const n=mx(5,Math.round(TAU*(dr?R:R*0.89)/11)),k=floor((th/TAU+0.5)*n);
    if(r<rad||r<rad+3&&(dr||h2(k,sd,437)<0.6)){
      let E,H;
      if(r<rad){
        const ec=dr?0:R*(0.16+0.17*h2(vI,vJ,439)),ex=ec*cos(h*40),ey=ec*sin(h*40),rn=hyp(dx-ex,dy-ey);
        gLab='Ganglion cell';
        if(rn<(dr?1.9:1.5)){gLab='Nucleolus';E=0.4;H=0.3+1.4*det(px,2,6)}
        else if(rn<rn0){gLab='Nucleus';E=0.16;H=0.07+0.55*line(abs(rn-rn0+0.4),0.4,px)}
        else{E=0.62;H=0.3+0.26*sstep(0.45,0.7,vnoise(x/2.2,y/2.2,434))*det(px,0.8,4);
          // A variable amount of lipofuscin beside the nucleus.
          if(hyp(dx+0.5*R*cos(h*40),dy+0.5*R*sin(h*40))<R*0.26)oY+=0.46*h*sstep(0.4,0.7,vnoise(x/1.5,y/1.5,435))*det(px,1,5)}
      }else{gLab='Satellite cell';E=0.42;H=0.08+mix(0.3,ringN(th,r,-r,-(rad+1.5),n,1.16,3,px,1.8,0.3,sd),det(px,1.5,5))}
      oE+=mix(fe,E,wl);oH+=mix(fh,H,wl);return}}
  gLab='Nerve fibres';const e0=oE,h0=oH;
  if(dr){
    if(px<10&&curveAt(o.cv,x/1000,y/1000))axons(cvS*1000,cvN*1000,px);
    else axons(x,y,px)
  }else fibro(x,y,px,0.5,436);
  if(wl<1){oE=e0+mix(fe,oE-e0,wl);oH=h0+mix(fh,oH-h0,wl)}
}
// Longitudinal fibres share the broad waves of their bundle. Smaller
// waves vary across the fascicle. An axon fades as it leaves the cut,
// while the elongated Schwann nucleus sits to one side of the axis.
function axons(al,ac,px){
  let E=0.373,H=0.014;
  if(px<10){
    const v=ac+7*sin(al/21+2.5*vnoise(al/160,ac/160,416))+16*sin(al/95)+6*vnoise(al/54,ac/21,419);
    const cell=floor(v/7.5+0.5),base=cell*7.5+(h2(cell,0,420)-0.5)*3.6;
    const k=v<base?cell-1:cell,lo=v<base?k*7.5+(h2(k,0,420)-0.5)*3.6:base;
    const hiB=v<base?base:(k+1)*7.5+(h2(k+1,0,420)-0.5)*3.6;
    const t=v-0.5*(lo+hiB),a=(hiB-lo)*0.5,depth=vnoise(al/36,k,421);
    E=mix(E,0.24+0.10*depth+(0.02+0.68*depth)*line(abs(t),a*0.22,px)+0.26*line(a-abs(t),0.54,px),det(px,1.5,10));
    if(px<6){
      gLab='Myelinated axons';
      const q=al/60+h2(k,0,417),j=floor(q),h=h2(j,k,418);
      let z=0;
      if(h<0.3){
        z=nucl((q-j-0.5)*60,t+(h<0.15?1:-1)*(a-1.5),4.8+1.8*h2(j,k,422),mn(1.36,a*0.53),1,0,px,1.8,0.3);
        if(px<2&&nM>0.5)gLab='Schwann cell nucleus'}
      H=mix(H,z,det(px,2,6))}}
  oE+=E;oH+=H
}
// Cut across, each myelinated fibre fits inside the nearest endoneurial
// interval. Only a minority of sections catch a Schwann nucleus. It
// curves around the outer rim and never occupies the axon's centre.
// The caller checks clearance at the fibre's centre. Do this after
// measuring the sheath, as that can itself need the Voronoi state.
function peripheralSeed(x,y,px){
  if(px<7)voro(x,y,12.6,0.63,549)
}
function peripheralX(px,room){
  let E=0.49,H=0.014;
  if(px<7){
    const fit=cellInr(vI,vJ,12.6,0.63,549),h=h2(vI,vJ,550),r=vF;
    const hasN=fit>4&&h2(vI,vJ,551)<0.25;
    const R=fit*(0.71+0.24*h),a=mn(R*(0.35+0.24*h),hasN?fit-2.65:R),w=det(px,1.3,7);
    let e=0.58,hx=0;
    if(room>fit){
      e-=0.3*aa(R-r,px);e+=0.49*aa(a-r,px);
      if(px<1)gLab=r<a?'Axon':r<R?'Myelin sheath':'Endoneurium';
      if(hasN){
        const arc=wrapA(atan2(vDy,vDx)-TAU*h2(vI,vJ,552))*(fit-1.36);
        hx=nucl(arc,r-fit+1.36,2.45,1.24,1,0,px,2,0.23);
        if(px<1&&nM>0.5)gLab='Schwann cell nucleus'}
    }else if(px<1)gLab='Endoneurium';
    E=mix(E,e,w);H=mix(H,hx,det(px,1.7,5))}
  oE+=E;oH+=H
}
// Flattened nuclei in staggered lamellae. For a closed fascicle keep
// the angular count integral so the ends of every layer meet.
function perineurium(px,b,width,s,r,side){
  gLab='Perineurium';
  const step=width/Math.round(width/5.5),i=floor(b/step),z=b-(i+0.5)*step;
  let h=0;
  if(px<5){
    if(r)h=ringN(wrapA(s+TAU*h2(i,0,441)),r,z,0,Math.round(TAU*r/(48+28*h2(i,0,442))),0.95,6,px,1.8,0.25,i);
    else{
      const period=48+28*h2(i,side,441),f=s/period+h2(i,side,442),k=floor(f);
      h=nucl((f-k-0.5+0.48*(h2(k,i,443)-0.5))*period,z,6,0.95,1,0,px,1.8,0.25)}}
  oE+=0.78+0.13*cos(TAU*z/step)*det(px,1,4);
  oH+=0.06+mix(0.05,h,det(px,1.5,5))
}
function epiF(x,y,px){fibro(x,y,px,0.6,412)}   // the collagen of a nerve's sheath
function nerve(x,y,px,d,o){
  const dep=-d*1000,hz=o&&o.hz;let al=hz?x:y,ac=hz?y:x;
  if(o&&o.cv&&curveAt(o.cv,x/1000,y/1000)){al=cvS*1000;ac=cvN*1000}   // a nerve with a drawn course: fascicles and axons follow it
  if(dep<260&&px<30){
    fatSeed(x,y,10);
    if(vnoise(fcX/260,fcY/260,411)>0.55&&-sdf(o.sh,fcX/1000,fcY/1000)*1000<255){
      // Mould the outer adipocytes up to the nerve edge and the inner
      // ones against the continuous outermost perineurial lamella.
      const lim=mn(dep,260-dep),t=mx(0,19-abs(fcD-lim));
      fcD=mn(fcD,lim)-t*t/76;
      gLab='Epineurium';fatIn(x,y,px,'Epineurium',epiF);fcS=0;return}}
  if(dep<260){gLab='Epineurium';const e0=oE,h0=oH;fibro(x,y,px,0.6,412);
    if(px>=30){const w=0.03+0.3*c01((px-30)/60),c=0.87*sstep(0.55-w,0.55+w,vnoise(x/260,y/260,411));   // (0.87: the fat cells are rounded, with the sheath between them)   // its islands of fat, a few pixels across from here on: by the share of the pixel they cover
      if(c>0){const f0=oE,g0=oH;fat(x,y,px);const fE=oE-f0,fH=oH-g0;oE=f0;oH=g0;lobMix(c,fE,fH,e0,h0)}}
    return}
  if(dep<286){perineurium(px,dep-260,26,al,0,2);return}
  // Fascicles side by side, each in its own perineurium, with a strip of epineurium between each two. de: the distance to the middle of the nearest strip.
  const xf=ac+120*(vnoise(al/2600,ac/900,413)-0.5),W=1150,k=floor(xf/W+0.5);
  const offset=xf-k*W-(h2(k,0,414)-0.5)*300,de=abs(offset);
  gLab='Nerve fascicle';
  if(px>10){const cA=line(de,70,px);   // the strip and the two sheaths are a few pixels wide at most: by the share of the pixel each covers
    if(cA>0){const cE=line(de,44,px),e0=oE,h0=oH;fibro(x,y,px,0.55,415);const w=cE/cA,sE=mix(0.78,oE-e0,w),sH=mix(0.11,oH-h0,w);oE=e0;oH=h0;
      if(cE>=cA-cE&&cE>=1-cA)gLab='Interfascicular epineurium';else if(cA-cE>=1-cA)gLab='Perineurium';
      if(cA>=1){oE+=sE;oH+=sH;return}
      axons(al,ac,px);lobMix(cA,sE,sH,e0,h0);return}
    axons(al,ac,px);return}
  if(de<70){if(de<44){gLab='Interfascicular epineurium';fibro(x,y,px,0.55,415);return}perineurium(px,de-44,26,al,0,offset<0?1:-1);return}
  axons(al,ac,px);
}
let gnT=0;
const GERM=['','Sertoli cell','Spermatogonium','Primary spermatocyte','Round spermatid','Elongating spermatid'];
// Each nucleus gets one depth and one stage throughout its profile. Keep
// its envelope inside its own cell, including beside a neighbouring tubule.
function germN(cx,cy,g,te,inr,px){
  gnT=0;nM=0;
  if(g<3||g>te+1)return 0;
  const dx=vDx,dy=vDy,c=h2(vI,vJ,337),f=g/te;
  const slope=1+1.16*mx(0,(hyp(cx,cy)+4.5)/inr-1);
  const fit=mn(cellInr(vI,vJ,8.9,0.59,336)*0.97,g/slope);
  if(fit<1.95)return 0;
  if(f<0.22){
    if(c<0.28){
      gnT=1;
      const r=hyp(cx,cy)||1,a=mn(fit,4.15);
      const h=nucl(dx,dy,a,a*0.72,cx/r,cy/r,px,0.85,1);
      return h+1.55*nM*aa(0.78-hyp(dx-0.45,dy+0.23),px)*det(px,0.55,1.8)}
    if(c>0.95)return 0;
    gnT=2;const a=mn(fit,3.18);
    return nucl(dx,dy,a,a*0.95,1,0,px,1.92,0.17)}
  if(f<0.57){
    if(c>0.91)return 0;
    gnT=3;const a=mn(fit,4.5);
    // Coarse clumps of meiotic chromatin within the larger primary nuclei.
    const h=nucl(dx,dy,a,a*0.98,1,0,px,1.54,0.4);
    if(!nM||px>=1.45)return h;
    const grain=speck(gX*1.09,gY*1.09)+0.68*speck(gY*2.24,gX*2.24);
    const clumps=0.58+1.37*sstep(-0.34,0.47,grain)+0.34*sstep(0.76,1,vF/a);
    return mix(h,nM*clumps,det(px,0.43,1.45)*(0.55+0.41*c))}
  // Different associations coexist around a human tubule. In some arcs
  // round cells reach the free edge, in others compact heads lie in groups.
  const late=sstep(0.32,0.64,vnoise((gX-dx)/56,(gY-dy)/56,335));
  if(f<1.02-0.26*late){
    if(g>te-1.8||c>0.96)return 0;
    gnT=4;const a=mn(fit,2.36-0.29*c);
    return nucl(dx,dy,a,a*0.97,1,0,px,2.02,0.2)}
  gnT=5;
  const r=hyp(cx,cy)||1,u=(dx*cx+dy*cy)/r,v=(dy*cx-dx*cy)/r+(c-0.5)*0.42*u;
  const a=mn(fit,2.75),b=0.83+0.42*(1-late);
  if(fit>3.27&&c<0.68)return nucl(u+(v<0?0.28:-0.28),abs(v)-1.31,2.52,b,1,0,px,2.45,0);
  return nucl(u,v,a,b,1,0,px,2.45,0)}
