// The viewer owns the full catalogue. Rendering workers need only the IDs
// and syndrome membership to select the same tissues.
const casesById=pathologyLibrary(),pathologies=[...casesById.values()];
// A case may have a different normal reference from the resting slide.
// Workers can draw it by ID, but it is not a disease in the library.
for(const c of pathologies)if(c.normalCase)casesById.set(c.normalCase,{id:c.normalCase});
let activeDisease=null;
// The two most recent case families can be compared without rebuilding
// their fine contours. Normal tissue and stain changes use no extra slot.
// Keep the small registered outlines in the plane. Only derived, lazily
// built geometry belongs here. A syndrome also needs each member's data.
const recentFamilies=new Map(),geometryReleases=new Map();
function geometryFamily(id){
  if(renalMassIds.includes(id))return 'renal-tumors';
  return id==='glotticscc'?'larynxscc':GLIO.includes(id)?'diffuse-glioma':id
}
function retainGeometry(id,release){
  const key=geometryFamily(id);
  if(!geometryReleases.has(key))geometryReleases.set(key,[]);
  geometryReleases.get(key).push(release)
}
function retainFields(o,...fields){
  retainGeometry(o.path,()=>{for(const key of fields)o[key]=null})
}
function selectGeometry(c){
  const key=geometryFamily(c.normalCase||c.id);
  recentFamilies.delete(key);
  recentFamilies.set(key,c.members||[]);
  if(recentFamilies.size<=2)return;
  recentFamilies.delete(recentFamilies.keys().next().value);
  const keep=new Set(recentFamilies.keys());
  for(const members of recentFamilies.values())for(const id of members)keep.add(geometryFamily(id));
  for(const [id,releases] of geometryReleases)if(!keep.has(id)){
    for(const release of releases)release();
    geometryReleases.delete(id)
  }
  // An old tile can still point to an entire displaced organ.
  tc.length=tcN=0
}
function setPathology(id){
  if(id&&!casesById.has(id))throw new RangeError('Unknown pathology '+id);
  const next=id?casesById.get(id):null;
  if(activeDisease===next)return;
  activeDisease=next;cellForget();
  if(next)selectGeometry(next);
  setMpn(id);livSelect();tuftSelect();tubSelect();lvSelect();dhSelect();
  lewySelect();caaSelect();ischemiaSelect();glioSelect();xaSelect();meningitisSelect();myoSelect();
  cxCase=lbMode?1:caaOn?2:0;
  boneMode=id==='osteoporosis'?-1:id==='osteopetrosis'?1:0;
  if(PL[0])coronalOutlines(PL[0]);
  if(PL[1])sagittalOutlines(PL[1])
}
// Choose surface relief once per case change. Always start from the
// normal outline, including on a direct switch between two skin cases.
function sagittalOutlines(P){
  if(!P.normalSub)P.normalSub=P.sub||[];
  const relief=pathOn('angiofibroma')?TSC_FACE:pathOn('graves')?GRV_NECK:pathOn('desmoid')?DW_SKIN:null;
  P.sub=relief?P.normalSub.concat(relief):P.normalSub
}
function coronalOutlines(P){
  if(!P.normalSub)P.normalSub=P.sub;
  const relief=pathOn('porokeratosis')?PORO_RIM:pathOn('skinscc')?SCC_SKIN:
    pathOn('ka')?KA_SKIN:pathOn('mastocytoma')?SMT_SKIN:
    pathOn('ra')?RA_SKIN:pathOn('psoriasis')?PSORIASIS_SKIN:pathOn('eczema')?ECZEMA_SKIN:null;
  P.sub=relief?P.normalSub.concat(relief):P.normalSub;
  swellSelect()
}
function pathOn(id){
  return activeDisease!==null&&(activeDisease.id===id||!!activeDisease.members&&activeDisease.members.includes(id))}

// ===== sampling: planes are built on first use =====
const BUILD=[buildCoronal,buildSagittal,buildTransverse];
let gPl=0,cR=0,cG=0,cB=0;
let gDb=0;   // mm from the surface of the body at the point being drawn (negative inside)
let gWs=null;   // where a part of the body is redrawn with an outline of its own (P.sub, below), that part: its wall draws the body wall there
let GL_R=247,GL_G=246,GL_B=249;
const tc=[];let tcN=0;
// Each list covers a 32 mm strip and the next one. Thus a point probe or
// small tile can straddle a strip boundary without merging lists. Wide
// overviews use all the outlines in the same order, including both sexes.
function stripIndex(all){
  const strips=new Map();
  for(const o of all)for(let j=floor(o.y0/32)-1;j<=floor(o.y1/32);j++){
    if(!strips.has(j))strips.set(j,[]);
    strips.get(j).push(o)}
  return {all,strips}
}
// Keep the normal anatomy and the most recent case index per plane. Jobs
// switch between these two repeatedly when comparing a finding with normal.
// Record where each lesion fits among the normal organs just once, so even
// switching cases does not have to inspect every other case's outlines.
function plane(){let P=PL[gPl];if(!P){
  P=PL[gPl]=BUILD[gPl]();P.tsub=null;
  if(!gPl)coronalOutlines(P);
  else if(gPl===1)sagittalOutlines(P);
  const normal=[],lesions=new Map();P.lesions=lesions;
  P.ORG.forEach((o,i)=>{
    if(!o.path){normal.push(o);return}
    if(!lesions.has(o.path))lesions.set(o.path,[]);
    lesions.get(o.path).push({o,i,at:normal.length})});
  P.normalIndex=stripIndex(normal)
  }return P}
function caseIndex(P,c){
  if(P.indexedCase===c)return P.caseIndex;
  if(P.gravid&&(c.normalCase==='placenta'||c.id==='placenta')){
    P.indexedCase=c;
    return P.caseIndex=gravidIndex(P)
  }
  let extra=P.lesions.get(c.id)||[];
  // A syndrome can combine lesions from anywhere in the drawing order.
  if(c.members)extra=[...new Set([c.id,...c.members])].flatMap(id=>P.lesions.get(id)||[]).sort((a,b)=>a.i-b.i);
  P.indexedCase=c;
  // A mass can also push normal organs aside. P.moved holds for a case a function that gives a Map from each such organ to the copy or copies that
  // stand in for it.
  const moved=new Map();
  if(P.moved)for(const id of [c.id,...(c.members||[])])if(P.moved[id])for(const [o,copy] of P.moved[id]())moved.set(o,copy);
  if(!extra.length&&!moved.size)return P.caseIndex=P.normalIndex;
  // Insert backwards so shared insertion points retain their original order.
  const all=P.normalIndex.all.slice();
  for(let j=extra.length-1;j>=0;j--)all.splice(extra[j].at,0,extra[j].o);
  return P.caseIndex=stripIndex(moved.size?all.flatMap(o=>moved.get(o)||o):all)
}
const emptyStrip=[];
// May a shape come within e mm of any point of a rect (centre cx, cy; half its sides hw, hh)? A grid's distance changes by at most 1.415 times
// the distance moved, so the rect is clear of the shape if the distance at its centre is more than e and 1.415 times its half-diagonal (and two
// steps of the grid, as it always was). A grid knows distance only as far as its band, so of a rect that is large beside the band (a tile at low
// power) the centre says nothing: such a rect is asked quarter by quarter, n times over at most. Otherwise every organ whose box held a low-power
// tile was a candidate in it, and every sample of the tile asked its distance to no purpose: half the tiles at 65 um per pixel had one.
function near(sh,cx,cy,hw,hh,e,n){
  const r=1.415*hyp(hw,hh),m=e+r+2*sh.h,v=sdf(sh,cx,cy);
  if(v>m)return false;
  if(v<e||n===0||m<sh.band)return true;   // (within reach at the centre; or asked often enough; or small enough for the centre to have told)
  hw/=2;hh/=2;n--;
  return near(sh,cx-hw,cy-hh,hw,hh,e,n)||near(sh,cx+hw,cy-hh,hw,hh,e,n)||near(sh,cx-hw,cy+hh,hw,hh,e,n)||near(sh,cx+hw,cy+hh,hw,hh,e,n)}
// Most tiles miss all the extra outlines. Use the same 1 mm margin as
// sample. Where any could reach, keep the original order and app numbers.
const tOutline=[],tApp=[];
let tCount=0;
function cullOutlines(L,apps,x0,y0,x1,y1){
  if(L)for(let i=0;i<L.length;i++){const a=L[i];
    if((a.sex===undefined||a.sex===gSex)&&x1>=a.x0-1&&x0<=a.x1+1&&y1>=a.y0-1&&y0<=a.y1+1){
      tOutline[tCount]=a;tApp[tCount++]=apps?i+1:0}}}
function cull(x0,y0,x1,y1,px){ // mm rect -> candidate organs (px: the pixel size the rect will be sampled at, if known)
  const P=plane(),index=activeDisease?caseIndex(P,activeDisease):P.normalIndex,
    L=y1-y0<=32?(index.strips.get(floor(y0/32))||emptyStrip):index.all,
    cx=(x0+x1)/2,cy=(y0+y1)/2,hw=(x1-x0)/2,hh=(y1-y0)/2,R=1.415*hyp(hw,hh);tcN=0;
  tCount=0;cullOutlines(P.more,false,x0,y0,x1,y1);cullOutlines(P.apps,true,x0,y0,x1,y1);
  for(let i=0;i<L.length;i++){const o=L[i];if(o.sex!==undefined&&o.sex!==gSex)continue;if(o.x1>=x0&&o.x0<=x1&&o.y1>=y0&&o.y0<=y1){
    if(!near(o.sh,cx,cy,hw,hh,o.ext,3))continue;   // nowhere in the rect near enough to draw
    if(o.tcl)o.tcl(o,cx,cy,R,px);   // (an organ that keeps lists of its own to cull for the rect)
    tc[tcN++]=o}}
  // The parts of the body redrawn with an outline of their own (P.sub), if the rect reaches any of them (P.tsub): for nearly every tile of the
  // slide it reaches none, and such a tile is drawn by sample(), which does not ask about them; the others by sampleS().
  P.tsub=null;const SB=P.sub;if(SB)for(let i=0;i<SB.length;i++){const a=SB[i];if(a.x1>=x0&&a.x0<=x1&&a.y1>=y0&&a.y0<=y1){P.tsub=SB;break}}
}
// Connected lumens. An organ with `join` (a list of lumen shapes) leaves out its wall wherever that would cross one of those lumens, so two tubes
// or vessels that each name the other meet as a branch instead of as two closed ends. An entry may be {sh, bx}: that lumen counts only inside the box
// bx (mm), for a tube that opens into another at one place and passes behind it at another. An organ with `under` (a list of organs) gives way wherever
// one of those would draw: the ureter and renal vessels pass into the kidney this way. (u.uR: how far from its own outline that organ draws, if less than its ext.)
function inAny(L,X,Y,d){const t=d<0?d:0;for(let k=0;k<L.length;k++){const j=L[k];if(j.sex!==undefined&&j.sex!==gSex||j.bx&&(X<j.bx[0]||Y<j.bx[1]||X>j.bx[2]||Y>j.bx[3]))continue;const f=sdf(j.sh||j,X,Y);if(f<t&&(!j.tie||f<t-j.tie))return true}return false}   // inside one of the lumens, and deeper in it than in the organ's own (j.tie: by more than this, mm, where two tubes decide between themselves: see J.ee in the tube)
function claims(u,X,Y){if(u.sex!==undefined&&u.sex!==gSex)return false;const d=sdf(u.sh,X,Y);return d<(u.uR||u.ext)&&!(u.join&&d>-(u.jm||0)&&inAny(u.join,X,Y,d))}
// app = index+1 of the appendage (a shape joined to the body outline) the point lies in, or 0
function tissueAt(x,y,px,dB,app,P){
  const X=x/1000,Y=y/1000,deep=dB<-1.2;gDb=dB;
  for(let i=0;i<tcN;i++){const o=tc[i];if(((o.app|0)!==app&&!o.any)||(!deep&&!o.open))continue;   // (o.any: an organ that runs on from the body into a part joined to it)
    const d=sdf(o.sh,X,Y);if(d<o.ext){
      if(o.join&&d>-(o.jm||0)&&inAny(o.join,X,Y,d))continue;                         // in its own wall (or mucosal folds) but inside the lumen it opens into
      if(o.under){let u=false;for(let k=0;k<o.under.length&&!u;k++)u=claims(o.under[k],X,Y);if(u)continue}   // gives way to something that passes through it
      gOrg=o.name;gLab='';if(o.fn(x,y,px,d,o)!==false)return}}
  gLab='';if(app){const a=P.apps[app-1];a.wall(x,y,px,dB,a)}else P.wall(x,y,px,dB);
}
// A part of the body redrawn with an outline of its own (a hand with its fingers apart where the body's outline has a mitten): within its box,
// from where its weight w rises above zero, distance is measured from its outline instead, the two eased together while the weight is below 1.
// (Asked only for a tile that reaches one of them (P.tsub, set in cull()), by sampleS(): sample(), which draws every other tile of the slide, does
// not know of them.)
function subOut(L,X,Y,dB){for(let i=0;i<L.length;i++){const a=L[i];if(X<a.x0||X>a.x1||Y<a.y0||Y>a.y1)continue;
  // Relief follows the original surface. A null result leaves this
  // location to the normal anatomy, including points deep to the lesion.
  if(a.relief){const d=a.relief(X,Y,dB);if(d===null)continue;gWs=a;return d}
  const w=a.w(X,Y);if(w<=0)continue;
  const ds=sdf(a.sh,X,Y);gWs=a;return w>=1?ds:dB+(ds-dB)*w}return dB}
// One sample: the stain at a point, as a colour (cR, cG, cB), and its names (gOrg, gLab).
function sample(x,y,px){
  gX=x;gY=y;gP=px;oH=0;oE=0;oR=0;oK=0;oY=0;oAmy=0;oMarker=0;gOrg='Glass';gLab='';cellEdge=cellTry;obEdge=false;fibN=0;
  const P=PL[gPl],X=x/1000,Y=y/1000,e=px/2000;let dB=sdf(P.body,X,Y),app=0;gWs=null;
  for(let i=0;i<tCount;i++){const a=tOutline[i];if(X<a.x0-1||X>a.x1+1||Y<a.y0-1||Y>a.y1+1)continue;
    const ds=sdf(a.sh,X,Y);if(ds<dB){dB=ds;app=tApp[i]}}
  if(dB>=e){cR=GL_R;cG=GL_G;cB=GL_B;return}
  tissueAt(x,y,px,dB<0?dB:0,app,P);
  if(cellWait){settleCell(sample,x,y,px);return}
  if(oH<0)oH=0;if(oE<0)oE=0;
  if(secDetail)sectionStain(x,y);
  if(stainMode)specialColor(x,y,px);
  else{
    cR=250*exp(-(0.65*oH+0.045*oE+0.06*oR+oK+0.10*oY));
    cG=248*exp(-(0.70*oH+0.85*oE+0.82*oR+oK+0.35*oY));
    cB=250*exp(-(0.29*oH+0.47*oE+0.70*oR+oK+0.85*oY));
  }
  if(dB>-e){const c=0.5-dB/(2*e);cR=GL_R+(cR-GL_R)*c;cG=GL_G+(cG-GL_G)*c;cB=GL_B+(cB-GL_B)*c}
}
// The same for a tile that reaches a part of the body redrawn with an outline of its own (P.tsub): sample(), line for line, but for the one that
// asks that outline. Two functions and not one that looks at P.tsub for itself: asked in only a few tiles of the slide, the question was no longer
// compiled into sample() but called, sample by sample, and the hand, which is those tiles, drew 2 to 4% more slowly than before. A change to
// either of the two is a change to both.
function sampleS(x,y,px){
  gX=x;gY=y;gP=px;oH=0;oE=0;oR=0;oK=0;oY=0;oAmy=0;oMarker=0;gOrg='Glass';gLab='';cellEdge=cellTry;obEdge=false;fibN=0;
  const P=PL[gPl],X=x/1000,Y=y/1000,e=px/2000;let dB=sdf(P.body,X,Y),app=0;gWs=null;
  dB=subOut(P.tsub,X,Y,dB);
  for(let i=0;i<tCount;i++){const a=tOutline[i];if(X<a.x0-1||X>a.x1+1||Y<a.y0-1||Y>a.y1+1)continue;
    const ds=sdf(a.sh,X,Y);if(ds<dB){dB=ds;app=tApp[i]}}
  if(dB>=e){cR=GL_R;cG=GL_G;cB=GL_B;return}
  tissueAt(x,y,px,dB<0?dB:0,app,P);
  if(cellWait){settleCell(sampleS,x,y,px);return}
  if(oH<0)oH=0;if(oE<0)oE=0;
  if(secDetail)sectionStain(x,y);
  if(stainMode)specialColor(x,y,px);
  else{
    cR=250*exp(-(0.65*oH+0.045*oE+0.06*oR+oK+0.10*oY));
    cG=248*exp(-(0.70*oH+0.85*oE+0.82*oR+oK+0.35*oY));
    cB=250*exp(-(0.29*oH+0.47*oE+0.70*oR+oK+0.85*oY));
  }
  if(dB>-e){const c=0.5-dB/(2*e);cR=GL_R+(cR-GL_R)*c;cG=GL_G+(cG-GL_G)*c;cB=GL_B+(cB-GL_B)*c}
}
// render a square tile: world origin (um), pixel size (um), n pixels per side, RGBA out
function renderTile(x0,y0,px,n,out){
  if(bxNow)return renderBiopsy(x0,y0,px,n,out);
  sectionLevel(px>250?px*0.5:px);
  { // a tile that lies wholly off the tissue is plain glass: no need to visit its pixels
    const P=plane(),cx=(x0+n*px*0.5)/1000,cy=(y0+n*px*0.5)/1000,rad=n*px*0.7072/1000+P.body.h;let far=sdf(P.body,cx,cy)>rad;
    for(let i=0;far&&i<P.apps.length;i++){const a=P.apps[i];if(a.sex!==undefined&&a.sex!==gSex)continue;if(sdf(a.sh,cx,cy)<=rad+a.sh.h)far=false}
    if(P.more)for(let i=0;far&&i<P.more.length;i++){const a=P.more[i];if(a.sex!==undefined&&a.sex!==gSex)continue;if(sdf(a.sh,cx,cy)<=rad+a.sh.h)far=false}
    if(P.sub)for(let i=0;far&&i<P.sub.length;i++){const a=P.sub[i];
      if(a.sh?sdf(a.sh,cx,cy)<=rad+a.sh.h:cx+rad>=a.x0&&cx-rad<=a.x1&&cy+rad>=a.y0&&cy-rad<=a.y1)far=false}
    if(far){for(let k=0,e=n*n*4;k<e;k+=4){out[k]=GL_R;out[k+1]=GL_G;out[k+2]=GL_B;out[k+3]=255}return}
  }
  const m=cellMargin(px);cull((x0-m)/1000,(y0-m)/1000,(x0+n*px+m)/1000,(y0+n*px+m)/1000,px);
  const ss=px>250?2:1,smp=plane().tsub?sampleS:sample;let k=0;
  for(let j=0;j<n;j++)for(let i=0;i<n;i++){
    if(ss===1){smp(x0+(i+0.5)*px,y0+(j+0.5)*px,px);out[k]=cR;out[k+1]=cG;out[k+2]=cB}
    else{let r=0,g=0,b=0;const q=px/ss;for(let b2=0;b2<ss;b2++)for(let a=0;a<ss;a++){smp(x0+i*px+(a+0.5)*q,y0+j*px+(b2+0.5)*q,q);r+=cR;g+=cG;b+=cB}
      out[k]=r/(ss*ss);out[k+1]=g/(ss*ss);out[k+2]=b/(ss*ss)}
    out[k+3]=255;k+=4}
}
function identify(x,y,px){
  bsProjection=null;sectionLevel(px);
  if(bxNow){
    // On the slide of a biopsy, whatever lies at that point of the section
    if(!bxFind(x/1000,y/1000))return {organ:'Glass',part:'',projected:null,rgb:[GL_R,GL_G,GL_B]};
    x=bxX;y=bxY
  }
  cull(x/1000-1,y/1000-1,x/1000+1,y/1000+1,px);(plane().tsub?sampleS:sample)(x,y,px);
  if(bxNow&&gLab==='Lumen'&&bxEmpty()){gOrg='Glass';gLab=''}
  return {organ:gOrg,part:gLab,projected:bsProjection,rgb:[cR,cG,cB]}}
const API={renderTile,identify,setPathology,setStain,setBiopsy,pathologies,stains,
  // The page draws and measures biopsies with these. Only surface() needs the anatomy.
  biopsy:{tools:BX_TOOLS,glass:BX_GLASS,lay:bxLay,fits:bxFits,cut:bxCut,surface:bxSurface,into:function(p,X,Y){bxAt(p,X,Y);return bxD>0?[bxX/1000,bxY/1000]:null},
    out:function(p,x,y){const a=x-p.x,b=y-p.y,u=a*p.c+b*p.s,v=b*p.c-a*p.s;return bxEdge(p,u,v)<0?bxOut(p,u,v):null}},
  setSex:function(v){v=v?1:0;if(v!==gSex){gSex=v;cellForget()}},
  setPlane:function(v){v=v===1?1:v===2?2:0;if(v!==gPl){gPl=v;cellForget()}},
  planes:['Coronal','Sagittal','Transverse']};
