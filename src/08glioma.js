// ===== diffuse gliomas of the right frontal lobe =====
// Three tumors with a mutation in IDH take the same place, so that one field can be compared among them, with the glioblastoma (08g_glioblastoma.js) and
// with normal brain: an oligodendroglioma (glio 1, 08oligo.js) and an astrocytoma of grade 2 or 3 (glio 2 and 3, 08astro.js). None has an edge. Tumor cells
// thin out among the cells of the brain over several millimeters, and the cortex, its layers and its vessels stay recognizable. The gyrus is broader
// and the sulci beside it are narrow.
//   glioFront  um inside the line where the tumor is half as dense as it gets, negative outside
//   glioLoad   how far the brain is taken over at a place, 0 to 1
//   glioHost   the share of the normal cells that are left there
// What belongs to one cell is settled once, at its middle, and kept in a table, so that all its points agree at every magnification.
const GLIO=['oligo','astro2','astro3'],GLNAME=['','Oligodendroglioma · ','Astrocytoma · ','Astrocytoma · '];
let glio=0;
function glioSelect(){glio=0;for(let k=0;k<3;k++)if(pathOn(GLIO[k]))glio=k+1}
const SW_GLIOMA={id:'oligo',x:[-58,-20.4],y:[17,60],by:0.66,side:-1,grid:null,how:(X,Y)=>sstep(1.28,0.62,glioOval(1000*X,1000*Y))};
function addGliomas(){
  const frame=mkShape(ellP(-37.5,43,23.5,16.5,0.44),2,0.6);
  for(const id of GLIO)NEW(add('Cerebrum',frame,0,glioMass,{path:id}))
}
function glioOval(x,y){const u=x+37500,v=y-43400,a=0.906*u+0.423*v,b=0.906*v-0.423*u;return hyp(a/17600,b/11400)}   // 1 on an oval round all three
function glioFront(x,y){
  const o=glio===1,u=x+(o?39400:34600),v=y-(o?42300:44300),a=0.906*u+0.423*v,b=0.906*v-0.423*u;
  return o?8300-hyp(0.57*a,b)+3000*(vnoiseK(40,a/4400,b/3600,17300)-0.5)+1500*(vnoiseK(41,a/1500,b/1250,17301)-0.5):
    8600-hyp(0.66*a,b)+3400*(vnoiseK(42,a/4700,b/3900,17302)-0.5)+1300*(vnoiseK(43,a/1600,b/1400,17303)-0.5)
}
function glioLoad(x,y){return sstep(-4700,glio===1?2400:2900,glioFront(x,y))}
function glioHost(load,dc){return 1-load*mix(0.22,0.78,sstep(2.3,3.1,dc))}
function glioMass(x,y,px){
  const X=x/1000,Y=y/1000;
  if(glioOval(x,y)>1.34||glioFront(x,y)<-4700)return false;
  const dc=cerDepth(X,Y,S.cortex);
  if(dc<0&&sdf(S.cortex.sh,X,Y)>=0)return false;   // (the broad gyri reach beyond the outline that the cerebrum has in Normal)
  gOrg='Cerebrum';cerebrumV(x,y,px,0,S.cortex,glio===1?oligoTissue:astroTissue)
}
// Is there room for a cell of radius r among the normal cells that are left? few: their share, dc: mm below the pia.
function glioRoom(x,y,r,dc,few){
  if(!pvClear(x,y,r))return false;
  if(dc<2.95){
    cxO=S.cortex;voro(x,y,46,0.9,113);
    if(h2(vI,vJ,1162)<few){const a=cxSite(vI,vJ);if(a.reach&&vF<=a.reach+r&&(vF<=a.base+r||vDx*a.x+vDy*a.y>0.7*vF))return false}}
  if(dc<3.4){
    voro2(x,y,24,0.9,116);
    if(vF<r+3.3&&h2(vI,vJ,120)<0.3*few||vF2<r+3.3&&h2(wI,wJ,120)<0.3*few)return false;
    voro(x,y,130,0.9,121);if(vF<r+5.4&&h2(vI,vJ,122)<0.4)return false}
  if(dc>2.3){voro2(x,y,17,0.9,117);if(vF<r+3.4&&h2(vI,vJ,118)<0.4*few||vF2<r+3.4&&h2(wI,wJ,118)<0.4*few)return false}
  return true
}
// ----- the cells of a tumor -----
// Places of a lattice (pitch GCP, by tumor). For each: i, j, state (0 no cell, 1 not settled, 2 it stands, -1 it gave way to a neighbor), middle, direction,
// half axes of the nucleus, radius of the body, stain and paleness of the nucleus, kind, and a number of its own.
const GC=14,GCP=[0,11.3,12.8,12.8];
let gcT=null,gcAge=-1;
function glioOpen(){
  if(!gcT){gcT=new Float64Array(4096*GC);cnT=new Float64Array(1024*8);ogS=new Float64Array(256*OSN);
    retainGeometry('oligo',()=>{gcT=cnT=ogS=GS_FELT.T=GS_FIBERS.T=null;gcAge=-1;gliFree()})}
  if(gcAge!==cellAge){gcAge=cellAge;gcT.fill(NaN);cnT.fill(NaN);ogS.fill(NaN)}
}
function gcRaw(i,j){
  const k=((i&255)+256*(j&15))*GC,T=gcT;
  if(T[k]===i&&T[k+1]===j)return k;
  const h=hi(i,j,17310+mn(glio,2)),P=GCP[glio],x=(i+0.5+((h&65535)/65536-0.5)*0.86)*P,y=(j+0.5+((h>>>16)/65536-0.5)*0.86)*P;
  T[k]=i;T[k+1]=j;T[k+2]=0;T[k+3]=x;T[k+4]=y;T[k+13]=h2(i,j,17315);
  if(glio===1)ogSeed(i,j,k,x,y);else astSeed(i,j,k,x,y);
  return k
}
function gcCell(i,j){
  const k=gcRaw(i,j),T=gcT;
  if(T[k+2]!==1)return k;
  // (A cell that needs fewer cells around it comes first. So a denser field keeps the cells of a looser one, and grade 3 those of grade 2.)
  const rank=gcRank(i,j),n=T[k+12]===3?2:1;let ok=2;
  for(let b=-n;b<=n;b++)for(let a=-n;a<=n;a++){
    if(!a&&!b||gcRank(i+a,j+b)<rank)continue;
    const q=gcRaw(i+a,j+b);if(!T[q+2])continue;
    const dx=T[q+3]-T[k+3],dy=T[q+4]-T[k+4];
    // (along the line between two nuclei each reaches as far as its ellipse does)
    if(dx*dx+dy*dy<(gcReach(k,dx,dy)+gcReach(q,dx,dy)+0.7)**2)ok=-1}
  T[k+2]=ok;return k
}
function gcRank(i,j){return 1-h2(i,j,GLOWN[glio])+1e-4*h2(i,j,17316)}
function gcReach(k,dx,dy){if(gcT[k+12]===3)return gcT[k+9];const T=gcT,l=hyp(dx,dy)||1,c=(dx*T[k+5]+dy*T[k+6])/l;return hyp(T[k+7]*c,T[k+8]*sqrt(mx(0,1-c*c)))}
// Is no tumor cell that stands within r um of a point?
function gcClear(x,y,r){
  const P=GCP[glio],I=floor(x/P),J=floor(y/P),T=gcT;
  for(let j=J-1;j<=J+1;j++)for(let i=I-1;i<=I+1;i++){
    const q=gcCell(i,j);
    if(T[q+2]===2){const dx=x-T[q+3],dy=y-T[q+4];if(hyp(dx,dy)<gcReach(q,dx,dy)+r)return false}}
  return true
}
// ----- branching capillaries -----
// Fine capillaries along the borders of a wide lattice, bent, fork at sharp angles and divide the tumor into small fields, like chicken wire. Some borders
// have none, and a vessel ends there in a round tip where it leaves the section. cnet finds the nearest: cnD um outside its wall (1e9 if none is near),
// cnS to one side of its middle, cnL along it, cnW half its width, cnZ its own number, cnC and cnE the direction.
let cnT=null,cnD=0,cnS=0,cnL=0,cnW=0,cnZ=0,cnC=1,cnE=0;
const CNP=104,cnX=new Float64Array(9),cnY=new Float64Array(9);
// Is there a capillary on the border between the seeds (i,j) and (k,l)? Half its width, or 0.
function cnEdge(i,j,k,l,x,y){
  const s=((i*7+j*59+k*211+l*13)&1023)*8,T=cnT;
  if(T[s]===i&&T[s+1]===j&&T[s+2]===k&&T[s+3]===l)return s;
  const z=hi(i*3+k*5,j*3+l*5,17320)/4294967296;
  T[s]=i;T[s+1]=j;T[s+2]=k;T[s+3]=l;T[s+5]=z;T[s+4]=h2(i*3+k*5,j*3+l*5,17321)<cnShare(x,y)?2.1+2.0*z*z:0;
  return s
}
function cnShare(x,y){const dc=cerDepth(x/1000,y/1000,S.cortex);return dc<0.1?0:(glio===1?0.84:0.42)*sstep(0.10,0.55,glioLoad(x,y))*(0.62+0.5*vnoise(x/1100,y/950,17322))*(dc<2.6?0.7:1)}
const cnI=new Int32Array(4),cnF=new Float64Array(4);
function cnet(x,y){
  cnD=1e9;
  const X=x+18*speck(y/57,x/57)+6.5*speck(x/26+9,y/26),Y=y+18*speck(x/57+40,y/57+13)+6.5*speck(y/26,x/26+5),a=floor(X/CNP),b=floor(Y/CNP),I=cnI,F=cnF;
  // the four nearest seeds
  F.fill(1e18);
  for(let n=0;n<9;n++){
    const i=a+n%3-1,j=b+(n/3|0)-1,h=hi(i,j,17323),u=(i+0.5+((h&65535)/65536-0.5)*0.84)*CNP,v=(j+0.5+((h>>>16)/65536-0.5)*0.84)*CNP,d=(u-X)**2+(v-Y)**2;
    cnX[n]=u;cnY[n]=v;
    let k=3;
    if(d>=F[3])continue;
    for(;k&&d<F[k-1];k--){F[k]=F[k-1];I[k]=I[k-1]}
    F[k]=d;I[k]=n}
  const far=k=>F[k]-F[0]>(k===1?40:60)*hyp(cnX[I[k]]-cnX[I[0]],cnY[I[k]]-cnY[I[0]]);
  if(far(1))return;   // (more than 20 um from the nearest border)
  // Three of them meet at a corner. Where a fourth is as near, two corners lie close together, and a border may be a short piece between them.
  const most=far(2)?2:F[3]-F[0]<24*hyp(cnX[I[3]]-cnX[I[0]],cnY[I[3]]-cnY[I[0]])?4:3;
  for(let q=1;q<mx(most,2);q++)for(let p=0;p<q;p++){
    let P=I[p],Q=I[q],t=1e9,v=-1e9,o=1;
    if(P>Q){const k=P;P=Q;Q=k}
    const dx=cnX[Q]-cnX[P],dy=cnY[Q]-cnY[P],l=hyp(dx,dy),c=-dy/l,s=dx/l,gx=(cnX[P]+cnX[Q])/2,gy=(cnY[P]+cnY[Q])/2,
      k=cnEdge(a+P%3-1,b+(P/3|0)-1,a+Q%3-1,b+(Q/3|0)-1,gx,gy),w=cnT[k+4];
    if(!w)continue;
    // how far the point lies from either end of this border, if one is near
    let ends=most===2?1:0;
    for(let r=0;most>2&&r<most;r++){
      if(r===p||r===q)continue;
      const R=I[r],ax=cnX[R]-cnX[P],ay=cnY[R]-cnY[P],D=2*(dx*ay-dy*ax),e=dx*dx+dy*dy,f=ax*ax+ay*ay,vx=cnX[P]+(ay*e-dy*f)/D,vy=cnY[P]+(dx*f-ax*e)/D;
      if(most===4){const k=I[6-p-q-r];if(hyp(cnX[k]-vx,cnY[k]-vy)<hyp(cnX[P]-vx,cnY[P]-vy))continue}
      // (the border runs on the side of the corner where P and Q are nearer than R)
      const out=ax*c+ay*s<0?1:-1,u=((X-vx)*c+(Y-vy)*s)*out;ends++;
      if(u<t){t=u;v=(vx-gx)*c+(vy-gy)*s;o=out}
    }
    if(!ends)continue;
    const g=((X-gx)*dx+(Y-gy)*dy)/l,d=(t>=0?abs(g):hyp(g,t))-w,was=cnD;
    if(d<was){cnS=g;cnW=w;cnZ=cnT[k+5];cnL=(X-gx)*c+(Y-gy)*s;cnC=c;cnE=s;cnV=v;cnO=o}
    cnD=was>50?d:sMin(was,d,7);   // (rounded where two of them meet)
  }
}
let cnV=0,cnO=1;   // where along it the nearest corner lies, and on which side of that corner the vessel runs
// Draws that capillary over what lies there. Returns the share of the pixel it takes.
function cnDraw(px,lab){
  const c=aa(-cnD,px);
  if(cellTry&&cnD<0)cellSeen=false;   // (a normal cell that it would cover in part is left out)
  if(c<=0)return 0;
  // Many are collapsed and show as a pink line. Others are open for a stretch, which narrows at its ends, and red cells pass there in single file. How far the
  // lumen stays from the outer face (shut) goes by the place alone, so that it runs on from one vessel into the next. Nuclei and red cells keep to the
  // stretch of vessel that they belong to, clear of its ends and of the corners.
  const f=det(px,1.2,5),wall=1.0,sd=floor(cnZ*1e6),shut=l=>wall+3*sstep(0.58,0.30,vnoise((gX-l*cnC)/33,(gY-l*cnE)/33,17326)),
    // (at: where along the vessel its middle lies, off: to which side of the axis, a and b its half axes)
    free=(k,seed,at,off,a,b)=>(at-cnV)*cnO>a+0.4&&(px>=CELL_PX||cellAsk(k,sd,seed,(cnL-at)*cnC+(cnS-off)*cnE,(cnL-at)*cnE-(cnS-off)*cnC,a,b,cnC,cnE,true)),open=aa(-cnD-shut(0),px);let E=mix(0.60,0.07,open),H=mix(0.10,0,open),R=0;
  if(open>0){const k=floor(cnL/7.4),z=hi(k,sd,17324),at=(k+0.5+0.12*((z>>>8&255)/255-0.5))*7.4,r=mn(3.1,cnW-shut(cnL-at)-0.1),q=(z&255)<128&&r>0.9?redCut(cnL-at,cnS,px,3.1,z,mn(0.95,r/3.1)):0;R=mix(0.30,(q>0||cellTry&&r>0.9&&(z&255)<128)&&free(k,17324,at,0,3,0.8*r)?1.25*sstep(0.9,1.2,r)*q:0,f)*open}
  let h=0;
  if(f){ // nuclei of the endothelium, on either side in turn
    const k=floor(cnL/15),z=hi(k,sd,17325),long=3.9+2.2*(z>>>24)/255,at=15*k+7.5+2*(7.2-long)*((z>>>8&255)/255-0.5),side=z&1024?1:-1,thick=mn(1.05+0.3*(z>>>16&255)/255,cnW-0.15);
    const off=side*(cnW-0.15-thick);
    if((z&255)<160)h=nucl(cnL-at,cnS-off,long,thick,1,0,px,1.95,0.22);
    if((h>0||cellTry&&(z&255)<160)&&!free(k,17325,at,off,long,thick))h=0;
    if(h>0){E=mix(E,0.36,nM*f);R*=1-nM*f}}
  H=mix(mix(0.24,0.03,open),mx(H*0.5,h),f);
  oE=mix(oE,E,c);oH=mix(oH,H,c);oR=mix(oR,R,c);oY*=1-c;oMarker*=1-c;
  if(gliStain===3)oMarker=mx(oMarker,0.86*nM*f*c*(h>0?1:0));
  if(gliStain>5&&h>0)gliProbe(floor(cnL/15),sd,cnL-(floor(cnL/15)+0.5)*15,cnS,4,1.3,nM*c,px,false);
  if(c>0.5)gLab=lab;
  return c
}
const GS_FELT=gliFine(4.6,9.2,0.42,17332),GS_FIBERS=gliFine(6.3,12.3,0.5,17330);
// A fibrillary ground: short, fine processes that cross in every direction over a soft mesh, and pale gaps between them. Mean 0.
function glioFelt(x,y,px){
  const w=det(px,0.9,3.6);
  if(!w)return 0;
  const u=x+1.5*speck(y/8,x/8),v=y+1.5*speck(x/8+31,y/8+17),f=det(px,0.7,1.6);
  return w*((0.13-0.06*f)*(c01(1-4*abs(speck(0.231*u+0.139*v,0.231*v-0.139*u)))+c01(1-4*abs(speck(0.087*u-0.273*v+50,0.087*v+0.273*u+9)))-0.456)
    +(f?0.20*f*(gliStrands(x,y,px,GS_FELT)-0.216):0)+0.12*speck(x/1.7,y/1.7)+0.07*speck(x/4.1,y/4.1)-0.07*(sstep(0.1,0.75,speck(0.083*x+0.031*y+21,0.083*y-0.031*x))-0.166))
}
// What GFAP shows of that ground: fine processes that lie across one another.
function glioFibers(x,y,px){const w=det(px,1.2,4);return w?mix(0.246,0.15+0.58*gliStrands(x,y,px,GS_FIBERS),w):0.246}
// ----- the same cells from farther off -----
// Where a nucleus is no wider than a pixel, each cell is a dot on its place of the lattice. s: the share of the places that hold one. The cells with the
// lowest numbers are those that stand when neighbors compete, so the dots are where the close view has its cells, without asking for their room.
// gdN: the share of the pixel that nuclei of radius r take, gdM: what the marker adds (R: the radius of a body, for a stain of the cytoplasm).
let gdN=0,gdM=0,gdH=1;   // (gdH: how much of the blue of those nuclei is left under the brown)
const GLOWN=[0,17360,17410,17410];
function glioDots(x,y,px,s,r,R){
  const P=GCP[glio],sd=17310+mn(glio,2),own=GLOWN[glio],I=floor(x/P),J=floor(y/P),mark=immuneStain&&gliStain!==1,a=gliStain===2?R:r;
  gdN=gdM=0;
  for(let j=J-1;j<=J+1;j++)for(let i=I-1;i<=I+1;i++){
    if(h2(i,j,own)>=s)continue;
    const h=hi(i,j,sd),X=(i+0.5+((h&65535)/65536-0.5)*0.86)*P,Y=(j+0.5+((h>>>16)/65536-0.5)*0.86)*P,d=hyp(x-X,y-Y);
    gdN+=discShare(d,r,px);
    if(mark)gdM+=discShare(d,a,px)*glioTint(X,Y,h2(i,j,17315))
  }
}
// How strongly the cell at (X,Y) takes up the marker that is on, by its own number z: in its nucleus, or for IDH1 in its body.
function glioTint(X,Y,z){
  const i=floor(X*4),j=floor(Y*4);
  if(gliStain===2)return 0.42+0.42*z;
  if(gliStain===3)return glio===1?0.52+0.34*h2(i,j,17381):0;
  if(stainMode==='p53')return glio===1?h2(i,j,17382)<0.035?0.3+0.4*z:0.02:h2(i,j,17382)<0.86?0.60+0.38*z:0.05;
  return stainMode==='ki67'&&h2(i,j,17383)<(glio===1?0.028:glio===3?0.095:0.022)?0.68+0.3*z:0
}
// Nuclei and marker from farther off: dots up to 16 um per pixel, and beyond that their mean. n: cells for each um2, s: their share of the places,
// A and B: the area of a nucleus and of a body, tint: the mean of the marker. lost, here: the share of the cells that room is left for, on the whole and at
// this point.
function glioFar(x,y,px,n,s,A,B,tint,lost=1,here=1){
  const w=det(px,16,28),mark=immuneStain&&gliStain!==1;gdN=gdM=0;
  if(w)glioDots(x,y,px,s,sqrt(A/PI),sqrt(B/PI));
  const more=n-(w?s/GCP[glio]/GCP[glio]:0);   // (the cells round the neurons are not on the lattice)
  const uneven=px<150?1+0.5*speck(x/47,y/47)*det(px,60,150):1;
  gdN=mn(0.94,mix(lost*n*A*uneven,here*(gdN+more*A),w));   // (dots of neighbors can add up to more than the pixel)
  if(mark){const a=gliStain===2?B:A;gdM=mix(lost*n*a*tint*uneven,here*(gdM+more*a*tint),w)}
  if(gliStain===2)gdM=tint*(1-exp(-gdM/tint));   // (bodies that touch share their place)
  gdH=nuclearStain&&gdN>1e-4?1-0.74*mn(1,gdM/gdN):1
}
