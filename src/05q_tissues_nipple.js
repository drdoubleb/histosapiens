// ===== nipple and areola (sagittal slide, female) =====
// The nipple stands on the breast's outline. Its skin and the areola's are thin-keratinised, deeply pigmented in the basal layer, hairless but for the
// tiny hairs of large sebaceous glands, and thrown into fine furrows on the nipple. The stroma is dense, with bundles of smooth muscle: in the
// nipple some run along it and some round it (cut across here), under the areola some run out from the nipple and some round it. The lactiferous
// ducts open at the tip, each lined for its last millimetre or two by the epidermis turned in, and plugged with keratin; below that their lining is
// two cells thick. Under the base of the nipple each widens into a lactiferous sinus, then tapers into a terminal duct
// within a lobule. A few acini open into the duct in this plane. In the areola stand the areolar (Montgomery) glands: a lobule like the breast's, deep in the dermis, whose duct
// rises to the surface with a sebaceous gland on either side of it; and eccrine sweat glands, as in other skin.
// Everything is laid out in the nipple's own frame: u, mm out along its axis from the breast's surface; v, mm across it.
let npO=null;
let npA=0,npI=0,npR=0;   // the duct last looked up: um along it from its opening, which one, and its radius there
let skPg=1,skTk=1;       // for skin: how much pigment its basal layer holds, and how thick its epidermis is, as multiples of the usual
const NPW=5.6,NPH=9.5,NPA=14;   // the nipple's half-width and height, and how far the areola reaches beyond it (mm)
const SKPY=0.03,ARE=0.354,ARH=0.124;   // what the areola's pigment comes to over the whole epidermis, from far off (measured)
// The terminal duct wall is measured along its middle (um), so both rows of nuclei
// can turn the lips of the acini. One profile serves the five lobules, turned
// with each duct, with the intervening acini in cross section as elsewhere.
function brTip(){
  return mkShape(crSpline([[-285,-13],[-250,-13],[-216,-13],[-196,-14],[-182,-23],[-181,-40],[-168,-52],[-151,-47],[-147,-32],[-151,-18],
    [-138,-11],[-100,-14],[-81,-13],[-69,-21],[-66,-38],[-58,-57],[-41,-61],[-30,-48],[-35,-30],[-41,-18],[-29,-12],[-9,-19],
    [7,-18],[18,-6],[16,9],[3,18],[-23,13],[-64,11],[-83,17],[-92,27],[-94,43],[-109,52],[-126,49],[-133,35],[-128,19],
    [-143,12],[-176,13],[-216,13],[-250,13],[-285,13],[-296,0]],true,2),40,1.5,true)
}
function nipBuild(c,ax,ay){ // c: the breast's outline (flat list of points); (ax,ay): where the nipple stands
  const n=c.length/2,cum=new Float64Array(n+1);let bi=0,bd=1e9,gx=0,gy=0;
  for(let i=0;i<n;i++){const j=(i+1)%n;cum[i+1]=cum[i]+hyp(c[j*2]-c[i*2],c[j*2+1]-c[i*2+1]);const d=hyp(c[i*2]-ax,c[i*2+1]-ay);if(d<bd){bd=d;bi=i}gx+=c[i*2]/n;gy+=c[i*2+1]/n}
  const at=s=>{let k=bi;while(k>0&&cum[k]>s)k--;while(k<n-1&&cum[k+1]<s)k++;const j=(k+1)%n,t=(s-cum[k])/(cum[k+1]-cum[k]);return [c[k*2]+(c[j*2]-c[k*2])*t,c[k*2+1]+(c[j*2+1]-c[k*2+1])*t]};
  const s0=cum[bi],M=NPW+4,o=at(s0),p0=at(s0-3),p1=at(s0+3);let tx=p1[0]-p0[0],ty=p1[1]-p0[1];{const l=hyp(tx,ty);tx/=l;ty/=l}
  let nx=ty,ny=-tx;if((o[0]-gx)*nx+(o[1]-gy)*ny<0){nx=-nx;ny=-ny}
  // the new stretch of outline: the old one, raised along its own normal by the nipple's profile; then evenly spaced and smoothed, which rounds the foot and the shoulder
  let Q=[];for(let s=-M;s<=M+1e-9;s+=0.1){const b=at(s0+s),a=at(s0+s-1.5),e=at(s0+s+1.5);let ux=e[0]-a[0],uy=e[1]-a[1];const l=hyp(ux,uy);ux/=l;uy/=l;let mx_=uy,my=-ux;if(mx_*nx+my*ny<0){mx_=-mx_;my=-my}
    const q=abs(s)/NPW,h=q<1?NPH*Math.pow(1-Math.pow(q,3.2),1/3.2):0;Q.push([b[0]+mx_*h,b[1]+my*h])}
  {const R=[Q[0]];let acc=0;for(let i=1;i<Q.length;i++){let ax0=Q[i-1][0],ay0=Q[i-1][1];const l=hyp(Q[i][0]-ax0,Q[i][1]-ay0);let d=0.2-acc;while(d<=l){R.push([ax0+(Q[i][0]-ax0)*d/l,ay0+(Q[i][1]-ay0)*d/l]);d+=0.2}acc=l-(d-0.2)}
    R.push(Q[Q.length-1]);Q=R;for(let k=0;k<22;k++){const w=Q.map(p=>p.slice());for(let i=1;i<Q.length-1;i++){Q[i][0]=(w[i-1][0]+2*w[i][0]+w[i+1][0])/4;Q[i][1]=(w[i-1][1]+2*w[i][1]+w[i+1][1])/4}}}
  const poly=[];for(let i=0;i<n;i++)if(cum[i]<s0-M)poly.push(c[i*2],c[i*2+1]);for(const p of Q)poly.push(p[0],p[1]);for(let i=0;i<n;i++)if(cum[i]>s0+M)poly.push(c[i*2],c[i*2+1]);
  const O={ox:o[0],oy:o[1],nx,ny,tx,ty,poly,ducts:[],mg:[]},P=(u,v)=>[o[0]+nx*u+tx*v,o[1]+ny*u+ty*v];
  // Follow the fan to five lobules of the breast's own lattice in this section.
  // The last millimetre is straight, with a narrow lumen entering the lobule.
  const S=[],lobules=[[-24,101],[-25,103],[-25,104],[-26,106],[-28,108]];
  const tip=O.tip=brTip(),start=sarc(tip,-240,-13),end=sarc(tip,-240,13);
  for(let i=-2;i<=2;i++){const hh=h2(i,3,782),o1=i*1.3,C=[P(NPH+0.7,o1),P(NPH-2.5,o1),P(4,o1*1.05),P(0.5,o1*1.2),P(-3,o1*1.9+0.5*(hh-0.5)),P(-7.5,o1*3.1),P(-12,o1*4.4+1.5*(hh-0.5))];
    const [li,lj]=lobules[i+2],h=hi(li,lj,492);
    const ex=4.2*(li+0.5+((h&65535)/65536-0.5)*0.9),ey=4.2*(lj+0.5+((h>>>16)/65536-0.5)*0.9);
    const [x0,y0]=C[C.length-1],r=hyp(ex-x0,ey-y0),ux=(ex-x0)/r,uy=(ey-y0)/r;
    C.push([ex-ux,ey-uy]);
    const pts=crSpline(C,false,0.35);pts.push(ex,ey);
    const m=pts.length/2,ar=new Float64Array(m);
    for(let k=1;k<m;k++)ar[k]=ar[k-1]+hyp(pts[k*2]-pts[k*2-2],pts[k*2+1]-pts[k*2-1]);
    const Lt=ar[m-1],rs=0.5+0.35*h2(i,5,782),K=[0,0.085,1.6,0.13,NPH-1,0.16,NPH+2.2,0.3,NPH+5,rs,NPH+8.5,0.42,NPH+12.5,0.2,Lt-4,0.083,Lt-1.25,0.007,Lt,0.007]; // luminal radius by distance from the opening (mm)
    const rad=a=>{let q=0;while(q<K.length-4&&a>K[q+2])q+=2;return mix(K[q+1],K[q+3],sstep(K[q],K[q+2],a))};
    for(let k=0;k<m-1;k++)S.push(pts[k*2]*1000,pts[k*2+1]*1000,pts[k*2+2]*1000,pts[k*2+3]*1000,ar[k]*1000,(ar[k+1]-ar[k])*1000,rad(ar[k])*1000,rad(ar[k+1])*1000,i+2);
    // Fit a whole count of outer cells round the tip to meet the rows
    // on both sides of the straight part, whose spacing is 13 and 6.5 um.
    const a=Lt*1000-240,scale=(13*Math.round((2*a+end-start)/13)-2*a)/(end-start);
    O.ducts.push({ex:ex*1000,ey:ey*1000,L:Lt*1000,ux,uy,scale,offset:a-scale*start})}
  // a grid over them: for each half-millimetre cell, the pieces of duct within 1.2 mm of it
  let x0=1e9,y0=1e9,x1=-1e9,y1=-1e9;const ns=S.length/9;for(let k=0;k<ns;k++){x0=mn(x0,mn(S[k*9],S[k*9+2]));x1=mx(x1,mx(S[k*9],S[k*9+2]));y0=mn(y0,mn(S[k*9+1],S[k*9+3]));y1=mx(y1,mx(S[k*9+1],S[k*9+3]))}
  const gh=500,pad=2600;x0-=pad;y0-=pad;x1+=pad;y1+=pad;const gnx=Math.ceil((x1-x0)/gh),gny=Math.ceil((y1-y0)/gh),cells=[];for(let k=0;k<gnx*gny;k++)cells.push([]);
  for(let k=0;k<ns;k++){const reach=mx(S[k*9+6],S[k*9+7])+1250+gh*0.71,a0=S[k*9],b0=S[k*9+1],a1=S[k*9+2],b1=S[k*9+3];
    for(let j=mx(0,floor((mn(b0,b1)-reach-y0)/gh));j<=mn(gny-1,floor((mx(b0,b1)+reach-y0)/gh));j++)for(let i=mx(0,floor((mn(a0,a1)-reach-x0)/gh));i<=mn(gnx-1,floor((mx(a0,a1)+reach-x0)/gh));i++)
      if(segD(x0+(i+0.5)*gh,y0+(j+0.5)*gh,a0,b0,a1,b1)<reach)cells[j*gnx+i].push(k)}
  const off=new Int32Array(gnx*gny+1);let tot=0;for(let k=0;k<gnx*gny;k++){off[k]=tot;tot+=cells[k].length}off[gnx*gny]=tot;const seg=new Int16Array(tot);for(let k=0,q=0;k<gnx*gny;k++)for(const v of cells[k])seg[q++]=v;
  O.g={x0,y0,h:gh,nx:gnx,ny:gny,off,seg,S:new Float64Array(S),x1:x0+gnx*gh,y1:y0+gny*gh};
  return O}
// um outside the lumen of the nearest lactiferous duct (below zero inside it); 1e9 if none is within about a millimetre.
// Each kind of call (k: 0 a pixel, asked twice; 1 the middle of a lobule, 2 of a fat cell, 3 of a bundle or cell) asks about the same point again and again:
// the last answer for each kind is kept (NDC) and given again, with npA, npI and npR, only for the very same point.
const NDC=new Float64Array(24).fill(NaN);
function nipDuctD(x,y,k){const o=(k|0)*6,C=NDC;let d=C[o+2];
  if(C[o]!==x||C[o+1]!==y){d=nipDuctD0(x,y);C[o]=x;C[o+1]=y;C[o+2]=d;C[o+3]=npA;C[o+4]=npI;C[o+5]=npR}
  else if(d<1e9){npA=C[o+3];npI=C[o+4];npR=C[o+5]}   // (from beyond the ducts' reach nothing is left in npA, npI, npR, now or then)
  return d}
function nipDuctD0(x,y){const g=npO.g;if(x<g.x0||y<g.y0||x>=g.x1||y>=g.y1)return 1e9;
  const c=floor((y-g.y0)/g.h)*g.nx+floor((x-g.x0)/g.h),S=g.S,sg=g.seg;let best=1e9;
  for(let k=g.off[c],e=g.off[c+1];k<e;k++){const q=sg[k]*9,ax=S[q],ay=S[q+1],ex=S[q+2]-ax,ey=S[q+3]-ay,u=((x-ax)*ex+(y-ay)*ey)/(ex*ex+ey*ey),t=c01(u),r=S[q+6]+(S[q+7]-S[q+6])*t,d=hyp(x-ax-t*ex,y-ay-t*ey)-r;
    if(d<best){best=d;npA=S[q+4]+t*S[q+5];npI=S[q+8];npR=r}}
  // Keep the distance from the lumen continuous where the straight terminal duct
  // enters its branched end. Use the same outline to keep other acini whole.
  if(best<135){
    const D=npO.ducts[npI];
    if(npA>D.L-240){
      const u=(x-D.ex)*D.ux+(y-D.ey)*D.uy,v=((y-D.ey)*D.ux-(x-D.ex)*D.uy)*(npI%2?-1:1),tip=npO.tip;
      const d=sdf(tip,u,v);
      if(d<tip.band){best=d+6;if(abs(d)<9)npA=D.offset+D.scale*sarc(tip,u,v)}
    }}
  return best}
// keratinised squamous epithelium, layer for layer as the epidermis is drawn: t um along it, d um below its surface, J where it ends, kr its keratin
function epiK(t,d,px,x,y,J,kr){
  if(d<kr){gLab='Stratum corneum';const tt=d+2.2*sin(t/7.5)+1.3*sin(t/3.1+d*0.8),l=abs(sin(tt*PI/3.7));oE+=mix(0.3,0.03+0.6*sstep(0.72,0.95,l),det(px,0.6,3));return}
  if(d-kr<4.5){gLab='Stratum granulosum';oE+=0.55;oH+=mix(0.75,0.4+0.9*vnoise(x/1.5,y/1.5,212),det(px,0.5,2));return}
  if(J-d<8.5){gLab='Stratum basale';oE+=0.55;oH+=0.2;const k=floor(t/6.3),f=t-(k+0.5)*6.3;oH+=mix(0.8,nucl((J-d)-4.4,f,3.4,2.1,1,0,px,2,0.3),det(px,1.5,5));
    oY+=0.55*sstep(0.5,0.85,vnoise(x/2.4,y/2.4,213))*sstep(8.5,4.5,J-d)*det(px,1,5)+(skPg-1)*(0.16+0.25*vnoise(x/2.4,y/2.4,213));return}
  gLab='Stratum spinosum';const tq=(d-kr)/(J-kr),fl=1+1.6*(1-tq)*(1-tq),v=(d-kr)+1.6*(J-kr)*(1-(1-tq)*(1-tq)*(1-tq))/3,w=det(px,2,7);voroB(t,v,10.5,0.85,214);
  const dsd=d-vDy/fl;oE+=0.66-0.25*line(vB,0.45,px)*w;oH+=0.12+mix(0.32,dsd>kr+7.6&&dsd<J-11.2?nucl(vDx,vDy/fl,3,2.6/sqrt(fl),1,0,px,1.7,0.5):0,w);if(skPg>1)oY+=(skPg-1)*0.1*sstep(22,8.5,J-d)}
const NDE=0.5,NDH=0.2;   // the wall of a duct, two cells thick, once its nuclei cannot be told apart
// A lactiferous duct, if this point is in one or in its wall. dep: um below the skin.
function nipDuct(x,y,px,dep){
  const gd=nipDuctD(x,y);if(gd>150)return false;
  const arc=npA,sq=sstep(1900,1300,arc),T=mix(12+9*sstep(15,85,npR),72,sq),Tf=mx(T,px*0.9);   // (seen from far off the wall is drawn a pixel wide, and as much paler)
  if(gd>(T+Tf)/2)return false;
  if(gd<=(T-Tf)/2){gOrg=arc<NPH*1000+1500?'Nipple':'Breast';
    if(-gd>npR*sstep(1200,2400,arc)&&arc<2400){gLab='Keratin plug';   // (the plug of keratin in its mouth, tapering away inwards)
      const l=abs(sin((gd+2.5*sin(arc/9))*PI/4.1));oE+=mix(0.26,0.05+0.5*sstep(0.7,0.95,l),det(px,0.6,3));return true}
    gLab=npR>300?'Lactiferous sinus':npR<42?'Terminal duct · lumen':'Lactiferous duct · lumen';oE+=0.045+0.05*vnoise(x/60,y/60,783)*sstep(0,-200,gd);return true}
  if(gd>dep)return false;   // (nearer the skin's surface than the duct's: the epidermis there is the skin's own, and the two meet at the lip)
  gOrg=arc<NPH*1000+1500?'Nipple':'Breast';const dl=T/Tf,e0=oE,h0=oH,y0=oY;
  if(sq>0){const p0=skPg;skPg=1+2.6*sq;epiK(arc,mx(0,gd),px,x,y,T,12*sq);skPg=p0;if(gLab!=='Stratum corneum')gLab='Lactiferous duct · squamous lining'}
  else{
    gLab=npR<42?'Terminal duct':'Lactiferous duct';oE+=NDE;
    const f=arc-6.5*Math.round(arc/6.5),f2=arc-13*Math.round(arc/13);
    const inner=nucl(gd-T*0.37,f,2.9,2.4,1,0,px,1.8,0.4),outer=nucl(gd-T*0.82,f2,1.3,4,1,0,px,2,0.2);
    const w=det(px,1.5,5),fine=sstep(75,15,npR)*(1-w);
    oH+=0.05+mix(NDH-0.05,mx(inner,outer),w)+0.23*fine;
    oE-=0.071*fine;oY+=0.028*fine;
    if(px<=2&&mx(inner,outer)>0.7)gLab=outer>inner?'Myoepithelial cell':'Luminal epithelial cell'}
  if(dl<1){ // A subpixel terminal wall shares a pixel with pale lumen and loose stroma.
    const end=sstep(42,12,npR)*(1-dl);
    oE=e0+(oE-e0)*dl+(1-dl)*0.3-0.164*end;oH=h0+(oH-h0)*dl+0.025*end;oY=y0+(oY-y0)*dl}
  return true}
// Where the breast's own tissue must give way to these ducts: m um to spare round them, except the five lobules they enter
function nipClear(cx,cy,m,isDuct){if(!npO||gSex)return true;const d=nipDuctD(cx,cy,1);if(d>m)return true;
  const D=npO.ducts[npI];return !isDuct&&hyp(cx-D.ex,cy-D.ey)<1}
// A bundle of smooth muscle at a point, if one lies there: how far inside its rounded outline the point is (um; below zero outside any). Each is
// whole: there or not by where its own middle lies. npL: 1 if it is cut along (then npU, npV: um along it and across it).
let npL=0,npU=0,npV=0;
function nipMus(x,y){const O=npO,X=x/1000-O.ox,Y=y/1000-O.oy,u=(X*O.nx+Y*O.ny)*1000,v=(X*O.tx+Y*O.ty)*1000,core=abs(v)<(NPW+0.5)*1000&&u>-2200;
  for(let pass=0;pass<2;pass++){const inC=pass===0;if(inC&&!core&&abs(v)>(NPW+0.8)*1000)continue;
    if(inC)voroB(u/2.4,v,165,0.8,784,18);else voroB(u,v/2.4,150,0.8,785,18);
    const d=vBS-9,cu=inC?u-vDx*2.4:u-vDx,cv=inC?v-vDy:v-vDy*2.4,ci=vI,cj=vJ;if(d<=0)continue;
    if(inC!==(abs(cv)<(NPW+0.5)*1000-(inC?120:-200)&&cu>-2200+(inC?150:-1e9)))continue;
    const cx=(O.ox+(cu*O.nx+cv*O.tx)/1000)*1000,cy=(O.oy+(cu*O.ny+cv*O.ty)/1000)*1000,cd=-sdf(O.sh,cx/1000,cy/1000)*1000;
    if(inC){if(cd<420||h2(ci,cj,786)>0.5)continue}
    else{const wa=sstep((NPW+NPA)*1000,(NPW+NPA-3)*1000,abs(cv));if(cd<520||cd>1700||h2(ci,cj,787)>0.4*wa)continue;
      if(nipMgNear(sarc(O.sh,cx/1000,cy/1000)*1000,560))continue;
      voro(cx,cy,1700,0.9,217);if(h2(vI,vJ,218)<SWP&&vF<260)continue}   // (clear of any sweat gland)
    if(nipDuctD(cx,cy,3)<130)continue;
    npL=h2(ci,cj,788)<0.55?1:0;npU=inC?u:v;npV=inC?v:u;return d}
  return -1}
function nipMgNear(s,m){const G=npO.mg;for(let k=0;k<G.length;k++)if(abs(s-G[k])<m)return true;return false}
// An areolar (Montgomery) gland, if this point is in one. s: um along the skin; dep: um below it
function nipMg(x,y,px,s,dep){const G=npO.mg,sh=npO.sh;
  for(let k=0;k<G.length;k++){const ds=s-G[k];if(abs(ds)>560)continue;
    const R=400+50*h2(k,1,789),cd=1340,r=hyp(ds,dep-cd);
    // Let the two side branches cross the wall of the collecting duct.
    const side=ds<0?-1:1,radius=150+30*h2(k,side+3,789),branch=abs(dep-390),offset=abs(ds);
    if(branch<6&&offset>=7&&offset<58){gOrg='Areola';gLab='Sebaceous duct';sebOil(x,y,px);return true}
    if(dep>95&&dep<cd-R+60&&offset<27){gOrg='Areola';if(abs(ds)<7){gLab='Areolar gland · duct';oE+=0.05;return true}
      gLab='Areolar gland · duct';oE+=NDE;const f=dep-6.5*Math.round(dep/6.5);oH+=0.05+mix(NDH-0.05,nucl(abs(ds)-13.5,f,2.9,2.4,1,0,px,1.8,0.4),det(px,1.5,5));return true}
    if(dep<=95&&offset<7+5*sstep(42,0,dep)){gOrg='Areola';gLab='Areolar gland · opening';oE+=0.04;return true}
    const di=ellIn(dep-470,offset-100,radius,60);
    if(di>0){
      gOrg='Areola';gLab='Sebaceous gland';
      sebAcinus(x,y,px,dep-470,offset-100,radius,60,mx(di,offset<100?12-branch:0),hyp(branch,mx(0,offset-85)),false);return true}
    if(branch<13&&offset<70){gOrg='Areola';gLab='Sebaceous duct';sebWall(offset,dep-390,px,6,7);return true}
    if(r<R*1.25){ // the lobule: acini in loose stroma, each acinus whole
      const Ro=R*lobO(x,y);if(r>=Ro)continue;gOrg='Areola';
      if(px>16){const wl=det(px,16,40);if(wl<=0){gLab='Areolar (Montgomery) gland';oE+=ARE;oH+=ARH;return true}}
      const e0=oE,h0=oH;
      voroB(x,y,64,0.75,495);const rr=vF,ax=vDx,ay=vDy,ai=vI,aj=vJ,R2=cellInr(ai,aj,64,0.75,495)*(0.6+0.22*h2(ai,aj,502)),cX=(x-ax)/1000,cY=(y-ay)/1000;
      if(rr<R2&&R*lobO(x-ax,y-ay)-hyp(sarc(sh,cX,cY)*1000-G[k],-sdf(sh,cX,cY)*1000-cd)>R2+10){const th=atan2(ay,ax),sd=ai*5+aj;
        if(rr<R2-11){gLab='Areolar gland · acinar lumen';oE+=0.06+(h2(ai,aj,496)<0.3?0.35:0)}
        else{gLab='Areolar gland · acinus';oE+=0.5;oH+=0.06+mix(0.4,mx(ringN(th,rr,-rr,-(R2-6.5),Math.max(6,Math.round(TAU*R2/6.5)),2.6,2.4,px,1.8,0.4,sd),ringN(th,rr,-rr,-(R2-1.6),Math.max(5,Math.round(TAU*R2/11)),1,3.2,px,2,0.2,sd+3)),det(px,1.5,5))}}
      else{gLab='Areolar gland · stroma';fibro(x,y,px,mix(0.3,0.74,sstep(Ro-60,Ro,r)),219);cellsN(x,y,px,14,0.3*sstep(Ro,Ro-60,r),2.3,1.8,0.3,497)}
      if(px>16){const wl=det(px,16,40);oE=e0+mix(ARE,oE-e0,wl);oH=h0+mix(ARH,oH-h0,wl);if(wl<0.5)gLab='Areolar (Montgomery) gland'}
      return true}}
  return false}
// The skin of the nipple and the areola and what lies under it; false where the breast's own wall is to draw the point.
function nipple(x,y,px,dep,a,der){   // der: the point lies in the dermis and not in the breast under it
  const O=npO,X=x/1000,Y=y/1000,dx=X-O.ox,dy=Y-O.oy,u=dx*O.nx+dy*O.ny,v=dx*O.tx+dy*O.ty,av=abs(v);
  if(av>NPW+NPA+3||u<-12)return false;
  const wA=sstep(NPW+NPA+1.3,NPW+NPA-1.3,av+0.8*(vnoise(x/1500,y/1500,790)-0.5)),core=av<NPW+0.5&&u>-2.2,wN=sstep(NPW+1.6,NPW+0.4,av)*sstep(-0.6,0.8,u);
  if(wA<=0&&!core)return false;
  if(!core&&!der)return false;
  const s=sarc(a.sh,X,Y)*1000;let d2=dep;
  if(wN>0){d2=dep-75*wN*(0.5+0.5*sin(TAU*s/520+3*vnoise(s/800,5,791)));if(d2<0){gOrg='Nipple';gLab='Surface furrow';oK+=0.0035;oH+=0.008;return true}}   // fine furrows of the nipple's skin
  if(!core&&wA>0.3&&nipMg(x,y,px,s,dep))return true;
  if(core&&d2>=700){gOrg='Nipple';if(nipBun(x,y,px,dep))return true;gLab='Dense fibrous stroma';fibro(x,y,px,0.74,219);return true}
  skPg=1+2.6*wA;skTk=1+0.5*wA;npZ=1;skHk=nipBun;skin(x,y,px,d2,X,Y,false,a.sh,core?mix(1900,800,wN):1900);skPg=1;skTk=1;npZ=0;skHk=null;if(gLab==='Smooth muscle')gOrg='Areola';
  if(wA>0.5)gOrg=wN>0.5?'Nipple':'Areola';
  return true}
let npZ=0;
function nipEcc(cx,cy){const X=cx/1000,Y=cy/1000,O=npO,dx=X-O.ox,dy=Y-O.oy;if(abs(dx*O.tx+dy*O.ty)<NPW+1.9)return true;return nipMgNear(sarc(O.sh,X,Y)*1000,700)}   // no sweat gland in the nipple, nor through an areolar gland
// Fat keeps clear of the lactiferous ducts, and there is none in the nipple or straight behind it, where the ducts gather in dense stroma.
function nipFat(fx,fy){if(nipDuctD(fx,fy,2)<=150)return false;const O=npO,dx=fx/1000-O.ox,dy=fy/1000-O.oy,u=dx*O.nx+dy*O.ny,v=dx*O.tx+dy*O.ty;
  return !(abs(v)<NPW+2+0.9*(vnoise(fx/1300,fy/1300,792)-0.5)*4&&u>-7.5)}
// Behind the nipple the breast's stroma is as dense as the nipple's own, and eases to the breast's usual over a few millimetres (0 to 1).
function nipCol(x,y){const O=npO,dx=x/1000-O.ox,dy=y/1000-O.oy;return sstep(NPW+4,NPW+0.5,abs(dx*O.tx+dy*O.ty))*sstep(-8.5,-2.2,dx*O.nx+dy*O.ny)}
function nipBun(x,y,px,dep){if(dep<330||nipMus(x,y)<=0)return false;gOrg='Nipple';gLab='Smooth muscle';if(npL)smusL(npU,npV,px);else smusX(x,y,px);return true}
