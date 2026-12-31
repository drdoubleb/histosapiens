// ===== the liver =====
function livQ(x,y){voro3(x,y,1150,0.55,63);return vF3-vF} // liver lobules: small where three lobules meet, which is where the portal tracts sit
// A portal tract sits at a meeting of three lobules. Use the circumcentre
// of their three central veins, the point equidistant from all three. The
// same nine sites as livQ cover the current square and the rim needed for
// complete triads at its edges. Cache only the geometry, never the tissue.
const tractCache={i:1e9,j:1e9,groups:[]};
function tractGroups(){
  const t=tractCache,p=lobSites;
  if(t.i===siteI&&t.j===siteJ)return t.groups;
  t.i=siteI;t.j=siteJ;
  const pts=[];
  for(let i=0;i<14;i+=2)for(let j=i+2;j<16;j+=2)for(let k=j+2;k<18;k+=2){
    const a=p[j]-p[i],b=p[j+1]-p[i+1],c=p[k]-p[i],d=p[k+1]-p[i+1],det2=2*(a*d-b*c);
    if(abs(det2)<1e-6)continue;
    const u=a*a+b*b,v=c*c+d*d,x=p[i]+(u*d-v*b)/det2,y=p[i+1]+(a*v-c*u)/det2;
    if(x< -0.14||x>1.14||y< -0.14||y>1.14)continue;
    const r=hyp(x-p[i],y-p[i+1]);
    let valid=true;
    for(let m=0;m<18;m+=2)if(m!==i&&m!==j&&m!==k&&hyp(x-p[m],y-p[m+1])<r){valid=false;break}
    if(!valid)continue;
    const X=(x+t.i)*1150,Y=(y+t.j)*1150,h=hi(Math.round(X),Math.round(Y),66),ang=TAU*(h&255)/256;
    pts.push({x:X,y:Y,c:cos(ang),s:sin(ang),h})
  }
  // Near a four-way junction two vertices may share a single tract.
  return t.groups=pts.filter(a=>!pts.some(b=>(b.h<a.h||b.h===a.h&&b.x<a.x)&&hyp(a.x-b.x,a.y-b.y)<105))
}
// Keep each erythrocyte whole inside the lumen. The same radial coordinates
// describe the vessel wall and the permissible centres of cells in the pool.
function lobularBlood(u,v,px,R,sd,occ){
  const w=det(px,2,6);
  let red=0;
  if(w){
    voro2(u,v,8,0.42,sd);
    if(vF<5&&h2(vI,vJ,sd+1)<occ&&hyp(u-vDx,v-vDy)<R-4)
      red=redFree(vDx,vDy,px,3.4,hi(vI,vJ,sd+2));
    if(vF2<5&&h2(wI,wJ,sd+1)<occ&&hyp(u-wDx,v-wDy)<R-4)
      red=mx(red,redFree(wDx,wDy,px,3.4,hi(wI,wJ,sd+2)))
  }
  oR+=mix(0.32*occ,1.35*red,w);oE+=0.04
}
// Shared by local triads and the larger profiles beside the cut ducts.
function portalVenule(x,y,px,r,R,h){
  gLab='Portal venule';
  if(r<R-3){lobularBlood(x,y,px,R-3,h,0.38);return}
  oE+=0.51;
  const w=det(px,1.4,5);oH+=0.03+mix(0.18,w?wallRow(atan2(y,x),R-1.5,Math.round(R/3),r-R+1.5,0.15,4.8,0.97,px,1.72,0.24,h,0.88):0,w)
}
// The outline of a portal tract. s compares the distances to the three nearest central veins through smooth extremes, so it is zero where they
// are equal and its level lines are circles nearby and rounded triangles farther out. The last step turns it into um from the junction (within
// 5% up to 130 um). Without the rounding the outline had the corners of the lattice.
const HEPT=42;
let hepO=null;   // the organ being drawn
// How far (um) a point lies outside the portal tract, negative in it. a, b and c are its distances from the three veins.
function tractFrom(x,y,a,b,c){
  const m=(a+b+c)/3,p=exp((a-m)/HEPT),q=exp((b-m)/HEPT),r=exp((c-m)/HEPT),s=mx(0,HEPT*Math.log((p+q+r)*(1/p+1/q+1/r)/9));
  return 9.165*sqrt(s)*(1+0.00135*s)-tractSize(x,y)
}
// Tracts differ in size, and their edge wanders a little.
function tractSize(x,y){return 61+20*vnoise(x/640,y/640,66)+9*(vnoise(x/37,y/37,68)-0.5)+4*(vnoise(x/15,y/15,72)-0.5)}
// The same at any place, from scratch. It leaves the lobule in the registers of voro3. More than about 35 um away it only says that the tract is far.
const TRFAR=175;
function tractGap(x,y){
  voro3(x,y,1150,0.55,63);
  if(hepRule)return sickGap(x,y);
  return vF3-vF>TRFAR?99:tractFrom(x,y,vF,vF2,vF3)
}
// um of parenchyma between a point and the nearest connective tissue: a portal tract, the sheath of the large vessels and ducts, or the capsule.
function livEdge(x,y,o){
  const t=hepMass?mn(tractGap(x,y),massGap(x,y)):tractGap(x,y),c=-1000*sdf(o.sh,x/1000,y/1000)-40;
  return mn(mn(t,c),o.sheath?o.sheath(x,y):1e9)
}
// A row of hepatocytes, the limiting plate, stands against all of these. The sinusoids end behind it, but some pass through where blood enters.
function livClose(depth,edge,x,y){
  if(edge>26)return depth;
  const gate=sstep(0.70,0.78,vnoise(x/33,y/33,73));
  return sMax(depth,(12+7*vnoise(x/27,y/29,74))*(1-gate)-2-edge,5)
}
// The depth of a place in its plate, from scratch: um from the wall of the nearest sinusoid, negative inside one.
function livDepth(x,y){
  if(hepMass){
    const t=mn(tractGap(x,y),-1000*sdf(hepO.sh,x/1000,y/1000)-40),d=massJoin(sinusDepth(x,y,vDx,vDy,vF,vF2-vF,wDx,wDy),hepO.sheath?mn(t,hepO.sheath(x,y)):t,x,y);
    return hepRule?sickDepth(d,x,y):d}
  const e=livEdge(x,y,hepO);
  const d=livClose(sinusDepth(x,y,vDx,vDy,vF,vF2-vF,wDx,wDy),e,x,y);
  return hepRule?sickDepth(d,x,y):d
}
// The same for a look beside the point that is being drawn, whose registers stay as they are.
function livBeside(x,y){regKeep();const d=livDepth(x,y);regBack();return d}
// The depth beside a wall in um, as in sheetSharp. raw: what the course of the sinusoids alone gives there. Where nothing else has a say, that course is
// followed half a um to the side, which is much cheaper than another look at everything. The channels run towards the middle of the lobule, so the look
// across the wall comes first, and it is the only one where the depth grows as it should. lx, ly and wx, wy: the place measured from the middle of its
// lobule and of the next one. edge: the depth at which the wall lies.
function livSharp(x,y,px,depth,raw,lx,ly,wx,wy,edge){
  const d=depth-edge;if(d>1.6||d<-0.6||px>1.9)return depth;
  if(depth!==raw)return edge+sheetSharp(x,y,px,d,edge?(X,Y)=>livBeside(X,Y)-edge:livBeside);
  const beside=abs(ly)>abs(lx);let g=0;
  for(let n=0;n<2;n++){
    const a=beside===(n<1)?0.5:0,b=0.5-a,r=hyp(lx+a,ly+b),q=(sinusDepth(x+a,y+b,lx+a,ly+b,r,hyp(wx+a,wy+b)-r,wx+a,wy+b,b?8:0)-depth)/0.5;
    if(abs(q)>=0.8)return depth;g=hyp(g,q)}
  return g<0.8?edge+mx(-0.6,mn(1.6,d/mx(0.16,g))):depth
}
// The three profiles of a portal tract. tpK: which one is nearest (1 venule, 2 duct, 3 arteriole), tpG: um outside its wall, (tpU,tpV): the
// offset from its middle, tpR: its radius, tpH: the number of the tract. The venule is a circle in coordinates stretched by tpS.
let tpK=0,tpG=0,tpU=0,tpV=0,tpR=0,tpH=0,tpQ=0;
function triadAt(x,y,dep,margin,o){
  tpK=0;tpG=1e3;
  for(const t of tractGroups()){
    const dx=x-t.x,dy=y-t.y;
    if(dx*dx+dy*dy>(hepRule?42000:14000)||(margin<250&&o.sheath(t.x,t.y)<55)||(dep<250&&sdf(o.sh,t.x/1000,t.y/1000)>-0.095))continue;
    // The largest, thin-walled profile is venous. An arteriole and a
    // cuboidal duct lie beside it in the same connective tissue.
    const h=t.h,u=t.c*dx+t.s*dy,v=(t.c*dy-t.s*dx)*(h&256?1:-1),
      X=(u+16)*(1+0.25*((h>>>9)&31)/31),Y=v*(0.83+0.26*((h>>>14)&31)/31),R=22+4*((h>>>19)&15)/15,g=hyp(X,Y)-R,
      a=u-24-3*h2(h,0,67),b=v-(v>0?1:-1)*(15.5+3*h2(h,1,67)),q=v>0?13+2*((h>>>23)&15)/15:13+2*(h>>>27)/31,f=hyp(a,b)-q;
    if(g<tpG){tpG=g;tpK=1;tpU=X;tpV=Y;tpR=R;tpH=h}
    if(hepRule&&ductShift(h)){
      // A diseased duct has moved away. Neither side of the triad belongs to one profile then, so both are asked everywhere.
      const k=ductShift(h),A=u-24-3*h2(h,0,67),B=v+15.5+3*h2(h,1,67),Q=13+2*(h>>>27)/31,F=hyp(A,B)-Q,C=A-DSU*k,D=v-15.5-3*h2(h,1,67)-DSV*k,P=hepKind==='pbc'?1.07*floridSize(h):13+2*((h>>>23)&15)/15,G=hyp(C,D)-P;
      if(F<tpG){tpG=F;tpK=3;tpU=A;tpV=B;tpR=Q;tpH=h;tpQ=A-t.s}
      if(G<tpG&&ductRoom(t)&&!(hepKind==='pbc'&&ductLost(h))){tpG=G;tpK=2;tpU=C;tpV=D;tpR=P;tpH=h}
    }else if(f<tpG){tpG=f;tpK=v>0?2:3;tpU=a;tpV=b;tpR=q;tpH=h;tpQ=a-t.s}
  }
}
// The nuclei of a small duct, as ringN places them: n around the middle at a radius of r-bm. Each is also looked for from the share beside its own, so
// that none is cut at the line between two.
function ductNuclei(t,r,bm,n,a,b,px,dens,ves,seed){
  const q=(t/TAU+0.5)*n,k=floor(q),f=q-k-0.5,o=f<0?-1:1;let h=0,m=0;
  for(let p=0;p<2;p++){
    const K=((k+p*o)%n+n)%n,z=h2(K,seed,93)-0.5,arc=(f-p*o-(h2(K,seed,91)-0.5)*0.24)*TAU/n*r,rad=r-bm-(h2(K,seed,92)-0.5)*a*0.5,
      v=nucl(rad,arc,a*(1+0.2*z),b*(1+0.16*z),1,0,px,dens*(1-0.2*z),ves);
    if(v>h){h=v;m=nM}}
  nM=m;return h
}
// An interlobular bile duct: a ring of cuboidal cells on a thin basement membrane. s: um from its middle, R: its radius.
function ductRing(a,b,s,R,px,h){
  gLab='Bile duct';
  const w=det(px,1.4,5),l=5+0.5*speck(a*0.31+h%61,b*0.31),c=aa(s-l,px),t=atan2(b,a);
  const side=w?abs(((t/TAU+0.5)*9)%1-(((h>>>3)&7)/7))*TAU/9*s:9;
  oE+=0.035+c*(0.415+0.17*line(R-0.4-s,0.45,px)*w+0.10*w*line(side>TAU*s/18?TAU*s/9-side:side,0.3,px));
  oH+=c*(0.085+mix(0.29,ductNuclei(t,s,9.4,9,2.95,2.5,px,1.75,0.45,h+3),w))
}
function hepaticArteriole(x,y,px,h){
  const a=tpU,b=tpV,s=hyp(a,b),w=det(px,1.4,5);
  gLab='Hepatic arteriole';
  if(s<6){oE+=0.05;if((h&7)!==0)oR+=mix(0.21,1.32*redFree(tpQ,b-0.4,px,3.25,h),w);return}
  const th=atan2(b,a);
  oE+=s<8.5?0.46:0.89;
  oH+=0.065+mix(0.2,w?wallRow(th,7.2,3,s-7.2,0.1,3.5,0.9,px,1.8,0.22,h+5,1)+wallRow(th,10.95,5,s-10.95,0.6,4.6,1.16,px,1.82,0.28,h+7,0.96):0,w);
  if(pathOn('amyloid')&&s>8&&h2(h,1,4730)<0.69){
    const m=aa(s-8.45-1.4*vnoise(x/9,y/9,4731),px+0.65);
    amyloidDeposit(x,y,px,m);
    if(m>0.5)gLab='Amyloid · hepatic arteriole'
  }
}
// The collagen of a tract bends around the vessels and the duct and runs along the edge farther out. Its strands are the level lines of this field.
// gap: um outside the tract, near: um outside the nearest profile.
function tractStrand(x,y,gap,near){
  const a=mx(0,near)+2,b=mx(0,-gap)+4;
  return 46*a/(a+b)+13*vnoise(x/41,y/37,75)+4.5*vnoise(x/14,y/15,76)
}
function strandAt(x,y){const g=tractGap(x,y);triadAt(x,y,1e3,1e3,hepO);return tractStrand(x,y,g,tpG)}
// Collagen whose strands follow a field f. along(X,Y) gives the field at the middle of a fibroblast, which lies along the strands. room(X,Y): um of
// space there, where something else lies in the collagen. A fibroblast needs 7.
function fibroF(x,y,px,amt,f,along,few=1,cleft=1,room=null){
  let E=px>4?fibFar(px,amt,0.0112,0.0023,0.0083):amt,H=FIBH;
  if(px>8&&px<390)E*=1+0.135*sstep(8,20,px)*lowGrain(x,y);
  if(px<20){
    const d=det(px,4,20),wv=3*vnoise(x/70,y/70,904),n=0.6*vnoise(f/5,wv,905)+0.4*vnoise(f/3.1+17.3,9.1-wv,906);
    E*=1+d*((n-0.5)*0.95+(vnoise(x/11,y/11,908)-0.5)*0.25);if(n<0.25)E*=1-d*0.6*cleft*sstep(0.25,0.13,n);
    if(px<3.9){
      voro(x,y,31,0.9,909);const w=det(px,2,3.9);
      if(h2(vI,vJ,910)<0.5*few){let h=0;
        if(vF<8.5){const dx=vDx,dy=vDy,i=vI,j=vJ,X=x-dx,Y=y-dy,u=along(X+3,Y)-along(X-3,Y),v=along(X,Y+3)-along(X,Y-3),l=hyp(u,v)||1;
          h=nucl(dx,dy,6.5,1.25,-v/l,u/l,px,1.9,0.15);
          if(room&&room(X,Y)<7)h=0;
          else if(px<CELL_PX&&(h>0||cellTry)&&!cellAsk(i,j,909,dx,dy,6.5,1.25,-v/l,u/l,x!==gX))h=0}   // (beside a mass the tissue has moved)
        H=mix(H,h,w)}else H*=1-w}}
  oE+=E;oH+=H
}
// gap: um outside the tract, so negative here.
function portal(x,y,px,dep,margin,o,gap){
  gLab='Portal tract';
  triadAt(x,y,dep,margin,o);
  if(tpG<0){
    if(tpK===1)return portalVenule(tpU,tpV,px,tpG+tpR,tpR,tpH);
    if(tpK===2)return ductRing(tpU,tpV,tpG+tpR,tpR,px,tpH);
    return hepaticArteriole(x,y,px,tpH)
  }
  if(px<CELL_PX)cellEdge=true;
  fibroF(x,y,px,0.78,tractStrand(x,y,gap,tpG),strandAt);
  // A few round cells, clear of the three profiles.
  const w=det(px,1.4,5);
  oH+=0.024*(1-w);
  if(w&&voro(x,y,11,0.75,70)<3&&h2(vI,vJ,71)<0.12){
    const m=nucl(vDx,vDy,2.3,2.15,1,0,px,2.1,0.05);
    if((m>0||cellTry)&&(px>=CELL_PX||cellAsk(vI,vJ,70,vDx,vDy,2.3,2.15,1,0)))oH+=w*m}
}
// Returns how much of the pixel is the mouth of a sinusoid.
function centralVein(x,y,px,lx,ly,r,cv,sd){
  gLab='Central vein';
  if(r<cv-1.3){lobularBlood(lx,ly,px,cv-1.3,sd,0.17);return 0}
  const w=det(px,2,6),n=w?wallRow(atan2(ly,lx),cv+0.15,Math.round(TAU*cv/17),r-cv-0.15,0.12,5.2,1.09,px,1.82,0.23,sd,0.9):0;
  // Continue the adjacent sinusoid through the thin wall, sparing each
  // endothelial nucleus. Test the same mouth all the way across the rim.
  let open=0;
  if(px<12){
    const dx=lx*(cv+2.2)/r,dy=ly*(cv+2.2)/r,X=x-lx+dx,Y=y-ly+dy;
    const depth=sinusDepth(X,Y,dx,dy,cv+2.2,30,0,0);
    open=aa(-depth,px+1.32)*(1-c01(n))
  }
  if(n>0.69&&px<=2)gLab='Central vein endothelium';
  else if(open>0.48)gLab='Hepatic sinusoid';
  oE+=mix(0.54,0.1,open);oH+=0.055+mix(0.22,n,w);return open
}
// Keep the existing channels in place as the circumference grows. A new set opens
// gradually halfway between them. The displacement is shared by successive generations.
function sinusRun(lx,ly,r,bend){
  const l=Math.log2(mx(1,r/43)),k=floor(l),n=16<<k,pitch=TAU*r/n;
  const a=atan2(ly,lx)*n/TAU+bend/pitch,j=Math.round(a);
  // Keep measuring to the old branch until the new one is closer.
  // Otherwise the depth jumps at the midpoint and cuts off deposits.
  const d=abs(a-j)*pitch;
  if(!(j&1))return d;
  const f=1-sstep(0,0.64,l-k);
  return mn(pitch-d,d+pitch*f*f*f*f);
}
// speck with rounded crests, so that the walls it bends have no corners.
function wave(x,y){
  const i=floor(x),j=floor(y);let a=x-i,b=y-j;const l=i&127,r=(i+1)&127,t=(j&127)<<7,d=((j+1)&127)<<7,u=secTable[l+t],w=secTable[l+d];
  a=a*a*(3-2*a);b=b*b*(3-2*b);
  return ((u+(secTable[r+t]-u)*a)*(1-b)+(w+(secTable[r+d]-w)*a)*b)/128
}
// The same for the eight fields that the liver asks for at every point. A tile is drawn row by row, and the points of a row share one coordinate.
// What depends on that one alone is kept, in four numbers for each field k. waveX: x runs along the row, waveY: y does.
// Fields 8 to 13 are 0 to 5 again, for the looks of livSharp just below the row.
const WVK=new Float64Array(56).fill(1e9);
function waveX(k,x,y){
  const i=floor(x),c=4*k;
  if(WVK[c]!==i||WVK[c+1]!==y){
    const j=floor(y),e=y-j,b=e*e*(3-2*e),l=i&127,r=(i+1)&127,t=(j&127)<<7,d=((j+1)&127)<<7,u=secTable[l+t],v=secTable[r+t],p=(u+(secTable[l+d]-u)*b)/128;
    WVK[c]=i;WVK[c+1]=y;WVK[c+2]=p;WVK[c+3]=(v+(secTable[r+d]-v)*b)/128-p}
  const a=x-i;return WVK[c+2]+WVK[c+3]*a*a*(3-2*a)
}
function waveY(k,x,y){
  const j=floor(y),c=4*k;
  if(WVK[c]!==j||WVK[c+1]!==x){
    const i=floor(x),e=x-i,a=e*e*(3-2*e),l=i&127,r=(i+1)&127,t=(j&127)<<7,d=((j+1)&127)<<7,u=secTable[l+t],v=secTable[l+d],p=(u+(secTable[r+t]-u)*a)/128;
    WVK[c]=j;WVK[c+1]=x;WVK[c+2]=p;WVK[c+3]=(v+(secTable[r+d]-v)*a)/128-p}
  const b=y-j;return WVK[c+2]+WVK[c+3]*b*b*(3-2*b)
}
// Half the width of a sinusoid here. Where it falls below zero the section shows none, so that the plates join.
function sinusWide(x,y,k=0){return 2.25+2.9*waveX(k,x*0.047+63,y*0.047)+1.5*waveY(k+1,y*0.0173+5,x*0.0173+40)}
function sinusDepth(x,y,lx,ly,r,sep,wx,wy,k=0){
  const bend=14*waveX(k+2,x*0.0213,y*0.0213)+7.8*waveY(k+3,y*0.046+32,x*0.046);
  const w=sinusWide(x,y,k);
  let depth=sinusRun(lx,ly,r,bend)-w;
  // Each lobule's channels can cross the divide a few microns. On either side the
  // same pair of channel walls meets, even when the nearest central vein changes.
  if(sep<24){
    const peer=sinusRun(wx,wy,r+sep,bend)-w+0.54*sep;
    const m=mx(0,1-abs(peer-depth)*0.4);
    depth=mn(depth,peer)-0.625*m*m;
  }
  const a=abs(waveX(k+4,x*0.026+27,y*0.026))*32+0.6*(2.6-w);
  if(a-5.5>depth+3.6)return depth;   // no link in reach, whatever the last term is
  const link=a+5.5*waveY(k+5,y*0.019+8,x*0.019),c=mx(0,1-abs(link-depth)/3.6);
  return mn(depth,link)-0.9*c*c;
}
// The cells of the sinusoids and plates are fitted once each, at their own places. They stay valid for one case, section and anatomy (cellAge).
const livCells=new Float64Array(16*16*13).fill(1e9);
// Where a pixel is wider than a sinusoid: the share that the nearest one takes of it. raw: the depth by the course of the sinusoids, depth: with all that
// closes them. (E, H) is the tone of plates and sinusoids together, (e, h) that of the plate as it is drawn, w how much of that counts. Leaves in hepE and hepH
// what the pixel shows, as sheetFar does. (bare: the plates are dead and the lining is gone) Up to 6 um per pixel the nuclei are dots.
function sinusFar(x,y,px,raw,depth,E,H,e=0,h=0,w=0,bare=false){
  const l=sinusWide(x,y),open=mn(1,line(raw+l,mx(0,raw+l-depth),px)*(1+0.09*sstep(7,16,px)));   // (a wide pixel also holds part of the next one)
  const dots=px<6&&!bare,n=hepNuc=dots?sinusDots(x,y,px):0,a=mix(1.30*E*(1+0.09*speck(x/20,y/20)),e,w),b=mix(1.233*H,h,w)-(dots?0.095:0),r=exp(-0.65*b-0.045*a)*(1+n*DOTR),g=exp(-0.70*b-0.85*a)*(1+n*DOTG);
  lightStain(r+((bare?LUMR:SINR)-r)*open,g+((bare?LUMG:SING)-g)*open);if(open>0.5)gLab='Hepatic sinusoid';return open
}
const SINR=exp(-0.65*0.018-0.045*0.235),SING=exp(-0.70*0.018-0.85*0.235);   // a sinusoid with its lining and blood
// The share of a pixel that the nuclei of hepatocytes take. They lie about where the cells have them, for to fit each one in would cost more than the rest.
function sinusDots(x,y,px){
  const a=(0.8*x+0.6*y)/20,b=(0.8*y-0.6*x)/20,i=floor(a),j=floor(b),h=hi(i,j,71),u=a-i-0.5-((h&255)/256-0.5)*DOTJ,v=b-j-0.5-(((h>>>8)&255)/256-0.5)*DOTJ;
  return h>>>16&7?discShare(20*hyp(u,v),3.5,px):0
}
const DOTJ=0.5;
const DOTR=exp(0.0045-0.65*1.35)-1,DOTG=exp(0.085-0.70*1.35)-1;   // the light that a nucleus takes away
function sinusFit(i,j,k){
  const C=livCells,h=hi(i,j,76);
  C[k]=i;C[k+1]=j;C[k+2]=0;C[k+12]=cellAge;
  const a=(i+0.5)*10+((h&255)/256-0.5)*3.2,b=(j+0.5)*10+(((h>>>8)&255)/256-0.5)*3.2;
  let x=0.8*a-0.6*b,y=0.6*a+0.8*b;
  voro3(x,y,1150,0.55,63);
  if(vF<43+26*h2(vI,vJ,64)||livEdge(x,y,hepO)<4)return;
  voro3(x,y,1150,0.55,63);
  const ax=x-vDx,ay=y-vDy;
  let d=livDepth(x,y);
  const red=d<-0.88&&(h>>>16)<43000;
  if(!red&&((h>>>16)<27900||d>2.55||d< -2.3))return;
  // Project a lining nucleus onto the actual wall. Estimate its tangent there, including
  // where the channel turns or joins another. Red cells move towards the open side.
  let nx=0,ny=0,slope=0,travel=0;
  for(let p=0;p<2;p++){
    nx=livDepth(x+1.08,y)-livDepth(x-1.08,y);
    ny=livDepth(x,y+1.08)-livDepth(x,y-1.08);
    const l=hyp(nx,ny);slope=l/2.16;
    if(slope<0.24){
      if(!red)return;
      const f=1/hyp(x-ax,y-ay);nx=(y-ay)*f;ny=(ax-x)*f;
    }else{nx/=l;ny/=l}
    const shift=red?c01((d+2.58)/mx(0.82,slope))*1.02:(d-0.06)/slope;
    travel+=abs(shift);
    if(travel>2.55)return;
    x-=shift*nx;y-=shift*ny;
    d=livDepth(x,y);
    if(red||abs(shift)<0.25)break;
  }
  if(red?d>-1.24:abs(d)>0.46)return;
  const z=hi(i,j,77),r=(z&255)/255;
  let skew=0,curve=0;
  if(!red){
    // Fit a single arc through the centre and two wall samples. Do not let a side
    // branch pull individual pixels of the nucleus onto a second wall.
    const u=2.72*ny,v=2.72*nx;
    const left=livDepth(x-u,y+v),right=livDepth(x+u,y-v);
    if(abs(left)>1.72||abs(right)>1.72)return;
    const f=1/mx(0.66,slope);
    skew=mx(-0.28,mn(0.28,(right-left)*f/5.44));
    curve=mx(-0.078,mn(0.078,(left+right-2*d)*f/14.7968));
    // Leave a pole out of a side branch. Keep or omit the nucleus whole.
    for(let t=-1;t<=1;t++){
      const sx=x+t*1.92*(ny-skew*nx),sy=y-t*1.92*(nx+skew*ny);
      const ix=sx-1.04*nx,iy=sy-1.04*ny;
      if(livDepth(ix,iy)>-0.12||
         livDepth(sx+1.04*nx,sy+1.04*ny)<0.05)return;
    }
  }
  // Only an occasional plump, lumen-facing cell where the sinusoid has room.
  // On routine H&E its position and profile suggest, but cannot prove, lineage.
  const kup=!red&&((z>>>16)&255)<44&&livDepth(x-3.3*nx,y-3.3*ny)<-0.95;
  C[k+2]=red?1:kup?3:2;C[k+3]=x;C[k+4]=y;C[k+5]=nx;C[k+6]=ny;
  C[k+7]=red?z:3.21+0.98*r;C[k+8]=red?mn(1,0.64-0.12*d):0.89+0.43*((z>>>8)&255)/255;
  C[k+9]=skew;C[k+10]=curve;C[k+11]=1.74+0.42*(z>>>24)/255;
}
// Evaluate the full footprint of each nearby cell. Cache only the fit in section
// coordinates, so the same cell is drawn through tile edges and zoom changes.
function sinusCells(x,y,px,gap,histo){
  const C=livCells,a=0.8*x+0.6*y,b=0.8*y-0.6*x;
  const lastI=floor((a+4)/10),lastJ=floor((b+4)/10);
  let n=0,red=0,body=0;
  for(let j=floor((b-4)/10);j<=lastJ;j++)for(let i=floor((a-4)/10);i<=lastI;i++){
    const k=((i&15)+((j&15)<<4))*13;
    if(C[k]!==i||C[k+1]!==j||C[k+12]!==cellAge){regKeep();sinusFit(i,j,k);regBack()}
    const kind=C[k+2];if(!kind)continue;
    const dx=x-C[k+3],dy=y-C[k+4];if(dx*dx+dy*dy>23)continue;
    // Leave out a cell that would lie across a parasitized macrophage.
    if(histo&&hcLivRoom(C[k+3],C[k+4],histo)<3.7)continue;
    const nx=C[k+5],ny=C[k+6],u=dx*ny-dy*nx,v=dx*nx+dy*ny;
    if(cellEdge&&x===gX&&!(kind===1?cellAsk(i,j,76,dx,dy,3.2,3.2,1,0):cellAsk(i,j,76,dx,dy,C[k+7],1,ny,-nx)))continue;
    if(kind===1){
      red=mx(red,redCut(u,v,px,3.37,C[k+7],C[k+8]));
    }else{
      const across=v+u*(C[k+9]+u*C[k+10]);
      if(kind===3){
        const m=aa(2.84-hyp(0.67*u,across+1.23),px+0.6);
        if(m>0){
          const grain=speck(1.22*x,1.22*y),w=m*det(px,1.6,4);
          body=mx(body,m);
          if(m>0.5&&px<=2)gLab='Probable Kupffer cell';
          oE+=w*gap*(0.27+0.18*grain);oY+=w*mx(0,grain-0.18)*0.48;
          n=mx(n,nucl(u-0.55,across+0.86,2.86,1.99,1,0,px,1.52,0.59)+0.13*m);
        }
      }else n=mx(n,nucl(u,across,C[k+7],C[k+8],1,0,px,C[k+11],0.25));
    }
  }
  if(red>0){
    const m=red*det(px,1.6,4)*sstep(-0.15,0.55,gap)*(1-c01(n))*(1-body);
    oR+=1.38*m;oY+=0.101*m;
  }
  return n*det(px,2,4);
}
// ----- hepatocytes -----
// Each square of a lattice, 20 um wide and turned by 37 degrees, holds one cell. Its nucleus, or the pair, is fitted into the plate that already
// exists, once, in section coordinates, so stains and zooms agree. Slots: i, j, radius (0: no nucleus in this section), the middle, half the way
// between two nuclei, cellAge, what 04e_tissues_liver_cells.js knows of the cell, 0 nothing yet, and hepGlass.
const HEPN=10,livPlates=new Float64Array((32*32+1)*HEPN).fill(1e9);   // (the last is hepNone)
function plateRoom(x,y,r){
  // Check the centre, then sample around the nucleus. A narrow
  // connecting sinusoid can cut through an otherwise roomy plate.
  if(livDepth(x,y)<r+1.55)return false;
  const u=r*0.76,v=r*1.07;
  return livDepth(x-u,y-u)>1.22&&livDepth(x+u,y-u)>1.22&&
         livDepth(x-u,y+u)>1.22&&livDepth(x+u,y+u)>1.22&&
         livDepth(x-v,y)>1.22&&livDepth(x+v,y)>1.22&&
         livDepth(x,y-v)>1.22&&livDepth(x,y+v)>1.22
}
// Is a place at least `need` um clear of the portal tracts, the capsule, the central vein and any collection of infected macrophages?
function plateFree(x,y,need){
  if(livEdge(x,y,hepO)<need)return false;
  voro3(x,y,1150,0.55,63);
  return vF>36.2+26*h2(vI,vJ,64)+need&&(!hepHisto||hcLivRoom(x,y,hepO)>need)&&(!hepRule||sickFree(x,y,need))
}
function plateFit(i,j,k){
  const C=livPlates;
  C[k]=i;C[k+1]=j;C[k+2]=0;C[k+7]=cellAge;C[k+8]=C[k+9]=0;
  const a=(i+0.5)*20,b=(j+0.5)*20,x=0.8*a-0.6*b,y=0.6*a+0.8*b;
  const paired=h2(i,j,73)<0.17,single=3.26+0.9*h2(i,j,74);
  // Try several positions within each oblique square. A pair has
  // less room to move, so try changing its orientation too. Keep
  // 1.8 µm for cytoplasm and antialiasing on either side of the fit.
  for(let p=0;p<10;p++){
    const z=hi(i,j,71+19*p),two=paired&&p<8,r=two?3.3:single;
    const angle=two?(z&31)*0.1:0,du=two?3.7*cos(angle):0,dv=two?3.7*sin(angle):0;
    const u=((z&65535)/32768-1)*(8.2-r-abs(du)),v=((z>>>16)/32768-1)*(8.2-r-abs(dv));
    const X=x+0.8*u-0.6*v,Y=y+0.6*u+0.8*v,ox=0.8*du-0.6*dv,oy=0.6*du+0.8*dv;
    if(!plateRoom(X+ox,Y+oy,r)||two&&!plateRoom(X-ox,Y-oy,r)||!plateFree(X,Y,two?10.4:r+3.4))continue;
    C[k+2]=r;C[k+3]=X;C[k+4]=Y;C[k+5]=ox;C[k+6]=oy;return
  }
}
function plateAt(i,j){
  const k=((i&31)+((j&31)<<5))*HEPN;
  if(livPlates[k]!==i||livPlates[k+1]!==j||livPlates[k+7]!==cellAge){if(livPlates[k+7]===cellAge)plateGen++;regKeep();plateFit(i,j,k);regBack()}
  return k
}
let plateGen=0;   // counts the cells that had to make room for others far away
// Whole hepatocytes bulge into the collagen beside them, so the edge of a tract or of the capsule is scalloped cell by cell. The result is added to
// the distance from that edge.
function plateScallop(x,y,px){
  hepCell(x,y);
  return det(px,1,3)*(2.9-3.1*mn(1.7,hepD*hepD/121))
}
let hepHisto=false;
// The last hepatocyte looked up while drawing: where, how far that holds (squared), and its shade (9: none).
let sameX=0,sameY=0,sameR=0,sameAge=-1,sameT=9;
function liver(x,y,px,d,o){
  const dep=-d*1000,sh=o&&o.sheath?o.sheath(x,y):1e9;   // (o.sheath: um outside the connective tissue that carries the large ducts in from the porta)
  hepO=o;
  if(hepScar)return cirrhosis(x,y,px,dep,sh,o);
  if(hepRule||hepStain)return sickLiver(x,y,px,dep,sh,o);
  if(dep<40&&(dep<30||px>=3||dep-40+plateScallop(x,y,px)<0)){gLab="Glisson's capsule";upperCapsule(x,y,px,0.75,o,dep);return}
  gLab='Hepatic parenchyma';
  let E=0.8,H=0.18;
  if(px>=500){
    if(sh<0){portalSheath(x,y,px);return}
    oE+=E*(0.96+0.08*vnoise(x/9000,y/9000,61));oH+=H;
    if(pathOn('amyloid'))amyLiver(x,y,px,0.7,0);
    return
  }
  const histo=hepHisto=activeDisease&&!gPl&&pathOn('histoplasmosis');
  voro3(x,y,1150,0.55,63);
  const r=vF||1e-3,q=vF3-vF,lx=vDx,ly=vDy,cv=34+26*h2(vI,vJ,64),z=2*r/(r+vF2),sep=vF2-r,wx=wDx,wy=wDy;
  let gap=q>TRFAR?99:tractFrom(x,y,vF,vF2,vF3);
  // The connective tissue of a tract runs on into that of a large duct or vessel.
  if(sh<90){const g=sMin(gap,sh,30);if(sh<gap&&(g<0&&(g< -9||px>=3||g+plateScallop(x,y,px)<0))){portalSheath(x,y,px);return}gap=g}
  if(px<3&&gap<9&&gap> -9)gap+=plateScallop(x,y,px);
  if(histo&&hcLiver(x,y,px,o))return;
  // A longitudinal portal tract can run through an existing vascular
  // profile. Keep the entire central vein or leave that profile out.
  if(px<60){
    if(r<cv+2.2){
      if(sh<170&&o.sheath(x-lx,y-ly)<cv+5){portalSheath(x,y,px);return}
      if(dep>=190||sdf(o.sh,(x-lx)/1000,(y-ly)/1000)< -(cv+44)/1000)
        {centralVein(x,y,px,lx,ly,r,cv,hi(vI,vJ,65));return}
    }
    if(gap<0){voro3(x,y,1150,0.55,63);portal(x,y,px,dep,sh,o,gap);return}
  }else{
    // Replace unresolved profiles with the measured light of their
    // fine detail. Let each fade away before the whole-liver view.
    const f=det(px,60,500),b=1+px-60,cm=aa(cv+2.2-r,b)*f,pm=aa(-gap,b)*f;
    E=mix(mix(E,0.119,cm),0.68,pm);H=mix(mix(H,0.03,cm),0.049,pm);
    oY+=0.028*cm+0.011*pm
  }
  // More light reaches the field through the open channels. Carry
  // their contribution until the lobular pattern itself fades.
  E*=(0.95+0.09*z)*(1-0.06*det(px,32,160));
  if(px>4&&px<230){
    // Carry the wider portions of the sinusoids into the unresolved
    // plates. The sign and coordinates follow the width in sinusDepth.
    const width=px>=24&&px<32?0.43*(sinusWide(x,y)-2.25)*det(px,14,32):0;
    E+=(0.14*lowGrain(x,y)-0.09*width)*sstep(4,14,px)*det(px,60,230)+0.7*farGrain(x,y,px)}
  if(px>2.9&&px<24){
    const raw=sinusDepth(x,y,lx,ly,r,sep,wx,wy),depth=hepMass?massJoin(raw,mn(gap,dep-40),x,y):livClose(raw,mn(gap,dep-40),x,y);
    sinusFar(x,y,px,raw,depth,E,H);oE+=hepE;oH+=hepH;
    const w=det(px,3,12);if(pathOn('amyloid'))amyLiver(x,y,px,z,w,depth,10,0.222,0);if(histo&&w)hcKup(x,y,px,w,o);return}
  if(px<12){const w=det(px,3,12);
    const raw=sinusDepth(x,y,lx,ly,r,sep,wx,wy),depth=livSharp(x,y,px,hepMass?massJoin(raw,mn(gap,dep-40),x,y):livClose(raw,mn(gap,dep-40),x,y),raw,lx,ly,wx,wy,0),open=aa(-depth*(1+1.3*det(px,1,3)),px+1.32);
    const lining=line(abs(depth-0.59),0.44,px+0.84);
    const cells=det(px,1.8,3.6);
    let hn=0,clear=10,tone=1,edge=0,duct=0;
    if(cells&&depth>-2){
      const C=livPlates,k=plateAt(floor((0.8*x+0.6*y)/20),floor((0.8*y-0.6*x)/20)),rr=C[k+2];
      if(rr){
        const i=C[k],j=C[k+1],hx=x-C[k+3],hy=y-C[k+4],ox=C[k+5],oy=C[k+6];
        clear=(ox?mn(hyp(hx-ox,hy-oy),hyp(hx+ox,hy+oy)):hyp(hx,hy))-rr;
        const ask=cellEdge&&x===gX&&clear<px+1;
        if(!ask||cellAsk(i,j,71,hx-ox,hy-oy,rr,rr,1,0))hn=nucl(hx-ox,hy-oy,rr,rr*0.94,1,0,px,1.55,0.85);
        if(ox&&(!ask||cellAsk(i,j,72,hx+ox,hy+oy,rr,rr,1,0)))hn=mx(hn,nucl(hx+ox,hy+oy,rr,rr*0.94,1,0,px,1.55,0.85))
      }
      // The membranes between neighbors, and here and there a bile canaliculus halfway along one.
      const fine=det(px,0.6,1);
      if(fine&&depth>0){
        // Well inside a cell and its square the last look still holds, because no border and no other neighbor has come into reach.
        const u=x-sameX,v=y-sameY,again=sameAge!==cellAge||u*u+v*v>=sameR;
        if(again){
          hepOwn(x,y,mx(0.57+px/2,0.99+px/1.4),depth);   // (no farther off is a border or the middle of one drawn)
          if(hepB<0.4+px/2&&depth<2.2*hepB+2&&hepAcross(x,y,lx,ly,wx,wy,raw>0?mx(1,depth/raw):1))hepB=hepM=99;   // (the cells do not touch)
          sameX=x;sameY=y;sameR=hepQ*hepQ;sameAge=cellAge;sameT=hepK<0?9:h2(C[hepK],C[hepK+1],77)-0.5}
        if(sameT<9){
          const rim=mn(gap,dep-40);
          tone=1+0.10*fine*sameT;
          if(again&&hepB<2)edge=line(hepB,0.40,px+0.3)*sstep(0.4,2.2,depth);
          if(rim<2)edge=mx(edge,line(rim-0.3,0.38,px+0.3));
          edge*=fine;
          if(again&&px<0.9&&hepM<2.2&&depth>3.4)duct=det(px,0.35,0.9)*aa(0.62-hyp(hepM*0.8,hepB*0.7),px+0.12)}}
    }
    let ec=((1.032-0.042*sstep(0.8,2.9,px)+0.093*speck(x/20,y/20))*(0.95+0.09*z)-0.135*sstep(1.8,-1.6,clear)*cells)*tone+0.27*edge;
    let hc=0.112+mix(0.11,hn,cells)+0.1*lining+0.09*edge;
    if(duct){ec=mix(ec,0.30,duct);hc=mix(hc,0.05,duct);if(duct>0.5)gLab='Bile canaliculus'}
    if(open>0.5)gLab='Hepatic sinusoid';
    ec=mix(ec,0.135,open);hc=mix(hc,0.024,open);
    if(px<4&&depth<7)hc+=sinusCells(x,y,px,open,histo?o:null);
    oE+=mix(E,ec,w);oH+=mix(H,hc,w);
    if(pathOn('amyloid'))amyLiver(x,y,px,z,w,depth,clear,hc,cells);
    if(histo)hcKup(x,y,px,w,o);
    return;
  }
  oE+=E;oH+=H;
  if(pathOn('amyloid'))amyLiver(x,y,px,z,0)
}
function portalSheath(x,y,px){gLab='Portal connective tissue';fibro(x,y,px,0.72,69);cellsN(x,y,px,11,0.14,2.3,2.1,0,70)}
