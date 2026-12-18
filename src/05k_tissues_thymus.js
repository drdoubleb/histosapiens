// ===== the thymus of an adult =====
// By middle age the thymus has given way to fat. It keeps its place and its shape behind the sternum, in a thin capsule, but what is left of the
// organ itself is islands and strands of thymic tissue scattered through the fat: a dark rim of lymphocytes (what was cortex) round a paler core
// of epithelial cells with fewer lymphocytes (what was medulla), where the Hassall's corpuscles lie, whorls of flattened epithelial cells round
// a keratinised centre.
// Islands and corpuscles are each whole or absent, judged from their own centres; a lymphocyte belongs to an island or not by where its own
// centre lies, so an island's edge is ragged cell by cell and no cell is cut by it. The fat cells mould to the islands.
// From far off: THF is the mean of the whole organ, THC and THM the means of rim and core (E, H, R, measured from the detail; the R stands for
// what dark nuclei on a pale ground do to a mean colour, which no mixture of the two stains alone gives).
const THI=900,THJ=0.8,THF=[0.082,0.036,0.021],THC=[0.23,0.417,0.127],THM=[0.481,0.252,0.073],THH=[0.893,0.073,0.02];   // (THH: a Hassall's corpuscle)
let thF=-1e9,thKI=1e9,thKJ=1e9,thOn=0,thCx=0,thCy=0,thA=0,thB=0,thCa=1,thSa=0,thZ=0,thSh=null,thAx=0;
function thIsle(x,y){ // the island at (x,y): thF is um inside its outline (negative outside it; -1e9 where the lattice cell holds none)
  voro(x,y,THI,THJ,980);const i=vI,j=vJ;
  if(i!==thKI||j!==thKJ){thKI=i;thKJ=j;thOn=0;
    const h=hi(i,j,980),cx=(i+0.5+((h&65535)/65536-0.5)*THJ)*THI,cy=(j+0.5+((h>>>16)/65536-0.5)*THJ)*THI;
    if(h2(i,j,981)<0.45+0.9*vnoise(cx/2600,cy/2600,979)){const asp=1+2.4*h2(i,j,982)*h2(i,j,978),dc=-sdf(thSh,cx/1000,cy/1000)*1000,hs=h2(i,j,983);   // (more islands in some parts than in others)
      let A=(85+330*hs*sqrt(hs))*sqrt(asp);A=mn(A,mn((cellInr(i,j,THI,THJ,980)-18)/1.42,(dc-60)/1.42));   // (its long half-axis may reach 1.42 times A where the outline bulges: it must fit its lattice cell and the organ)
      if(A>45){const a=thAx+(h2(i,j,984)-0.5)*1.5;thOn=1;thCx=cx;thCy=cy;thA=A;thB=mx(A/asp,38);if(thB>A)thB=A;thCa=cos(a);thSa=sin(a);thZ=45+50*h2(i,j,985)}}}
  if(!thOn){thF=-1e9;return}
  const dx=x-thCx,dy=y-thCy,rr=hyp(dx,dy);if(rr<1){thF=thB;return}
  const r=hyp((dx*thCa+dy*thSa)/thA,(dy*thCa-dx*thSa)/thB),q=0.72+0.5*vnoise(x/170,y/170,986)+0.2*vnoise(x/52,y/52,987);
  thF=(q-r)*rr/r;
}
function thHassall(r,th,R,px,sd){ // a Hassall's corpuscle of radius R, seen at r from its centre in direction th
  gLab="Hassall's corpuscle";
  if(px>=6){oE+=THH[0];oH+=THH[1];oR+=THH[2];return}
  const w=det(px,2.5,6),c=0.48*R;
  if(r<c){oE+=1.06+0.035*sin(r*0.9+3*vnoise(r/7,th*2,sd+5))*w;   // the centre: keratin, glassy and deep pink, with a few dark grains
    voro(r*cos(th),r*sin(th),10,0.9,sd+3);if(h2(vI,vJ,sd+4)<0.1)oH+=1.5*aa(0.9-vF,px)*w;return}
  const rw=r+1.6*(vnoise(th*3.1,r/9,sd+6)-0.5),k=(R-c)/3,l=mx(0,(rw-c)/k),f=l-floor(l),n=floor(l),m=5+3*n,u=(th+PI)/TAU*m+0.37*n+h2(n,3,sd),ui=floor(u),uf=(u-ui-0.5)/m*TAU*r;   // three shells of flattened cells wrapped round it, each cell a crescent with a thin dark nucleus
  oE+=0.86+0.1*line(abs(f-0.5)*k,0.25*k,px)*w-0.22*line(mn(f,1-f)*k,0.45,px)*w;
  let H=0.07;if(h2(ui%m,n,sd+1)<0.5)H=mix(H,nucl(uf,(f-0.5)*k,mn(4.6,0.34*TAU*r/m),mn(0.95,0.26*k),1,0,px,1.8,0.2),w);
  oH+=H;
}
let thHI=1e9,thHJ=1e9,thHOn=0,thHX=0,thHY=0,thHR=0,thHr=0,thHa=0,thHs=0;
function thHas(x,y){ // the Hassall's corpuscle nearest (x,y), if its lattice cell holds one: whole or absent, and only where the core is deep enough to hold it
  voro(x,y,190,0.8,988);const ci=vI,cj=vJ;thHr=vF;thHa=atan2(vDy,vDx);thHs=1000+((ci*7+cj)&3)*8;
  if(ci!==thHI||cj!==thHJ){thHI=ci;thHJ=cj;thHOn=0;
    if(h2(ci,cj,989)<0.55){const h=hi(ci,cj,988);thHX=(ci+0.5+((h&65535)/65536-0.5)*0.8)*190;thHY=(cj+0.5+((h>>>16)/65536-0.5)*0.8)*190;
      thHR=mn(19+27*h2(ci,cj,990)*h2(ci,cj,991),cellInr(ci,cj,190,0.8,988)-9);thIsle(thHX,thHY);thHOn=thF>thZ+thHR+10&&thHR>15?1:0}}
}
function thCells(x,y,px,f,zc){ // the tissue of an island at a point f um inside its outline, where the rim is zc deep
  thHas(x,y);
  if(thHOn&&thHr<thHR){thHassall(thHr,thHa,thHR,px,thHs);return}
  // the cells, on a lattice of their own: each is of the rim, of the core or of neither by where its own centre lies
  voro(x,y,6.6,0.9,993);const li=vI,lj=vJ,ldx=vDx,ldy=vDy,h=hi(li,lj,993),lx=(li+0.5+((h&65535)/65536-0.5)*0.9)*6.6,ly=(lj+0.5+((h>>>16)/65536-0.5)*0.9)*6.6;
  thIsle(lx,ly);const fc=thF-1-6*h2(li,lj,994),core=fc>thZ+6*(h2(li,lj,996)-0.5),t=h2(li,lj,995);
  gLab=f>zc?'Medulla':'Cortex';
  let H=0;const E=f<0?0.3:mix(0.36,0.56,sstep(zc-9,zc+9,f));   // (the ground between the nuclei: pinker in the core, where the epithelial cells are)
  if(fc>0&&!(thHOn&&hyp(lx-thHX,ly-thHY)<thHR+3.6)){
    if(!core){if(t<0.9){const r=nucFit(li,lj,6.6,0.9,993,2.8);H=nucl(ldx,ldy,r,r*0.94,1,0,px,2.1,0.15)}}   // lymphocytes, nucleus to nucleus
    else if(t<0.4){const r=nucFit(li,lj,6.6,0.9,993,2.7);H=nucl(ldx,ldy,r,r*0.94,1,0,px,2.1,0.15)}
    else if(t<0.58){const a=h2(li,lj,997)*PI,r=nucFit(li,lj,6.6,0.9,993,3.4);H=nucl(ldx,ldy,r,r*0.76,cos(a),sin(a),px,1.15,0.6)}}   // epithelial cells: larger, paler, oval nuclei
  if(px<2&&H>0.4)gLab=core&&t>=0.4?'Thymic epithelial cell':'Thymocyte';
  oE+=E;oH+=H;
}
function thymus(x,y,px,d,o){
  const dep=-d*1000;
  if(dep<0){const Y=y/1000;if(-dep>o.w*sstep(339,345,Y)*sstep(389.5,386,Y))return false;   // the loose tissue between it and the sternum and the great vessels; at its two ends it lies bare in the fat of the mediastinum
    gOrg='Mediastinum';gLab='Loose connective tissue';fibro(x,y,px,0.36,999);return}
  if(px>=180){gLab='Thymus';oE+=THF[0];oH+=THF[1];oR+=THF[2];return}
  if(dep<28){gLab='Capsule';fibroD(x,y,px,0.62,o,dep);return}
  thSh=o.sh;thAx=o.ax;thIsle(x,y);const f=thF,zc=thZ,e0=oE,h0=oH,r0=oR,far=px>90?det(px,90,180):1;
  let isl=0,fE=0,fH=0,fR=0,lab='';   // (isl: the island's share of this pixel; fE, fH, fR: what the island is here)
  if(f>-3-px){
    if(px>=4){const m=sstep(zc-10,zc+14,f);fE=mix(THC[0],THM[0],m);fH=mix(THC[1],THM[1],m);fR=mix(THC[2],THM[2],m);lab=m>0.5?'Medulla':'Cortex';
      if(px<16&&f>zc){thHas(x,y);thIsle(x,y);   // a corpuscle is still to be seen from here, as a pink dot
        if(thHOn){const c=aa(thHR-thHr,px)*det(px,10,16);if(c>0){fE=mix(fE,THH[0],c);fH=mix(fH,THH[1],c);fR=mix(fR,THH[2],c);if(c>0.5)lab="Hassall's corpuscle"}}}}   // from where its cells cannot be told apart
    if(px<7&&f>-3){thCells(x,y,px,f,zc);lab=gLab;const w=det(px,4,7);fE=mix(fE,oE-e0,w);fH=mix(fH,oH-h0,w);fR*=1-w;oE=e0;oH=h0}
    isl=px<4?(f>-3?1:0):aa(f+3,px);
    if(isl>=1){oE+=mix(THF[0],fE,far);oH+=mix(THF[1],fH,far);oR+=mix(THF[2],fR,far);gLab=far<0.5?'Thymus':lab;return}}
  // fat, in lobules between thin septa; the fat cells mould to the islands
  let lim=f>-1e8?-f-3:1e9;gLab='Adipose tissue';
  // (the septa as in adipose tissue elsewhere: drawn whole to 16 um per pixel, then by the share of the pixel they cover)
  {voroB(x,y,2100,0.85,998);const sb=vB,ok=lim>14&&dep>60;
    if(px<16){if(sb<8&&ok){gLab='Septum';septum(x,y,px,sb,vNx,vNy,0.7,8)}else{if(sb-8<lim&&dep>60)lim=sb-8;fat(x,y,px,lim)}}
    else{const c=ok?line(sb,8,px):0;
      if(c>=1){gLab='Septum';septum(x,y,px,sb,vNx,vNy,0.7,8)}
      else{const e1=oE,h1=oH;if(px<30&&sb-8<lim&&dep>60)lim=sb-8;fat(x,y,px,lim);if(c>0){lobMix(c,0.7,FIBH,e1,h1);if(c>0.5)gLab='Septum'}}}}
  if(isl>0){oE=e0+mix(oE-e0,fE,isl);oH=h0+mix(oH-h0,fH,isl);oR=r0+mix(oR-r0,fR,isl);if(isl>0.5)gLab=lab}
  if(far<1){oE=e0+mix(THF[0],oE-e0,far);oH=h0+mix(THF[1],oH-h0,far);oR=r0+mix(THF[2],oR-r0,far);if(far<0.5)gLab='Thymus'}
}
