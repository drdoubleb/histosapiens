// ===== basic tissues: stroma, fat, muscle, blood, bone, cartilage, vessels, skin =====
function fibro(x,y,px,amt,seed){ // irregular collagenous stroma, one continuous texture for the whole body
  let E=amt,H=0.035;
  if(px<20){const d=det(px,4,20),n=fibTex(x,y);
    E*=1+d*((n-0.5)*0.62+(vnoise(x/11,y/11,908)-0.5)*0.25);if(n<0.2)E*=1-d*0.55*sstep(0.2,0.1,n);
    if(px<5){voro(x,y,36,0.9,909);const w=det(px,2,5);
      if(h2(vI,vJ,910)<0.45){let h=0;if(vF<8.5){const dx=vDx,dy=vDy;fibDir(x-dx,y-dy);h=nucl(dx,dy,6.5,1.25,fbC,fbS,px,1.9,0.15)}H=mix(H,h,w)}else H*=1-w}
  }
  oE+=E;oH+=H;
}
function fat(x,y,px,lim){ // lim: distance to something the fat cells must mould to (a septum), if any
  let m=0.075,H=0.012;
  if(px<30){if(x!==fcPX||y!==fcPY)fatSeed(x,y);const d=det(px,5,30),b=lim<fcB?lim:fcB;
    m=mix(m,line(b,0.85,px),d);
    if(px<4){const ang=h2(fcI,fcJ,12)*TAU,da=abs(wrapA(atan2(fcDy,fcDx)-ang));
      H=1.9*aa((1-hyp((b-1.9)/1.5,da*fcF/6.5))*1.5,px)*det(px,2,4)}
  }
  oE+=0.03+0.8*m;oH+=H;
}
// adipose lobules with fibrous septa and the odd vessel
function fatLob(x,y,px){ // fat in lobules; each adipocyte beside a septum ends at it with its own membrane instead of being crossed by it
  gLab='Adipose tissue';let lim=1e9;
  if(px<140){voroB(x,y,2300,0.85,13);
    if(px<40){if(vB<11){gLab='Fibrous septum';septum(x,y,px,vB,vNx,vNy,0.7,11);return}lim=vB-11}
    else oE+=0.5*line(vB,11,px)*det(px,30,140)}
  fat(x,y,px,lim);
}
function smusL(u,v,px,lam){ // smooth muscle, cells running along u. lam: spacing of elastic lamellae in v, which the nuclei keep clear of; without it the cells undulate gently
  if(!lam)v+=5*sin(u/41+2.2*vnoise(u/190,v/70,50));
  let E=0.78,H=0.055;
  if(px<12){const d=det(px,3,12);E+=0.26*(vnoise(u/60,v/4.5,51)-0.5)*d;
    if(px<5){voro(u/7,v,7.5,0.9,52);const w=det(px,2,5);let h=0;
      if(h2(vI,vJ,53)<0.55){const vs=v-vDy;if(!lam||abs(vs/lam-floor(vs/lam)-0.5)*lam>3)h=nucl(vDx*7,vDy,8.5,1.45,1,0,px,1.75,0.3)}
      H=mix(H,h,w)}}
  oE+=E;oH+=H;
}
function smusX(x,y,px){ // smooth muscle cut across
  let E=0.74,H=0.11;
  if(px<5){voroB(x,y,7.2,0.8,54);const w=det(px,1.5,5);E-=0.22*line(vB,0.4,px)*w;
    H=mix(H,h2(vI,vJ,55)<0.33?nucl(vDx,vDy,1.9,1.9,1,0,px,1.8,0.3):0,w)}
  oE+=E;oH+=H;
}
function muscle(x,y,px,cx,sx){ // skeletal muscle, fibres along (cx,sx)
  gLab='Skeletal muscle';
  const u=x*cx+y*sx;let v=-x*sx+y*cx,E=0.98,H=0.045;
  if(px<400){voroB(u/5,v,1500,0.8,21);const p=line(vB,13,px)*det(px,80,400);
    if(p>0.5&&px<30){gLab='Perimysium';fibro(x,y,px,0.5,22);return}
    E=mix(E,0.35,p)}
  if(px<25){const d=det(px,5,25);
    v+=44*(vnoise(u/700,v/260,23)-0.5);
    const W=54,k=floor(v/W),t=v-k*W,e0=(h2(k,0,24)-0.5)*W*0.36,e1=(h2(k+1,0,24)-0.5)*W*0.36;
    const dl=t-e0,dr=W+e1-t,de=dl<dr?dl:dr;
    E=mix(E,0.18,line(de,0.9,px)*d);
    E*=1+0.07*(h2(k,1,25)-0.5)*d;
    if(px<6){const w=det(px,2.5,6),Ls=95,side=dl<dr?0:1,kk=dl<dr?k:k+1,q=u/Ls+h2(kk,2,26),j=floor(q);
      let hn=0;if(h2(j,kk*2+side,27)<0.62){const u0=(q-j-0.5-(h2(j,kk,28)-0.5)*0.5)*Ls;hn=nucl(u0,de-2.6,7.5,1.5,1,0,px,1.8,0.25)}
      H=mix(H,hn,w)}
    if(px<0.9)E*=1+0.085*sin(u*TAU/2.3)*det(px,0.35,0.9)*aa(de-2,px);
  }
  oE+=E;oH+=H;
}
function leuko(dx,dy,r,px,t){ // white cell; returns coverage
  const kind=t<0.6?0:t<0.85?1:2,R=kind===1?4.4:6.3,c=aa(R-r,px);if(c<=0)return 0;
  const a=t*40,ca=cos(a),sa=sin(a),u=dx*ca+dy*sa,v=dy*ca-dx*sa;let h=0,e=0.28,rr=0;
  if(kind===0){const d1=hyp(u-2.3,v-0.9),d2=hyp(u+2.2,v-1),d3=hyp(u,v+2.2),dm=mn(d1,mn(d2,d3));h=2.3*aa(2.05-dm,px);
    h=mx(h,1.6*aa(0.5-abs(v-0.9+(u*u)*0.0),px)*aa(2.2-abs(u),px));}
  else if(kind===1){h=2.4*aa(3.5-r,px);e=0.2}
  else{const d1=hyp(u-2.4,v),d2=hyp(u+2.4,v);h=2.2*aa(2.2-mn(d1,d2),px);rr=0.75*(0.5+vnoise(gX*1.4,gY*1.4,45));e=0.5}
  oH+=h*c;oE+=e*c;oR+=rr*c*(1-c01(h));return c;
}
const BLR=1,BLE=0.06;   // blood at low power: the amounts that give the mean colour of the packed red cells drawn at high power
function blood(x,y,px){
  gLab='Blood';
  if(px>5){oR+=BLR;oE+=BLE;return}
  const d=det(px,1.5,5);let r=rbcM(x,y,px,41,0.88),c=0;
  if(px<2.6){voro(x,y,58,0.9,43);const h=h2(vI,vJ,44);if(h<0.2){gLab='Leukocyte';c=leuko(vDx,vDy,vF,px,h/0.2)*det(px,1.5,2.6)}}
  oR+=mix(BLR,0.3+1.75*r,d)*(1-c);oE+=mix(BLE,0.16,d);
}
// bone: dep = mm below the bone surface; ct = cortical thickness mm; red = fraction of haematopoietic marrow
// Lamellar bone matrix with osteocytes, in osteons round Haversian canals. Two flat tones, each the stain that lets through the mean light of the
// detail it stands for (measured): BMM, the matrix with its lacunae and osteocytes, once those can no longer be seen; BMF, the whole, canals
// included, from far off.
const BMM=[1.08,0.112],BMF=[1.0087,0.1099,0.0298];
function boneM(x,y,px){
  if(px>=40){oE+=BMF[0];oH+=BMF[1];oR+=BMF[2];return}
  voro(x,y,230,0.8,31);const r=vF,d=det(px,8,40),R=20+10*h2(vI,vJ,32);
  if(r<R){gLab='Haversian canal';oE+=mix(BMF[0],0.12,d);oH+=mix(BMF[1],0.04,d);oR+=mix(BMF[2],px<6?rbcM(x,y,px,33,0.3):0.146,d);return}   // (0.146: its red cells, when they cannot be told apart)
  const w=px<5?det(px,1.5,5):0;let E=mix(BMM[0],1.12,w),H=mix(BMM[1],0.1,w);
  if(w>0){E*=1+0.07*sin(r*TAU/7.5)*w;
    const ring=floor(r/24),rr=(ring+0.5)*24,n=Math.max(5,floor(TAU*rr/30)),th=atan2(vDy,vDx),t=(th/TAU+0.5)*n+h2(ring,vI,34),k=floor(t),f=t-k-0.5;
    const arc=f*TAU/n*r,rad=r-rr,q=hyp(arc/5.2,rad/2);
    if(h2(k,ring+vJ*7,35)<0.7){const c=aa((1-q)*2,px)*w;E=mix(E,0.1,c);H=mix(H,nucl(arc,rad,3.4,1.15,1,0,px,2,0.1),c)}}   // an osteocyte in its lacuna (the matrix round the lacuna keeps its stain)
  oE+=mix(BMF[0],E,d);oH+=mix(BMF[1],H,d);oR+=BMF[2]*(1-d);
}
const MGE=0.34,MGH=0.13;   // the loose ground of cellular marrow, between its cells
// What bone() tells marrow() about the bone round it: the bone's outline if it has one, the cortex's thickness (mm), the distance from the cortex at this pixel (um),
// and the trabecular field here with the level below which it is bone (or the osteoblasts on it).
let mwSh=null;
let mwCt=0;
let mwDc=1e9;
let mwN=1;
let mwTh=-1;
// The distance (um) from a point in cellular marrow to the nearest fat cell: to the nearest edge of the fat-cell tessellation that has a fat cell beyond it.
// Negative if the point is itself inside a fat cell.
function fatRoom(x,y,red){
  const S=78,J=0.9,qx=x/S,qy=y/S,ix=floor(qx),iy=floor(qy);let best=1e9,bi=0,bj=0,bx=0,by=0;
  for(let j=-1;j<=1;j++)for(let i=-1;i<=1;i++){const h=hi(ix+i,iy+j,36),cx=ix+i+0.5+((h&65535)/65536-0.5)*J-qx,cy=iy+j+0.5+((h>>>16)/65536-0.5)*J-qy,d=cx*cx+cy*cy;
    if(d<best){best=d;bi=ix+i;bj=iy+j;bx=cx;by=cy}}
  if(h2(bi,bj,37)>red*0.62)return -1;
  let m=1e9;
  for(let j=-2;j<=2;j++)for(let i=-2;i<=2;i++){if((i===0&&j===0)||h2(bi+i,bj+j,37)<=red*0.62)continue;
    const h=hi(bi+i,bj+j,36),cx=bi+i+0.5+((h&65535)/65536-0.5)*J-qx,cy=bj+j+0.5+((h>>>16)/65536-0.5)*J-qy,ex=cx-bx,ey=cy-by,
      d=(cx*cx+cy*cy-best)/(2*sqrt(ex*ex+ey*ey));if(d<m)m=d}
  return m*S-0.9;
}
function marrow(x,y,px,red){
  gLab=red>0.5?'Haematopoietic marrow':'Fatty marrow';
  // Two flat tones, each the stain that lets through the mean light of the detail it stands for (measured at 1 to 4 um per pixel, for each share of
  // red marrow): the whole marrow, fat cells and cells together, from far off; and its cellular part alone, once its cells can no longer be told apart.
  const fE=0.0463+0.0397*red+0.0726*red*red,fH=0.0044+0.1678*red+0.0236*red*red,fR=0.0067+0.1278*red-0.0352*red*red;
  if(px>60){oE+=fE;oH+=fH;oR+=fR;return}
  const MWE=0.336+0.01*red,MWH=0.302+0.024*red,MWR=0.083+0.013*red;
  voroB(x,y,78,0.9,36);const isFat=h2(vI,vJ,37)>red*0.62,b=vB,bnx=vNx,bny=vNy,fI=vI,fJ=vJ,fDx=vDx,fDy=vDy,fF=vF,d=det(px,6,60);
  // A megakaryocyte is whole wherever its own centre lies in cellular marrow, clear of bone: the fat cells around it give way, and no other cell overlaps it.
  let mk=false,mDx=0,mDy=0;
  if(px<8){voro(x,y,200,0.9,38);const hm=h2(vI,vJ,39);
    if(hm<0.9&&vF<34&&cellInr(vI,vJ,200,0.9,38)>23){mDx=vDx;mDy=vDy;const r=vF,cx=x-mDx,cy=y-mDy;voro(cx,cy,78,0.9,36);
      if(h2(vI,vJ,37)<=red*0.62&&trabN(cx,cy)>0.15){mk=true;
        if(r<21){gLab='Megakaryocyte';const c=aa(19-r,px);
          const a=hm*90,d1=hyp(mDx-5*cos(a),mDy-5*sin(a)),d2=hyp(mDx+4*cos(a+1),mDy+4*sin(a+1)),d3=hyp(mDx-3*cos(a+2.4),mDy+5*sin(a+2.4)),d4=hyp(mDx+1,mDy-1);
          const dm=mn(mn(d1,d2),mn(d3,d4));
          oE+=mix(isFat?0.03:MGE,0.62*(0.94+0.12*vnoise(x/2.2,y/2.2,41))+0.3*line(19-r,0.5,px),c);oH+=c*2.1*aa(5.2-dm,px)*(0.75+0.5*vnoise(x*0.9,y*0.9,40))+(isFat?0:MGH*(1-c));return}}}}
  if(isFat&&b>0.9){let H=0;if(px<4){const ang=h2(fI,fJ,12)*TAU,da=abs(wrapA(atan2(fDy,fDx)-ang));H=1.9*aa((1-hyp((b-1.9)/1.5,da*fF/6.5))*1.5,px)*det(px,2,4)}   // the fat cell's own nucleus, flattened against its rim
    oE+=mix(fE,0.03,d);oH+=mix(fH,H,d);oR+=mix(fR,0,d);return}
  if(isFat){oE+=0.7;return}
  // cellular marrow
  let E=MGE,H=MGH,R=0;   // the loose ground between the cells
  if(px<8){
    // Every cell is drawn whole. Its nucleus is no larger than fits inside its own patch of the tessellation, and its cytoplasm stops a hair short of the
    // patch's edge, so two cells that crowd each other are flattened against one another, with a cleft between, and neither is sliced.
    voroB(x,y,8.4,0.62,46);const t=h2(vI,vJ,47),t2=h2(vI,vJ,48),sDx=vDx,sDy=vDy,sF=vF,sB=vB,inr=cellInr(vI,vJ,8.4,0.62,46);
    // ...and only where the whole of it is clear of fat cells, of a megakaryocyte and of bone. The room it has is measured from its own centre, so the
    // answer is the same for every pixel of the cell.
    const cx=x-sDx,cy=y-sDy;let room=b<16?fatRoom(cx,cy,red):1e9,fade=1;
    if(mk)room=mn(room,hyp(mDx-sDx,mDy-sDy)-20);
    if(mwN<mwTh+0.03)room=mn(room,(trabN(cx,cy)-mwTh)/0.0018);                       // trabeculae and the osteoblasts along them
    if(mwDc<16){if(mwSh)room=mn(room,(-sdf(mwSh,cx/1000,cy/1000)-mwCt)*1000);     // the inner face of the cortex
      else fade=sstep(1.5,8,mwDc)}                                                 // (where the bone's outline is not to hand, the cells fade out towards it)
    if(t<0.13){const r=mn(3.3,inr-0.2);if(r>2.6&&room>r+0.4){const c=aa(r-sF,px)*fade;R=c*(1-0.4*aa(r*0.4-sF,px))*1.4;H*=1-c}}          // a red cell
    else if(t<0.5){const rn=mn(3.1,inr-0.55),rc=rn+1.1;                                              // erythroid: a small, dark, round nucleus in a thin rim of blue cytoplasm
      if(rn>2&&room>rc+0.3){const c=aa(mn(rc-sF,sB-0.3),px)*fade;E=mix(E,0.46,c);H=mx(mix(H,0.36,c),fade*nucl(sDx,sDy,rn,rn,1,0,px,2.5,0))}}
    else if(t<0.94){const f=mn(1,(inr-0.55)/4),rc=4*f+1.7;                                           // myeloid: a larger nucleus in pink, granular cytoplasm
      if(f>0.55&&room>rc+0.3){const a=t2*TAU,c=aa(mn(rc-sF,sB-0.3),px)*fade;E=mix(E,0.62*(0.92+0.16*vnoise(x/1.4,y/1.4,49)*det(px,0.5,2)),c);H=mx(mix(H,0.1,c),fade*nucl(sDx,sDy,4*f,3.5*f,cos(a),sin(a),px,1.5,0.55))}}
    const w=det(px,2.5,8);H=mix(MWH,H,w);R=mix(MWR,R,w);E=mix(MWE,E,w);
  }else{H=MWH;R=MWR;E=MWE}
  oE+=mix(fE,E,d);oH+=mix(fH,H,d);oR+=mix(fR,R,d);
}
const OBE=0.49,OBH=0.185;   // the row of osteoblasts on a trabecula, when its cells cannot be told apart
function trabA(x,y){return vnoise(x/820,y/820,30)-0.5+0.3*(vnoise(x/330,y/330,30)-0.5)}   // the field whose values near zero are trabecular bone
function trabN(x,y){return abs(trabA(x,y))}
function bone(x,y,px,dep,ct,red,tr,shp){ // tr: how much spongy bone the marrow space holds (1, or less in the shaft of a long bone); shp: the bone's outline, where it has one
  if(dep<0.07){gLab='Periosteum';fibro(x,y,px,0.75,29);return}
  if(dep<ct){gLab='Cortical bone';boneM(x,y,px);return}
  // Trabecular bone in marrow: the trabeculae are where the field n is under a threshold. sh is how much of this pixel's stain is bone's.
  // At high power a trabecula has a sharp edge. From lower power a pixel is wider than that edge, and then wider than the trabecula: it holds bone
  // and marrow in some proportion c. That is found by taking the field to change steadily across the pixel, by as much as it does from one side of
  // the pixel to the other (dl is the half of that). A trabecula thinner than a pixel so fades into a paler, broader band instead of breaking into
  // dots or vanishing, where trabeculae crowd the bone is darker, and a patch of bone keeps its own share of bone, and so its colour, at every level.
  // Only when a pixel is as wide as the pattern itself does the share become the same everywhere (0.2 for each unit of k).
  // Along each trabecula runs a row of osteoblasts. Below 4 um per pixel its cells are drawn; above, it is a band too fine to hold cells, which
  // takes the share ob of the pixel that it covers and the tone its cells average to (OBE, OBH; measured), so the bone does not lose it.
  const k=tr===undefined?1:tr,n=trabN(x,y);let sh,c=0,ob=0;
  if(px<=7.5){sh=c=sstep(0.07*k,(0.07-mx(0.0012,0.0016*px))*k,n);   // (the edge of a trabecula is sharp at high power)
    if(px>=4){const dr=0.00036*px,a0=0.07*k;ob=(mn(n+dr,a0+0.008)-mx(n-dr,a0))/(2*dr);ob=ob<0?0:ob>1?1:ob}}
  else{const w=0.064*k;
    if(n<w+0.014+0.0014*px){const h=px*0.5,g=0.48*hyp(trabA(x+h,y)-trabA(x-h,y),trabA(x,y+h)-trabA(x,y-h)),dl=mx(0.006*k,g),d2=dl*dl,   // (further than that from a trabecula, a pixel holds none of it)
        f=1+1.75*d2+2.6*d2*d2,far=sstep(0.5,0.3,dl)*sstep(1100,600,px),do_=mx(0.0027,g);   // (f: the field has fewer values far from zero than near it)
      c=(mn(n+dl,w)-mx(n-dl,-w))*f/(2*dl);c=c<0?0:c>1?1:c;c=mix(0.2*k,c,far);
      const a0=0.07*k;ob=(mx(0,mn(n+do_,a0+0.008)-mx(n-do_,a0))+mx(0,mn(n+do_,-a0)-mx(n-do_,-a0-0.008)))*f/(2*do_);ob=mix(0.025,ob>1-c?1-c:ob,far)}
    // Light adds, stain does not: a pixel half bone and half marrow lets through the mean of their light, which is more than a pixel of half their
    // stain would. The share of stain that gives that light, in green, where the two differ most (D: how much more of it bone absorbs than marrow):
    const D=0.911-0.255*red-0.05*red*red;sh=c<=0?0:c>=1?1:-Math.log(1-c*(1-exp(-D)))/D}
  if(sh>=0.999){gLab='Trabecular bone';boneM(x,y,px);return}
  mwSh=shp||null;mwCt=ct;mwDc=(dep-ct)*1000;mwN=n;mwTh=0.07*k+(px<4?0.008:0);
  if(sh>0.001||ob>0.001){const e0=oE,h0=oH,r0=oR;marrow(x,y,px,red);let me=oE-e0,mh=oH-h0,mr=oR-r0,lab=gLab;
    if(ob>0.001){const q=mn(1,ob/(1-c));me=mix(me,OBE,q);mh=mix(mh,OBH,q);mr*=1-q;if(q>0.5)lab='Osteoblasts'}
    if(sh>0.001){oE=e0;oH=h0;oR=r0;boneM(x,y,px);oE=e0+mix(me,oE-e0,sh);oH=h0+mix(mh,oH-h0,sh);oR=r0+mix(mr,oR-r0,sh);gLab=sh>0.5?'Trabecular bone':lab}
    else{oE=e0+me;oH=h0+mh;oR=r0+mr;gLab=lab}
    return}
  if(n<0.07*k+0.008&&px<4){gLab='Osteoblasts';oE+=0.5;cellsN(x,y,px,8,0.7,2.3,1.9,0.3,56);return}
  marrow(x,y,px,red);
}
function cartilage(x,y,px,dep){ // dep = um below the perichondrium
  gLab='Hyaline cartilage';
  let pw=0,pe=0,ph=0; // perichondrium: the surrounding collagen condenses and then merges into the matrix instead of stopping at a line
  if(dep<72){pw=1-sstep(30,72,dep);const e0=oE,h0=oH;fibro(x,y,px,mix(0.5,0.76,sstep(-5,26,dep)),57);pe=oE-e0;ph=oH-h0;oE=e0;oH=h0;
    if(pw>0.5)gLab='Perichondrium';if(pw>=1){oE+=pe;oH+=ph;return}}
  const zone=sstep(60,300,dep);let E=0.2+0.1*(1-zone),H=0.34+0.12*zone;
  if(px<30){const d=det(px,6,30);voro(x,y,36,0.85,58);
    const h=h2(vI,vJ,59),pair=h<0.42&&zone>0.4?1:0,a=h*17,ca=cos(a),sa=sin(a);
    let dx=vDx*ca+vDy*sa,dy=vDy*ca-vDx*sa;if(pair)dx=abs(dx)-mix(4,6.5,zone);
    const ra=mix(5,8.5,zone),rb=mix(2.6,7,zone),q=hyp(dx/ra,dy/rb);
    H+=0.3*sstep(2.1,1,q)*d;                                   // territorial matrix
    const lac=aa((1-q)*rb,px)*d;
    if(lac>0){E=mix(E,0.05,lac);H=mix(H,0.02,lac);
      if(px<5){const cq=hyp((dx+0.6)/(ra*0.62),dy/(rb*0.62));const cc=aa((1-cq)*rb*0.6,px);E+=0.45*cc*lac;
        H+=nucl(dx+0.6,dy,mn(2.4,ra*0.4),mn(2.2,rb*0.42),1,0,px,2,0.3)*lac}}
  }
  oE+=mix(E,pe,pw);oH+=mix(H,ph,pw);
}
function regionFat(X,Y){
  const ax=abs(X);let t=10500;
  t=mix(t,6500,sstep(880,960,Y));                 // legs
  t=mix(t,4800,sstep(165,205,ax)*sstep(960,880,Y));  // arms
  t=mix(1700,t,sstep(215,300,Y));                 // head and neck
  t=mix(t,2400,sstep(1600,1680,Y));               // feet
  if(ax>225&&Y>790&&Y<990)t=mix(t,1900,sstep(790,840,Y));
  return t;
}
// Hair. Follicles stand at uneven intervals along the skin, all leaning the same way; each is drawn in the plane of the section, from its opening down
// to its bulb: the shaft in its inner and outer root sheaths, the bulb with its matrix round a dermal papilla, a sebaceous gland opening into the
// upper part, and the arrector pili muscle running from below the gland up to the papillary dermis, on the side to which the hair leans.
// s: um along the skin; lim: how much depth there is to hold a follicle; scalp: long, close-set terminal hairs rather than sparse fine ones.
const HT=0.32,HC=0.9524,HS=0.3048;   // tangent, cosine and sine of the lean
const HFE=0.464,HFH=0.145,HFY=0.151,HFS=0.27,HFB=0.03,HGS=0.043,HGB=0.004;   // (HFS, HFB: the follicles' share of the dermis they reach into, on the scalp and elsewhere; HGS, HGB: the glands')
const PCE=0.2,PCH=0.105,SGE=0.295,SGH=0.1;   // a Pacinian corpuscle from far off   // a follicle from far off: the mean of its shaft, sheaths and bulb
function ellIn(u,v,ru,rv){ // roughly how far inside an ellipse a point is, in um (negative outside)
  const e=hyp(u/ru,v/rv);return e<1e-6?mn(ru,rv):(1-e)*e/hyp(u/(ru*ru),v/(rv*rv));
}
// One hair follicle with its sebaceous gland, in its own coordinates: a, um down the follicle from its opening; rho, um to one side of its axis (the gland
// lies on the negative side). dep: um below the skin surface; j: where the epidermis ends; L: the follicle's length; rs0: the radius of the shaft.
// Returns 1 if it drew the point, 2 if the point is the follicle's but is drawn by what lies round it, 0 if the point is not the follicle's.
function follicleU(x,y,px,a,rho,dep,j,L,rs0,scalp,fd){
  const ar=abs(rho),T0=(scalp?40:26)+mx(0,110-a)*0.45,ro0=rs0+15+T0;
  if(!(a>-40&&a<L+25&&ar<ro0+215))return 0;
  // the bulb: over its last quarter of a millimetre the follicle swells and closes round below, and the outer root sheath thins to a layer or two
  const tb=(a-(L-240))/260,qb=mx(0,(tb-0.55)/0.45),ro=tb>0?ro0*(1+0.5*sstep(0,0.55,tb))*sqrt(mx(0,1-qb*qb)):ro0;
  const ri=ro-mix(T0,9,sstep(L-420,L-190,a)),rs=ri*rs0/(rs0+15);
  // the sebaceous gland, on the side to which the hair leans: lobes that cluster round the top of a short duct
  const G=scalp?1:0.72,da=a-0.3*L-20,dr=rho+ro0+25,d1=ellIn(da-175*G,dr+50*G,165*G,62*G),d2=ellIn(da-95*G,dr+120*G,105*G,50*G);
  if(px>=12){ // from far off: a dark column with a pale gland beside it
    const hf=scalp?HFS:HFB,hg=scalp?HGS:HGB,fy=scalp?HFY:HFY*0.4,bE=0.71+fd*(hf*(HFE-0.71)+hg*(SGE-0.71)),bH=0.035+fd*(hf*(HFH-0.035)+hg*(SGH-0.035)),bY=fd*hf*fy;   // the dermis round it at this distance
    if(dep>j&&a<L&&ar<ro+9){gLab='Hair follicle';oE+=mix(HFE,bE,fd);oH+=mix(HFH,bH,fd);oY+=mix(fy,bY,fd);return 1}
    if(dep>j&&(d1>0||d2>0)){gLab='Sebaceous gland';oE+=mix(SGE,bE,fd);oH+=mix(SGH,bH,fd);oY+=bY*fd;return 1}
    return 2}
  const d3=ellIn(da-10*G,dr+52*G,48*G,40*G),dm=mx(d1,mx(d2,d3)),dn=d1+d2+d3-dm-mn(d1,mn(d2,d3));   // dm: um inside the nearest lobe; dn: inside the next one
  if(dep>j+20&&rho<0&&da<40&&da>-110&&dm<6){ // its duct, up into the follicular canal
    const ax=0.3*L+20+12*G,ay=-(ro0+25+28*G),bx=0.3*L-34,by=-(ri-2),ex=bx-ax,ey=by-ay,t=c01(((a-ax)*ex+(rho-ay)*ey)/(ex*ex+ey*ey)),dd=hyp(a-ax-t*ex,rho-ay-t*ey);
    if(dd<24&&ar>ri-3){gLab='Sebaceous duct';if(dd>12){oE+=0.36;oH+=0.07;cellsN(x,y,px,7.5,0.8,2.6,2,0.25,242)}else oE+=0.1+0.12*vnoise(x/5,y/5,239);return 1}}
  if(tb>0){
    if(tb<1&&ar<ro+9){
      const u=(L+20-a)/150,pr=u>0&&u<1?ro0*(0.14*(1-u)+0.42*sin(PI*Math.pow(u,1.3))):0;
      if(ar<pr){gLab='Dermal papilla';oE+=0.3;oH+=0.03;cellsN(x,y,px,11,0.45,2.2,1.9,0.2,232);if(px<3){voro(x,y,46,0.8,240);if(vF<5.5){if(vF>4)oE+=0.3;else oR+=rbcM(x,y,px,241,0.8)*1.2}}return 1}
      if(ar>ro){gLab='Connective tissue sheath';oE+=0.72;oH+=0.06;return 1}
      if(a>L-170-70*mx(0,1-ar*ar/(ri*ri))){gLab='Hair matrix';oE+=0.45;oH+=0.1;oY+=0.2*sstep(L-30,L-130,a)*sstep(ri,0.3*ri,ar)*(scalp?1:0.4);cellsN(x,y,px,6.4,0.92,2.5,2.1,0.1,233);return 1}}
    else if(tb>=1)return 2}
  if(a>=0||ar<rs+4){
    if(ar<rs){if(a<0.3*L&&ar>rs-3.5&&dep<j)return 2;gLab='Hair shaft';oE+=0.5;oY+=scalp?0.5:0.22;oH+=0.05+0.15*line(ar,rs*0.14,px);return 1}
    if(dep<j){if(ar<rs+4){gLab='Follicular canal';return 1}return 2}   // (through the epidermis: only the canal and the shaft in it)
    if(ar<ri){if(a<0.3*L){gLab='Follicular canal';oE+=0.08*sstep(0.6,0.9,vnoise(x/5,y/9,234));return 1}
      gLab='Inner root sheath';oE+=0.78;oH+=0.04+0.5*sstep(0.62,0.9,vnoise(x/2.2,y/2.2,235))*det(px,0.8,3);return 1}
    if(ar<ro){gLab=a<110?'Infundibulum':'Outer root sheath';oE+=0.33;const m=(ri+ro)/2;oH+=0.06+nucl(a-9.5*Math.round(a/9.5),ar-m+(ro-ri)*0.22*(Math.round(a/9.5)&1?1:-1),2.8,3.6,0,1,px,1.6,0.35);return 1}
    if(ar<ro+9){gLab='Connective tissue sheath';oE+=0.72;oH+=0.05;return 1}}
  if(dep>j+20&&rho<0&&dm>0){gLab='Sebaceous gland';
    if(dm<9||dn>0&&dm-dn<3.2){oE+=0.5;oH+=0.12;cellsN(x,y,px,7,0.8,2.3,1.9,0.2,236);return 1}   // the dark, flat cells at the edge of each lobe
    voroB(x,y,25,0.85,237);const rp=sstep(9,55,dn>0?mn(dm,dm-dn+5):dm);   // the cells swell and fill with lipid on their way in from the edge
    oE+=mix(0.3,0.11,rp)+0.07*vnoise(x/2.6,y/2.6,238)+0.3*line(vB,0.5,px)*det(px,1,5);oH+=0.02+nucl(vDx,vDy,2.5,2.5,1,0,px,1.7,0.25);return 1}
  return 0;
}
function hairUnit(x,y,px,s,dep,j,lim,scalp,fd){ // fd: how far the follicles have faded into the flat tone of the dermis that is used from far off (0 to 1)
  const P=scalp?640:1500,sp=s-dep*HT,k0=floor(sp/P);
  for(let k=k0-1;k<=k0+1;k++){
    if(h2(k,1,231)>(scalp?0.95:0.62))continue;
    const L=mn(scalp?mix(1750,2100,h2(k,2,231)):mix(900,1550,h2(k,2,231)),lim-110);if(L<650)continue;
    const sk=(k+0.5+0.36*(h2(k,0,231)-0.5))*P,ds=s-sk,a=ds*HS+dep*HC,rho=ds*HC-dep*HS,ar=abs(rho);   // a: um down the follicle from its opening; rho: um to one side of its axis
    const rs0=scalp?30+8*h2(k,3,231):13+9*h2(k,3,231),f=follicleU(x,y,px,a,rho,dep,j,L,rs0,scalp,fd);
    if(f===1)return true;if(f===2)continue;
    // arrector pili: from the follicle below the gland up to the papillary dermis
    const ab=0.68*L,rm=rs0+15+(scalp?40:26),bx=sk+ab*HS-rm*HC,by=ab*HC+rm*HS,ty=150;
    if(px<12&&dep>ty&&dep<by&&s<bx+30){
      const tx=bx-(scalp?0.8:0.9)*(by-150),ex=tx-bx,ey=ty-by,el=hyp(ex,ey),u=((s-bx)*ex+(dep-by)*ey)/el,v=((s-bx)*ey-(dep-by)*ex)/el;
      if(u>0&&u<el&&abs(v)<mix(24,11,u/el)&&ar>=rm+9){gLab='Arrector pili muscle';smusL(u,v,px);oE+=0.05;oH+=0.035;return true}}}
  return false;
}
function skin(x,y,px,dep,X,Y,acral,sh,lim){ // acral: 0 for thin skin, 1 for the thick skin of palm and sole, or a value between where one eases into the other; lim: the depth there is for hair follicles
  gOrg='Skin';
  const aw=+acral,sc=mix(15,320,aw),ep=mix(62,185,aw);acral=aw>0.5;
  let hf=0,hg=0,hfY=HFY;   // (from very far off the follicles and their glands are not drawn one by one: hf and hg are their shares of the dermis, mixed into its colour)
  if(aw<0.02&&dep<2400){const scalp=gPl===0?Y<98&&abs(X)<90:gPl===1&&(Y<72||X>28&&Y<150)&&X>-78,hl=mn(scalp?1925:1225,(lim||1e9)-110);if(!scalp)hfY=HFY*0.4;
    const fd=sstep(36,56,px);   // between 36 and 56 um a pixel the follicles fade into the dermis, which takes up their share of the colour
    if(px<56){const s=sarc(sh||S.body,X,Y)*1000;if(hairUnit(x,y,px,s,dep,sc+ep*(1+0.5*sin(TAU*s/105+4*vnoise(s/900,3,211))),lim||1e9,scalp,fd))return}
    if(hl>=650&&dep<hl){hf=fd*(scalp?HFS:HFB);hg=fd*(scalp?HGS:HGB)}}
  if(px>35){const a=bandC(dep,0,sc,px),b=bandC(dep,sc,sc+ep*1.3,px),r=mx(0,1-a-b);
    oE+=a*0.45+b*0.62+r*(0.71+hf*(HFE-0.71)+hg*(SGE-0.71));oH+=b*0.5+r*(0.035+hf*(HFH-0.035)+hg*(SGH-0.035));oY+=r*hf*hfY;gLab=dep<sc+ep*1.3?'Epidermis':'Dermis';return}
  const s=sarc(sh||S.body,X,Y)*1000,lam=acral?210:105;
  const j=sc+ep*(1+0.5*sin(TAU*s/lam+4*vnoise(s/900,3,211)))+55*aw;
  if(dep<sc){gLab='Stratum corneum';
    if(acral){oE+=0.6+0.12*sin(dep*TAU/8+0.8*sin(s/31))*det(px,1,6)}
    else{const t=dep+2.2*sin(s/7.5)+1.3*sin(s/3.1+dep*0.8),l=abs(sin(t*PI/3.7));oE+=mix(0.3,0.03+0.6*sstep(0.72,0.95,l),det(px,0.6,3))}
    return}
  if(dep<j){
    const t=(dep-sc)/(j-sc);
    if(dep-sc<4.5){gLab='Stratum granulosum';oE+=0.55;oH+=mix(0.75,0.4+0.9*vnoise(x/1.5,y/1.5,212),det(px,0.5,2));return}
    if(j-dep<8.5){gLab='Stratum basale';oE+=0.55;oH+=0.2;const k=floor(s/6.3),f=s-(k+0.5)*6.3;
      oH+=mix(0.8,nucl((j-dep)-4.4,f,3.4,2.1,1,0,px,2,0.3),det(px,1.5,5));
      oY+=0.55*sstep(0.5,0.85,vnoise(x/2.4,y/2.4,213))*sstep(8.5,4.5,j-dep)*det(px,1,5);return}
    gLab='Stratum spinosum';
    const fl=1+1.6*(1-t)*(1-t),v=(dep-sc)+1.6*(j-sc)*(1-(1-t)*(1-t)*(1-t))/3,w=det(px,2,7);
    voroB(s,v,10.5,0.85,214);
    const dsd=dep-vDy/fl;oE+=0.66-0.25*line(vB,0.45,px)*w;oH+=0.12+mix(0.32,dsd>sc+7.6&&dsd<j-11.2?nucl(vDx,vDy/fl,3,2.6/sqrt(fl),1,0,px,1.7,0.5):0,w);return}
  const dd=dep-j;
  if(acral&&px<12){ // thick skin: Meissner corpuscles in some of the dermal papillae
    const ph=(TAU*s/lam+4*vnoise(s/900,3,211)-1.5*PI)/TAU,kp=Math.round(ph),da=(ph-kp)*lam,dv=dep-(sc+0.5*ep+55+66);
    if(h2(kp,7,224)<0.3&&hyp(da/21,dv/58)<1){gLab='Meissner corpuscle';oE+=0.5+0.14*sin(dv*TAU/7.5)*det(px,0.8,3);oH+=0.03+nucl(da,dv-13*Math.round(dv/13),6.5,1.7,1,0,px,1.5,0.3);return}
  }
  if(acral&&dep>1350){ // Pacinian corpuscles deep in the dermis: an oval of thin lamellae, wider apart toward the outside, round a nerve ending
    voro(x,y,2300,0.6,225);
    if(vF<410&&h2(vI,vJ,226)<0.45){const cd=-sdf(sh||S.body,(x-vDx)/1000,(y-vDy)/1000)*1000;
      if(cd>1800&&cd<(lim||3300)-470){
        const th=PI*h2(vI,vJ,228),c=cos(th),sn=sin(th),u=vDx*c+vDy*sn,v=vDy*c-vDx*sn,r0=hyp(u/400,v/255),r=r0*(1+0.05*(vnoise(x/90,y/90,229)-0.5));
        if(r<1){gLab='Pacinian corpuscle';const w=det(px,2,9);
          if(w<=0){const f=sstep(35,20,px);oE+=mix(0.71,PCE,f);oH+=mix(0.035,PCH,f);return}   // (it fades into the dermis between 20 and 35 um a pixel)
          const R=hyp(u,v)/mx(r0,1e-3),rum=r*R;
          if(rum<21){oE+=mix(PCE,0.5+0.2*line(rum-7*Math.round(rum/7),1.2,px)+0.25*aa(3.5-rum,px),w);oH+=mix(PCH,0.03,w);return}   // the inner core, and the axon in it
          const q=26*Math.pow(r,0.6),m=q-floor(q)-0.5,d=m*R*Math.pow(r,0.4)/15.6;   // d: um from the nearest lamella
          oE+=mix(PCE,0.12+0.5*line(d,1.5,px)+0.3*sstep(0.955,0.985,r),w);
          oH+=mix(PCH,0.02+0.5*aa(1.4-abs(d),px)*sstep(0.56,0.76,vnoise(x/9,y/9,227)),w);return}}}}
  if(dd<110&&px<8){voro(x,y,75,0.9,221);if(h2(vI,vJ,222)<0.35&&vF<6){gLab='Capillary';if(vF>4.2){oE+=0.3;oH+=0.5}else oR+=rbcM(x,y,px,223,0.8)*1.4;return}}
  if(dep>1150&&px<30){voro(x,y,1700,0.9,217);
    if(h2(vI,vJ,218)<0.5&&vF<125){gLab='Eccrine sweat gland';voroB(x,y,34,0.8,220);const b=vB;
      if(b<1.3)oE+=0.4;else if(b>10.5)oE+=0.04;else{oE+=0.62;oH+=0.1+mix(0.3,ringN(atan2(vDy,vDx),vF,b,5.5,7,2.4,2.4,px,1.8,0.4,vI*31+vJ),det(px,1.5,5))}
      return}}
  gLab=dd<140?'Papillary dermis':'Reticular dermis';fibro(x,y,px,mix(0.46,0.74,sstep(50,260,dd)),219);
}
function bodyWall(x,y,px,dB){
  // thin skin eases into the thick skin of the hand and of the foot over a few centimetres, with no step in any layer
  const X=x/1000,Y=y/1000,ax=abs(X),acral=mx(sstep(1690,1720,Y),ax>236&&Y<990?sstep(836,866,Y):0);
  wallLayers(x,y,px,-dB*1000,X,Y,acral,S.body,mix(2300,3300,acral),regionFat(X,Y)*(0.8+0.4*vnoise(x/30000,y/30000,201)));
}
function wallLayers(x,y,px,dep,X,Y,acral,sh,sk,ft){ // dermis | subcutis | fascia | muscle; at both edges of the subcutis each fat cell is kept or dropped whole
  const jz=sk+260*(vnoise(x/900,y/900,203)-0.5);
  let fatH=dep>=jz&&dep<sk+ft;
  if(px<30&&(abs(dep-jz)<75||abs(dep-sk-ft)<75)){fatSeed(x,y);const ds=-sdf(sh,fcX/1000,fcY/1000)*1000;fatH=ds>=sk+260*(vnoise(fcX/900,fcY/900,203)-0.5)&&ds<sk+ft}
  if(fatH){gOrg='Subcutis';fatLob(x,y,px);return}
  if(dep<sk+ft*0.5){skin(x,y,px,dep,X,Y,acral,sh,sk);return}
  if(dep<sk+ft+110){gOrg='Deep fascia';gLab='Dense connective tissue';fibroD(x,y,px,0.85,sh,dep);return}
  gOrg='Skeletal muscle';muscle(x,y,px,0,1);
}
let fbC=1,fbS=0;
function fibLp(s,g){return g+16*vnoise(s/130,g/70,911)+3.5*vnoise(s/24,g/24,912)}
function fibroL(s,g,px,amt){ // collagen that runs parallel to a surface, in layer coordinates (s along it, g depth below it)
  let E=amt,H=0.035;
  if(px<20){const d=det(px,4,20),p=fibLp(s,g),wv=3*vnoise(s/70,g/70,904);
    const n=0.6*vnoise(p/5,wv,905)+0.4*vnoise(p/3.1+17.3,9.1-wv,906);
    E*=1+d*((n-0.5)*0.62+(vnoise(s/11,g/11,908)-0.5)*0.25);if(n<0.24)E*=1-d*0.55*sstep(0.24,0.14,n);
    if(px<5){voro(s,g,36,0.9,913);const w=det(px,2,5);
      if(h2(vI,vJ,914)<0.45){let h=0;if(vF<8.5){const dx=vDx,dy=vDy,ss=s-dx,gs=g-dy,sl=(fibLp(ss+3,gs)-fibLp(ss-3,gs))/6,l=hyp(1,sl);h=nucl(dx,dy,6.5,1.25,1/l,-sl/l,px,1.9,0.15)}H=mix(H,h,w)}else H*=1-w}
  }
  oE+=E;oH+=H;
}
function fibroD(x,y,px,amt,o,dep){ // collagen of a capsule or fascia, parallel to the surface: in layer coordinates where the shape records distance along its outline, otherwise from its distance field
  const sh=o&&(o.nx?o:o.sh);
  if(sh&&sh.cs)fibroL(sarc(sh,x/1000,y/1000)*1000,dep,px,amt);else if(sh)fibroP(x,y,px,amt,sh,dep);else fibro(x,y,px,amt,0);
}
function smusF(x,y,px,cell){ // smooth muscle (or, with cell set, a cellular spindle-cell stroma) whose bundles follow the same directions as the collagen around it
  let E=cell?0.62:0.78,H=cell?0.085:0.05;   // (H: what the nuclei come to when they cannot be told apart)
  if(px<12){const d=det(px,3,12);E+=0.26*(fibTex(x,y)-0.5)*d;
    if(px<5){const w=det(px,2,5),sz=cell?13:19,oc=cell?0.6:0.5,a=cell?5.2:7.5;
      voro2(x,y,sz,0.9,52);const d2=vF2,bx=wDx,by=wDy,bi=wI,bj=wJ;let h=0;
      if(h2(vI,vJ,53)<oc&&vF<a+1.5){const dx=vDx,dy=vDy;fibDir(x-dx,y-dy);h=nucl(dx,dy,a,1.4,fbC,fbS,px,1.75,0.3)}
      if(d2<a+1.5&&h2(bi,bj,53)<oc){fibDir(x-bx,y-by);h=mx(h,nucl(bx,by,a,1.4,fbC,fbS,px,1.75,0.3))}
      H=mix(H,h,w)}}
  oE+=E;oH+=H;
}
function vesselRing(x,y,px,dx,dy,r,R,wall,sd){ // a small artery or vein cut across, centred (dx,dy) away: blood, endothelium, rings of smooth muscle
  const Rl=R-wall;
  if(r<Rl-1.2){blood(x,y,px);return}
  const th=atan2(dy,dx),w=det(px,1.5,5);
  if(r<Rl+1.2){oE+=0.5;oH+=0.06+mix(0.25,ringN(th,r,-r,-Rl,mx(5,Math.round(TAU*Rl/16)),0.9,3.4,px,1.9,0.2,sd),w);return}
  const k=mx(1,Math.round((wall-1.2)/5.5)),lw=(wall-1.2)/k,t=(r-Rl-1.2)/lw,li=mn(k-1,floor(t)),rc=Rl+1.2+(li+0.5)*lw;
  oE+=0.8-0.1*cos(t*TAU)*det(px,0.8,3);
  oH+=0.08+mix(0.12,ringN(th,r,-r,-rc,mx(4,Math.round(TAU*rc/22)),mn(1.25,lw*0.4),5.5,px,1.75,0.3,sd+7*li+3),w);
}
function fibMus(x,y,px,t,amt){ // fibromuscular stroma: smooth muscle where t > 0.5, collagen elsewhere, easing from one into the other; both follow the same field
  const w=sstep(0.44,0.56,t);
  if(w<=0){fibro(x,y,px,amt,0);return}
  if(w>=1){smusF(x,y,px,0);return}
  const e0=oE,h0=oH;fibro(x,y,px,amt,0);const e1=oE-e0,h1=oH-h0;oE=e0;oH=h0;smusF(x,y,px,0);
  oE=e0+mix(e1,oE-e0,w);oH=h0+mix(h1,oH-h0,w);
}
// ----- stroma -----
// Fibre direction is set at the nodes of a coarse grid and turns smoothly from node to node. Each node carries its own wavy fibre texture in its
// own rotated frame; a pixel blends the four around it, so bundles sweep and interweave in every direction with no seam and no preferred axis,
// and a fibroblast or muscle nucleus lies along the fibre that passes through its own centre.
const FBL=140,ftC=new Float64Array(4),ftS=new Float64Array(4);let ftI=1e9,ftJ=1e9;
function fibFrames(x,y){const i=floor(x/FBL),j=floor(y/FBL);if(i===ftI&&j===ftJ)return;ftI=i;ftJ=j;
  for(let k=0;k<4;k++){const a=i+(k&1),b=j+(k>>1),t=4.7*vnoise(a*FBL/1500+0.31,b*FBL/1500+0.77,901)+1.6*vnoise(a*FBL/420,b*FBL/420,902);ftC[k]=cos(t);ftS[k]=sin(t)}}
function fibTex(x,y){ // streaky fibre texture in 0..1
  fibFrames(x,y);
  const fx=x/FBL-ftI,fy=y/FBL-ftJ,sx=fx*fx*(3-2*fx),sy=fy*fy*(3-2*fy),q=5*vnoise(x/260,y/260,903),A=7+13*vnoise(x/330,y/330,907);
  let n=0,ww=0;
  for(let k=0;k<4;k++){const w=((k&1)?sx:1-sx)*((k>>1)?sy:1-sy);if(w<0.004)continue;
    const c=ftC[k],sn=ftS[k],u=x*c+y*sn,v=y*c-x*sn+A*sin(u/43+q)+4*sin(u/15.3+2.1*q);
    n+=w*(vnoise(u/64,v/5.5,904+((ftI+k)&1)+2*((ftJ+(k>>1))&1))-0.5);ww+=w*w}
  return 0.5+n/sqrt(ww);
}
function fibDir(x,y){ // unit vector (fbC,fbS) along the fibres at a point: the nearest node's direction, tilted by the local wave
  fibFrames(x,y);
  const k=(x/FBL-ftI>0.5?1:0)+(y/FBL-ftJ>0.5?2:0),c=ftC[k],sn=ftS[k],u=x*c+y*sn,q=5*vnoise(x/260,y/260,903),A=7+13*vnoise(x/330,y/330,907);
  const m=-(A/43*cos(u/43+q)+4/15.3*cos(u/15.3+2.1*q)),l=hyp(1,m);fbC=(c-sn*m)/l;fbS=(sn+c*m)/l;
}
function fibPw(x,y){return 10*vnoise(x/110,y/110,916)+3*vnoise(x/24,y/24,917)}
function fibroP(x,y,px,amt,sh,dep){ // collagen parallel to a surface known only by its distance field: the fibres are level lines of depth, gently waved
  let E=amt,H=0.035;
  if(px<20){const d=det(px,4,20),p=dep+fibPw(x,y),wv=3*vnoise(x/70,y/70,904),n=0.6*vnoise(p/5,wv,905)+0.4*vnoise(p/3.1+17.3,9.1-wv,906);
    E*=1+d*((n-0.5)*0.62+(vnoise(x/11,y/11,908)-0.5)*0.25);if(n<0.24)E*=1-d*0.55*sstep(0.24,0.14,n);
    if(px<5){voro(x,y,36,0.9,909);const w=det(px,2,5);
      if(h2(vI,vJ,910)<0.45){let h=0;
        if(vF<8.5){const dx=vDx,dy=vDy,sx=x-dx,sy=y-dy; // the nucleus lies across the gradient of depth at its own centre
          const gx=(sdf(sh,(sx-4)/1000,sy/1000)-sdf(sh,(sx+4)/1000,sy/1000))*1000+fibPw(sx+4,sy)-fibPw(sx-4,sy);
          const gy=(sdf(sh,sx/1000,(sy-4)/1000)-sdf(sh,sx/1000,(sy+4)/1000))*1000+fibPw(sx,sy+4)-fibPw(sx,sy-4),l=hyp(gx,gy)||1;
          h=nucl(dx,dy,6.5,1.25,-gy/l,gx/l,px,1.9,0.15)}
        H=mix(H,h,w)}else H*=1-w}
  }
  oE+=E;oH+=H;
}
function septum(x,y,px,b,nx,ny,amt,hw){ // a thin fibrous septum along a Voronoi border (this point is b from it, normal nx,ny; half-width hw): fibres and nuclei run along it
  let E=amt,H=0.035;
  if(px<20){const d=det(px,4,20),sg=nx>0||nx===0&&ny>0?1:-1,t=sg*(y*nx-x*ny),n=vnoise(t/60,sg*b/4.5+3*vnoise(t/90,0.5,921),922);
    E*=1+d*((n-0.5)*0.6+(vnoise(x/11,y/11,908)-0.5)*0.2);
    if(px<5){voro(x,y,30,0.9,923);const w=det(px,2,5);let h=0;
      if(h2(vI,vJ,924)<0.45&&abs(b+nx*vDx+ny*vDy)<hw-1.6)h=nucl(vDx,vDy,6,1.2,-ny,nx,px,1.9,0.15);
      H=mix(H,h,w)}}
  oE+=E;oH+=H;
}
