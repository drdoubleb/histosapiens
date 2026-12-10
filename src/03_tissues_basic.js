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
function boneM(x,y,px){ // lamellar bone matrix with osteocytes
  let E=1.12,H=0.1;
  if(px<40){voro(x,y,230,0.8,31);const r=vF,d=det(px,8,40);
    const R=20+10*h2(vI,vJ,32);
    if(r<R){gLab='Haversian canal';oE+=mix(E,0.12,d);oH+=mix(H,0.04,d);if(px<6){const m=rbcM(x,y,px,33,0.3);oR+=m}return}
    if(px<5){const w=det(px,1.5,5);E*=1+0.07*sin(r*TAU/7.5)*w;
      const ring=floor(r/24),rr=(ring+0.5)*24,n=Math.max(5,floor(TAU*rr/30)),th=atan2(vDy,vDx),t=(th/TAU+0.5)*n+h2(ring,vI,34),k=floor(t),f=t-k-0.5;
      const arc=f*TAU/n*r,rad=r-rr,q=hyp(arc/5.2,rad/2);
      if(h2(k,ring+vJ*7,35)<0.7){E=mix(E,0.1,aa((1-q)*2,px)*w);H=mix(H,nucl(arc,rad,3.4,1.15,1,0,px,2,0.1),w)}}
  }
  oE+=E;oH+=H;
}
const MWH=0.36,MWE=0.43,MWR=0.055,MGE=0.34,MGH=0.13;   // cellular marrow before its cells can be told apart: the amounts that give their mean colour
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
  const fE=0.03+0.062*red,fH=0.21*red,fR=0.089*red;   // the whole marrow at low power: the mean colour of its fat cells and its cells together
  if(px>60){oE+=fE;oH+=fH;oR+=fR;return}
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
function trabN(x,y){return abs(vnoise(x/820,y/820,30)-0.5+0.3*(vnoise(x/330,y/330,30)-0.5))}   // the field whose low values are trabecular bone
function bone(x,y,px,dep,ct,red,tr,shp){ // tr: how much spongy bone the marrow space holds (1, or less in the shaft of a long bone); shp: the bone's outline, where it has one
  if(dep<0.07){gLab='Periosteum';fibro(x,y,px,0.75,29);return}
  if(dep<ct){gLab='Cortical bone';boneM(x,y,px);return}
  // Trabecular bone in marrow. sh is the share of bone at this point: the pattern of the trabeculae at high power, their mean share from far off, and
  // between the two a pattern of rising contrast, so the bone neither vanishes nor appears from one zoom level to the next.
  const k=tr===undefined?1:tr,n=trabN(x,y),tb=sstep(0.07*k,(0.07-mx(0.0012,mn(0.012,0.0016*px)))*k,n),   // (the edge of a trabecula is sharp at high power)
    sh=mix((0.15+0.04*red)*k,tb,detL(px,32,256));   // (the far-off share is what gives the mean colour, a little under the true share)
  if(sh>=0.999){gLab='Trabecular bone';boneM(x,y,px);return}
  mwSh=shp||null;mwCt=ct;mwDc=(dep-ct)*1000;mwN=n;mwTh=0.07*k+(px<4?0.008:0);
  if(sh>0.001){const e0=oE,h0=oH,r0=oR;marrow(x,y,px,red);const me=oE-e0,mh=oH-h0,mr=oR-r0,lab=gLab;oE=e0;oH=h0;oR=r0;boneM(x,y,px);
    oE=e0+mix(me,oE-e0,sh);oH=h0+mix(mh,oH-h0,sh);oR=r0+mix(mr,oR-r0,sh);gLab=sh>0.5?'Trabecular bone':lab;return}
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
// blood vessel wall around a lumen shape; o.w = wall um, o.art = arterial
function vessel(x,y,px,d,o){
  const g=d*1000;if(g>o.w)return false;
  gOrg=o.nameAt?o.nameAt(x/1000,y/1000):o.name;   // a long vessel changes its name along its course
  if(g<0){blood(x,y,px);return}
  const med=o.w*(o.art?0.72:0.45);
  if(px>12){oE+=g<med?0.85:0.55;oH+=g<med?0.14:0.05;gLab=g<med?'Tunica media':'Adventitia';return}
  const s=sarc(o.sh,x/1000,y/1000)*1000;
  if(g<2.4){gLab='Endothelium';oE+=0.45;const k=floor(s/26),f=s-(k+0.5)*26;if(h2(k,3,60)<0.7)oH+=nucl(f,g-1.2,5.5,1.1,1,0,px,1.9,0.2);return}
  if(g<med){gLab='Tunica media';
    if(o.art){const gw=g+4.5*sin(s/21+3*vnoise(s/90,g/40,61)),l=abs(gw/15-floor(gw/15)-0.5)*15; // wavy elastic lamellae; the muscle between them waves with them
      const el=line(l,1.0,px);if(el>0.5){gLab='Elastic lamella';oE+=1.15;return}
      smusL(s,gw,px,15);return}
    smusL(s,g,px);return}
  gLab='Adventitia';fibroL(s,g,px,0.52);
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
function skin(x,y,px,dep,X,Y,acral,sh){ // acral: 0 for thin skin, 1 for the thick skin of palm and sole, or a value between where one eases into the other
  gOrg='Skin';
  const aw=+acral,sc=mix(15,320,aw),ep=mix(62,185,aw);acral=aw>0.5;
  if(px>35){const a=bandC(dep,0,sc,px),b=bandC(dep,sc,sc+ep*1.3,px),r=mx(0,1-a-b);
    oE+=a*0.45+b*0.62+r*0.71;oH+=b*0.5+r*0.035;gLab=dep<sc+ep*1.3?'Epidermis':'Dermis';return}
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
  if(dep<sk+ft*0.5){skin(x,y,px,dep,X,Y,acral,sh);return}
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
