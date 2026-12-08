// ===== basic tissues: stroma, fat, muscle, blood, bone, cartilage, vessels, skin =====
function fibro(x,y,px,amt,seed){ // collagenous stroma: one continuous texture for the whole body, so layers that both call it meet without a seam
  let E=amt,H=0.035;
  if(px<20){const d=det(px,4,20),q=5*vnoise(x/260,y/260,902),A=7+13*vnoise(x/330,y/330,903),t=sstep(0.4,0.6,vnoise(x/700,y/700,901));let n=0;
    if(t<1){const ya=y+A*sin(x/43+q)+4*sin(x/15.3+2.1*q);n=(1-t)*(0.6*vnoise(x/64,ya/5.5,904)+0.4*vnoise(x/39+17.3,ya/5.5+9.1,905))}
    if(t>0){const xb=x+A*sin(y/43+q)+4*sin(y/15.3+2.1*q);n+=t*(0.6*vnoise(xb/5.5,y/64,906)+0.4*vnoise(xb/5.5+9.1,y/39+17.3,907))}
    E*=1+d*((n-0.5)*0.62+(vnoise(x/11,y/11,908)-0.5)*0.25);if(n<0.24)E*=1-d*0.55*sstep(0.24,0.14,n);
    if(px<5){voro(x,y,36,0.9,909);
      if(h2(vI,vJ,910)<0.45){const c=vnoise((x-vDx)/700,(y-vDy)/700,901)<0.5?1:0;H=mix(H,nucl(vDx,vDy,6.5,1.25,c,1-c,px,1.9,0.15),det(px,2,5))}else H*=1-det(px,2,5)}
  }
  oE+=E;oH+=H;
}
function fat(x,y,px){
  let m=0.075,H=0.012;
  if(px<30){if(x!==fcPX||y!==fcPY)fatSeed(x,y);const d=det(px,5,30),b=fcB;
    m=mix(m,line(b,0.85,px),d);
    if(px<4){const ang=h2(fcI,fcJ,12)*TAU,da=abs(wrapA(atan2(fcDy,fcDx)-ang));
      H=1.9*aa((1-hyp((b-1.9)/1.5,da*fcF/6.5))*1.5,px)*det(px,2,4)}
  }
  oE+=0.03+0.8*m;oH+=H;
}
// adipose lobules with fibrous septa and the odd vessel
function fatLob(x,y,px){
  gLab='Adipose tissue';
  if(px<140){voroB(x,y,2300,0.85,13);const s=line(vB,11,px)*det(px,30,140);
    if(s>0.5&&px<40){gLab='Fibrous septum';fibro(x,y,px,0.7,14);return}
    oE+=0.5*s}
  fat(x,y,px);
}
function smusL(u,v,px){ // smooth muscle, cells running along u
  let E=0.78,H=0.14;
  if(px<12){const d=det(px,3,12);E+=0.26*(vnoise(u/60,v/4.5,51)-0.5)*d;
    if(px<5){voro(u/7,v,7.5,0.9,52);const w=det(px,2,5);
      H=mix(H,h2(vI,vJ,53)<0.55?nucl(vDx*7,vDy,8.5,1.45,1,0,px,1.75,0.3):0,w)}}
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
function blood(x,y,px){
  gLab='Blood';
  if(px>5){oR+=1.15;oE+=0.1;return}
  const d=det(px,1.5,5);let r=rbcM(x,y,px,41,0.88),c=0;
  if(px<2.6){voro(x,y,58,0.9,43);const h=h2(vI,vJ,44);if(h<0.2){gLab='Leukocyte';c=leuko(vDx,vDy,vF,px,h/0.2)*det(px,1.5,2.6)}}
  oR+=mix(1.15,1.7*r,d)*(1-c);oE+=0.1;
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
function marrow(x,y,px,red){
  gLab=red>0.5?'Haematopoietic marrow':'Fatty marrow';
  if(px>60){oE+=0.06+0.3*red;oH+=0.03+0.75*red;oR+=0.12*red;return}
  voroB(x,y,78,0.9,36);const isFat=h2(vI,vJ,37)>red*0.62,b=vB,d=det(px,6,60);
  if(isFat&&b>0.9){let H=0;if(px<4){const ang=h2(vI,vJ,12)*TAU,da=abs(wrapA(atan2(vDy,vDx)-ang));H=1.9*aa(6-da*vF,px)*aa(3.2-b,px)*det(px,2,4)}
    oE+=mix(0.06+0.3*red,0.03,d);oH+=mix(0.03+0.75*red,H,d);return}
  if(isFat){oE+=0.7;return}
  // cellular marrow
  let E=0.36,H=0,R=0;
  if(px<8){
    voro(x,y,290,0.9,38);const hm=h2(vI,vJ,39);
    if(hm<0.5&&vF<21){gLab='Megakaryocyte';const c=aa(19-vF,px);E=mix(E,0.62,c);
      const a=hm*90,d1=hyp(vDx-5*cos(a),vDy-5*sin(a)),d2=hyp(vDx+4*cos(a+1),vDy+4*sin(a+1)),d3=hyp(vDx-3*cos(a+2.4),vDy+5*sin(a+2.4)),d4=hyp(vDx+1,vDy-1);
      const dm=mn(mn(d1,d2),mn(d3,d4));H=2.1*aa(5.2-dm,px)*(0.75+0.5*vnoise(x*0.9,y*0.9,40));oE+=E;oH+=H;return}
    voro(x,y,9.4,0.9,46);const t=h2(vI,vJ,47),t2=h2(vI,vJ,48);
    if(t<0.2){R=rbcM(x,y,px,49,1)*1.4}
    else if(t<0.5){H=nucl(vDx,vDy,2.6,2.6,1,0,px,2.5,0)}          // erythroid: small, dark, round
    else if(t<0.92){const a=t2*TAU;H=nucl(vDx,vDy,3.7,3,cos(a),sin(a),px,1.5,0.55);E=0.5}  // myeloid
    const w=det(px,2.5,8);H=mix(0.72,H,w);R=mix(0.1,R,w);E=mix(0.36,E,w);
  }else{H=0.72;R=0.1}
  oE+=mix(0.06+0.3*red,E,d);oH+=mix(0.03+0.75*red,H,d);oR+=mix(0.12*red,R,d);
}
function bone(x,y,px,dep,ct,red){
  if(dep<0.07){gLab='Periosteum';fibro(x,y,px,0.75,29);return}
  if(dep<ct){gLab='Cortical bone';boneM(x,y,px);return}
  // trabecular bone in marrow
  const n=abs(vnoise(x/820,y/820,30)-0.5+0.3*(vnoise(x/330,y/330,30)-0.5));
  const tb=sstep(0.07,0.058,n),w=det(px,40,260);
  if(mix(0.2,tb,w)>0.5||(w<=0)){ if(w<=0){oE+=0.2*1.1+0.8*(0.06+0.3*red);oH+=0.02+0.8*(0.03+0.75*red);oR+=0.1*red;return}
    gLab='Trabecular bone';boneM(x,y,px);return}
  if(n<0.078&&px<4){gLab='Osteoblasts';oE+=0.5;cellsN(x,y,px,8,0.7,2.3,1.9,0.3,56);return}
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
  gOrg=o.name;
  if(g<0){blood(x,y,px);return}
  const med=o.w*(o.art?0.72:0.45);
  if(px>12){oE+=g<med?0.85:0.55;oH+=g<med?0.14:0.05;gLab=g<med?'Tunica media':'Adventitia';return}
  const s=sarc(o.sh,x/1000,y/1000)*1000;
  if(g<2.4){gLab='Endothelium';oE+=0.45;const k=floor(s/26),f=s-(k+0.5)*26;if(h2(k,3,60)<0.7)oH+=nucl(f,g-1.2,5.5,1.1,1,0,px,1.9,0.2);return}
  if(g<med){gLab='Tunica media';
    if(o.art){const gw=g+4.5*sin(s/21+3*vnoise(s/90,g/40,61)),l=abs(gw/15-floor(gw/15)-0.5)*15;
      const el=line(l,1.0,px);if(el>0.5){gLab='Elastic lamella';oE+=1.15;return}}
    smusL(s,g,px);return}
  gLab='Adventitia';fibro(x,y,px,0.52,62);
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
function skin(x,y,px,dep,X,Y,acral,sh){
  gOrg='Skin';
  const sc=acral?320:15,ep=acral?185:62;
  if(px>35){const a=bandC(dep,0,sc,px),b=bandC(dep,sc,sc+ep*1.3,px),r=mx(0,1-a-b);
    oE+=a*0.45+b*0.62+r*0.62;oH+=b*0.5+r*0.04;gLab=dep<sc+ep*1.3?'Epidermis':'Dermis';return}
  const s=sarc(sh||S.body,X,Y)*1000,lam=acral?210:105;
  const j=sc+ep*(1+0.5*sin(TAU*s/lam+4*vnoise(s/900,3,211)))+(acral?55:0);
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
  const X=x/1000,Y=y/1000,ax=abs(X),acral=Y>1705||(ax>236&&Y>850&&Y<990);
  wallLayers(x,y,px,-dB*1000,X,Y,acral,S.body,acral?3300:2300,regionFat(X,Y)*(0.8+0.4*vnoise(x/30000,y/30000,201)));
}
function wallLayers(x,y,px,dep,X,Y,acral,sh,sk,ft){ // dermis | subcutis | fascia | muscle; at both edges of the subcutis each fat cell is kept or dropped whole
  const jz=sk+260*(vnoise(x/900,y/900,203)-0.5);
  let fatH=dep>=jz&&dep<sk+ft;
  if(px<30&&(abs(dep-jz)<75||abs(dep-sk-ft)<75)){fatSeed(x,y);const ds=-sdf(sh,fcX/1000,fcY/1000)*1000;fatH=ds>=sk+260*(vnoise(fcX/900,fcY/900,203)-0.5)&&ds<sk+ft}
  if(fatH){gOrg='Subcutis';fatLob(x,y,px);return}
  if(dep<sk+ft*0.5){skin(x,y,px,dep,X,Y,acral,sh);return}
  if(dep<sk+ft+110){gOrg='Deep fascia';gLab='Dense connective tissue';fibro(x,y,px,0.85,202);return}
  gOrg='Skeletal muscle';muscle(x,y,px,0,1);
}
