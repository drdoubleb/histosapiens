// ===== ear: auricle, external canal, drum, middle ear, cochlea, vestibule =====
// Everything here is laid out for the right ear, in millimetres; the left is its mirror image (o.s = -1), so positions are taken as o.s*x.
function auricleWall(x,y,px,dS,a){ // thin skin over a little connective tissue (the plate of elastic cartilage is a shape of its own); the lobule is skin over fat
  const dep=-dS*1000;
  if(dep<850){skin(x,y,px,dep,x/1000,y/1000,0,a.sh,850);return}
  gOrg='Auricle';if(a.lob){fatLob(x,y,px);if(gLab==='Adipose tissue')gLab='Fat of the lobule'}else{gLab='Subcutaneous tissue';fibro(x,y,px,0.5,671)}
}
function drumSide(o,X,Y){return ((X-o.ax)*(o.by-o.ay)-(Y-o.ay)*(o.bx-o.ax))/o.L}   // mm lateral (+) or medial (-) of the line of the tympanic membrane
function earCanal(x,y,px,d,o){ // lined by skin: thin and bound to the bone in its inner part, thicker in its outer part, with hairs and ceruminous glands
  const X=o.s*x/1000,Y=y/1000;if(drumSide(o,X,Y)<0.04)return false;   // (beyond the drum is the tympanic cavity)
  const g=d*1000;gOrg='External acoustic meatus';
  if(g<0){gLab='Lumen';oK+=0.0035;oH+=0.008;return}   // (open to the air: the tint of the bare glass outside, so no line shows at its mouth)
  if(g>-gDb*1000||g>mix(280,1700,sstep(60,66,X)))return false;   // (nearer the outer surface than the canal: the skin there is the body's own, and the two meet at the lip)
  if(X>62&&g>300&&px<30){ // ceruminous glands in the dermis of the outer part: coils of wide tubules, each coil whole and clear of the epidermis and the cartilage
    voro(x,y,820,0.8,681);const cx=x-vDx,cy=y-vDy,cr=190,gc=sdf(o.sh,cx/1000,cy/1000)*1000;
    if(h2(vI,vJ,682)<0.7&&vF<cr&&o.s*cx/1000>62.5&&gc>330+cr&&gc<mix(280,1700,sstep(60,66,o.s*cx/1000))-cr-30){gLab='Ceruminous gland';voroB(x,y,54,0.8,683);const b=vB;
      if(b<1.5)oE+=0.4;else if(b>17){oE+=0.05;oY+=0.12}else{oE+=0.68;oH+=0.08+mix(0.25,ringN(atan2(vDy,vDx),vF,b,7,8.5,2.8,2.8,px,1.8,0.4,vI*31+vJ),det(px,1.5,5))}
      return}}
  skin(x,y,px,g,x/1000,y/1000,0,o.sh,mix(280,1700,sstep(60,66,X)));gOrg='External acoustic meatus';if(gLab==='Eccrine sweat gland')gLab='Ceruminous gland';
}
function drum(x,y,px,d,o){ // tympanic membrane: skin without, mucosa within, and between them a sheet of radial and circular collagen
  const X=o.s*x/1000,Y=y/1000,n=drumSide(o,X,Y)*1000,t=((X-o.ax)*(o.bx-o.ax)+(Y-o.ay)*(o.by-o.ay))/o.L;
  if(abs(n)>52+(px>30?px*0.5:0)||t<-0.2||t>o.L+0.2)return false;
  gOrg='Tympanic membrane';
  if(px>30){const c=line(n,52,px);gLab=c>0.3?'Tympanic membrane':'Lumen';oE+=0.6*c;oH+=0.15*c;return}   // (from far off: a thin line, as much of each pixel as it covers)
  if(n>24){gLab=n>44?'Keratin':'Epidermis';oE+=n>44?0.7:0.5;if(n<=44)oH+=0.12+nucl((t*1000)%9-4.5,n-33,2.6,3.2,1,0,px,1.7,0.3);return}
  if(n>-42){gLab='Lamina propria (radial and circular fibres)';oE+=0.72+0.1*sin(n*0.9)*det(px,1,4);oH+=0.03+nucl((t*1000)%31-15.5,n+9,5,1.3,1,0,px,1.4,0.2);return}
  gLab='Mucosa';oE+=0.45;oH+=0.1+nucl((t*1000)%10-5,n+47,3.2,2,1,0,px,1.6,0.3);
}
function tympCavity(x,y,px,d,o){ // an air space lined by a thin mucosa on the bone
  const X=o.s*x/1000,Y=y/1000;if(drumSide(o,X,Y)>0&&Y>o.ay-0.3&&Y<o.by+0.3)return false;
  const g=d*1000;gOrg='Tympanic cavity';
  if(g<0){gLab='Air space';return}
  if(g<9){gLab='Mucosa (simple cuboidal epithelium)';oE+=0.5;oH+=0.3;return}
  if(g<70){gLab='Lamina propria';fibro(x,y,px,0.45,672);return}
  return false;
}
function ossicle(x,y,px,d){bone(x,y,px,-d,5,0)}   // compact bone under a thin periosteum
function innerSpace(x,y,px,d,o){ // a space of the bony labyrinth, filled with perilymph, holding a membranous sac or duct filled with endolymph
  const g=d*1000;gOrg=o.name;
  if(g>0)return false;
  if(g>-9){gLab='Endosteum';oE+=0.7;oH+=0.1;return}
  const X=o.s*x/1000-o.cx,Y=y/1000-o.cy,e=hyp(X/o.rx,Y/o.ry),t=(1-e)*mn(o.rx,o.ry)*1000;   // t: um inside the wall of the membranous part
  if(o.mac){const a=atan2(Y/o.ry,X/o.rx);   // a macula on the floor of the sac: hair cells and supporting cells under a jelly weighted with otoconia
    if(a>0.5&&a<2.6){const k=sstep(0.5,0.75,a)*sstep(2.6,2.35,a);
      if(t<0&&t>-110*k){gLab='Macula · nerve fibres and connective tissue';fibro(x,y,px,0.4,673);return}
      if(t>=0&&t<36*k+4){gLab='Macula · hair cells and supporting cells';oE+=0.5;oH+=0.06;if(px<12)cellsN(x,y,px,7.5,0.85,2.5,1.9,0.2,674);else oH+=0.3;return}
      if(t>=0&&t<60*k){gLab='Otolithic membrane';oE+=0.2;return}
      if(t>=0&&t<74*k){gLab='Otoconia';oE+=0.25;oH+=0.25+0.5*sstep(0.35,0.7,vnoise(x/3,y/3,675))*det(px,1,5);return}}}
  const c=line(t,2.2,px);
  if(c>0.5){gLab=o.wall;oE+=0.5*c;oH+=0.25*c;return}
  if(t>0){gLab=o.inner+' · endolymph';oE+=0.035}else{gLab='Perilymph';oE+=0.02}
}
function iam(x,y,px,d,o){ // internal acoustic meatus: a canal lined by dura and filled with fluid, opening into the posterior fossa
  const w=-d*1000;if(w<0)return false;
  if(w>140||sdf(S.cav,x/1000,y/1000)<0.3){gOrg='Meninges';csf(x,y,px);return}
  gOrg='Dura mater';gLab='Dense connective tissue';fibroD(x,y,px,0.8,o,w);
}
function temporalBone(x,y,px,d,o){
  const X=x/1000,Y=y/1000,q=sdf(S.cav,X,Y);if(q<1.2)return false;   // (the dura, and the fluid inside it, are the skull's)
  const ax=abs(X);
  if(px<400&&(ax>55.5&&Y>151.5||ax>57&&Y<141.5)){ // mastoid air cells: each whole, by where its own centre lies
    voroB(x,y,1700,0.75,676);const cx=(x-vDx)/1000,cy=(y-vDy)/1000,ac=abs(cx);
    if((ac>56.3&&cy>152.3||ac>57.8&&cy<140.7)&&-sdf(o.sh,cx,cy)>1.5&&sdf(S.cav,cx,cy)>3&&h2(vI,vJ,677)<0.85){
      gOrg='Mastoid air cells';
      if(vB>122){gLab='Air space';return}
      if(vB>112){gLab='Mucosa';oE+=0.5;oH+=0.3;return}
      bone(x,y,px,(112-vB)/1000+0.08,5,0);return}}   // (thin plates of bone between the cells)
  const oc=hyp((ax-44.8)/7,(Y-147)/10)<1;   // round the labyrinth the bone is dense: the otic capsule
  let dep=mx(-d,q<7.4?mn(q-1.2,7.4-q):-1);for(let i=0;i<o.holes.length;i++)dep=mn(dep,sdf(o.holes[i],X,Y));   // (a cortex round the canal, the tympanic cavity and the internal meatus as well)
  bone(x,y,px,oc?0.3:dep,1.6,0.5);if(oc)gLab='Otic capsule · '+gLab.charAt(0).toLowerCase()+gLab.slice(1);
}
// The cochlea, cut along the axis of its modiolus: the canal is met five times, twice in each full turn, on alternate sides.
const COS=[[1,3.3,0.95,1.05],[-1,2.95,1.55,0.95],[1,2.3,2.45,0.82],[-1,1.9,3.0,0.72],[1,1.25,3.65,0.6]];   // side of the axis, mm from it, mm up it, radius of the canal
function cochlea(x,y,px,d,o){
  const X=o.s*x/1000-o.bx,Y=y/1000-o.by,q=X*o.ax+Y*o.ay,p=-X*o.ay+Y*o.ax;   // q: mm up the axis of the modiolus from its base; p: mm to one side of it
  let ps=0,qs=0,r=0,R=0,best=1e9;
  for(let i=0;i<COS.length;i++){const c=COS[i],u=p*c[0]-c[1],v=q-c[2],dd=hyp(u,v)-c[3];if(dd<best){best=dd;ps=u;qs=v;r=c[3];R=c[1]}}
  gOrg='Cochlea';
  if(best<0){cochDuct(x,y,px,ps*1000,qs*1000,r*1000);return}
  if(best<0.011){gLab='Endosteum';oE+=0.72;oH+=0.1;return}
  const ge=hyp((ps+r+0.3)/0.21,(qs+0.04)/0.32);   // the spiral ganglion lies in the modiolus at the root of each osseous spiral lamina
  if(ge<1){gLab='Spiral ganglion';
    if(px>10){oE+=0.47;oH+=0.115;return}   // (from far off: the mean of its cells and fibres)
    voroB(x,y,24,0.75,655);const rr=vF,dx=vDx,dy=vDy;
    if(h2(vI,vJ,656)<0.8&&rr<9){gLab='Spiral ganglion cell';const rn=hyp(dx-1,dy);
      if(rn<1.2){oE+=0.4;oH+=0.3+1.2*det(px,2,6)}else if(rn<4){oE+=0.16;oH+=0.07+0.5*line(abs(rn-3.6),0.4,px)}else{oE+=0.6;oH+=0.27}}
    else{oE+=0.42;oH+=0.05;cellsN(x,y,px,9,0.3,1.9,2,0.2,657)}
    return}
  const core=0.7*(1-q/4.6)+0.12;
  if(q>-0.6&&q<4.05&&abs(p)<core*0.62){gLab='Cochlear nerve';axons(q*1000,p*1000,px);return}   // its fibres run down the core of the modiolus to the meatus
  {const a=-ps-r-0.48,b=R-r-0.48-core*0.62;   // and from each ganglion a bundle runs in through the bone to join them, sloping towards the base
    if(a>0&&b>0.05&&a<b+0.1&&abs(qs+0.04+0.3*a/b)<0.075*(1-0.35*a/b)){gLab='Cochlear nerve';axons(ps*1000,(qs+0.3*a/b)*1000,px);return}}
  if(ps<-r&&abs(qs)<0.05&&ps>-r-0.12){gLab='Osseous spiral lamina';oE+=0.8;oH+=0.05;return}
  return false;   // (the bone of the modiolus and of the otic capsule is the temporal bone's)
}
function cochDuct(x,y,px,P,Q,r){ // one cut of the cochlear canal (um): P towards the outer wall, Q towards the apex
  const w=r-hyp(P,Q),pl=-0.15*r;   // w: um in from the bony wall; pl: where the osseous spiral lamina ends and the basilar membrane begins
  const lw=r*(0.07+0.17*exp(-(Q/(0.3*r))*(Q/(0.3*r))))*sstep(0,0.3*r,P);
  if(w<lw){ // spiral ligament, with the stria vascularis on its face in the cochlear duct
    if(Q>0.1*r&&Q<0.6*r&&lw-w<34){gLab='Stria vascularis';oE+=0.55;oH+=0.12;
      if(px<6){voro(x,y,38,0.9,651);if(h2(vI,vJ,658)<0.35&&vF<4.5){gLab='Capillary of the stria';oR+=1.2*aa(4.5-vF,px);return}}
      cellsN(x,y,px,7.5,0.8,2.3,1.9,0.2,652);return}
    gLab='Spiral ligament';fibro(x,y,px,0.36,653);cellsN(x,y,px,17,0.3,2.2,1.9,0.2,654);return}
  if(P<pl){const tl=mix(18,46,sstep(pl,-r,P));
    if(abs(Q)<tl){gLab='Osseous spiral lamina';if(abs(Q)<tl*0.3){oE+=0.42;oH+=0.06}else{oE+=0.82;oH+=0.05}return}
    const lh=90*sstep(-0.52*r,-0.38*r,P);
    if(Q>0&&Q<lh&&(P<-0.22*r||Q>60*sstep(-0.22*r,pl,P))){gLab='Spiral limbus';oE+=0.5;oH+=0.03;cellsN(x,y,px,12,0.4,2.2,1.9,0.2,659);return}}
  else if(px<3){if(Q>-10&&Q<=0.5){gLab='Basilar membrane';oE+=0.72;oH+=0.04;return}}
  else{const cb=line(Q+4.75,5.25,px);if(cb>0){oE+=0.72*cb;if(cb>0.5){gLab='Basilar membrane';return}}}   // (from far off, a thin line: as much of each pixel as it covers)
  const u=P-pl;
  if(Q>0&&Q<70&&u>-45&&corti(x,y,px,u,Q))return;
  // tectorial membrane: from the lip of the limbus out over the hair cells
  if(P>-0.3*r&&u<168){const c=u<0?mx(100,0):mix(95,74,sstep(0,168,u)),th=mix(28,9,sstep(-0.3*r-pl,168,u));
    if(abs(Q-c)<th/2&&!(u<0&&Q<90*sstep(-0.52*r,-0.38*r,P))){gLab='Tectorial membrane';oE+=0.24+0.05*sin(P*0.5)*det(px,1,4);return}}
  // vestibular (Reissner) membrane: from the limbus to the outer wall above the stria
  const ax=-0.4*r,ay=94,bx=0.76*r,by=0.62*r,L=hyp(bx-ax,by-ay),dn=((P-ax)*(by-ay)-(Q-ay)*(bx-ax))/L,tt=((P-ax)*(bx-ax)+(Q-ay)*(by-ay))/L;
  if(tt>0&&tt<L+40){const c=line(dn,2.4,px);
    if(px<1.6){if(c>0.5){gLab='Vestibular (Reissner) membrane';oE+=0.5*c;oH+=0.2*c+nucl(tt%14-7,dn,3.4,1.6,1,0,px,1.6,0.3);return}}
    else if(c>0){oE+=0.5*c;oH+=0.25*c;if(c>0.4){gLab='Vestibular (Reissner) membrane';return}}}
  if(Q<0){gLab='Scala tympani · perilymph';oE+=0.02}
  else if(dn>0&&P>ax){gLab='Cochlear duct (scala media) · endolymph';oE+=0.04}
  else{gLab='Scala vestibuli · perilymph';oE+=0.02}
}
function corti(x,y,px,u,Q){ // the organ of Corti on the basilar membrane (um): u outwards from the tip of the osseous lamina, Q up from the membrane
  const H=u<0?14+28*sstep(-45,0,u):u<112?64:u<165?mix(62,26,sstep(112,165,u)):13;
  if(Q>=64&&Q<70&&px<2&&(u>3&&u<13||u>77&&u<111)){const f=u<18?u-8:(u-76)%12-6,m=f-1.8*Math.round(f/1.8);   // the hair bundles stand on the hair cells, above the reticular lamina
    if(abs(f)<3.3&&Q<69.5-abs(f)*0.7&&line(m,0.32,px)>0.5){gLab='Stereocilia';oE+=0.6;return true}}
  if(Q>H)return false;
  gLab='Organ of Corti';
  if(px>4){oE+=0.4;oH+=0.2;return true}
  if(u<0){gLab='Inner border cell';oE+=0.3;oH+=nucl(u%11+5.5,Q-H*0.4,3.2,3.6,1,0,px,1.5,0.4);return true}
  if(u<112){
    if(abs(Q-62)<2.2){gLab='Reticular lamina';oE+=0.7;return true}
    // the tunnel, between the two rows of pillar cells that lean together over it
    const d1=((u-18)*57-(Q-3)*22)/61.1,d2=((u-72)*57+(Q-3)*32)/65.4;
    if(Q<60&&u>16&&u<74){
      if(abs(d1)<2.6&&Q>2){gLab='Inner pillar cell';oE+=0.8;return true}
      if(abs(d2)<2.6&&Q>2){gLab='Outer pillar cell';oE+=0.8;return true}
      if(d1>0&&d2<0){if(Q<11){gLab=u<45?'Inner pillar cell':'Outer pillar cell';oE+=0.4;oH+=nucl(u-(u<45?25:65),Q-6,4,3,1,0,px,1.5,0.4);return true}gLab='Tunnel of Corti';return true}}
    if(u<18){gLab='Inner hair cell';const e=hyp((u-8)/8.5,(Q-39)/22);if(e<1){oE+=0.5;oH+=nucl(u-8,Q-34,4,4.4,1,0,px,1.7,0.3)}else{gLab='Inner phalangeal cell';oE+=0.25;oH+=nucl(u-9,Q-9,3.6,3,1,0,px,1.5,0.4)}return true}
    if(u>76){const k=floor((u-76)/12),f=u-76-(k+0.5)*12;   // three outer hair cells, each on its Deiters cell
      if(abs(f)<4.6){if(Q>29){gLab='Outer hair cell';oE+=0.5;oH+=nucl(f,Q-37,3.5,4,1,0,px,1.7,0.3)}else{gLab='Deiters cell';oE+=0.27;oH+=nucl(f,Q-12,3.6,3.6,1,0,px,1.5,0.4)}return true}
      if(Q<24){gLab='Deiters cell';oE+=0.27;return true}}
    gLab='Space of Nuel';return true}
  if(u<165){gLab='Hensen cell';oE+=0.22;oH+=nucl(u%12.5-6.25,Q-H*0.5,3.6,4.2,1,0,px,1.4,0.5);return true}
  gLab='Claudius cell';oE+=0.3;oH+=nucl(u%11-5.5,Q-6.5,3.4,3,1,0,px,1.5,0.4);return true;
}
