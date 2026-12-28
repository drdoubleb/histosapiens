// Systemic lupus erythematosus. The renal lesions use the very same lobular
// tuft, poles, capillary lattice and clearance from Bowman's space as normal.
// Affected glomeruli are scattered throughout both cortices, with varying
// amounts of hypercellularity and hyaline material from loop to loop.
function lupusTuft(x,y,px,w,u,v,room,i,j,mes,f,z){
  gLab='Proliferative lupus nephritis';
  // Match the light transmitted by the tufts at high power.
  const flatE=0.448,flatH=0.234;
  oY+=(1-w)*0.021;
  if(!w){oE+=flatE;oH+=flatH;return}
  let e=0.42+0.12*mes,h=0.085,red=0;
  if(room>4.35&&mes+0.46*z>0.02){
    // The smooth pink subendothelial deposit expands around part or all
    // of the circumference. The endothelium lies on its luminal side.
    const a=mn(room-0.32,6.3+2.4*f),b=a*(0.75+0.24*z);
    const d=b*(1-hyp(u/a,v/b))+0.32*speck(x/3.8,y/3.8);
    const k=h2(i,j,1932),plug=k<0.09,wire=k<0.66;
    const thick=wire?0.36+b*(0.28+0.19*f+0.16*u/a-0.11*v/b):0.56;
    const lumen=aa(d-thick,px+0.47),wall=aa(d,px+0.52)-lumen;
    const deposit=wall+(plug?lumen:0);
    let n=nucl(u,v-(b-thick-1.12),mn(3.4,a*0.69),1.5+z*0.37,1,0,px,1.89,0.31);
    if(!plug&&h2(i,j,1933)<0.80){
      const t=mn(2.37,b*0.43);
      n=mx(n,nucl(u+f-0.5,v+0.46*b,t,t*0.92,1,0,px,2.15,0.19))
    }else if(!wire&&b>4)red=1.45*redCut(u,v+1,px,3.18,hi(i,j,1934),0.9);
    const open=lumen*(1-c01(n))*(plug?0:1);
    e+=(wire?0.88:0.41)*deposit-0.36*open;
    h+=n+0.023*deposit-0.055*open;red*=open;
    if(px<3&&d>0)gLab=plug?'Hyaline pseudothrombus':wire&&wall>0.42?'Wire loop':n>0.22?'Endocapillary hypercellularity':'Glomerular capillary';
  }else if(room>2.1){
    // One, two or three nuclei in the mesangial matrix, according to
    // the room left by the adjacent loops. A few show nuclear breakup.
    const pair=room>5.32,tri=room>5.97&&z<0.54;
    const a=mn(pair?room-3.05:room-0.15,3.1+0.38*f);
    const dx=pair?abs(u)-2.98:u,dy=tri?v+1.67:v+0.85*(z-0.5);
    let n=nucl(dx,dy+0.19*u,0.94*a,a*(0.72+0.18*f),1,0,px,1.97,0.38);
    if(tri)n=mx(n,nucl(u,v-3.11,2.62,2.25,1,0,px,1.84,0.42));
    if(f<0.13)n=2.58*aa(0.51-hyp(dx,dy)*0.27+0.78*speck(x/1.14,y/1.13),px)*aa(room-hyp(u,v),px);
    e+=0.063;h+=0.05+n;
    if(px<3&&n>0.4)gLab=f<0.13?'Karyorrhexis':'Mesangial hypercellularity'
  }
  const blur=sstep(0.42,3.5,px);
  oE+=mix(flatE,e*(1-0.068*blur),w);
  oH+=mix(flatH,h*(1-0.23*blur-0.17*(1-w)),w);oR+=red*w
}

// Photosensitive distribution in lupus. Follow the existing dermoepidermal junction
// over the bridge of the nose and the lateral aspects of both forearms.
// Hair follicles and sebaceous glands keep their own outlines.
function lupusSkin(x,y,px,s,dep,j){
  // In dermatomyositis the same change lies over the outer side of the thigh, the holster sign.
  const dm=myMode===MYDM,nose=!dm&&gPl===1&&x< -92000&&y>111000&&y<136000;
  const arm=!dm&&gPl===0&&abs(x)>244000&&y>657000&&y<716000,thigh=dm&&gPl===0&&abs(x)>150000&&abs(x)<200000&&y>1012000&&y<1096000;
  if(!(nose||arm||thigh))return false;
  const spread=nose?sstep(12500,9500,abs(y-123500)):thigh?sstep(42000,35000,abs(y-1054000)):sstep(29500,24000,abs(y-686500));
  const flare=spread*sstep(0.17,0.51,vnoise(s/570,4,1941));
  if(!flare)return false;
  const d=dep-j;
  if(d<0){
    const r=-d/hyp(1,skSlope);
    if(r>=8.5||px>=24)return false;
    return interfaceCell(x,y,px,r,flare)
  }
  // Small vessels with lymphocytic cuffs. Space them in two rows, with
  // the upper row deep enough to clear even the tips of the rete ridges.
  const deep=dep>257,spacing=deep?286:197,t=s/spacing,k=Math.round(t);
  const u=spacing*(t-k-0.32*(h2(k,deep,1943)-0.5));
  const v=dep-(deep?365:171)-47*(h2(k,deep,1944)-0.5);
  const r=hyp(u,1.15*v),a=9+8*h2(k,deep,1945);
  const vessel=vnoise((s-u)/570,4,1941)>0.2&&h2(k,deep,1950)<0.88;
  const cuff=vessel?(dm?0.66:1)*(1-0.57*h2(k,deep,1949)):0;
  if(r<a&&vessel){
    const w=det(px,2,9),wall=aa(r-a+3.28,px);
    const n=wallRow(atan2(1.15*v,u),a-2.01,5,r-a+2.01,0.3,4.3,1.12,px,1.91,0.31,k+31*deep,0.95);
    oH+=mix(0.097,0.047*wall+n,w);oE+=mix(0.25,0.048+0.52*wall,w);
    if(w)oR+=w*rbcM(s,dep,px,1947,0.66)*(1-wall);
    oR+=0.133*(1-w);gLab='Dermal venule';return true
  }
  if(d>90&&(!vessel||r>82))return false;
  // Use the density at each lymphocyte's centre. Keep an entire nucleus
  // on the dermal side of the basal row and outside the venular wall.
  const w=det(px,1.5,6);
  let p=s,b=d,rc=r,n=0;
  if(w){
    voro(s,dep,7.35,0.65,1948);
    p-=vDx;rc=hyp(u-vDx,1.15*(v-vDy));b+=skSlope*vDx-vDy
  }
  const around=cuff*sstep(64,26,rc+15*speck(p/33,(w?dep-vDy:dep)/32))*sstep(2,10,rc-a);
  const junction=sstep(62,4,b)*sstep(0.12,0.7,vnoise(p/86,(w?dep-vDy:dep)/48,1946));
  const count=flare*mx(around*0.95,junction*0.68);
  if(w&&h2(vI,vJ,1954)<count&&b>3*hyp(1,skSlope)&&(!vessel||rc>a+3.1)){
    const radius=mn(cellInr(vI,vJ,7.35,0.65,1948),2.47+0.68*h2(vI,vJ,1955));
    n=nucl(vDx,vDy,radius,0.91*radius,1,0,px,2.29,0.1)
  }
  const edema=flare*sstep(91,32,d);
  fibro(x,y,px,mix(0.46,0.74,sstep(50,260,d))*(1-0.48*edema-0.29*count),219);
  oH+=mix(0.39*count,n,w);
  gLab=around>0.12?'Perivascular lymphocytes':count>0.09||n>0.3?'Interface dermatitis':d>140?'Reticular dermis':'Papillary dermis';
  return true
}

// Distance up the anterior mitral leaflet from the free edge. The true
// surface, measured by its own distance field, seats both vegetations.
function lupusAxis(pts){
  const [x,y]=pts[2],dx=x-pts[1][0],dy=y-pts[1][1],l=hyp(dx,dy);
  return {x:x*1000,y:y*1000,c:dx/l,s:dy/l}
}
function lupusValve(x,y,px,d,o){
  const a=o.tip,dx=x-a.x,dy=y-a.y,t=-dx*a.c-dy*a.s;
  if(t<1620||t>7040||d< -167)return false;
  const atrial=dx*a.s-dy*a.c>0,u=t-(atrial?3350:5870);
  // Irregular, sessile, partly confluent verrucae. A shallow band of
  // fibrinoid change replaces the endothelium at each attachment.
  const f=atrial?1:0.66,q=u/f,z=d/f;
  let rim=sMin(hyp(q*0.62,z-89)-762,hyp(q+927,z-308)-394,146);
  rim=sMin(rim,hyp((q-816)*0.78,z-137)-482,157);
  rim+=95*speck(x/205,y/243)+45*speck(x/102,y/106)+11*speck(x/24,y/36);
  if(rim>0||d< -67-77*speck(x/145,y/121))return false;
  const w=det(px,1,8),grain=c01(0.5+speck(x/79,y/84));
  if(d<0){
    gLab='Fibrinoid change';
    oE+=1.14+0.25*grain;oH+=0.052;
    cellsN(x,y,px,9.4,0.22,2.66,2.19,0.16,1951);return true
  }
  gLab='Libman–Sacks vegetation';
  const v=z+q*q/2730+79*speck(q/202,z/202)+29*speck(q/87,z/94);
  const band=sstep(-0.13,0.26,speck(q/230,v/38)+0.3*speck(x/49,y/55));
  const fibrin=0.18*speck(q/28,v/3.6)+0.15*speck(x/2.4,y/2.3);
  oE+=0.93+fibrin*w+0.18*grain-0.49*band;
  oH+=0.112+0.045*grain;
  const red=band*(0.62+0.67*grain);
  oR+=red*mix(0.21,w?1.31*rbcM(x,y,px,1952,0.64):0,w);
  cellsN(x,y,px,14,0.29,2.56,2.07,0.23,1953);
  return true
}

// Basal injury shared by lupus and lichen sclerosus.
function interfaceCell(x,y,px,r,flare){
  // Along the normal basal row, keep some cells, give others a clear
  // vacuole or shrink an apoptotic keratinocyte into a colloid body.
  const q=skRow-r*abs(skSlope)/6.5,k=floor(q),u=(q-k-0.5)*6.5;
  const f=h2(k,skSide,1942);
  if(f>0.76*flare)return false;
  const a=det(px,1.2,5),v=r-4.1-0.42*speck(x/8,y/7);
  // Fade the injury back into basal cytoplasm around the cell, before
  // reaching the edges of its 6.5 µm place in the row.
  const radius=hyp(u,v*0.84),rim=sstep(3.25,2.68,radius);
  gLab=!rim&&a?'Stratum basale':f<0.12?'Apoptotic keratinocyte':'Basal vacuolar change';
  if(f<0.12){
    const body=aa(2.65-radius,px+0.52);
    oE+=mix(0.86,0.55+rim*(1.26*body-0.37),a);
    oH+=mix(0.13,0.2+rim*(nucl(u+0.39,v,1.03,0.85,1,0,px,2.03,0.1)-0.135),a)
  }else{
    const clear=aa(3.2-radius,px+0.57);
    oE+=mix(0.23,0.55-rim*(0.06+0.42*clear),a);
    oH+=mix(0.12,0.2+rim*(nucl(u,v-1.51,1.36,1.42,1,0,px,1.79,0.35)-0.06-0.11*clear),a)
  }
  return true
}
