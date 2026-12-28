// Neighboring cells bend together.
function tropBendX(x,y){return 24*vnoise(x/87,y/71,9904)+1.23*speck(x/14,y/14)}
function tropBendY(x,y){return 27*vnoise(x/81,y/92,9905)+1.36*speck(y/15,x/15+31)}
// Implantation-site intermediate trophoblast has abundant cytoplasm. The
// chorionic-type cells of ETT are smaller, more uniform and closely packed.
// Warp the entire cell lattice, including the nuclei and their stain masks.
// tropCell finds the cell at a point: its place in the lattice (tcI, tcJ), the
// point as seen from its middle (tcX, tcY, tcF away) and how far inside its
// outline (tcS). tropMiddle: where that middle lies on the slide.
let tcA=0,tcB=0,tcI=0,tcJ=0,tcX=0,tcY=0,tcF=0,tcS=0,tmX=0,tmY=0;
function tropCell(x,y,kind){
  const size=kind==='eps'?27:kind==='ett'?15.6:22.7;
  tcA=x+tropBendX(x,y);tcB=y+tropBendY(x,y);
  unitBorder(0.8*tcA-0.6*tcB,0.6*tcA+0.8*tcB,size,0.67,kind==='eps'?9901:kind==='ett'?9902:9903,0.305*size,1);
  tcI=vI;tcJ=vJ;tcX=vDx;tcY=vDy;tcF=vF;tcS=vBS
}
function tropMiddle(x,y){
  const A=tcA-0.8*tcX-0.6*tcY,B=tcB+0.6*tcX-0.8*tcY;
  let X=A,Y=B;   // (a start that no point of the cell changes)
  for(let n=0;n<10;n++){const p=A-tropBendX(X,Y);Y=B-tropBendY(X,Y);X=p}
  tmX=X;tmY=Y
}
// room: um from the point to where these cells end. space: if the caller has
// already found the cell and knows that it stands whole, the radius that its
// nucleus may have.
function trophoblastCells(x,y,px,kind,room,space=0){
  const eps=kind==='eps',ett=kind==='ett',hpl=stainMode==='hpl',hcg=stainMode==='hcg'&&!eps,
    p63=stainMode==='p63'&&ett,ki=stainMode==='ki67'&&!eps,
    w=det(px,1.23,ett?5:7),detail=detL(px,2,ett?9:13),
    field=0.68*(vnoise((0.83*x+0.55*y)/263,(0.83*y-0.55*x)/174,9900)-0.5)+0.61*(vnoise((0.42*x-0.91*y)/121,(0.42*y+0.91*x)/139,9919)-0.5);
  gLab=eps?'EPS · implantation-site trophoblast':ett?'ETT · chorionic-type trophoblast':'PSTT · implantation-site trophoblast';
  // Fit the mean light at 0.35 µm/pixel separately for each stain.
  // Cytoplasmic DAB leaves dark nuclei. Nuclear DAB masks the counterstain.
  const H=hpl?(eps?0.242:ett?0.264:0.293):p63?0.155:ki?(ett?0.245:0.221):eps?0.207:ett?0.281:0.249,
    E=(eps?0.488:ett?0.3:0.424)+0.158*field,
    M=hpl?(eps?0.722:ett?0.065:0.683):hcg?(ett?0.029:0.006):p63?0.171:ki?(ett?0.057:0.041):0;
  oH=H;oE=E;oMarker=M;
  if(!M)oY+=0.019*(1-w);
  mitRoom=room;
  if(!detail)return;
  const size=eps?27:ett?15.6:22.7,seed=eps?9901:ett?9902:9903;
  if(!space)tropCell(x,y,kind);
  const i=tcI,j=tcJ,cx=tcX,cy=tcY,far=tcF,side=tcS,
    q=h2(i,j,9906),z=h2(i,j,9907),t=h2(i,j,9908),cycling=h2(i,j,9909),
    reach=mn(cellInr(i,j,size,0.67,seed)-0.74,space||99),
    multi=!ett&&reach>7.55&&z<(eps?0.49:0.067);
  // Mitoses are scarce in both tumors, more so in PSTT.
  let divides=!eps&&!multi&&t>0.09&&reach>3.65&&(ett?cycling>0.0047&&cycling<0.0056:cycling<0.0007);
  if(divides){
    tropMiddle(x,y);
    divides=mitosisFits(tmX,tmY,2*(i+65536+131072*(j+65536))+(ett?1:0),ett?6:7.4)
  }
  // A dividing cell is round. Its corners draw back from the neighbors.
  const border=mn(room,divides?sMin(side,mx(0.53*size,1.29*(reach+0.74))-far,2.4):side),cleft=sstep(0.74,-0.49,border),rim=line(abs(border-0.92),0.52,px),
    grain=speck(x/4.7,y/5.1),pale=ett?sstep(0.12,0.87,q):q;
  let e=(eps?0.69:ett?0.547:0.625)-(ett?0.367:0.228)*pale+0.158*field
    +0.12*grain+0.119*rim;
  e=mix(e,0.126,0.77*cleft);
  oE=mix(E,e,detail);
  if(!w)return;
  const pos=p63?h2(i,j,9910)<0.944:ki&&cycling<(ett?0.204:0.147);
  let nucleus=0,cover=0,nucleolus=0;
  if(t>0.09&&(space||room>0.25)){
    const angle=TAU*h2(i,j,9911),c=cos(angle),s=sin(angle),
      u=cx*c+cy*s,v=cy*c-cx*s;
    if(multi){
      // Fit two to four nuclei inside one continuous cytoplasmic margin.
      // Their arrangement and individual shapes vary together with cell size.
      const n=reach>10.7&&q<0.45?4:reach>8.65&&q<0.78?3:2,
        f=mn(1,reach/(n===4?10.8:n===3?9.32:8.15));
      if(w>0.36)gLab=eps?'EPS · multinucleated trophoblast':'PSTT · multinucleated trophoblast';
      for(let k=0;k<n;k++){
        const r=h2(i+k,j,9912),h=h2(i,j+k,9913),a=k*TAU/n+0.39*(r-0.5),
          d=(n===4?6.35:n===3?5.11:4.09)*f,
          du=u-d*cos(a),dv=v-d*sin(a)-1.4*(h-0.5),
          ink=nucl(du,dv,(3.63+0.48*r)*f,(3.12+0.64*h)*f,cos(a),sin(a),px,2.25+0.61*h,0.25+0.31*r);
        nucleus=mx(nucleus,ink);cover=mx(cover,nM)
      }
    }else{
      const r=mn(reach,ett?4.37+0.85*t:eps?4.78+2.42*t:5.08+4.22*t*t),
        l=r*(ett?0.86+0.13*z:0.68+0.31*q);
      if(divides){
        nucleus=mitosis(u,v,mn(reach,ett?4.37+0.85*t:5.05+1.24*t),h2(i,j,9918),px,2,border);
        cover=nM;
        if(mitNear&&w>0.42)gLab=ett?'ETT · mitotic figure':'PSTT · mitotic figure'
      }else{
        const shift=0.84*(reach-r)*(1-q),dx=u-shift+0.26*(z-0.5)*v,
          dy=v+(ett?0.11:0.39)*sin(u*0.71+7*q),
          density=ett?2.03+0.25*q:eps?2.19+0.68*q:2.09+0.61*z;
        nucleus=nucl(dx,dy,r,l,1,0,px,density,ett?0.54:eps?0.3+0.31*z:0.44+0.41*q);
        cover=nM;
        if(cover&&px<1.7&&r>3.62&&!eps&&(!ett||q>0.59)){
          const d=hyp(dx-0.48*r*(z-0.5),dy+0.76*l*(t-0.5));
          nucleolus=det(px,0.57,1.7)*cover*aa((ett?0.69:1.08)+0.43*q-d,px);
          nucleus+=1.48*nucleolus;
          if(!ett&&nucleolus>0.48)gLab='PSTT · prominent nucleolus'
        }
      }
    }
  }
  // Soften cells against a fascicle or vessel. The same coverage limits
  // the nuclear counterstain, cytoplasmic hPL and nuclear markers.
  const edge=divides||space?1:sstep(0.25,4.9,room),m=cover*edge;
  oH=mix(H,0.059+0.043*(1-q)+nucleus*edge*(1-0.196*sstep(0.56,1.55,px)),w)
    -(p63?0.21:hpl&&!ett?0:ki?0.12:0.064)*w*(1-w);
  oE+=w*(0.72*nucleolus*edge-0.216*m);
  if(divides)oE*=mix(1,mitClear,w);
  if(hcg){
    // Scattered positive cells in ETT and rare multinucleated cells
    // in PSTT. The same cell boundaries spare the nuclei in both stains.
    const positive=h2(i,j,9915)<(ett?0.064:multi?0.29:0);
    oMarker=mix(M,positive?(1-m)*(1-0.69*cleft)*(0.51+0.14*z+0.055*grain):0,w)
  }else if(hpl){
    const positive=!ett||h2(i,j,9914)<0.092,
      cyt=positive?(1-m)*(1-0.69*cleft)*(0.76+0.2*z+0.081*grain)*(ett?0.68:1):0;
    oMarker=mix(M,cyt,w)+(ett?0:0.103)*w*(1-w)
  }else if(p63||ki)oMarker=mix(M,pos?m*(0.87+0.12*q):0,w)*(1-(p63?0.22:0)*w*(1-w))
}
