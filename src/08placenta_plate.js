// The fetal surface of the disc and the membranes reflected off its rim.
// s runs along the amnion from the cord insertion. g increases towards
// the villi. Both are in um. The cord is cut lengthwise and truncated
// across its free end. The amnion turns up its sides, not over the cut.
function placentalSurface(x,y,px,s,g,f){
  const thick=250+900*f;
  if(g>=thick||g< -14000||g<0&&(abs(s)>7100||f<=0.5))return false;
  // A little sway of the whole cord, dying away before the insertion.
  // The two fillets each turn through a quarter circle. Measure distance
  // along them as well as depth to keep the epithelial row continuous.
  const sway=g< -2000?sstep(-2000,-6400,g):0,
    u=s-(sway?480*sway*sin(g/2360):0),a=abs(u),sg=u<0?-1:1;
  let d=g,t=s;
  if(f>0.5&&a<7100){
    if(g< -2000){
      d=5100-a+170*sway*sin(g/1800);
      t=sg*(7100-1000*PI+g+2000)
    }else{
      d=hyp(7100-a,g+2000)-2000;
      t=sg*(7100-2000*atan2(7100-a,g+2000))
    }
    if(g< -13300&&g+14000<0.041*(u+5800)+120*sstep(4740,5130,a))return false
  }
  if(d<0)return false;
  const cord=g<0;
  gOrg=cord?'Umbilical cord':'Placenta';
  if(d<136&&placentalAmnion(t,d,px)){
    if(!f&&pathOn('chorioamnionitis'))maternalChorio(x,y,px,d);
    return true
  }
  // The vessel functions return clearance on their outer side, so
  // nuclei in the connective tissue can stay clear of the muscle.
  let room=d-127;
  if(f>0.5&&a<13700){
    const gap=placentalTrunks(x,y,px,u,g);
    if(gap<0)return true;
    room=mn(room,gap)
  }
  if(cord||f>0.5&&a<7100&&g<610){
    const w=mix(sstep(-310,610,g),1,sstep(4900,7100,a));
    gLab=cord?"Wharton's jelly":'Chorionic plate';
    placentalJelly(x,y,px,w,room);
    if(g< -2600&&pathOn('chorioamnionitis'))inflamedCord(x,y,px,u,g,1e6);
    return true
  }
  if(f>0.6&&a>13700){
    const gap=placentalBranches(x,y,px,s,g,thick);
    if(gap<0)return true;
    room=mn(room,gap)
  }
  // On the free membranes there are several rows of chorion laeve
  // trophoblast facing the decidua. Beneath the plate a thinner,
  // discontinuous layer of trophoblast lies in patches of fibrin.
  const h=thick-g;
  if(h<110){
    const grain=vnoise(s/145,1,9143),layer=mix(62+33*grain,16+52*grain,f);
    room=mn(room,h-layer);
    if(h<layer){
      const fibrin=f*sstep(0.32,0.72,vnoise(s/527,0,9144)+0.22*grain);
      gLab=fibrin>0.68?'Subchorionic fibrin':'Chorionic trophoblast';
      const blur=1-det(px,0.75,7);
      oE+=0.33+0.51*fibrin+0.17*(grain-0.5)-blur*(0.05-0.022*fibrin);
      oH+=0.058*(1-fibrin);
      // Fit the edge cells between the plate and the intervillous
      // space. Cells are sparse in the thin fibrin-covered areas.
      let nucleus=0;
      const w=det(px,1.45,6);
      if(px<7){
        voroB(s,h,14,0.67,9145);
        oE-=(1-blur)*(1-fibrin)*0.14*line(vB,0.62,px);
        if(w&&vF<7){
          const ss=s-vDx,hh=h-vDy,q=vnoise(ss/145,1,9143),
            ff=f*sstep(0.32,0.72,vnoise(ss/527,0,9144)+0.22*q);
          if(h2(vI,vJ,9146)<0.82*(1-ff)&&hh>4.7&&hh<mix(62+33*q,16+52*q,f)-4.7){
            const r=mn(3.41+0.91*h2(vI,vJ,9147),cellInr(vI,vJ,14,0.67,9145)-0.28);
            nucleus=nucl(vDx,vDy,r,0.88*r,1,0,px,1.8,0.45)
          }
        }
      }
      oH+=mix(0.151*(1-fibrin)*(1-9.4/layer),nucleus,w);
      if(!f&&pathOn('chorioamnionitis'))maternalChorio(x,y,px,d);
      return true
    }
  }
  gLab=f<0.5?'Chorionic connective tissue':'Chorionic plate';
  placentalJelly(x,y,px,1,room);
  if(!f&&pathOn('chorioamnionitis'))maternalChorio(x,y,px,d);
  return true
}

function placentalAmnion(t,d,px){
  const z=13+3*vnoise(t/84,0,9120);
  if(d<z){
    const q=t+3.6*vnoise(t/27,0,9121),k=floor(q/12),r=q-12*k-6,
      w=det(px,1.15,5),b=h2(k,2,9122),v=h2(k,3,9122)-0.5;
    gLab='Amniotic epithelium';
    oE+=0.38+w*(0.04+0.14*(b-0.5)-0.2*line(6-abs(r),0.54,px));
    const h=w?nucl(r+1.4*(b-0.5),d-z*0.58+2.4*v,3.45+0.62*v,3.3-0.45*v,1,0,px,1.83,0.46):0;
    oH+=0.063+mix(0.188,h*(1-0.136*sstep(0.65,2.6,px)),w);
    return true
  }
  const p=d-z;
  if(p>114)return false;
  const k=28+13*vnoise(t/211,1,9124),l=72+17*vnoise(t/242,1,9125);
  if(p>=l+20)return false;
  // Acellular compact layer over the basement membrane. A row of
  // sparse spindle cells lies deeper, among looser parallel fibres.
  gLab=p<k?'Compact layer of amnion':'Amniotic mesenchyme';
  const loose=sstep(k-4,k+6,p),fine=det(px,3,17),
    tex=fine?(vnoise(fibLp(t,p)/4,t/116,9126)-0.5)*fine:0;
  oE+=(0.643-0.032*(1-det(px,0.5,5))-0.37*loose-0.17*sstep(l-8,l+8,p))*(1+0.56*tex)+0.41*line(abs(p-0.95),0.95,px);
  const w=det(px,1.3,5);
  let nucleus=0;
  if(w&&p>k){
    voro(t*0.51,p,24,0.81,9127);
    if(p-vDy>k+3.5&&p-vDy<l+16&&h2(vI,vJ,9128)<0.69)
      nucleus=nucl(vDx/0.51,vDy,6.6,1.41,1,0,px,1.8,0.26)
  }
  oH+=0.036*loose+mix(0.014*loose,nucleus,w);return true
}

// Wharton's jelly contains widely separated stellate stromal cells in
// pale ground substance. The plate has a denser collagenous meshwork.
function placentalJelly(x,y,px,w,room){
  const q=vnoise(x/417,y/326,9130),fine=det(px,4,20);
  let e=0.107+0.236*w+0.12*(q-0.5);
  oH+=(0.074-0.047*w)*(0.8+0.4*q);
  if(fine){
    const p=fibTex(x,y);
    e*=1+fine*(0.73*(p-0.5)+0.16*(vnoise(x/15,y/15,9134)-0.5));
    oH+=fine*(0.092-0.058*w)*(p-0.5)
  }
  if(px>4&&px<390)e+=0.069*sstep(4,9,px)*lowGrain(x,y);
  oE+=e;
  const r=det(px,1.8,6.2);
  if(r&&room>0){
    voro(x,y,31,0.79,9131);
    if(vF<17&&h2(vI,vJ,9132)<0.73){
      const edge=sstep(0,6,room);
      const ang=h2(vI,vJ,9133)*PI,c=cos(ang),e=sin(ang),
        u=vDx*c+vDy*e,v=vDy*c-vDx*e;
      oE+=r*edge*0.23*mx(sstep(15,2,abs(u)+3*abs(v)),sstep(11,2,abs(v)+3*abs(u+0.58*v)));
      oH+=r*edge*nucl(u,v,4.7,2.05,1,0,px,1.75,0.38)
    }
  }
  oH+=(1-r)*0.019;oE+=(1-r)*0.009
}

// A broad central vein leaves the plane near the insertion. The smaller,
// thicker-walled arteries turn out into the chorionic plate. The same
// coordinates follow each lumen around its turn and into the plate.
function placentalTrunks(x,y,px,u,g){
  const side=u<0?-1:1,a=abs(u);
  if(a<1800){
    const v=u-115*sin(g/955),z=mx(0,(g+2210)*0.54),r=hyp(v,z),
      R=1520+84*sin(g/1246),gap=r-R;
    if(gap>=0)return gap;
    const t=z?atan2(z,-v)*1520-2210:v<0?g:1520*PI-4420-g;
    const depth=cordVesselWall(x,y,px,t,gap,305+42*sin(t/735),false,false);
    if(g< -2600&&depth>0&&pathOn('chorioamnionitis'))inflamedCord(x,y,px,u,g,depth);
    return gap
  }
  let t,b;
  const end=2450*PI/2;
  if(a>=5410){
    t=end+a-5410;b=g-570
  }else if(g< -1880){
    t=g+1880;b=2960-a
  }else{
    const v=5410-a,z=g+1880;
    t=2450*atan2(z,v);b=hyp(v,z)-2450
  }
  const p=sstep(-900,end,t),q=t+2056*side;
  b+=mix(123,42,p)*sin(q/647)+mix(32,14,p)*sin(q/168);
  const r=mix(961,339,p)+mix(38,21,p)*sin(q/469),
    tail=mx(0,a-(side<0?10100:11900))*0.31,
    gap=hyp(b,tail)-r;
  if(gap>=0)return gap;
  const arc=tail?(side<0?10100:11900)+atan2(tail,-b)*339:
    b<0?t-end+5410:2*(side<0?10100:11900)+339*PI-(t-end+5410),
    wall=mix(614,121,p)+mix(43,11,p)*sin(arc/206+side);
  const depth=cordVesselWall(x,y,px,arc+side*6929,gap,wall,true,a>4900);
  if(g< -2600&&u>0&&depth>0&&pathOn('chorioamnionitis'))inflamedCord(x,y,px,u,g,depth);
  return gap
}

// Inner longitudinal and outer circular smooth muscle. Umbilical
// vessels have no internal elastic lamina or separate adventitia.
function cordVesselWall(x,y,px,t,gap,wall,artery,branch){
  const dep=gap+wall,fold=(artery?0.078:0.044)*wall,
    h=dep+fold*(0.58*sin(t/67)+0.34*sin(t/31)+0.08*sin(t/9));
  if(h<0){
    blood(x,y,px);
    if(gLab==='Blood')gLab=branch?'Fetal blood in chorionic artery':artery?'Fetal blood in umbilical artery':'Fetal blood in umbilical vein';
    return
  }
  if(h<2.4){gLab='Fetal endothelium';vsEndothelium(t,h,px);return}
  gLab=branch?'Chorionic artery':artery?'Umbilical artery':'Umbilical vein';
  const b=dep/wall,k=(artery?0.33:0.22)+0.09*sin(t/192)+0.035*sin(t/35),
    room=mn(mn(h-2.4,-gap),abs(dep-k*wall)),hn=oH;
  if(b<k)smusL(t,dep,px);
  else if(artery||vnoise(t/243,dep/48,9166)<0.65)vsMus(t,gap,px,0,0.41,0);
  else fibroL(t,gap,px,0.51);
  if(room<5)oH=mix(hn,oH,sstep(0,5,room));
  if(artery&&b<k)oE-=0.18*sstep(k,0,b);
  oE-=0.022*(1-det(px,0.5,5));
  return h-2.4
}

// Obliquely and transversely cut fetal vessels farther out on the disc.
function placentalBranches(x,y,px,s,g,thick){
  const j=floor((abs(s)-13700)/2680),i=s<0?-1:1,
    q=abs(s)-13700-(j+0.32+0.36*h2(j,i,9160))*2680,
    h=g-0.49*thick-67*(h2(j,i,9161)-0.5),
    a=0.25*(h2(j,i,9162)-0.5),b=0.54+0.44*h2(j,i,9163),
    u=(q+a*h)*b,v=h-a*q,r=hyp(u,v),
    R=115+193*h2(j,i,9164);
  if(R>0.324*thick)return 1e6;
  if(r>=R)return r-R;
  const artery=h2(j,i,9165)>0.48,w=R*(artery?0.34:0.13);
  vesselRing(x,y,px,u,v,r,R,w,9170+j);
  gLab=r<R-w?'Fetal blood in chorionic vessel':artery?'Chorionic artery':'Chorionic vein';
  return r-R
}
