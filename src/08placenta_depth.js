// Focal placenta accreta spectrum in the anterior wall. Work in the
// coordinates of the existing placental bed. s runs along the basal plate,
// z outwards through the myometrium. Both are in micrometres.
// Each bay has a rounded end. The narrowing spaces between them leave
// oblique bundles of myometrium, some cut across as islands within the bed.
function placentalBay(s,z,a,b,c,d,r,t){
  const u=c-a,v=d-b,k=c01(((s-a)*u+(z-b)*v)/(u*u+v*v));
  return mix(r,t,k)-hyp(s-a-k*u,z-b-k*v)
}
function villousExtent(s,z,through){
  const u=s+145*sin(z/582+0.37)+330*(vnoise(s/814,z/655,1878)-0.5),
    v=z+270*(vnoise(s/711,z/896,1879)-0.5);
  let h=-1e4;
  if(z<5950){
    h=placentalBay(u,v,0,930,-150,4510,1330,610);
    h=-sMin(-h,-placentalBay(u,v,410,1410,1550,3310,660,398),380);
    h=-sMin(-h,-placentalBay(u,v,-710,1370,-1720,2770,570,304),310);
    h=-sMin(-h,-placentalBay(u,v,220,3060,885,4180,480,332),260);
    h=-sMin(-h,-placentalBay(u,v,-640,3460,-1340,4060,365,178),230)
  }
  if(through&&z>3100){
    h=-sMin(-h,-placentalBay(u,v,15,4260,480,6570,658,516),330);
    h=-sMin(-h,-placentalBay(u,v,460,6500,-32,8800,589,736),250);
    h=-sMin(-h,-placentalBay(u,v,150,5360,-985,6890,406,238),310);
    h=-sMin(-h,-placentalBay(u,v,350,6920,1370,7540,394,210),330);
    h=-sMin(-h,-placentalBay(u,v,-400,8810,-1120,8910,535,352),240)
  }
  if(z<5400){
    h=sMin(h,-placentalBay(u,v,-1010,2000,155,2650,118,167),160);
    h=sMin(h,-placentalBay(u,v,1100,2410,490,2880,150,114),160);
    h=sMin(h,-placentalBay(u,v,-484,3910,60,3630,86,123),135)
  }
  if(through&&z>5000)h=sMin(h,-placentalBay(u,v,120,5950,820,6390,85,135),120);
  return h+184*(vnoise(s/262,z/246,1880)-0.5)+72*(vnoise(s/94,z/84,1881)-0.5)
    +23*(vnoise(s/31,z/24,1882)-0.5)
}
// The first villi are continuous with the pre-existing intervillous
// space. Towards the outer surface a thin rim of fibrin covers the
// projecting lobule. It does not carry the cut ends of the serosa with it.
function deepBed(s,z,through){
  const extent=villousExtent(s,z,through);
  return z>1600?extent:-sMin(z-muscleBoundary(s),-extent,245)
}
// Restore the thin gap around free villi gradually at the shoulders of
// the defect. Round the protruding edge under a layer of surface fibrin.
function invasiveMargin(x,y,s,z,depth){
  if(z>8160)return depth-sstep(8160,8530,z)*(39+51*vnoise(s/158,z/195,1883));
  if(z<1500&&abs(s)>1430)
    return depth-sstep(1430,1730,abs(s))*sstep(1500,1200,z)*(8+21*vnoise(x/46,y/43,8194));
  return depth
}
function intramuralVilli(x,y,px,s,z,o,through){
  const depth=deepBed(s,z,through);
  if(depth<=0)return false;
  gOrg='Placenta';
  const margin=invasiveMargin(x,y,s,z,depth);
  if(z>8160&&margin<=0){
    gLab='Percreta · surface fibrin';
    oE=0.83+0.17*vnoise(s/86,z/46,1885)+(px<32?0.12*speck(x/8,y/8):0);oH=0.06;oR=0;
    return true
  }
  placentalVilli(x,y,px,margin,margin<290?o.invading:null);
  // Patchy basal fibrinoid lies between some villi and the muscle.
  if(z<8160&&px<47&&margin>=0&&margin<21&&gLab.startsWith('Intervillous')&&
      margin<21*vnoise(s/142,z/116,1886)&&!(z<1500&&abs(s)>1430)){
    oH=0.065;oE=0.74+0.26*speck(x/8,y/8);oR=0;gLab='Fibrinoid'
  }
  gLab=(through?'Percreta · ':'Increta · ')+gLab;
  return true
}
