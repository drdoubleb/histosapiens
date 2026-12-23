// Black pigment stones settle in the fundus. Each has its own outline
// ahead of the lumen, well clear of the folds and the cystic duct.
function addScdStones(gb){
  const stones=[[-81,679.77,3.53,1.35],[-86.23,677.15,2.39,0.73],[-75.73,677.47,2.25,2.92],
    [-81.46,673.75,2.43,-1.84],[-86.53,672.9,1.94,1.26],[-77.32,673.58,1.52,1.1],
    [-74.32,674.03,1.24,-2.4],[-85.34,680.57,0.84,-0.4],[-76.88,680.82,0.69,-1.19],
    [-80.32,670.13,1.04,0.57],[-88.84,675.01,0.91,0.52],[-84.72,674.82,0.41,-0.96]];
  for(const [X,Y,R,a] of stones){
    const sh=EL(X,Y,R,R,0,0.38);
    ORG.splice(ORG.indexOf(gb),0,NEW({name:gb.name,path:'scd',sh,wall:gb.sh,ext:0.29,fn:scdStone,
      cx:X*1000,cy:Y*1000,r:R*1000,c:cos(a),s:sin(a)}))
  }
}
function scdStone(x,y,px,d,o){
  const dx=x-o.cx,dy=y-o.cy,r=o.r,u=dx*o.c+dy*o.s,v=dy*o.c-dx*o.s,
    broad=vnoise(x/630,y/540,17650)-0.5,grit=vnoise(x/103,y/147,17651)-0.5,
    facet=mx(u+0.2*r,mx(0.82*v-0.57*u+0.1*r,-0.94*v-0.33*u+0.14*r)),
    radial=hyp(u,1.07*v),shell=sMax(radial,facet,0.072*r),
    fine=vnoise(u/22,v/19,17652)-0.5,
    edge=r-shell+0.115*r*broad+68*grit+17*fine+4*(vnoise(x/5,y/4,17653)-0.5);
  if(edge<0||sdf(o.wall,x/1000,y/1000)> -0.9)return false;
  // Deposition around an eccentric core, in broken layers that follow
  // the flat contact faces more closely towards the outer surface.
  const depth=mix(hyp(u-0.09*r,v+0.06*r),shell,sstep(0.08,0.98,radial/r))-167*broad-43*grit,
    layers=vnoise(depth/98,o.cx/600,17654)-0.5,
    band=det(px,10,59)*(vnoise((depth-12*fine)/38,o.cy/270,17655)-0.5),
    grain=det(px,4,22)*fine+det(px,0.7,5)*(vnoise(u/3,v/3,17656)-0.5)+
      (px<2.3?det(px,0.45,2.3)*(0.53*speck(x,y)+0.29*speck(u*2,v*2)):0),
    dark=1.79+1.15*layers+0.67*band+0.85*grit+0.91*grain+0.51*sstep(100,0,edge);
  // Fissures through the brittle pigment interrupt several layers.
  const crack=det(px,7,42)*sstep(0.34,0.67,vnoise(x/470,y/505,17657));
  let split=0;
  if(crack){
    voroB(x+39*grit+11*fine,y+28*grit-8*fine,615,0.98,17658);
    split=crack*line(vB,3.4+4*grit,px)
  }
  oK=mx(0.1,dark)*(1-split);oY=(1.06-0.83*layers+0.57*broad)*(1-split);
  gLab=scdLabel+'black pigment gallstone'
}
