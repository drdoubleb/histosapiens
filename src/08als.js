// ===== amyotrophic lateral sclerosis in the cord and medulla: why the muscle beside them wastes =====
// Motor neurons of the ventral horns, the hypoglossal nucleus and the nucleus ambiguus are lost, and with them the fibers of the corticospinal
// tracts. The nuclei that move the eyes are spared. Each neuron is that of the normal slide, kept, shrunken or gone.
let alsOn=false;
let alsTr=0;                     // the share of its fibers that the tract has lost, at the place last asked about
let alsMn=0;                     // whether motor neurons are lost there
let alsIn=0;                     // 1 inside a macrophage of the tract
function alsCord(a,v,hx,g){
  // An oval beside the dorsal horn on each side, and a narrow strip along the ventral fissure.
  const r=0.235*g.rx,u=(a-g.tip[0]*0.62-0.13*g.rx-1.02*r)/r,z=(v+0.25*g.ry)/(0.37*g.ry),q=hyp(u+0.22*z,z)+0.22*(vnoise(a*1.7+3,v*1.7+9,1938)-0.5);
  alsTr=0.80*mx(sstep(1.08,0.70,q),0.62*sstep(0.80,0.35,a+0.10*sin(3*v))*sstep(g.fs-0.05,g.fs+0.45,v)*sstep(g.ry,0.8*g.ry,v));alsMn=1
}
function alsMedulla(a,v,w){alsTr=0.78*sstep(1.04,0.84,hyp((a-2.5)/2.4,(v-6)/2)/w);alsMn=v<1?1:0}
function alsLost(i,j){return h2(i,j,1941)<0.70}
function alsShrunk(i,j){return h2(i,j,1942)<0.55?0.72:0.92}
// Bunina bodies: a few minute, bright pink beads in the cytoplasm of a neuron that is left.
function alsBunina(dx,dy,i,j,R,px){
  if(px>1.6||h2(i,j,1943)>0.62)return 0;let m=0;const n=1+floor(3*h2(i,j,1944));
  for(let k=0;k<n;k++){const a=TAU*h2(i*3+k,j,1945),d=R*(0.50+0.12*h2(i*3+k,j,1946)),r=1.0+0.55*h2(i*3+k,j,1947);m=mx(m,aa(r-hyp(dx-d*cos(a),dy-d*sin(a)),px+0.1))}
  return m*det(px,0.7,1.6)
}
// More glial nuclei in the emptied horn.
function alsGlia(x,y,px){cellsN(x,y,px,21,0.30,2.25,1.85,0.25,1948)}
// A tract that has lost fibers: pale ground with glial nuclei, and macrophages that carry the myelin away.
function alsTract(x,y,px,lost){
  alsIn=0;if(px>=12)return;
  const w=det(px,2.5,12);voro(x,y,31,0.85,1949);
  const i=vI,j=vJ,dx=vDx,dy=vDy,R=mn(7.4,cellInr(i,j,31,0.85,1949)-0.4);
  if(R>5&&h2(i,j,1950)<0.42*lost&&foamCell(dx,dy,i,j,R,px,w,0,1951)>0.5)alsIn=1
}
function alsName(l){return alsTr<0.35?l:alsIn?'Foamy macrophage':'Degenerated corticospinal tract'}
