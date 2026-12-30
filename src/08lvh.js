// ===== hypertensive heart disease =====
// The left ventricle works against a high pressure. Its wall and the septum thicken inwards, so that the chamber becomes narrow while the outline of the
// heart hardly changes. The muscle cells grow wider, their nuclei large, dark and squared off, and collagen increases between them. The right ventricle
// and the atria are spared.
let lvOn=false;
function lvSelect(){lvOn=pathOn('hypertensive-heart')}
// How far (mm) the wall reaches into the old chamber. It thins out towards the valves.
function lvThick(X,Y){
  const w=vnoise(X/7.3,Y/8.1,2701)-0.5;
  return sstep(449,464,Y)*(3.2+2.4*sstep(38,57,X)+0.8*sstep(494,512,Y)+1.0*w)
}
// The distance (mm) from the lining of the hypertrophied chamber, negative inside it. d: the distance from the old lining, which its grid knows only for the
// first two millimeters inwards. Farther in it follows from the oval itself.
function lvWall(X,Y,d){
  let e=d;
  if(d<-1){
    const x=X-46,y=Y-478,u=x*0.9211-y*0.3894,v=y*0.9211+x*0.3894,l=hyp(u/20,v/37);
    e=mix(d,l>0.05?(l-1)*l/hyp(u/400,v/1369):-20,sstep(-1.0,-1.7,d))}
  return e+lvThick(X,Y)
}
// um of the left ventricle's territory: positive in its wall and in the septum, negative in the right ventricle, the atria and the base.
function lvField(x,y){
  const X=x/1000-46,Y=y/1000-478,u=X*0.9211-Y*0.3894,v=Y*0.9211+X*0.3894,a=x/1000+14,b=y/1000-484,p=a*0.9888+b*0.1494,q=b*0.9888-a*0.1494,
    l=hyp(u/20,v/37),r=hyp(p/16,q/31);   // both chambers as ovals: 1 at their lining
  return mn((r*1.12-l)*9000,(y/1000-447+0.12*(x/1000-46))*1000)+600*(vnoise(x/2100,y/1900,2702)-0.5)
}
// Interstitial fibrosis, patchy, 0 to 1
function lvScar(x,y){return sstep(0.46,0.80,0.60*vnoise(x/540,y/420,2703)+0.40*vnoise(x/130,y/110,2704))}
// A nucleus of a hypertrophied cell. Many are squared off like a boxcar. (z,m): along the fiber and across it.
function lvNucleus(z,m,i,j,px){
  const g=h2(i,j,2705),box=h2(i,j,2706)<0.62,a=7.0+3.6*g,b=3.0+1.9*h2(i,j,2707);let f=1;
  if(box){const p=z*z/(a*a),q=m*m/(b*b),s=p+q;f=s>1e-6?sqrt(sqrt(p*p+q*q)/s):1}   // (the length in the fourth power instead of the second)
  return nucl(z*f,m*f,a,b,1,0,px,1.85+0.45*g,0.38)
}
// The same cut across, about the middle of the cell last looked up: large and angular.
function lvRound(px){
  const t=TAU*h2(vI,vJ,2709),c=cos(t),s=sin(t),u=vDx*c+vDy*s,v=vDy*c-vDx*s,g=h2(vI,vJ,2705);
  return nucl(u,v,3.6+1.9*g,(3.6+1.9*g)*(0.62+0.32*h2(vI,vJ,2707)),1,0,px,1.85+0.45*g,0.38)
}
// Collagen between the fibers, in place of the thin cleft: m is its share of the pixel.
function lvCollagen(m,s,t,px){
  if(m<=0)return;
  const e=0.50+0.22*(vnoise(s/23,t/1.7,2708)-0.5)*det(px,1,4);
  oE=mix(oE,e,m);oH=mix(oH,0.035,m);oR*=1-m;if(m>0.5)gLab='Interstitial fibrosis'
}
