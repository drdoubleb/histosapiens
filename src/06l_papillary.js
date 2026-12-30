// Signed side of the inflow face looking from hinge to tip. On an AV valve
// this faces into the open orifice. On a semilunar cusp it faces the ventricle.
function cardiacLeaf(n,pts,R,inflow,av=false){
  // Only the anterior mitral leaflet needs room for vegetations.
  const anterior=n==='Mitral valve'&&inflow===1;
  return NEW(add(n,ST(pts,R,1.5,true),anterior?1.22:0,valveLeaflet,
    {axis:valveAxis(pts),inflow,av,tip:anterior?lupusAxis(pts):null}))}

// The shape of each outflow tract continues below its cusps into the
// ventricle. Reuse their exact midlines to decide which side owns the
// blood and which lining to draw. Extend the annulus beyond both hinges
// so the boundary also divides the walls. Only tiles at the root need it.
function cardiacOutlet(v,left,right,name){
  const p=left.axis.pts.slice(2,-2),q=right.axis.pts;
  for(let i=q.length-6;i>=2;i-=2)p.push(q[i],q[i+1]);
  const n=p.length,dx=p[n-2]-p[0],dy=p[n-1]-p[1],L=hyp(dx,dy),c=dx/L,s=dy/L;
  p.push(p[n-2]+7*c,p[n-1]+7*s);
  p.unshift(p[0]-7*c,p[1]-7*s);
  // A cusp tip can be the closest point even far upstream, where the
  // tangent of one leaflet alone gives the wrong side. Across each pair
  // the midline is a single-valued height along the hinge-to-hinge axis.
  const X=p[0],Y=p[1],step=(14+L)/512,h=new Float32Array(513);
  let top=Y;
  for(let i=0;i<p.length;i+=2){
    top=mn(top,p[i+1]);
    const x=p[i]-X,y=p[i+1]-Y;
    p[i]=(c*x+s*y)/step;p[i+1]=c*y-s*x
  }
  for(let i=0,j=2;i<=512;i++){
    while(j<p.length-2&&i>p[j])j+=2;
    h[i]=mix(p[j-1],p[j+1],(i-p[j-2])/(p[j]-p[j-2]))
  }
  v.root={X,Y,c,s,step,h,top};v.ventricle=name;
  v.tcl=(o,X,Y,R)=>{o.fn=Y+R<top?vessel:outflowTract}
}
function outflowTract(x,y,px,d,o){
  const a=o.root,X=x/1000-a.X,Y=y/1000-a.Y,u=(X*a.c+Y*a.s)/a.step,i=u|0;
  if(y/1000<a.top||u<0||u>=512||Y*a.c-X*a.s<=mix(a.h[i],a.h[i+1],u-i))return vessel(x,y,px,d,o);
  gOrg=o.ventricle;
  if(d>0)return d<=0.052&&endocard(x,y,px,d*1000,o);
  blood(x,y,px)
}

// A representative cut through the subvalvular apparatus. Only the
// strands in this section are drawn. In three dimensions both mitral
// papillary muscles send chordae to both leaflets.
function ventricularProfiles(rv,lv,pt){
  const start=ORG.length,leaflets=ORG.filter(o=>o.fn===valveLeaflet);
  // No endothelium buried in an insertion. Each foreground structure
  // knows just the profiles to which it is attached.
  function attach(a,b){(a.contacts||(a.contacts=[])).push(b.sh)}
  function seat(x,y,b){for(const a of leaflets)if(sdf(a.sh,x,y)<0)attach(a,b)}
  // The muscular crest separates inflow from outflow. Seat the pulmonary
  // cusp on the outflow wall, clear of the mobile tricuspid leaflet.
  const crest=NEW(add('Right ventricle',ST([[-12.42,445.45],[-11.85,448],[-11.66,450.8],[-11.94,454.4]],
    [0.46,0.59,0.86,0.7],1,true,true),0,ventricularMuscle,{u:0,v:1}));
  seat(-11.4,450.8,crest);
  function profile(chamber,tip,side,head,base,r){
    // The marginal and secondary chordae converge on a common stem.
    const fork=[mix(tip[0],head[0],0.46),mix(tip[1],head[1],0.46)];
    function strand(a,b,radii){
      const dx=b[0]-a[0],dy=b[1]-a[1],L=hyp(dx,dy);
      return NEW(add(chamber.name,ST([a,b],radii,0.6,true),0,chorda,{u:dx/L,v:dy/L}))}
    const stem=strand(tip,head,radS([0.16,0.15,0.25,0.36]));
    const branch=strand(side,fork,radS([0.22,0.18,0.18]));
    seat(tip[0],tip[1],stem);seat(side[0],side[1],branch);
    attach(stem,branch);
    const dx=base[0]-head[0],dy=base[1]-head[1],L=hyp(dx,dy),u=dx/L,v=dy/L;
    const cap=[head[0]+u*(r-0.28),head[1]+v*(r-0.28)];
    const muscle=NEW(add(chamber.name,ST([cap,base],radS([r,1.55*r,2.35*r]),1,true,true),0,ventricularMuscle,{u,v,vent:chamber.sh,head}));
    attach(stem,muscle)}
  profile(rv,[-19,462],[-20.3,458],[-23,477],[-32,499],1.65);
  profile(rv,[-15.5,462],[-14.3,458],[-8,479],[0,501],1.25);
  profile(lv,[43,459],[41.4,455],[36.5,475],[35.5,501],2.2);
  profile(lv,[48,455],[49.2,451],[56,473],[70,501],2.4);
  // In front of chamber blood (including the overlapping right ventricular
  // outflow tract), behind the valve leaflets.
  ORG.splice(ORG.indexOf(pt),0,...ORG.splice(start))}
function valveSurface(o,x,y,px,d){
  if(px>=3.5||d<=-0.0024||o.contacts&&inAny(o.contacts,x/1000,y/1000,0))return false;
  gLab='Endothelium';vsEndothelium(1000*sarc(o.sh,x/1000,y/1000),-1000*d,px);return true}
function chorda(x,y,px,d,o){
  if(valveSurface(o,x,y,px,d))return;
  gLab='Chorda tendinea';
  fibroL(o.u*x+o.v*y,o.u*y-o.v*x,px,0.96)}
function ventricularMuscle(x,y,px,d,o){
  let z=o.vent?sdf(o.vent,x/1000,y/1000):-2;if(lvOn&&o.vent&&x>12000)z=lvWall(x/1000,y/1000,z);
  if(z>=0.31)return false;
  // The lining continues down the shaft but never across its root.
  if(d>-0.052&&z<0.052&&endocard(x,y,px,1000*mx(z,-d),o)!==false)return;
  // Longitudinal working myocytes blend into the wall's fibre field.
  const w=sstep(-1.4,0.31,z);
  cardL(o.u*x+o.v*y,o.u*y-o.v*x,px,0,lvOn&&x>12000?0.05+0.42*lvScar(x,y):0);
  if(o.head&&d> -0.85){
    // Collagen fans out from the chordal insertion into the papillary
    // tip. End individual muscle fibres at slightly different depths.
    const dx=x-o.head[0]*1000,dy=y-o.head[1]*1000,s=dx*o.u+dy*o.v,t=dy*o.u-dx*o.v;
    if(s<780&&abs(t)<820){
      const depth=640*sstep(820,0,abs(t))*(0.61+0.58*vnoise(t/45,s/230,1851));
      const f=sstep(depth+39,depth-32,s);
      if(f>0){
        const e=oE,h=oH,r=oR;oE=oH=oR=0;
        fibroL(s,t,px,0.85);oE=mix(e,oE,f);oH=mix(h,oH,f);oR=r*(1-f)
      }
    }
  }
  if(w>0){
    const e=oE,h=oH,r=oR;oE=oH=oR=0;
    myocardium(x,y,px);
    oE=mix(e,oE,w);oH=mix(h,oH,w);oR=mix(r,oR,w)}
  gLab=o.vent?'Papillary muscle':'Supraventricular crest'}
