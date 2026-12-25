// MEN2B. Two subepithelial nodules on the vestibular surfaces of the
// lips. Each contains a loose tangle of enlarged nerve fascicles. Profiles
// in the plane of the section bend along their length, others turn out
// of the plane. Centre along the lip and depth from its resting surface,
// half-length, radius, tilt and bend (distances in µm).
const lipBundles=[
  [[-359,388,147,59,-0.45,23],[-368,539,88,66,0.3,4],[-203,510,92,39,1.15,14],
   [-73,235,133,49,-0.32,24],[125,217,65,54,1.13,3],[308,362,161,56,0.66,-25],
   [35,387,150,77,0.19,-23],[79,583,202,46,0.03,24],[354,556,58,47,-0.32,5]],
  [[-662,455,113,45,-0.41,17],[-518,322,76,51,-0.31,-6],[-551,580,87,51,0.89,3],
   [-295,220,135,51,-0.46,15],[-346,430,105,80,1.07,9],[-238,604,227,47,0.07,-17],
   [-98,343,146,69,-0.28,-29],[-74,111,68,53,-0.68,5],[109,127,117,49,0.23,13],
   [156,294,93,59,1.2,-5],[128,494,280,57,0.04,-34],[234,650,174,44,-0.1,24],
   [318,261,135,62,0.78,26],[518,391,91,66,0.18,3],[540,574,99,47,-0.75,-17],
   [689,521,68,32,0.71,5]]
];
const NEUROMA='Mucosal neuroma · ';
function addLipNeuromas(vest){
  NEW(add('Oral vestibule',mkShape([-96.6,170,-93,170,-93,177,-96.6,177],1,0.16),0,lipNodule,
    {path:'mucosal-neuroma',vest}));
  ORG.splice(ORG.indexOf(vest),0,ORG.pop())
}
function lipNodule(x,y,px,d,o){
  const lower=y>173500,c=lower?0.804:0.873,s=lower?0.594:-0.488,
    dx=x+(lower?94500:94800),dy=y-(lower?175054:172468),sign=lower?1:-1,
    t=dx*c+dy*s,z=(dy*c-dx*s)*sign;
  if(z< -620||z>1030)return false;
  const lift=(lower?534:386)*bump(t,0,lower?1230:890);
  if(!lift)return false;
  // Carry the epithelium and its papillae outwards. Its attachment follows
  // the swelling. Gradually return the gland lobules underneath
  // to native coordinates before reaching the orbicularis.
  const offset=lift*sstep(980,-230,z);
  const u=x-sign*s*offset,v=y+sign*c*offset,e=sdf(o.vest.sh,u/1000,v/1000);
  if(e>0.39&&z<765){
    gOrg=lower?'Lower lip':'Upper lip';
    const bundles=lipBundles[lower?1:0];
    for(let i=0;i<bundles.length;i++){
      const f=bundles[i],a=t-f[0],b=z-f[1],len=f[2],r=f[3];
      if(abs(a)>len+25||abs(b)>len+25)continue;
      const ca=cos(f[4]),sa=sin(f[4]),p=a*ca+b*sa;
      if(abs(p)>len+14)continue;
      const q=b*ca-a*sa-f[5]*(0.64*sin(p*3.22/len)+0.45*cos(p*3.56/len));
      if(abs(q)>r+14)continue;
      const w=p/len,l=abs(w),stretch=len/r,
        k=hyp(w*mix(1,l,sstep(1.2,3.2,stretch)),q/r),
        h=(1-k)*r*(1+0.59*(stretch-1)*w*w)+7*(vnoise(x/40,y/47,14800)-0.5);
      if(h<0)continue;
      const cuff=7.7+0.093*r+4.4*vnoise(x/85,y/79,14801);
      if(h<cuff){
        // Flat perineurial nuclei lie between concentric lamellae.
        perineurium(px,h,cuff,atan2(q/r,w),sqrt(len*r),1);
        gLab=NEUROMA+'thickened perineurium'
      }else lipFascicle(p,q,px,i,len/r,h-cuff);
      return
    }
  }
  return tube(u,v,px,e,o.vest)
}
// Schwann cells are long and wavy in the longitudinal profiles. The
// nearer a cross-section, the shorter the nuclei and their processes.
function lipFascicle(p,q,px,i,aspect,room){
  const along=sstep(1.25,3.75,aspect),fine=det(px,1.35,5.4),w=det(px,3.4,15),
    u=p+870*i,v=q+along*(3.2*sin(0.083*p+q/41)+2.2*sin(0.142*p+q/18)),
    k=1.12+1.11*along,stain=stainMode==='s100';
  gLab=NEUROMA+'enlarged nerve fascicle';
  let n=0,m=0;
  if(w){
    const y1=v+2.5*(vnoise(u/18,v/11,14802)-0.5);
    oE=w*(0.202*(vnoise(u/(6*k),y1/2,14803)-0.5)+0.071*sin(3*y1));
    voro(u/k,y1,11.3,0.89,14804);
    const a=vDx*k,b=vDy,h=h2(vI,vJ,14805),occ=h2(vI,vJ,14806),
      r=1.45+0.76*h,ax=k*(2.54+0.51*occ),dy=b+0.54*sin(a*0.52+5*h);
    if(fine&&occ<0.87&&room>0.9){
      n=nucl(a,dy,ax,r,1,0,px,1.65+0.58*h,0.29);
      if(nM>0.5)gLab=NEUROMA+'Schwann cell'
    }
    if(stain){
      const process=mx(0,1-abs(dy)/(2.6+1.6*h))*sstep(3*ax,0,abs(a));
      m=c01((0.15+0.82*h)*(0.14+1.44*process)+0.28*n+0.19*speck(u/2,v/2));
    }
  }
  oE+=0.428;oH=0.065+mix(0.12,n,fine);
  if(stain)oMarker=mix(0.23,m,w)
}
