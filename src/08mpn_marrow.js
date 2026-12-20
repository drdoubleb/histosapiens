// One circulating population and one marrow program per case. Keep the
// lineage mix, fat and stromal changes independent of the selected stain.
let mpnMode='',mpnLabel='',mpnTissue='',mpnCell='',mpnKey=0;
const mpnTypes=new Map([
  ['pv',[6,'panmyelosis','mature megakaryocyte']],
  ['et',[8,'megakaryocytic proliferation','large hyperlobulated megakaryocyte']],
  ['pmf',[10,'fibrotic marrow','atypical megakaryocyte']],
  ['cml',[12,'granulocytic hyperplasia','dwarf megakaryocyte']]
]);
function setMpn(id){
  const t=mpnTypes.get(id);
  mpnMode=t?id:'';
  mpnKey=t?t[0]:0;
  mpnLabel=t?id.toUpperCase()+' · ':'';
  mpnTissue=t?mpnLabel+t[1]:'';
  mpnCell=t?mpnLabel+t[2]:''
}

// Leave yellow marrow alone. Preserve the normal adipocyte sites and
// the changing red marrow fraction from the axial to peripheral skeleton.
function mpnSet(red){
  const pv=mpnMode==='pv',et=mpnMode==='et',pmf=mpnMode==='pmf',
    t=et?0.95*(1-0.66*red):0.59-(pv?0.49:pmf?0.46:0.583)*sqrt(red),u=lut(MWTU,t);
  MWP=t<0.208?0.5*t/0.208:lut(MWTP,t);
  MWC=1.3+2.7*u;MWQ=u<1?0.6:0.6+0.4*(u-1);
  mwL=46;mwG=1;mwPF=t;
  mwCE=pv?0.254:pmf?0.272:et?0.275:0.29;mwCH=pv?0.318:pmf?0.216:et?0.29:0.296;mwCR=0.122;
  const D=0.85*(mwCE-MWXE)+0.7*mwCH+0.82*mwCR,
    w=-Math.log(1-(1-t)*(1-exp(-D)))/D;
  mwFE=mix(MWXE,mwCE,w);mwFH=w*mwCH;mwFR=w*mwCR
}
function mpnErythroid(t){
  // Expand the erythroid islands in PV. CML has a greatly increased
  // myeloid to erythroid ratio with maturation through segmented forms.
  return mpnMode==='pv'?0.218+0.82*t:mpnMode==='cml'?0.18*t:mpnMode==='pmf'?0.78*t:t
}

// The same candidate near the center of a marrow space can be followed
// between all four views. Grow neighbors out from retained cells with
// wide gaps in ET and much closer apposition in primary myelofibrosis.
// No candidate can reach the edge of its search square. Each cache entry
// depends on bone geometry, disease, local fat fraction and position.
const mpnGroups=new Array(128);
function mpnCluster(x,y){
  const step=279,i=floor(x/step),j=floor(y/step),k=(i+17*j)&127;
  let a=mpnGroups[k];
  if(!a)mpnGroups[k]=a={cells:[]};
  if(a.i!==i||a.j!==j||a.key!==mwRed||a.shell!==mwSh||a.ct!==mwCt||a.level!==mwTh){
    a.i=i;a.j=j;a.key=mwRed;a.shell=mwSh;a.ct=mwCt;a.level=mwTh;a.n=0;
    const pmf=mpnMode==='pmf',et=mpnMode==='et',pv=mpnMode==='pv',
      X=(i+0.23+0.54*h2(i,j,8500))*step,Y=(j+0.23+0.54*h2(i,j,8501))*step,
      z=h2(i,j,8502),count=pmf?2+floor(z*7):et?2+floor(z*3):pv?2+floor(z*4):3+floor(z*5);
    for(let m=0;m<12&&a.n<count;m++){
      const t=h2(i,j,8510+m),r=pmf?14+12*t:et?26+14*t:pv?13+16*t:9+5*t;
      let cx=X,cy=Y;
      if(m){
        const u=a.n?a.cells[floor(h2(i,j,8530+m)*a.n)]:null,
          angle=h2(i,j,8550+m)*TAU,gap=h2(i,j,8570+m),
          reach=u?(r+u.r)*(pmf?0.965:1.06)+(pmf?2*gap:et?14+19*gap:pv?9+25*gap:13+75*gap):35+75*gap;
        cx=(u?u.x:X)+reach*cos(angle);cy=(u?u.y:Y)+reach*sin(angle)
      }
      const room=r*1.08+15;
      if(abs(cx-(i+0.5)*step)>step/2-room||abs(cy-(j+0.5)*step)>step/2-room||
        mpnClear(a,cx,cy)<r*(pmf?0.855:1.04)||trabD(cx,cy,mwTh,trabN(cx,cy))<room||
        (mwSh&&(-sdf(mwSh,cx/1000,cy/1000)-mwCt)*1000<room)||fatRoom(cx,cy)<4)continue;
      const c=a.cells[a.n]||(a.cells[a.n]={});
      c.x=cx;c.y=cy;c.r=r;c.seed=hi(i,j,8590+m);a.n++
    }
  }
  if(!a.n)return null;
  let min=1e9;
  for(let m=0;m<a.n;m++){
    const c=a.cells[m],d=hyp(x-c.x,y-c.y)-c.r;
    if(d<min){a.near=c;min=d}
  }
  return min<15?a:null
}
function mpnClear(a,x,y){
  let d=1e9;
  for(let m=0;m<a.n;m++){
    const c=a.cells[m];d=mn(d,hyp(x-c.x,y-c.y)-1.04*c.r)
  }
  return d
}
function mpnProfile(a,x,y,px){
  const c=a.near,dx=x-c.x,dy=y-c.y;
  a.cover=0;
  if(hyp(dx,dy)>c.r*1.08+px/2)return false;
  const e=oE,h=oH,m=oMarker,w=detL(px,3,32);
  a.cover=mpnMega(x,y,px,dx,dy,c.r,c.seed,mpnMode)*w;
  if(a.cover>=1){gLab=mpnCell;return true}
  a.e=oE;a.h=oH;a.mark=oMarker;
  oE=e;oH=h;oMarker=m;
  return false
}
function mpnBlend(a){
  const q=a.cover;
  oE=mix(oE,a.e,q);oH=mix(oH,a.h,q);oR*=1-q;
  oMarker=mix(oMarker,a.mark,q);
  if(q>0.5)gLab=mpnCell
}

// In the overt fibrotic example, attenuated cords persist between
// collagen bundles. Always decide survival at the precursor's own center.
function mpnScar(x,y){
  return sstep(0.23,0.78,vnoise(x/109,y/145,8603))
}
function mpnReplaced(i,j,x,y){
  return h2(i,j,8604)<0.3+0.65*mpnScar(x,y)
}
function mpnCollagen(x,y,px){
  const w=detL(px,2,46);
  if(!w)return 0;
  const scar=mpnScar(x,y),u=y+0.46*x+93*vnoise(x/95,y/132,8605),
    fiber=det(px,0.35,4)*sin(u*1.21+6*vnoise(x/19,y/14,8606));
  return w*((0.10+0.23*scar)*(1+0.4*fiber+0.23*sin(u*0.36))-0.20)
}

// Spindle cells in the collagen-rich areas, aligned with the local
// bundle. Test the whole profile at its center against the sinus lumen.
function mpnSpindles(x,y,px,group){
  if(px>5)return 0;
  voro(x,y,23,0.58,8611);
  const dx=vDx,dy=vDy,a=0.46+h2(vI,vJ,8612)-0.5,u=x-dx,v=y-dy;
  if(vF>7||abs(dy+a*dx)>1.6+0.5*px||mpnScar(u,v)<0.47||mwChannel(u,v)<5||
    group&&mpnClear(group,u,v)<7||fatRoom(u,v)<5)return 0;
  const q=nucl(dx,dy,5.71,1.04,cos(a),-sin(a),px,1.88,0.27);
  if(nM>0.5&&px<2)gLab='Spindle cell';
  return det(px,1.25,5)*q
}

// Silver impregnation of the marrow scaffold. Occasional fine fibers
// around normal sinusoids become a dense branching network in overt PMF.
// The second family crosses the first at varying angles. Neither stain
// changes the positions of the cells, adipocytes or trabeculae.
function mpnSilverMean(active){
  return active&&mpnMode==='pmf'?0.123:active&&mpnMode==='cml'?0.024:0.012
}
function mpnFibers(x,y,px,active,h){
  const pmf=active&&mpnMode==='pmf',mean=mpnSilverMean(active),
    w=det(px,0.68,6);
  if(!w)return mean;
  const d=mwChannel(x,y),u=x+13*vnoise(x/22,y/14,8607)+2.3*vnoise(x/6,y/6,8614),
    v=y+17*vnoise(x/22,y/25,8608)+2.1*vnoise(x/7,y/6,8615);
  voroB(u,v,24,0.9,8609,1.6);
  const mesh=pmf?0.68+0.32*mpnScar(x,y):active&&mpnMode==='cml'?0.57:0.46,
    keep=pmf||h2(vI+vNI,vJ+vNJ,8616)<(mesh-0.25);
  let q=mx(keep?line(vB,pmf?0.54:0.26,px+0.12)*mesh:0,line(abs(d),pmf?0.58:0.25,px+0.12));
  if(pmf){
    voroB(u+v*0.31,v-u*0.29,14,0.86,8610,0.66);
    q=mx(q,mesh*line(vB,0.31,px+0.12))
  }
  return mix(mean,q*sstep(-6,0,d)*sstep(2,0.42,h),w)
}
function mpnSilver(){
  const ink=1-0.97*c01(oMarker),h=0.46*oH,t=0.21*oE+0.13*oR;
  cR=250*exp(-0.62*h-0.38*t-oK-0.1*oY)*ink;
  cG=248*exp(-0.65*h-0.77*t-oK-0.35*oY)*ink;
  cB=246*exp(-0.46*h-1.14*t-oK-0.85*oY)*ink
}
