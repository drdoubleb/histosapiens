// One circulating population and one marrow program per case. Keep the
// lineage mix, fat and stromal changes independent of the selected stain.
let mpnMode='',mpnLabel='',mpnTissue='',mpnCell='',mpnKey=0;
const mpnTypes=new Map([
  ['pv',[6,'panmyelosis','mature megakaryocyte']],
  ['et',[8,'megakaryocytic proliferation','large hyperlobulated megakaryocyte']],
  ['pre-pmf',[14,'hypercellular marrow','atypical megakaryocyte']],
  ['pmf',[10,'fibrotic marrow','atypical megakaryocyte']],
  ['cml',[12,'granulocytic hyperplasia','dwarf megakaryocyte']]
]);
function setMpn(id){
  const t=mpnTypes.get(id);
  mpnMode=t?id:'';
  mpnKey=t?t[0]:0;
  mpnLabel=t?(id==='pre-pmf'?'Pre-PMF':id.toUpperCase())+' · ':'';
  mpnTissue=t?mpnLabel+t[1]:'';
  mpnCell=t?mpnLabel+t[2]:''
}

// Leave yellow marrow alone. Preserve the normal adipocyte sites and
// the changing red marrow fraction from the axial to peripheral skeleton.
function mpnSet(red){
  const pv=mpnMode==='pv',et=mpnMode==='et',pmf=mpnMode==='pmf',
    t=et?0.95*(1-0.66*red):0.59-(pv?0.49:pmf?0.46:mpnMode==='pre-pmf'?0.473:0.583)*sqrt(red),u=lut(MWTU,t);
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
  return mpnMode==='pv'?0.218+0.82*t:mpnMode==='cml'?0.18*t:mpnMode==='pre-pmf'?0.48*t:mpnMode==='pmf'?0.78*t:t
}

// The same candidate near the center of a marrow space can be followed
// across the MPNs. Grow neighbors out from retained cells with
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
    // Pre-PMF has a mixture of scattered cells and tight aggregates.
    // Allow more trials to fill the gaps between large and small cells.
    const pre=mpnMode==='pre-pmf',pmf=mpnMode==='pmf',et=mpnMode==='et',pv=mpnMode==='pv',
      X=(i+0.23+0.54*h2(i,j,8500))*step,Y=(j+0.23+0.54*h2(i,j,8501))*step,
      z=h2(i,j,8502),count=pre?1+floor(z*z*12):pmf?2+floor(z*7):et?2+floor(z*3):pv?2+floor(z*4):3+floor(z*5);
    for(let m=0;m<(pre?29:12)&&a.n<count;m++){
      const t=h2(i,j,8510+m),r=pre?11+19*t:pmf?14+12*t:et?26+14*t:pv?13+16*t:9+5*t;
      let cx=X,cy=Y;
      if(m){
        const u=a.n?a.cells[floor(h2(i,j,8530+m)*a.n)]:null,
          angle=h2(i,j,8550+m)*TAU,gap=h2(i,j,8570+m),
          reach=u?(r+u.r)*(pre?0.92:pmf?0.965:1.06)+(pre?1.5*gap:pmf?2*gap:et?14+19*gap:pv?9+25*gap:13+75*gap):35+75*gap;
        cx=(u?u.x:X)+reach*cos(angle);cy=(u?u.y:Y)+reach*sin(angle)
      }
      const room=r*1.08+15;
      if(abs(cx-(i+0.5)*step)>step/2-room||abs(cy-(j+0.5)*step)>step/2-room||
        mpnClear(a,cx,cy)<r*(pre?0.76:pmf?0.855:1.04)||trabD(cx,cy,mwTh,trabN(cx,cy))<room||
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

// Share the same slowly bending bundle and fine undulations between
// the eosinophilic fibers and the spindle nuclei nestled along them.
function mpnPhase(x,y){
  return y+0.46*x+93*vnoise(x/95,y/132,8605)+4.4*vnoise(x/19,y/14,8606)
}
function mpnCollagen(x,y,px){
  const w=detL(px,2,46);
  if(!w)return 0;
  const scar=mpnScar(x,y),u=mpnPhase(x,y),
    fiber=det(px,0.35,4)*sin(u*1.21)*(0.56+0.82*vnoise(x/31,y/23,8617));
  return w*((0.10+0.23*scar)*(1+0.38*fiber+0.22*sin(u*0.36))-0.20)
}

// Reject tightly spaced sites before drawing. A spindle nucleus must
// fit as a whole on its own side of the nearest Voronoi border.
function mpnSpindleSite(x,y,reach){
  if(voro(x,y,23,0.84,8611)>reach)return false;
  const u=x-vDx,v=y-vDy;
  return mpnScar(u,v)>0.47&&mwChannel(u,v)>7&&cellInr(vI,vJ,23,0.84,8611)>5.9
}
// Leave room for spindle nuclei by checking the center of each precursor.
function mpnReplaced(i,j,x,y){
  return h2(i,j,8604)<0.3+0.65*mpnScar(x,y)||mpnSpindleSite(x,y,9.5)
}
function mpnSpindles(x,y,px,group){
  if(px>=5||!mpnSpindleSite(x,y,6.8))return 0;
  const dx=vDx,dy=vDy,u=x-dx,v=y-dy,
    gx=mpnPhase(u+2,v)-mpnPhase(u-2,v),gy=mpnPhase(u,v+2)-mpnPhase(u,v-2),g=hyp(gx,gy);
  // The gradient points across the fibers. Measure displacement along
  // a fiber on its tangent and gently bend the nucleus with the bundle.
  if(g<1.1)return 0;
  const along=(dx*gy-dy*gx)/g,across=mix((dx*gx+dy*gy)/g,4*(mpnPhase(x,y)-mpnPhase(u,v))/g,0.72);
  if(abs(across)>1.25+0.5*px||group&&mpnClear(group,u,v)<6.5||fatRoom(u,v)<6||
     trabD(u,v,mwTh,trabN(u,v))<6+liningWidth(u,v)||mwSh&&(-sdf(mwSh,u/1000,v/1000)-mwCt)*1000<6)return 0;
  const q=nucl(along,across,4.7+0.97*h2(vI,vJ,8612),0.93+0.3*h2(vI,vJ,8618),1,0,px,1.88,0.27);
  if(nM>0.5&&px<2)gLab='Spindle cell';
  return det(px,1.25,5)*q
}

// Silver impregnation of the marrow scaffold. Occasional fine fibers
// around normal sinusoids become a dense branching network in overt PMF.
// The second family crosses the first at varying angles. Neither stain
// changes the positions of the cells, adipocytes or trabeculae.
function mpnSilverMean(active){
  return active&&mpnMode==='pmf'?0.123:active&&mpnMode==='pre-pmf'?0.034:active&&mpnMode==='cml'?0.024:0.012
}
function mpnFibers(x,y,px,active,h){
  const pmf=active&&mpnMode==='pmf',pre=active&&mpnMode==='pre-pmf',mean=mpnSilverMean(active),
    w=det(px,0.68,6);
  if(!w)return mean;
  const d=mwChannel(x,y),u=x+13*vnoise(x/22,y/14,8607)+2.3*vnoise(x/6,y/6,8614),
    v=y+17*vnoise(x/22,y/25,8608)+2.1*vnoise(x/7,y/6,8615);
  voroB(u,v,24,0.9,8609,1.6);
  // MF-1 in the prefibrotic example. Fine fibers meet loosely, with
  // most of the intersections around vessels. Reserve the dense second
  // set of crossings and collagen bundles for the overt phase.
  const mesh=pre?0.78+0.16*sstep(67,0,abs(d)):pmf?0.68+0.32*mpnScar(x,y):active&&mpnMode==='cml'?0.57:0.46,
    keep=pmf||h2(vI+vNI,vJ+vNJ,8616)<mesh-0.25;
  let q=mx(keep?line(vB,pmf?0.54:pre?0.34:0.26,px+0.12)*mesh:0,line(abs(d),pmf?0.58:pre?0.36:0.25,px+0.12));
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
