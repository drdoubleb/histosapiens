// Make room for the deep jugular chain. Keep the counts along the
// rest of the skin fixed, including the ear and shoulder.
function fitNeck(P1,P,m1){
  for(let i=0;i<m1.length;i++){
    const y=P[2*i+1];
    if(y>181&&y<292){
      const dx=(9.6*sstep(181,237,y)+5.2*sstep(231,273,y))*sstep(292,265,y);
      P1[2*i]=P[2*i]+=P[2*i]<0?-dx:dx;m1[i]=1
    }
  }
}

// The common carotid divides near the upper edge of the thyroid cartilage.
// The section follows the cervical internal carotid, a short length of
// external carotid (lost behind the gland) and the compressed jugular.
// Trace a single luminal surface round the fork. The widening at the
// origin of the internal branch is the carotid bulb.
function carotidSheaths(){
  const trunk=ST([[37.6,229.3],[37.05,235],[37.55,253],[37.8,271],[38.7,287.7]],radS([3.1,2.94,2.88,3]),2),
    internal=ST([[37.8,230.1],[40.3,225.7],[41.15,219.5],[41.02,210.1],[38.4,201],[37.25,194],[37.45,182.7]],radS([2.68,2.92,2.34,2.27,2.24,2.21,2.18]),2),
    external=ST([[37.5,229.6],[33.7,225.3],[31.35,220.2],[30.8,215.4]],radS([2.09,1.91,1.83]),2),
    artery=unite([trunk,internal,external],1.35,0.18,1.6,0.21,38.7,292),
    jugular=ST([[46.2,196.6],[46.18,204.5],[47.38,214],[47.92,231],[47.7,254],[48.36,269],[49.1,280],[49.6,288]],
      radS([2.18,1.9,2.22,2.54,2.8,3,3,3.08,3.6,4.1]),1.35,true,true),
    path=[[43.27,231],[42.52,238],[42.75,254],[43.06,268],[43.62,279],[43.81,286]],
    vagus=ST(path,radS([0.84,1.05,1.07,1,0.92]),1.5),
    loose=SP([[37.4,179.1],[40.89,188],[42,193],[47.8,194.4],[49.5,203],[51.25,216],[51.75,234],[52.04,262],[53.0,274],[54.96,287],[52.3,292.8],
      [46,292.7],[35,292.1],[33.2,278],[33.24,262],[32.7,232],[32,227],[34,220],[36.7,214],[34.04,199],[33.8,186]],1.5);
  // The banks meet slightly above the control points of the two
  // branches. Follow the ridge between them to the tip of the divider.
  const nameAt=(X,Y)=>Y>=225.41?'Common carotid artery':
    Y>210&&abs(X)<36.62+0.21*sstep(224.4,224.75,Y)?'External carotid artery':'Internal carotid artery';
  // The internal carotid is elastic near its origin. The distal branches
  // lose lamellae towards the skull and the submandibular gland.
  const elAt=(X,Y)=>Y<=210?sstep(199,218,Y):
    mix(sstep(220,227,Y),sstep(199,218,Y),sstep(35.4,37.8,abs(X)));
  const glomus=EL(36,220.88,0.94,1.78,-0.17,1);
  for(const s of [1,-1]){
    const side=sh=>s>0?sh:mirS(sh);
    NEW(add('Common carotid artery',side(artery),0.86,vessel,{w:860,art:true,tr:[s*37.6,228.2,6.1,5600,540,0],elAt,nameAt}));
    NEW(add('Internal jugular vein',side(jugular),0.39,vessel,{w:390,art:false}));
    NEW(add('Carotid body',side(glomus),0,carotidBody));
    NEW(add('Vagus nerve',side(vagus),0,nerve,{cv:mkCurve(crSpline(s>0?path:flipX(path),false,0.7),1.35,0.2)}));
    NEW(add('Carotid sheath',side(loose),0,(x,y,px,d,o)=>{
      if(d> -0.18){gLab='Deep cervical fascia';fibroD(x,y,px,0.68,o.sh,-d*1000)}
      else{gLab='Loose connective tissue';fibro(x,y,px,0.36,524)}}))
  }
}
// Vascular nests of glomus cells. The smaller, elongated type II
// profiles lie along the edges of nests. Their identity is modelled.
function glomusClear(x,y){
  voroB(x,y,338,0.91,820);
  return vB+5*(vnoise(x/27,y/27,821)-0.5)>16}
function carotidBody(x,y,px,d,o){
  const dep=-1000*d;
  if(dep<34){gLab='Capsule';fibroD(x,y,px,0.67,o,dep);return}
  // Broader connective tissue septa separate groups of nests.
  voroB(x,y,338,0.91,820);
  const sept=vB+5*(vnoise(x/27,y/27,821)-0.5);
  if(sept<12){gLab='Connective tissue septum';fibro(x,y,px,0.58,822);return}
  const w=det(px,3.5,8),e0=oE,h0=oH,r0=oR;
  gLab='Glomus cell nests';
  if(w>0){
    // Shape the capillary bed independently of the smaller cell lattice.
    voroB(x,y,62,0.88,819,3.2);
    const sm=aa(2.65-vBS,px);
    if(sm>0){
      // Use the straight segment for the red cell axis. In the flared
      // junction of several segments no one axis runs across the lumen.
      const run=sstep(1.2,0.1,vB-vBS);
      clD=vB;clNx=vNx;clNy=vNy;
      clSinus(x,y,px,2.65,0.63);
      oR=r0+(oR-r0)*run;oH=h0+(oH-h0)*run
    }
    voroB(x,y,11.8,0.84,823);
    const i=vI,j=vJ,dx=vDx,dy=vDy,b=vB;
    const room=cellInr(i,j,11.8,0.84,823),r=mn(3.45,room-0.45);
    let E=0.42+0.18*h2(i,j,824)+0.18*(vnoise(x/1.4,y/1.4,825)-0.5)*det(px,0.45,2)+0.12*line(b,0.38,px),H=0.055;
    // Judge capsule and septal clearance at the cell centre so the
    // boundary cannot slice a nucleus in half.
    if(r>1.65&&h2(i,j,826)<0.94&&
       (dep>48||sdf(o.sh,(x-dx)/1000,(y-dy)/1000)<-0.038)&&
       (sept>26||glomusClear(x-dx,y-dy))){
      voroB(x-dx,y-dy,62,0.88,819,3.2);
      const side=vBS<8&&h2(i,j,827)<0.42;
      if(vBS>(side?4.25:r+2.9)){
        if(side){H+=nucl(dx,dy,r,1.27,-vNy,vNx,px,2.15,0.13);E*=0.76}
        else H+=nucl(dx,dy,r,r*0.93,1,0,px,1.75,0.47);
        if(px<4&&b>0.55)gLab=side?'Sustentacular cell':'Glomus cell'
      }
    }
    if(sm>0.5)gLab='Capillary';
    oE+=mix(E,0.16,sm);oH+=H*(1-sm)
  }
  oE=e0+mix(0.43,oE-e0,w);oH=h0+mix(0.15,oH-h0,w);oR=r0+mix(0.055,oR-r0,w);
}
