// Outer surface of the pyloric ring, in mm. Both sides use the same
// thickness and rounding as the common wall in tube() (J.pyl).
function coronalPylorus(X,Y,d,other){
  const e=sdf(other.sh,X,Y);
  if(e<d)return 1e3;   // the other wall owns this point
  const u=mix((X-26-0.91*(Y-664.1))*0.74,X-30.3+0.08*(Y-673),sstep(666,671,Y)),
    T=2.05+2.27*sstep(-5.4,-0.55,u)+0.48*sstep(1.5,4.5,u),
    h=mx(0,1-(e-d)/1.5),lim=other.sh.band-0.1;
  return d-T-0.375*h*h*sstep(lim,lim-0.6,e)
}

function coronalBowelSurfaces(face,loops,duo,asc,dsc,hfl,sfl,sig,ile,apx,jej){
  // The direction of the mesenteric border of each loop, towards the
  // root or the fold that leads to it. Preserve the sex of pelvic loops.
  const direction=[-48,-90,-125,-52,-17,-86,-116,-142,-153,-46,-69,-107,-116,-113],
    mes='Mesenteric connective tissue',free=()=>1;
  loops.forEach(([[cx,cy],o],i)=>{
    const a=direction[i]*PI/180;
    o.attachedName=mes;
    face(o,1.55,(X,Y)=>sstep(0.33,0.44,abs(wrapA(atan2(Y-cy,X-cx)-a))))
  });

  // Oblique sections continue beyond the ends of their lumens. Measure
  // the gap from the true outer coat, including at the en face tips.
  const slant=(o,X,Y,d)=>d<=o.ext+0.4&&obAt(o.ob,X,Y,d,sarc(o.sh,X,Y))&&obZ>0?obG:d;
  // Only the bulb is mobile. Beyond the fixed C-loop the jejunum
  // becomes free again, except along its medial mesenteric border.
  const stomach=duo.mrg.find(j=>j.pyl);
  face(duo,2.05,(X,Y)=>Y<686?sstep(8,13,X):0,(X,Y,d)=>
    X>=13&&X<=45&&Y>=650&&Y<=686?coronalPylorus(X,Y,d,stomach):d-2.05);
  jej.attachedName=mes;
  face(jej,1.55,(X,Y)=>{
    if(!curveAt(jej.cv,X,Y))return 0;
    return cvN<0?sstep(31,38,cvS):sstep(7,11,cvS)
  },(X,Y,d)=>slant(jej,X,Y,d)-1.55);

  // The nonperitoneal posterior face of the ascending and descending
  // colon is out of this plane. The medial and lateral margins are free.
  for(const o of [hfl,sfl])face(o,2.57,free,(X,Y,d)=>slant(o,X,Y,d)-2.57);
  face(dsc,2.57,free);
  sig.attachedName='Mesocolic connective tissue';
  face(sig,2.57,(X,Y)=>curveAt(sig.cv,X,Y)&&cvN<0?
    1-sstep(7,14,cvS)*sstep(89,82,cvS):1,(X,Y,d)=>slant(sig,X,Y,d)-2.57);

  // The caecum shares a rounded wall with the terminal ileum and
  // appendix. Blend the thicknesses as in tube() on both sides of each
  // junction. The mesoappendix faces the terminal ileum above it.
  const joint=(o,T,t,X,Y,d)=>{
    const e=sdf(o.sh,X,Y),delta=e-d;
    if(delta<0)return 1e3;
    const lim=o.sh.band-0.1,h=mx(0,1-delta/1.5);
    return d-T-(0.5*(t-T)*sstep(2.5,0,delta)+0.375*h*h)*sstep(lim,lim-0.6,e)
  };
  face(asc,2.57,free,(X,Y,d)=>Y<795?d-2.57:Y<815?
    joint(ile,2.57,1.81,X,Y,d):joint(apx,2.57,2.08,X,Y,d));
  ile.attachedName=apx.attachedName=mes;
  face(ile,1.81,(X,Y)=>Y<803.5+0.45*(X+114.5)?
    1-sstep(-107,-104,X)*sstep(-93,-96,X):1,(X,Y,d)=>joint(asc,1.81,2.57,X,Y,d));
  face(apx,2.08,(X,Y)=>{
    const v=Y-826;
    return X> -116+v*(1.4-0.022*v)?1-sstep(6,10,v)*sstep(33,29,v):1
  },(X,Y,d)=>joint(asc,2.08,2.57,X,Y,d))
}
