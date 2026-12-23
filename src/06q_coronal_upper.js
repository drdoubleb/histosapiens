// The same free arcs govern the visceral lining and the opposing fold.
function coronalUpperSurfaces(face,liverO,spl,gb,stomach,duo){
  // Most of the bare area is posterior to this section. Leave the caval
  // attachment, porta hepatis and gallbladder bed free of mesothelium.
  face(liverO,0,(X,Y)=>{
    if(Y<578)return sstep(9,12,abs(X+21));
    if(Y<600)return 1;
    return mx(sstep(-51,-55,X),sstep(-12,-8,X))*sstep(1.03,1.5,sdf(gb.sh,X,Y))
  });
  // The hilar attachment spans the intervals between the vessels too.
  face(spl,0,(X,Y)=>mx(sstep(125,128,X),mx(sstep(615,612,Y),sstep(655,659,Y))));
  face(gb,1.03,(X,Y)=>sstep(0,0.45,sdf(liverO.sh,X,Y))*sstep(2.53,2.95,sdf(gb.cystic,X,Y)));
  // Only the left side of the abdominal esophagus faces the cavity.
  // The branches of the left gastric artery enter the lesser curvature
  // between the leaves of the lesser omentum.
  const free=stomach.seroAt;
  stomach.attachedName='Omental connective tissue';
  face(stomach,4.8,(X,Y,muc)=>{
    if(!free(X,Y,muc||(stomach.alt(X,Y)===1?mucEso:mucStomach)))return 0;
    return mx(sstep(74,80,X),mx(sstep(590,587,Y),sstep(642,646,Y)))
  },(X,Y,d)=>X>=13&&X<=45&&Y>=650&&Y<=686?coronalPylorus(X,Y,d,duo):d-4.8)
}

// Keep the original capsule fibres. The extra arc coordinate on these
// two outlines is used only for the row of flattened surface cells.
function upperCapsule(x,y,px,amt,o,dep){
  if(!o||!o.seroAt)return fibroD(x,y,px,amt,o,dep);
  if(dep<2.5&&o.seroAt(x/1000,y/1000)>0)return serosalFace(sarc(o.sh,x/1000,y/1000)*1000,dep,px);
  fibroP(x,y,px,amt,o.sh,dep)
}
