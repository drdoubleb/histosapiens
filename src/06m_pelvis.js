// A section through the pelvic floor. The coronal plate shows the paired
// sides of the funnel. In the midline only the part behind the hiatus
// lies in the section, between the puborectalis sling and the coccyx.
function floorStrip(path,r,sex,paired){
  const sh=ST(path,r,1),cv=mkCurve(crSpline(path,false,0.65),5,0.4);
  const draw=(x,y,px,d)=>{
    curveAt(cv,(paired?abs(x):x)/1000,y/1000);
    // A thin investing fascia broadens at the attachments. Stop the
    // fibres before the ends of the centre line, where its distance
    // along the muscle would be constant.
    const a=mn(cvS,cv.L-cvS);
    if(d> -0.15||a<0.9+0.65*vnoise(x/480,y/480,1776)){
      gLab='Pelvic fascia';fibro(x,y,px,0.66,1777);return}
    muscle(cvS*1000,cvN*1000,px,1,0)
  };
  NEW(add('Levator ani',sh,0,draw,{sex}));
  if(paired)NEW(add('Levator ani',mirS(sh),0,draw,{sex}))
}
function coronalFloor(){
  // Obturator internus lines the lateral wall. The levator takes its
  // origin along the fascia on the medial face of this muscle.
  const pair=(name,sh,fn)=>{NEW(add(name,sh,0,fn));NEW(add(name,mirS(sh),0,fn))};
  const obt=SP([[41,875],[45.5,882],[46,898],[44.2,911],[41,913],[37.5,903],[36.4,889]],1);
  pair('Obturator internus',obt,(x,y,px,d)=>{
    // Assign fibres to the muscle by their centres, leaving the
    // connective tissue between them continuous with the fascia.
    if(d> -0.28){
      if(d< -0.07&&px<25){
        voro(x,y,52,0.8,477);
        if(sdf(obt,abs(x-vDx)/1000,(y-vDy)/1000)< -0.18){muscleX(x,y,px);return}
      }
      gLab='Obturator fascia';fibro(x,y,px,0.7,1778);return
    }
    muscleX(x,y,px)
  });
  floorStrip([[38,886],[32,893],[24,901.5],[15,908.3],[5,913.7]],[1.3,2.1,2.4,2.9,1.4],0,true);
  floorStrip([[38,886],[32,893],[25,902],[19,909.5],[11,915.1]],[1.3,2,2.2,2.8,1.7],1,true);
  // Fat below the diaphragm extends into the ischioanal fossa. The
  // open interval between the medial margins of the muscles is the hiatus.
  pair('Ischioanal fossa',SP([[37,886.5],[41,905],[40,916],[34,921],[23,922],[11,916],[9,911],[21,904],[31,893]],1),
    (x,y,px)=>fatLob(x,y,px));
  return NEW(add('Extraperitoneal fat',SP(mirrorHalf([[0,861],[26,856],[35,868],[40,891],[38,910],[12,915],[0,916]]),1),0,(x,y,px)=>fatLob(x,y,px)))
}
function sagittalFloor(){
  floorStrip([[17,906],[23,907.4],[30,910.5],[35,913],[38.7,913.5]],[1.7,1.9,1.6,1.3,0.85],0,false);
  floorStrip([[-9,907.6],[5,904.1],[17,904.2],[28,908.6],[35,912.9],[38.7,913.5]],[1.8,2,1.6,1.5,1.1,0.85],1,false);
  // The anococcygeal ligament extends from the back of the
  // external anal sphincter to the tip of the coccyx.
  for(const sex of [0,1]){
    const path=sex?[[0,931],[12,927.2],[27,921.9],[39.8,914.5]]:[[18,929],[24,925.6],[32,920.6],[39.8,914.5]];
    NEW(add('Anococcygeal ligament',ST(path,[1.35,1.15,0.9,0.72],1),0,(x,y,px)=>{
      gLab='Dense connective tissue';fibro(x,y,px,0.74,1779)
    },{sex}));
    const fat=sex?[[-11,909],[2,905],[16,904],[30,910],[38,914],[23,923],[0,931],[-3,922]]:
      [[13,908],[19,906],[26,908],[38,914],[30,922],[19,929],[16,919]];
    NEW(add('Deep postanal space',SP(fat,1),0,(x,y,px)=>fatLob(x,y,px),{sex}))
  }
}
