// A left lateral aortic node just below the renal vessels. Its medial end
// tapers into the fat above the loop of small bowel. The hilum faces down
// and medially, opposite the largest subcapsular deposit.
function addEmbryonalNode(){
  const sh=SP([[21.9,760.11],[23.75,758.13],[27.35,756.74],[31.32,755.81],
    [34.73,755.24],[37.77,755.51],[40.08,757.88],[40.65,760.82],[39.58,763.72],
    [37.31,765.01],[34.9,764.77],[32.57,763.49],[31.06,762.12],[28.78,762.11],
    [25.97,761.91],[23.31,761.41]],2.72,false,0.135);
  NEW(add('Left para-aortic lymph node',sh,0.54,embryonalNode,
    {sex:1,path:'embryonal',reactive:true,hil:[31.06,762.12,0.6,-0.8]}))
}
// The deposit's bulk, before its uneven front is drawn: um inside.
let embO=null;
function embBase(x,y){
  const u=x-34540,v=y-758310+0.12*u;
  return sMax(4330-hyp(u,1.23*v),1185-hyp(x-28940,(y-757350)*1.16),275)
}
// It shortens the residual paracortex along the direction of expansion.
// The hilar vessels and the subcapsular sinus are spared.
function embBend(x,y){
  const u=x-34540,v=y-758310+0.12*u,r=hyp(u,1.23*v),
    shift=277*sstep(-1340,350,embBase(x,y))*sstep(123,739,-1000*sdf(embO.sh,x/1000,y/1000))*sstep(793,1580,hyp(x-31060,y-762120));
  lnX=x-shift*u/r;lnY=y-shift*v/r
}
function embryonalNode(x,y,px,d,o){
  mitSite=embryonalNode;mitO=o;
  if(d>0){
    // Compress the immediately adjacent fat parallel to the capsule and
    // return to the native lobules before reaching the bowel serosa.
    const shift=204*sstep(0.54,0,d);
    sdfD(o.sh,x/1000,y/1000,d);
    gOrg='Mesentery';
    return fatLob(x-shift*sgX,y-shift*sgY,px,1000*d+204-shift)
  }
  const dep=-1000*d;
  if(dep<45)return lymphNode(x,y,px,d,o);
  const u=x-34540,v=y-758310+0.12*u,base=embBase(x,y),
    broad=vnoise(x/531,y/399,16290),fine=vnoise(x/147,y/117,16291),
    // Irregular tongues intersect the cortex. Some efface the sinus, but
    // neither the deposits nor their stromal reaction cross the capsule.
    front=base+1145*(broad-0.5)+357*(fine-0.5)+116*(vnoise(x/52,y/38,16292)-0.5)
      +37*(vnoise(x/14,y/17,16293)-0.5),
    gap=mn(front,dep-49-27*vnoise(x/178,y/194,16294));
  if(px<CELL_PX&&gap> -38&&gap<66)cellEdge=true;
  if(gap<=0){
    embO=o;embBend(x,y);
    const X=lnX,Y=lnY;
    if(X===x&&Y===y)return lymphNode(x,y,px,d,o);
    lnBend=embBend;lymphNode(X,Y,px,sdf(o.sh,X/1000,Y/1000),o);lnBend=null;
    return
  }
  const label='Metastatic embryonal carcinoma · ',
    band=57*sstep(0.39,0.91,vnoise(x/161,y/233,16295))*sstep(72,185,dep);
  if(front<band){
    fibro(x,y,px,0.51,16296);
    cellsN(x,y,px,11.7,0.59,2.79,2.39,0.26,16297);
    gLab=label+'reactive stroma';return
  }
  const nec=hyp((u-180)*0.69,v-304)-685+682*(broad-0.5)+261*(fine-0.5)+74*(vnoise(x/32,y/28,16298)-0.5);
  if(nec<0)return geographicNecrosis(x,y,px,nec,label+'necrosis');
  embryonalField(x,y,px,mn(gap,front-band),label);
  const dying=sstep(105,0,nec);
  oH*=1-0.45*dying;oE+=0.148*dying;oMarker*=1-0.91*dying;
  // Viable nuclei fade into the same debris that fills the center.
  if(nec<46){
    const live=sstep(0,46,nec),e=oE,h=oH,yellow=oY;
    oE=oH=oY=0;
    geographicNecrosis(x,y,px,0,live<0.5?label+'necrosis':gLab);
    oE=mix(oE,e,live);oH=mix(oH,h,live);oY=mix(oY,yellow,live);
    oR*=live;oMarker*=live
  }
}
