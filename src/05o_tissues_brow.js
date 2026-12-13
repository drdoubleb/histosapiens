// ===== the eyebrow (sagittal slide) =====
// Over the upper rim of the orbit the skin is thick and stands out in a low ridge. Its hairs are short, stout and set close and very obliquely,
// each with its sebaceous gland. Under the dermis the fibres of two muscles end among the fat: the frontalis, coming down from the forehead and cut
// along its fibres here, and the orbicularis oculi, circling the orbit and cut across. Beneath them a pad of fat lies on the periosteum.
// bw.sh: the ridge, a shape that is part of the body's outline (see `more` in the plane); bw.bone: the frontal bone under it.
let bwO=null;
function browDep(X,Y){const a=sdf(PL[1].body,X,Y),b=sdf(bwO.sh,X,Y);return -(a<b?a:b)*1000}   // um below the surface, ridge and all
// Where the fat begins: nearer the surface under the ridge than elsewhere (the dermis of the ridge is 1.7 mm thick), along an uneven line.
function browJz(x,y){const X=x/1000,Y=y/1000;return 2300-600*sstep(0.2,1.8,sdf(PL[1].body,X,Y)-sdf(bwO.sh,X,Y))+260*(vnoise(x/900,y/900,203)-0.5)}
function browLim(x,y){return browJz(x,y)-260*(vnoise(x/900,y/900,203)-0.5)}
const BWM=250;   // um from one bundle of muscle to the next
// A bundle of muscle at (s along the skin, dep below it), if one lies there: how far inside its rounded outline the point is (um; below zero outside
// any). Each bundle is whole: it is there or not by where its own middle lies, clear of the dermis above and the bone below. bwL: 1 if it is cut along.
let bwL=0,bwI=0,bwJ=0;
function browMus(s,dep,X,Y){
  voroB(s/2.1,dep,BWM,0.8,761,26);const d=vBS-13,vc=dep-vDy;
  if(d<=-60||vc<2130||h2(vI,vJ,762)>0.8*sstep(4100,3300,vc))return -1e3;
  bwL=h2(vI,vJ,763)<sstep(108,97,Y)*0.9?1:0;bwI=vI;bwJ=vJ;return d}
function browWall(x,y,px,dep,X,Y){
  const sh=PL[1].body,jz=browJz(x,y);skDp=browDep;skLm=browLim;
  if(dep<jz-80){skJz=1;skin(x,y,px,dep,X,Y,0,sh,2300);skJz=0;skDp=skLm=null;return}
  const s=sarc(sh,X,Y)*1000,bd=sdf(bwO.bone,X,Y)*1000>230?browMus(s,dep,X,Y):-1e3;   // (no bundle within a quarter of a millimetre of the bone)
  if(bd>0){skDp=skLm=null;gOrg='Eyebrow';
    if(bwL){const e=0.02,gx=(sarc(sh,X+e,Y)-sarc(sh,X-e,Y))/(2*e),gy=(sarc(sh,X,Y+e)-sarc(sh,X,Y-e))/(2*e),gl=hyp(gx,gy)||1;muscle(x,y,px,gx/gl,gy/gl);if(gLab==='Skeletal muscle')gLab='Frontalis muscle'}
    else{muscleX(x,y,px);if(gLab!=='Perimysium')gLab='Orbicularis oculi'}
    return}
  // fat, cell by cell: a fat cell is there if its own middle lies below the dermis and clear of every bundle
  let isFat=dep>=jz&&bd<-45;
  if(px<30){fatSeed(x,y);const fX=fcX/1000,fY=fcY/1000,fd=browDep(fX,fY);
    isFat=fd>=browJz(fcX,fcY)&&(sdf(bwO.bone,fX,fY)*1000<=230||browMus(sarc(sh,fX,fY)*1000,fd,fX,fY)<-45)}
  if(isFat){skDp=skLm=null;gOrg='Eyebrow';fatLob(x,y,px);if(gLab==='Adipose tissue')gLab='Fat of the brow';return}
  if(dep<jz+45&&bd<-45){skJz=1;skin(x,y,px,dep,X,Y,0,sh,2300);skJz=0;skDp=skLm=null;return}
  skDp=skLm=null;
  gOrg='Eyebrow';gLab='Loose connective tissue';fibro(x,y,px,0.5,764);cellsN(x,y,px,17,0.25,2.3,1.9,0.2,765);
}
