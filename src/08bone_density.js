// Keep the outer contour, periosteum and articular coverings. Alter the
// medullary boundary and the amount of bone on the existing framework.
// Negative for osteoporosis, positive for osteopetrosis.
let boneMode=0;
const porousName='Osteoporosis · ',marbleName='Osteopetrosis · ';
function densityScale(x,y,tr){
  const wide=0.68*speck(x/1420,y/1170)+0.32*speck(x/410,y/370),
    fine=0.65*speck(x/176,y/208)+0.35*speck(x/67,y/71);
  // In osteopetrosis broad trabeculae coalesce. Spongiosa extends
  // farther into the shafts and crowds the subendplate marrow.
  if(boneMode>0)return (0.82+1.99*tr)*(1+0.23*wide+0.1*fine);
  // Lose whole stretches of a plate as well as thinning the surviving
  // parts. The marrow fills each perforation.
  const bridge=wide+0.57*speck(x/586,y/493)+0.17*fine;
  return tr*(0.58+0.15*wide+0.08*fine)*sstep(-0.41,-0.07,bridge)
}
function densityBone(x,y,px,dep,ct,red,tr,shp){
  const dense=boneMode>0;
  // At whole-slide levels use the average contribution. Coarse tiles
  // can be the first request to a worker, before the fine noise exists.
  const k=px<390?densityScale(x,y,tr):dense?0.82+1.99*tr:0.42*tr;
  // Let tongues of marrow reach different depths along the endosteal
  // surface. The superior neck loses more cortex than the inferior side.
  const wide=vnoise(x/1360,y/1140,13906)-0.5,
    fine=px<390?vnoise(x/278,y/311,13907)+0.42*speck(x/105,y/78)-0.5:0;
  if(dense){
    ct=0.07+(ct-0.07)*(1.14+0.15*wide)+mn(ct,1.2)*0.12*fine;
    if(dep>=ct&&k>1.5&&px<390&&marbleCartilage(x,y,px,k))return
  }else{
    const a=abs(x),neck=gPl===0&&y>890000&&y<947000?
      sstep(96000,117000,a)*sstep(143000,130000,a)*sstep(890000,912000,y)*sstep(947000,935000,y):0;
    ct=0.07+(ct-0.07)*(0.62+0.18*wide-0.23*neck*sstep(-3000,10000,a-y+812000))+mn(ct,1.4)*0.24*fine;
    if(k<0.035&&dep>=ct){
      mwSh=shp||null;mwCt=ct;mwDc=(dep-ct)*1000;mwN=1;mwTh=-1;ocNear=0;
      marrow(x,y,px,red);
      if(gLab==='Fatty marrow'||gLab==='Haematopoietic marrow')gLab=porousName+'expanded marrow space';
      return
    }
  }
  boneSection(x,y,px,dep,ct,red,k,shp,tr===1);
  if(gLab==='Trabecular bone')gLab=dense?marbleName+'thick trabecula':porousName+'thin trabecula';
  else if(gLab==='Cortical bone')gLab=dense?marbleName+'cortex':porousName+'thin cortex';
  else if(gLab==='Haematopoietic marrow'||gLab==='Fatty marrow')gLab=dense?marbleName+'residual marrow':porousName+'expanded marrow space';
  else if(gLab==='Osteoclast')gLab=(dense?marbleName:porousName)+'osteoclast'
}

// Incompletely remodelled spongiosa in the long bones. Only some of
// the thick plates contain remnants. Taper through the metaphyses.
function marbleCartilage(x,y,px,k){
  if(gPl||gOrg!=='Femur'&&gOrg!=='Tibia'&&gOrg!=='Humerus'&&gOrg!=='Femoral neck'&&gOrg!=='Greater trochanter'&&gOrg!=='Lesser trochanter'&&gOrg!=='Femoral head'&&gOrg!=='Humeral head')return false;
  const site=sstep(1.5,2.4,k)*sstep(0.45,0.81,vnoise(x/907,y/875,13910)+0.26*speck(x/153,y/218));
  if(!site)return false;
  const core=0.029*site*(1+0.43*speck(x/96,y/69)+0.25*speck(x/24,y/35)),
    edge=core-abs(trabA(x,y)+0.025*speck(x/117,y/124)+0.006*speck(x/17,y/15));
  if(edge<=0)return false;
  const w=det(px,1,6),grain=speck(x/23,y/26),t=det(px,16,135),
    rim=sstep(0.004,0,edge),f=sstep(0,0.002,edge);
  let gap=0;
  if(w){
    voro(x,y,20,0.93,13911);
    const angle=PI*h2(vI,vJ,13914),c=cos(angle),s=sin(angle);
    if(h2(vI,vJ,13912)<0.38)gap=w*aa(3.2+3.45*h2(vI,vJ,13913)-hyp(0.88*(c*vDx+s*vDy),1.19*(s*vDx-c*vDy))+0.67*speck(x/2.4,y/2.8),px)*sstep(0,0.008,edge)
  }
  oH+=mix(0.112,0.42+t*(0.12*grain+0.38*rim),f)*(1-0.76*gap);
  oE+=mix(1.08,0.62-t*(0.31-0.14*rim),f)*(1-0.69*gap);
  gLab=marbleName+'calcified cartilage';
  return true
}

// An osteoclast-rich adult phenotype. Broad multinucleated cells lie
// against the matrix without a deep resorption bay or a ruffled border.
function marbleClast(x,y,px,shp,ct,dep,red,cx,cy,v,a0){
  if(abs(v)<a0||abs(v)>a0+0.041)return false;
  const d=trabD(cx,cy,a0,abs(v));
  if(d<7||d>14)return false;
  if(shp?-sdf(shp,cx/1000,cy/1000)-ct<0.04:dep-ct<0.04)return false;
  if(red!==mwRed)mwSet(red);
  if(fatRoom(cx,cy)<16)return false;
  ocNear=2;ocX=cx;ocY=cy;ocNX=v>0?tbX:-tbX;ocNY=v>0?tbY:-tbY;
  const dx=x-cx,dy=y-cy,u=dx*ocNY-dy*ocNX,b=dx*ocNX+dy*ocNY,
    edge=14*(1-hyp(u/22,b/14))+1.4*speck(x/11,y/10)+0.68*speck(x/3,y/4);
  if(edge<0)return false;
  const w=det(px,1.5,5);
  let hn=0;
  if(w){
    voro(x,y,7.3,0.63,13915);
    const U=u-vDx*ocNY+vDy*ocNX,B=b-vDx*ocNX-vDy*ocNY;
    if(hyp(U/18,(B-1)/9.9)<1&&h2(vI,vJ,13916)<0.89){
      const r=mn(2.9+0.48*h2(vI,vJ,13917),cellInr(vI,vJ,7.3,0.63,13915)-0.12);
      hn=nucl(vDx,vDy,r,r*0.94,1,0,px,1.9,0.42)
    }
  }
  oE+=0.72+w*(0.13*speck(x/1.84,y/1.74)+0.14*speck(x/5,y/4));
  oH+=0.095+mix(0.26,hn,w);
  gLab='Osteoclast';return true
}
