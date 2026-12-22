// One cut through a flat macule of the left shoulder. Use the ordinary
// epidermis, including its rete ridges, adnexal openings and melanocytes.
// skPg controls pigment in keratinocytes independently of cell number.
function addCafeAuLait(){
  NEW(add('Skin',mkShape([96,288,115,288,115,295,96,295],1,0.5),0,cafeAuLait,{path:'cafe-au-lait',open:true}))
}
function cafeAuLait(x,y,px){
  if(gDb< -0.4)return false;
  const w=sstep(9,8.55,abs(x/1000-105.5));
  if(!w)return false;
  skPg=1+w*(3.6+0.55*vnoise(x/135,y/135,8921));
  bodyWall(x,y,px,gDb);skPg=1;
  if(w>0.3&&(gLab==='Stratum basale'||gLab==='Epidermis'))gLab='Café-au-lait macule · basal hyperpigmentation'
}

// Three small melanocytic hamartomas on the anterior surface of the
// iris. Depth is measured from the actual scalloped stromal border.
function lischNodule(x,y,px,ly,ga){
  const upper=ly< -4.1,u=1000*(ly+(upper?4.8:ly<0?3.45:-3.98)),
    a=upper?119:ly<0?205:163,b=upper?94:ly<0?168:136;
  if(abs(u)>a||ga>23||ga< -b)return false;
  const room=mn(b*(1-hyp(u/a,ga/b)),23-ga);
  if(room<0)return false;
  gOrg='Eye · iris';gLab='Lisch nodule · melanocytic hamartoma';
  const f=det(px,0.9,6),p=vnoise(x/50,y/50,8923),dense=sstep(0.22,0.73,p);
  let pigment=0.325+0.36*dense,h=0.23;
  if(f){
    voro(x,y,11.7,0.77,8924);
    const t=4*p+1.7*(h2(vI,vJ,8925)-0.5),c=cos(t),s=sin(t),
      r=hyp((vDx*c+vDy*s)/8,(vDy*c-vDx*s)/4.5);
    h=0;
    if(room+vDx*ga/b+vDy*u/a>5&&h2(vI,vJ,8926)<0.9)
      h=nucl(vDx,vDy,3.9,2.42,c,s,px,1.69,0.46);
    const grain=px<1?det(px,0.28,1)*speck(x*1.7,y*1.7):0;
    const brown=(0.3+1.8*h2(vI,vJ,8927))*(0.63+0.69*dense)*sstep(1.36,0.66,r)*(1-0.8*(h?nM:0));
    pigment=mix(pigment,0.115+brown*mx(0,1+grain*2.05-0.14*(1-det(px,0.35,1.3))),f)
  }
  oH+=0.095+mix(0.234,h,f);oE+=0.395+0.07*(p-0.5);oY+=pigment;oK+=pigment*0.26;
  return true
}
