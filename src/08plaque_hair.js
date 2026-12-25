// The epidermis turns down into each follicle. Use the native oblique
// section of its shaft and canal. On these raised skin surfaces the
// upper follicular epithelium and the rete share one basal contour.
// Below the ostium retain the original duct, gland, sheaths and bulb.
let plaqueLoad=0;
function plaqueFollicle(x,y,px,a,rho,dep,j,L,rs,fd,k){
  const neck=mn(338,fuP*L-51),w=plaqueLoad*sstep(neck,neck-119,a);
  if(!w||abs(rho)>172)return follicleU(x,y,px,a,rho,dep,j,L,rs,false,fd);
  const r0=hyp(rho,fuZ),axis=rho+w*(11*sin(a/69+k)+3*sin(a/34+k)),
    // The cut can leave the shaft before it leaves the canal.
    off=fuZ+w*mx(0,rs*1.31-fuZ)*sstep(85,0,dep)*(0.54+0.56*h2(k,3,15911)),
    r=hyp(axis,off),inner=rs+hkv(HKI),
    gap=r-inner+w*(6*sstep(240,80,dep)-10*sstep(86,0,dep)),
    thick=hkv(HKT)+w*(27+15*h2(k,4,15911)+13*sstep(150,45,dep)),
    cuff=thick-gap,turn=gap-5-w*(5+12*sstep(150,62,dep));
  if(cuff< -45)return 0;
  if(r<rs){hairShaft(px,a+L,axis,r,rs,false,dep);return 1}
  if(gap<0){
    // Flakes of loose keratin in the narrowing infundibular space.
    gLab='Follicular canal';
    oE=mix(0.08*sstep(0.6,0.9,vnoise(x/5,y/9,234)),0.195,w);
    if(px<6)oE+=det(px,1,6)*w*(0.16*speck(a/19,r/2)+0.17*line(gap+2+sin(a/16),0.91,px));
    return 1
  }
  // Fade back into the native basal row before the sebaceous opening.
  const f=sstep(0,0.76,w);
  if(turn<0){
    gLab='Infundibulum';
    const d=turn+1.2*sin(a/8)+2*speck(a/29,turn/10),n=line(d-6*Math.round(d/6),1,px);
    oE=0.42+det(px,1,5)*(0.18*speck(a/17,d/2)-0.17*n);
    oH=0.058;return 1
  }
  if(!skHk(x,y,px,dep,cuff-63*(1-f),turn))return 0;
  if(f<1&&r0<inner+hkv(HKT)+10){
    const H=oH,E=oE,R=oR,lab=gLab;
    oH=oE=oR=0;
    const native=follicleU(x,y,px,a,rho,dep,j,L,rs,false,fd);
    if(native!==1){oH=H;oE=E;oR=R;gLab=lab;return 1}
    oH=mix(oH,H,f);oE=mix(oE,E,f);oR*=f;
    if(f>0.5)gLab=lab
  }
  return 1
}
