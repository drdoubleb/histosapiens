// Pigmented ocular fundus lesions of FAP in the projected eye.
// Three patches, ending between native cells. The enlarged RPE extends
// into the photoreceptor segments, with a second row in the thickest part.
function fapFundus(t,v,px){
  const c=t>0?22207.5:t< -18000?-18832.5:-17257.5,
    a=t>0?270:t< -18000?360:540,u=t-c,edge=a-abs(u);
  if(edge<=0)return false;
  const w=sstep(0,a*0.77,edge),layer=sstep(0.42,0.98,w),
    top=235-w*(13+3*sin(t/72))-16*layer,base=top+16*layer;
  if(v<top)return false;
  const second=v<base,k=det(px,0.7,4),h=second?v-top:v-base,
    s=t-c+11.25,cell=Math.round(s/22.5),b=h2(cell,floor(c),second?4022:4020),
    dark=0.51+0.65*sstep(0,90,edge)+0.16*b+0.26*sstep(9,2,h),
    fine=det(px,1.5,4),grain=k?(vnoise(t/1.45,v/1.67,4021)-0.5)*k:0;
  gLab='Pigmented fundus lesion · '+(second?'RPE hyperplasia':'enlarged pigment epithelium');
  oE+=0.43;oY+=1.08;oK+=dark+1.31*grain-0.3*k*sstep(10,11.25,abs(s-22.5*cell));
  // Test the cell center so the taper cannot bisect the last nucleus.
  if(!second||abs(22.5*cell-11.25)<0.435*a){
    const y=second?h-7:v-243,sx=s-22.5*cell+(b-0.5)*9,d=hyp(sx,1.25*y);
    oK*=1-0.86*sstep(7.2,3.9,d)*fine;
    oY*=1-0.8*sstep(6,4,d)*fine;
    // Match the transmitted light of the pigment, cell borders and
    // perinuclear clearing when a pixel spans several granules.
    oK-=0.25*(1-fine)+0.031*(1-k);oY-=0.23*(1-fine);
    oH+=fine?mix(0.17,nucl(sx,y,4.6,3.6,1,0,px,1.93,0.22),fine):0.17
  }
  return true
}
