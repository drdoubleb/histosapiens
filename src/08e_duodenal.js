// Two intestinal-type adenomas on the lateral wall of D2. Count entire
// rows of villi from the native lining. The valleys between the broader
// dysplastic fronds continue down into open tubular glands.
const DUOA='Duodenal adenoma · ';
function duoTubules(x,y,px,g,t,along){
  const upper=t<103500,c=upper?100440:106950,u=t-c,
    a=upper?930:1860,edge=a-abs(u);
  if(edge<0||g>=262)return false;
  // End each shoulder inside the lumen of an existing crypt. Its native
  // half keeps the adjoining villus and all its cells in place.
  // Gradually leave the fold's converging normals. Continuing to project
  // along them at this height would pinch the tips in the valley.
  t=mix(t,along,sstep(0,a*0.76,edge));
  const q=t-c,rim=sstep(0,264,edge),rise=sstep(0,a*0.77,edge)*
    (upper?544+36*sin(q/125):1020+48*sin(q/214)+23*cos(q/116)),
    d=g+rise;
  if(d< -610){gLab='Lumen';return true}
  const k=detL(px,9,44),cover=sstep(-515,-53,d);
  if(k){
    const s=t+rim*(12*sin(g/88+t/220)+14*(vnoise(t/195,g/137,4011)-0.5)+8*sin(g/61-t/193)),
      i=floor(s/186),j=Math.round(s/93),z=h2(i,0,4012),w=h2(j,0,4013),
      v=s-(i+0.5)*186,h=(upper?176+195*z:326+235*z),
      open=!(j&1),border=edge<46,shift=border?(h2(j*1.5,1,135)-0.5)*7:0,
      b=s-93*j-shift,lo=open?-30:66+58*w,end=border?225.8:rise+164+36*w,
      width=border?4.2:8.1+3.7*w,dist=hyp(b,d<lo?d-lo:mx(0,d-end))-width,
      r=73+5.2*sin(g/53+i),cap=r-h,tip=r-hyp(v,mn(0,d-cap)),
      gland=open?d>=lo:d>lo-43,
      dl=open?(gland?dist:mix(tip,abs(b)-width,sstep(-105,lo,d))):mn(sMax(d,tip,10),dist);
    if(dl<0)gLab=d<0?'Lumen':DUOA+'gland lumen';
    else if(dl<26){
      gLab=DUOA+(gland?'dysplastic tubule':'dysplastic frond');
      let arc=gland?cryptQ(d,b,j,end,lo):d>cap?(v>0?1:-1)*(d-cap+PI*29):atan2(v,cap-d)*58;
      if(open&&abs(d-lo)<40){
        const at=gland?cryptQ(lo,b,j,end,lo):(v>0?1:-1)*(lo-cap+PI*29);
        arc+=(4.93*Math.round(at/4.93)-at)*sstep(40,0,abs(d-lo))
      }
      adenomaCells(arc,dl,px,gland?j:i)
    }else{
      gLab=DUOA+'lamina propria';
      voro(s,g,10.3,0.69,4014);
      const fit=mn(dl-26-vF,262-g+vDy),n=fit>2.65&&h2(vI,vJ,4015)<0.68?
        nucl(vDx,vDy,2.56,2.16,1,0,px,2.04,0.23):0;
      oE+=0.33+0.12*secDetail*speck(x*0.16,y*0.3);oH+=0.023+mix(0.078,n,det(px,1,5))
    }
  }
  if(k<1){
    if(k<0.5)gLab=cover?DUOA+'low-grade dysplasia':'Lumen';
    oH=mix(0.24*cover,oH,k);oE=mix(0.263*cover,oE,k);oY=mix(0.03*cover,oY,k)
  }
  return true
}
