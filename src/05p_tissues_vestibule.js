// ===== the nasal vestibule (sagittal slide) =====
// The front of the nasal cavity, inside the nostril, is lined by skin: a keratinised epidermis with stout hairs (the vibrissae), sebaceous glands and
// sweat glands. Further in the hairs and glands stop, the keratin thins away and the epithelium becomes non-keratinised squamous; that thins in
// turn, and gives way to the respiratory epithelium of the cavity. Nothing changes along a line: k is 1 on the skin and 0 on the squamous lining.
let vsSh=null;   // the outline of the lumen the vestibule is part of
function vestK(x,y){return sstep(-88.4,-90.2,x/1000+0.35*(vnoise(x/900,y/900,771)-0.5))}
function vestTm(x){return mix(2100,250,sstep(-90.5,-87,x/1000))}   // the depth of its mucosa, um: the skin's dermis in front, the cavity's lamina propria behind
function vestDep(X,Y){return sdf(vsSh,X,Y)*1000}
function vestLim(x,y){return vestTm(x)}
function vestSkin(x,y,px,gm,tm){skDp=vestDep;skLm=vestLim;skin(x,y,px,gm,x/1000,y/1000,0,vsSh,tm);skDp=skLm=null;gOrg='Nasal vestibule';
  if(gLab==='Hair shaft')gLab='Vibrissa';else if(gLab==='Hair follicle')gLab='Vibrissa follicle'}
function mucVest(t,gm,px,x,y,tm){
  if(gm<0){gLab='Lumen';return}
  const k0=vestK(x,y);
  if(k0>=1){vestSkin(x,y,px,gm,tm);return}
  // Between the skin and the squamous lining: one epithelium whose keratin thins away and whose base moves from the skin's line to the lining's
  // (for the last part of the way to the skin it has the skin's own measures, ridge for ridge, and is faded into it there).
  const X=x/1000,k=k0>=0.85?1:k0/0.85,sb=sarc(vsSh,X,y/1000)*1000,kr=15*k;
  const J=mix((330+60*sin(TAU*sb/260+3*vnoise(sb/700,1,391))*sstep(0.14,0.45,esoK))*esoK,62*(1+0.5*sin(TAU*sb/105+4*vnoise(sb/900,3,211))),k),g=gm-kr;   // (its ridges flatten as it thins)
  let e1=0,h1=0,r1=0,y1=0,l1='',q=0;
  if(k0>0.85&&gm<650){const e0=oE,h0=oH,r0=oR,y0=oY;q=(k0-0.85)/0.15;vestSkin(x,y,px,gm,tm);e1=oE;h1=oH;r1=oR;y1=oY;l1=gLab;oE=e0;oH=h0;oR=r0;oY=y0}
  if(px>24){ // from far off: bands, each by the share of the pixel it covers
    const A=bandC(gm,0,kr,px),B=bandC(gm,kr,kr+mix(330*esoK,62*1.3,k),px),r=mx(0,1-A-B),e0=oE,h0=oH;
    vestBed(x,y,px,mx(0,g-J),k,t,gm,tm);
    oE=e0+r*(oE-e0)+A*0.45+B*mix(0.416,0.62,k);oH=h0+r*(oH-h0)+B*mix(0.284,0.5,k);gLab=gm<kr+J?(k>0.5?'Epidermis':'Stratified squamous epithelium'):'Lamina propria'}
  else if(g<0){gLab='Stratum corneum';const tt=gm+2.2*sin(sb/7.5)+1.3*sin(sb/3.1+gm*0.8),l=abs(sin(tt*PI/3.7));oE+=mix(0.3,0.03+0.6*sstep(0.72,0.95,l),det(px,0.6,3))}
  else{sqJ=J;sqG=1-k;const ep=squamous(sb,g,px);sqJ=0;sqG=1;if(!ep)vestBed(x,y,px,g-J,k,t,gm,tm)}
  if(q>0){oE=mix(oE,e1,q);oH=mix(oH,h1,q);oR=mix(oR,r1,q);oY=mix(oY,y1,q);if(q>0.5)gLab=l1}
}
function vestBed(x,y,px,dd,k,t,gm,tm){ // what lies under that epithelium, dd um below it: the dermis on the skin's side, a looser and more cellular lamina propria on the lining's
  // (over the last 0.6 mm before the line where the respiratory lining begins, x = -86.5 mm: see vst in the sagittal world, it gives way to the
  // lamina propria under that lining, as mucResp draws it, so the two meet with no line through them)
  gLab=k>0.5?(dd<140?'Papillary dermis':'Reticular dermis'):'Lamina propria';
  const e0=oE,h0=oH,r0=oR,m=1-k,qq=m*sstep(380,120,dd),a=m*sstep(0.6,0,-86.5-x/1000);
  fibro(x,y,px,mix(mix(0.45,0.6,sstep(60,300,dd)),mix(0.46,0.74,sstep(50,260,dd)),k),219);
  if(qq>0){oE=e0+mix(oE-e0,0.3,qq);oH=h0+mix(oH-h0,0.02,qq);cellsN(x,y,px,9.6,0.42*qq,2.4,1.95,0.2,132)}
  if(a>0){const e1=oE,h1=oH,r1=oR;oE=e0;oH=h0;oR=r0;fibro(x,y,px,0.45,151);cellsBand(t,gm,px,16,0.3,2.3,1.9,0.2,152,54,tm,110);
    oE=mix(e1,oE,a);oH=mix(h1,oH,a);oR=mix(r1,oR,a);gLab='Lamina propria'}
}
