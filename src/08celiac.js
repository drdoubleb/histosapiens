// Active celiac disease of the duodenum. The villi are lost over three stretches, least at their ends and most in the middle, and the crypts grow longer. The
// crypts are those of the normal mucosa and open where they did. The lining of the ampulla is spared.
const CEL='Celiac disease · ';
// How far a place lies inside a stretch (um along the lining, negative outside it), and how severe the disease is there. (gutPrep keeps the crypts at the ends open.)
function celPast(t){const c=t/62;return 62*(c<3000?mn(c-522,2412-c):c<5100?mn(c-4320,4923-c):mn(c-5283,6120-c))}
function celReach(t){return celPast(t)>0?celSlow(t,0):0}
// How much higher the surface stands above the muscularis mucosae, since the crypts have grown longer.
function celRise(t){return celPast(t)>0?celSlow(t,1):0}
// Both change slowly. They are worked out at every half crypt (31 um), kept for the last 128 of these, and read between.
const celK=new Int32Array(128).fill(-1),celV=new Float64Array(512);
function celSlow(t,i){
  const n=floor(t/31),k=(n&127)*4+i;
  if(celK[n&127]!==n){
    celK[n&127]=n;
    for(let j=0;j<2;j++){
      const s=(n+j)*31,d=celPast(s),r=d<=0?0:sstep(-900,12200,d)*sstep(0,900,d)*(0.71+0.29*vnoise(s/1488,0,8529)),q=(n&127)*4+2*j;
      celV[q]=r;celV[q+1]=r*(178+30*vnoise(s/330,0,8530))}}
  return celV[k]+(t/31-n)*(celV[k+2]-celV[k])
}
// Neighbouring crypts bend together. They return to their old course at the base.
let cbT=0,cbG=0;
function celBend(t,g,px){
  cbT=t;cbG=g;
  const r=g<223&&px<12?celReach(t):0;if(!r)return;
  const n=sstep(223,116,g)*sstep(0.1,0.6,r)*det(px,6,12);   // (from further off it does not show)
  cbT+=n*(8.4*sin(g/72+t/168)+5.7*sin(t/65-g/39));cbG+=n*(7.4*sin(g/88+t/59)+4.6*sin(t/28)+4*sin(g/71-t/109))
}
// A dividing cell of the regenerating crypt rounds up near the lumen. Its plate stands across the row, so that both daughters stay in the lining. z: the depth
// of the middle of the cell that brick() has found.
function celMitosis(z,d,px,k){
  if(z<60||cyEnd-z<62||h2(bkC,k,8541)>=0.024||!illMuch(k*62))return false;
  const c=h2(bkC,k,8544),w=det(px,1,4.8),h=mitosis(bkU*1.21,d-14.6,3.6,c,px,2,4-abs(bkU)*1.21);
  oH+=0.07+mix(0.24,h,w);oE+=0.49*mix(1,mitClear,w);
  gLab=mitNear&&w>0.5?'Crypt mitosis':'Crypt of Lieberkühn';
  return true
}
// The share of cells in a crypt that make way for a lymphocyte: many near its mouth, few further down. z: the depth of the middle of the cell.
function celIel(z,k){const r=celReach(k*62);return r?0.036+(0.12+0.3*r)*sstep(96,30,z):0.026}
function celLabel(t,px){
  const past=celPast(t);if(past<0)return;
  const cd3=stainMode==='cd3',w=det(px,1.4,5.2),n=gLab;
  if(px>=30){if(n==='Mucosa'){gLab=CEL+'blunted mucosa';if(cd3)oMarker=0.017}return}
  if(n==='Lumen'||n==='Muscularis mucosae')return;
  if(n==='Villus epithelium'||n==='Surface epithelium'){gLab=CEL+'surface enterocyte';if(cd3)oMarker+=0.045*(1-w)}
  else if(n==='Crypt of Lieberkühn')gLab=CEL+'hyperplastic crypt';
  else if(n==='Villus core'||n==='Lamina propria'){gLab=CEL+(n==='Villus core'?'blunted villus':'lamina propria');if(cd3)oMarker+=0.039*(1-w)}
  else gLab=CEL+(n==='Paneth cell'?n:n.charAt(0).toLowerCase()+n.slice(1))
}
// Keep the same membranous and cytoplasmic reaction in the case and control.
function gutCD3(d,r,px,w){
  oMarker=mx(oMarker,w*(1-0.85*nM)*surfaceDAB(r-d,px,0.65))
}
