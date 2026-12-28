// Two areas of anogenital lichen sclerosus in the female sagittal
// section. Follow the external skin, leaving the vaginal lining alone.
// s is the native arc length along the skin, in micrometres.
const LS_PREFIX='Lichen sclerosus · ';
function lsExtent(s){
  return mx(sstep(9600,6790,abs(s-1061300)),sstep(3990,2360,abs(s-1120950)))
}
// Compact orthokeratosis. Long anucleate plates lie parallel to the
// surface with fine eosinophilic edges and occasional intervening clefts.
function lsKeratin(s,dep,px,k){
  if(k<1)cornified(s,dep,0,px);
  const w=det(px,0.58,4.5);
  let e=0.79;
  if(w){
    const z=dep+1.3*speck(s/87,dep/33)+0.45*speck(s/24,dep/11),
      i=floor(z/3.45),t=z-i*3.45,
      pitch=42+19*h2(i,0,9230),q=s/pitch+h2(i,0,9231),cell=floor(q),
      flake=h2(i,cell,9232),open=skinNoise(s/42,i,9233),
      bevel=sstep(0,0.16,mn(q-cell,cell+1-q)),
      cleft=sstep(0.53,0.94,open)*sstep(1.2,0,t),
      edge=line(t-2.92,0.29,px);
    e+=w*(0.19*(flake-0.5)*bevel+0.11*speck(s/39,z/6)+0.18*edge-0.65*cleft-0.09*sstep(0.64,0,t))
  }
  oE=mix(oE,e,k)
}
function lsBasal(x,y,px,s,r,k){
  const injury=k*sstep(0.18,0.75,skinNoise(s/152,1,9202));
  if(!injury||px>=24||!interfaceCell(x,y,px,r,injury))return false;
  if(gLab!=='Stratum basale')gLab=LS_PREFIX+(gLab==='Basal vacuolar change'?'basal vacuolar change':'apoptotic keratinocyte');
  return true
}
// A compact pale zone separates the junction from the lymphocytic band.
// At the edge of a plaque the sclerosis is less developed and lymphocytes
// lie closer to the basal cells. Both boundaries undulate independently.
function lsFront(s,k){
  return 95+k*(161+94*skinNoise(s/631,1,9203)+52*skinNoise(s/206,3,9204)+17*skinNoise(s/63,2,9205))
}
function lsDermis(x,y,px,s,dep,j,k){
  const d=dep-j,front=lsFront(s,k),v=dep-front,
    z=k*sstep(232,128,v),w=det(px,1.3,6);
  if(!z)return false;
  // Leave some flattened fibrocytes in the homogenized collagen. Small
  // variations in eosin and short clefts follow the surface of the skin.
  const hyaline=sstep(22,-36,v)*k,edema=sstep(52,0,d),
    amt=mix(0.46,0.74,sstep(50,260,d)),h0=oH,e0=oE;
  fibro(x,y,px,amt*(1-0.047*sstep(4,22,px)),219);
  const normalE=oE,normalH=oH;
  if(hyaline){
    const f=dep+7*speck(s/126,dep/66)+2*speck(s/47,dep/17),
      l=vnoise(s/104,f/18,9206),q=det(px,3,15);
    let e=0.42+0.12*(l-0.5)-0.20*edema,
      h=0.003;
    if(q)e+=q*(0.028*speck(s/36,f/2.4)-0.124*sstep(0.14,0.02,vnoise(s/70,f/3,9207)));
    if(w&&d>1){
      voro(s,dep,59,0.85,9208);
      if(vF<8&&h2(vI,vJ,9209)<0.38&&d-vDy+vDx*skSlope>4){
        const a=0.15*(h2(vI,vJ,9210)-0.5);
        h+=w*nucl(vDx,vDy,6.4,1.14,cos(a),sin(a),px,1.64,0.2)
      }
    }
    oE=mix(oE,e0+e,hyaline);oH=mix(oH,h0+h,hyaline)
  }
  // Thin-walled vessels in two planes: ectatic capillaries high in the
  // pale zone and cuffed venules along its deep border.
  const superficial=dep<243,step=superficial?271:338,i=Math.round(s/step),
    along=(i+0.30*(h2(i,0,9211)-0.5))*step,
    extent=lsExtent(along),level=superficial?182+36*h2(i,0,9212):mx(334,lsFront(along,extent)+25+34*h2(i,1,9212)),
    u=(s-along)*0.75,b=dep-level,r=hyp(u,b),a=8+9*h2(i,superficial,9213),
    vessel=h2(i,superficial,9214)<(superficial?0.48:0.69)&&(!superficial||extent>0.72&&lsFront(along,extent)-level>96);
  if(vessel&&r<a){
    const wall=aa(r-a+2.1,px),n=wallRow(atan2(b,u),a-1.22,5,r-a+1.22,0.15,4,0.98,px,1.88,0.25,i+31*superficial,0.95);
    oE=mix(normalE,e0+mix(0.177,0.042+0.44*wall,w),k);
    oH=mix(normalH,h0+mix(0.082,0.07*wall+n,w),k);
    oR+=k*mix(0.27,(1-wall)*rbcM(s,dep,px,9215,0.76),w);
    gLab=LS_PREFIX+(superficial?'dilated capillary':'dermal venule');return true
  }
  // Sample density at each cell centre so entire nuclei appear together.
  let ds=0,dz=0;
  if(w){voro(s,dep,7.48,0.67,9216);ds=vDx;dz=vDy}
  const p=s-ds,g=dep-dz,rel=w?g-lsFront(p,lsExtent(p)):v,room=d-dz+ds*skSlope,
    cv=hyp(u-ds*0.75,b-dz)-a,
    width=41+72*skinNoise(p/252,0,9217),flare=0.42+0.58*skinNoise(p/485,0,9218),
    band=sstep(-36,12,rel)*sstep(width+44,width-9,rel)*flare,
    cuff=vessel&&!superficial?sstep(69,21,cv)*0.81:0,
    shallow=0.57*(1-k)*sstep(80,6,room),
    count=mx(shallow,mx(cuff,band))*(0.58+0.46*vnoise(p/51,g/35,9219));
  let n=0;
  if(w&&vF<4.5&&h2(vI,vJ,9220)<count&&room>3.5*hyp(1,skSlope)&&(!vessel||cv>3.4)){
    const radius=mn(cellInr(vI,vJ,7.48,0.67,9216),2.52+0.63*h2(vI,vJ,9221));
    n=nucl(ds,dz,radius,0.94*radius,1,0,px,2.47,0.11);
    if(n)oE-=z*0.14*sstep(0,1,n)
  }
  // Fade out spindle nuclei within the dense round-cell infiltrate.
  oH=mix(oH,h0,z*w*sstep(0.05,0.38,count));
  oH+=z*mix(0.43*count,n,w);
  oE-=z*0.17*count;
  gLab=z<0.08?(d<140?'Papillary dermis':'Reticular dermis'):
    LS_PREFIX+(n>0.6?'lymphocyte':cuff>0.38?'perivascular lymphocytes':count>0.13?'lymphocytic band':
    hyaline>0.44?(d<32?'subepithelial edema':'homogenized collagen'):'superficial dermis');
  return true
}
