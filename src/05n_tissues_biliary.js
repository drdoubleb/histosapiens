// ===== the bile ducts and the pancreatic duct =====
// The large ducts are lined by one row of tall columnar cells, pale, with their nuclei at the base, on a thin lamina propria. Their wall is dense
// collagen with bundles of smooth muscle running in it, few in the hepatic ducts and more towards the duodenum, and small lobules of peribiliary
// glands; outside it, loose adventitia. There is no submucosa and no continuous muscle coat. Where the common bile duct and the pancreatic duct pass
// through the wall of the duodenum, the sphincter of Oddi gathers round them.
// Bile left in the lumen after processing: here and there a pale clump of yellow-brown precipitate, clear of the lining. The clumps are a smooth
// field above a level; each pixel takes the share of it that it covers (the edge softened by as far as the field changes across one pixel), so
// the lumen comes to the same tint from any distance. Their finer ripple and granularity fade to their mean as they become too small to draw.
// The field is made of B-spline noise (bsN), not vnoise: vnoise is flat across each line of its lattice, so a level cut from it turns square
// there, and the clumps would look blocky wherever the lattice is a few pixels wide. Scaled (1.54) to cover as much of the lumen as before.
let bnX=0,bnY=0;   // the slope of the field, per um, left by bsN
const BSQ=new Float64Array(64),BSK=new Float64Array(12).fill(NaN);   // (the 16 lattice values each octave used last, and where: neighbouring pixels share them)
function bsN(x,y,s,w){ // cubic B-spline through hashed lattice values (0 to 1); adds w times its slope to bnX, bnY
  const ix=floor(x),iy=floor(y),t=x-ix,u=y-iy,t2=t*t,u2=u*u,t1=1-t,u1=1-u,c=(s&3)*3,o=(s&3)*16,Q=BSQ;
  if(BSK[c]!==ix||BSK[c+1]!==iy||BSK[c+2]!==s){BSK[c]=ix;BSK[c+1]=iy;BSK[c+2]=s;for(let k=0;k<16;k++)Q[o+k]=h2(ix+(k&3)-1,iy+(k>>2)-1,s)}
  const a0=t1*t1*t1/6,a1=0.5*t2*t-t2+2/3,a2=-0.5*t2*t+0.5*(t2+t)+1/6,a3=t2*t/6,d0=-0.5*t1*t1,d1=1.5*t2-2*t,d2=-1.5*t2+t+0.5,d3=0.5*t2;
  let b0=u1*u1*u1/6,b1=0.5*u2*u-u2+2/3,b2=-0.5*u2*u+0.5*(u2+u)+1/6,b3=u2*u/6,e0=-0.5*u1*u1,e1=1.5*u2-2*u,e2=-1.5*u2+u+0.5,e3=0.5*u2,v=0,gx=0,gy=0;
  for(let j=0;j<4;j++){const p=o+j*4,q0=Q[p],q1=Q[p+1],q2=Q[p+2],q3=Q[p+3],r=a0*q0+a1*q1+a2*q2+a3*q3,rd=d0*q0+d1*q1+d2*q2+d3*q3;
    v+=b0*r;gx+=b0*rd;gy+=e0*r;b0=b1;b1=b2;b2=b3;e0=e1;e1=e2;e2=e3}   // (row j's weights move up into b0, e0)
  bnX+=w*gx;bnY+=w*gy;return v}
function bileLum(x,y,px,g){
  if(g>-50)return;
  // The field, octave by octave; after each, if the rest could not lift it to the level (each octave lies within ±0.5 of its mean, and its slope
  // within 1 a cell: so k is at most km), there is no bile here and the finer octaves are not worked out.
  const f=det(px,20,70),km=0.71*px*(0.0022+0.0034*f)+0.01;bnX=0;bnY=0;
  const A=bsN(x/1400,y/1400,786,0.77/1400);if(0.5+1.54*(0.5*(A-0.5)+0.175+0.075*f)<0.67-km)return;
  const B=bsN(x/330,y/330,783,0.539/330);if(0.5+1.54*(0.5*(A-0.5)+0.35*(B-0.5)+0.075*f)<0.67-km)return;
  // Bile keeps clear of the wall: towards it the level the field must reach rises, so a clump ends there along an edge of its own, as it does
  // everywhere else. (Fading the clump out by its distance from the wall would end it along a soft line parallel to the wall.)
  const wl=sstep(-420,-50,g),th=0.67+0.5*wl,n=0.5+1.54*(0.5*(A-0.5)+0.35*(B-0.5)+0.15*f*(bsN(x/70,y/70,784,0.231*f/70)-0.5)),k=mx(0.01,0.5*px*(hyp(bnX,bnY)+(wl>0&&wl<1?0.002:0)));   // (k: half the change of the field, and of its level, across one pixel)
  if(n<th-k)return;
  const a=sstep(th-k,th+k,n)*(1+0.5*(vnoise(x/9,y/9,785)-0.5)*det(px,1,6));
  oY+=0.26*a;oE+=0.05*a;oH+=0.03*a;if(a>0.5)gLab='Bile';
}
function mucBile(t,gm,px,x,y,tm){
  if(gm<0){gLab='Lumen';return}   // (bile lies out in the lumen, clear of the tips of the folds, not between them: see `lum` in the tube)
  if(gm<24){gLab='Columnar epithelium';colEpi(t,gm,24,px,5.4,0,11,0.5);if(gm<1.3)oE+=0.22*det(px,0.6,2.5);return}
  gLab='Lamina propria';lamina(x,y,px);
}
// The wall: collagen with smooth muscle in it where the field n runs above a level set by k, the share of the wall that is muscle. Peribiliary glands,
// each acinus drawn whole or not at all, wherever their lobule field is high enough and the acinus's own centre lies inside this layer.
function ductWall(x,y,px,gg,tmp,o,t0,k,gth){
  if(gth<1&&px<40){
    if(px>=12){if(glandF(x,y)>=gth&&gg>60&&gg<tmp-60){gLab='Peribiliary glands';oE+=0.445;oH+=0.165;return}}   // (from far off: a cluster and the dense wall between its acini, measured)
    else if(glandCell(x,y,gth,px)){const gs=sdf(o.sh,gaX/1000,gaY/1000)*1000-t0;if(gs>45&&gs<tmp-45){glandDraw(x,y,px);gLab='Peribiliary gland';return}}}
  const n=0.7*vnoise(x/150,y/150,781)+0.3*vnoise(x/48,y/48,782),t=0.5+(n-1+k)*5;
  gLab=t>0.5?'Smooth muscle':'Dense connective tissue';
  fibMus(x,y,px,t,0.62);
}

// The sphincter of Oddi. Towards the mouth each bundle tapers off in the
// connective tissue shared with the core of the papilla. 'room' is the
// distance to the midline between the two lumens, measured conservatively.
function oddi(x,y,px,g,t,o,duo){
  const X=x/1000,Y=y/1000,room=500*(sdf(duo,X,Y)-sdf(o.sh,X,Y));
  const u=0.7*(x-y),v=0.7*(x+y);
  bnX=bnY=0;
  const h=bsN(u/290,v/95,1480,0)-0.5;
  const w=bsN(u/180,(v+72*h)/160,1481,0)-0.54;
  const edge=mn(room-60,mn(g-28,t-g-36))+126*h;
  // Collagen separates longitudinal and transversely cut fascicles.
  // At low power the narrow septa fade to their share of the coat.
  const k=sstep(-12-mn(40,px),12+mn(40,px),edge)*mix(0.84,sstep(0.012,0.038,abs(w)),det(px,12,75));
  gLab=k>0.5?'Sphincter of Oddi':'Interstitial connective tissue';
  if(k<1)fibro(x,y,px,0.4,161);
  if(k>0){
    const E=oE,H=oH;oE=oH=0;
    // Match the transmitted light through the resolved transverse bundles.
    if(w>0){smusX(x,y,px);const f=1-det(px,1.5,5);oH-=0.03*f;oE-=0.056*f}
    else smusF(x,y,px,0);
    oE=mix(E,oE,k);oH=mix(H,oH,k)}
}

// The same columnar duct in longitudinal section and cut across at the
// neck. Pancreatic juice leaves a clear lumen.
function pancreaticDuct(sh,lum){
  return NEW(tubeOrg('Pancreatic duct',sh,'gi',{muc:mucBile,lum,tm:90,tsm:0,tmp:300,tad:150,
    cut:25,mH:0.145,mE:0.337,sero:false,axial:true,seed:954,
    wf:(x,y,px,g,t,o,t0)=>ductWall(x,y,px,g,t,o,t0,0.03,1)}))
}
