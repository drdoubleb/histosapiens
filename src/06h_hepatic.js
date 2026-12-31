// Selected ducts cut along their axes. From the right anterior and
// posterior sectors and the medial and lateral parts of the left lobe,
// follow progressively smaller tributaries into the lobular portal tracts.
// The last coordinate of each fine branch lies at a meeting of lobules.
function hepaticPaths(right){
  const {paths,branch}=branchList(),seg='Segmental bile duct',fine='Intrahepatic bile duct';
  if(right){
    branch('Right hepatic duct',-39,625.5,1.72, -44,621,1.45, -49,618.4,1.36, -57,618,1.25, -66,616.4,1.22);
    branch('Right anterior sectoral duct',-65,616.7,0.96, -69,613,0.92, -71,606.5,0.75, -69,599,0.56, -64,593,0.31, -60.04,587.62,0.047);
    branch(seg,-71,606.5,0.54, -63,603,0.48, -56,602.8,0.25, -49.2,603.59,0.042);
    branch(fine,-63,603,0.23, -59,599.5,0.16, -56.16,597.87,0.038);
    branch(fine,-69,599,0.35, -73,597.6,0.26, -77.35,598.06,0.043);
    branch('Right posterior sectoral duct',-65,616.6,1.02, -79,615,0.97, -89,616,0.78, -103,612,0.58, -114,613,0.29, -122.97,618.81,0.045);
    branch(seg,-89,616,0.6, -99,609,0.53, -107,599,0.42, -112,589,0.2, -117.28,581.93,0.043);
    branch(fine,-107,599,0.3, -117,595,0.21, -126.22,595.76,0.044);
    branch(seg,-79,615,0.7, -85,623,0.62, -97,632,0.55, -106,644,0.43, -114,655,0.28, -116,664,0.15, -119.37,671.34,0.041);
    branch(fine,-85,623,0.34, -80,628.5,0.25, -79.38,633.91,0.048);
    branch(fine,-97,632,0.31, -103,630.5,0.22, -109.23,627.78,0.045);
    branch(fine,-107.1,645.5,0.26, -113,643.1,0.18, -120.68,646.18,0.04);
    branch(fine,-105.2,642.8,0.27, -102.7,650,0.21, -102.28,656.73,0.04);
    branch(fine,-114,655,0.19, -118.58,661.3,0.12, -122.14,663.66,0.039);
    branch(fine,-116,664,0.105, -112.4,666.2,0.088, -109.44,669.25,0.032);
  }else{
    branch('Left hepatic duct',-26,623.5,1.45, -21,619,1.45, -18.5,613,1.27, -17,606.5,1.14, -13,600,0.94);
    branch('Left medial sectoral duct',-17,606.5,0.84, -20,601,0.7, -24.2,599.6,0.49, -28,601.3,0.25, -32.05,603.75,0.041);
    branch(seg,-20,601,0.51, -20,595.5,0.34, -21.08,589.91,0.049);
    branch('Left lateral sectoral duct',-14,601.4,0.81, -8,594.4,0.77, -2,591,0.54, 4,590.1,0.29, 10.15,591.19,0.046);
    branch(seg,-8,594.4,0.55, -6.8,587,0.46, -8.4,581.1,0.22, -12.57,578.61,0.04);
    branch(fine,-6.8,587,0.3, -1,585.6,0.22, 3.48,581.86,0.043);
    branch(fine,-2,591,0.29, 1.5,594.3,0.21, 8.07,598,0.042)}
  return paths}

const hepaticReach=0.29;   // mm, minimum search distance on either side of every edge
function hepaticTree(right,outlet){
  const paths=hepaticPaths(right),side=right?-1:1,z=right?577:640;
  // u increases towards the liver. Copy both banks of the existing
  // duct on the short overlap, then turn away before its old end cap.
  const along=(X,Y)=>(side*X-Y+z)*0.70710678;
  const {P,edges,length}=ductOutline(paths,0.44,0.011,(x,y,d)=>{
    const u=along(x,y);
    return u>=0.5?d:mx(-u-5,mix(sdf(outlet.sh,x,y),d,sstep(-2.6,0.5,u)))});
  // Match the count of cells on both banks, distributing the difference
  // over the whole tree. The return around the hidden cap is never drawn.
  const cuts=[];
  for(const a of edges){
    const t=(-3-along(a.x,a.y))/((side*a.dx-a.dy)*0.70710678);
    if(t>=0&&t<1)cuts.push([a.t+t*a.l,sarc(outlet.sh,a.x+t*a.dx,a.y+t*a.dy)])}
  if(cuts.length!==2)throw Error('Hepatic duct must cross the outlet on each bank');
  if(cuts[1][0]-cuts[0][0]<length/2)cuts.reverse();
  const [[s0,t0],[s1,t1]]=cuts,L=s1-s0+(s1<s0?length:0);
  // The count runs backwards on the old stroke. Change the cell
  // number between cells, never in the middle of a nucleus.
  const pitch=0.0054,skip=pitch*Math.round((t1-t0+L)/pitch),corr=t1-t0+L-skip;
  const seam=pitch*Math.round((t0-L/2)/pitch);
  for(const a of edges){
    const s=a.t-s0+(a.t+a.l<s0?length:0);
    a.t=s-t0-corr*s/L}
  const b=ductIndex(edges,0.26,2.8,r=>mx(hepaticReach,r*1.22+0.12));
  b.sh=mkShape(P,2,0.3);
  b.tips={};b.lastX=0;b.lastY=0;b.lastGap=1e9;
  for(const p of paths){
    const r=p.r[p.r.length-1];if(r>0.05)continue;
    const [x,y]=p.pts[p.pts.length-1],[u,v]=p.pts[p.pts.length-2],l=hyp(x-u,y-v),dx=(x-u)/l,dy=(y-v)/l;
    const X=x+(r+0.113)*dx,Y=y+(r+0.113)*dy;
    const tip={x:X-0.024*dy,y:Y+0.024*dx,u:X+0.055*dy,v:Y-0.055*dx};
    for(let j=floor((Y-b.y0-0.12)/b.step);j<=floor((Y-b.y0+0.12)/b.step);j++)
      for(let i=floor((X-b.x0-0.12)/b.step);i<=floor((X-b.x0+0.12)/b.step);i++)
        b.tips[i+j*b.cols]=tip}
  outlet.fn=(x,y,px,d,o)=>along(x/1000,y/1000)>=-3?false:tube(x,y,px,d,o);
  NEW(add(paths[0].name,b.sh,1.12,hepaticWall,{b,along,outlet,seam,skip}));
  return b}

// A long oblique edge can reach a bin across the lumen where the nearer
// bank is no longer indexed. Beyond the guaranteed search distance the
// whole outline gives the reliable sign (half a grid diagonal < 0.29 mm).
// Use the same test for the lumen and the connective tissue around it.
function hepaticDistance(b,X,Y,d){
  const f=ductDistance(b,X,Y);
  if(f< -hepaticReach&&(d===undefined?sdf(b.sh,X,Y):d)>0)return 9;
  return f}

// The two small vascular profiles at the end of a longitudinal cut
// lie across it, in the same portal connective tissue as the duct.
function hepaticGap(b,X,Y){
  if(b.lastX===X&&b.lastY===Y)return b.lastGap;
  return portalMargin(b,X,Y,hepaticDistance(b,X,Y))}
function portalMargin(b,X,Y,f){
  if(f>1.6)return 1e9;
  const gap=f*1000-55-1425*sstep(0.015,1.4,brR)-(hepWide?hepaticWiden(brR)*mix(1,0.25,sstep(0.1,1.2,brR)):0);
  if(brR>0.055)return gap;
  const t=b.tips[floor((Y-b.y0)/b.step)*b.cols+floor((X-b.x0)/b.step)];
  return t?sMin(gap,sMin(1000*hyp(X-t.x,Y-t.y)-82,1000*hyp(X-t.u,Y-t.v)-51,28),48):gap}

function portalPair(b,X,Y,x,y,px){
  const t=b.tips[floor((Y-b.y0)/b.step)*b.cols+floor((X-b.x0)/b.step)];
  if(!t)return false;
  const r=1000*hyp(X-t.x,Y-t.y),a=1000*hyp(X-t.u,Y-t.v);
  if(r>47&&a>21)return false;
  gOrg='Liver';
  const h=hi(Math.round(1000*t.x),Math.round(1000*t.y),66);
  if(r<=47){portalVenule(x-1000*t.x,y-1000*t.y,px,r,47,h);if(hepStain)hepVenous(r-47);return}
  gLab='Hepatic arteriole';
  if(hepStain)hepMuscle(a-5);
  if(a<11){lobularBlood(x-1000*t.u,y-1000*t.v,px,11,h+9,0.5);return}
  const th=atan2(Y-t.v,X-t.u);
  oE+=a<13.5?0.46:0.9;
  oH+=0.08+mix(0.2,px<5?wallRow(th,12.2,4,a-12.2,0.12,4,0.92,px,1.8,0.22,h,1)+wallRow(th,17,7,a-17,0.8,4.7,1.45,px,1.8,0.3,h+1,0.95):0,det(px,1.5,5))
}

// The tall epithelium lowers to a single cuboidal row in the smaller
// ducts. Smooth muscle and peribiliary glands disappear before the
// fibrous wall narrows to the connective tissue of a portal tract.
function hepaticWall(x,y,px,d,o){
  const X=x/1000,Y=y/1000,u=o.along(X,Y);
  if(u< -3)return false;
  const f=hepaticDistance(o.b,X,Y,d);
  // The hepatocytes just outside the duct need the same distance.
  // Reuse the result only at the identical point on this section.
  o.b.lastX=X;o.b.lastY=Y;o.b.lastGap=portalMargin(o.b,X,Y,f);
  if(f>0.81+0.001*hepaticWiden(brR,u))return false;
  const r=brR,k=sstep(0.06,1.4,r),tm=15+95*k,tmp=(16+414*k)*(1-0.45*hepWide*k);
  const g=(u< -2?mix(sdf(o.outlet.sh,X,Y),f,sstep(-3,-2,u))*1000:f*1000)-hepaticWiden(r,u);
  if(g>tm+tmp+9+251*k*(1-0.5*hepWide))return r<0.1?portalPair(o.b,X,Y,x,y,px):false;
  gOrg=r<0.051?'Interlobular bile duct':r<0.15?'Septal bile duct':r<0.35?'Intrahepatic bile duct':brName;
  if(g<0){gLab='Lumen';bileLum(x,y,px,g);return}
  const s=(-brS+(-brS<o.seam?o.skip:0))*1000;
  if(g<tm){
    if(px>=25){gLab='Mucosa';oH+=0.145;oE+=0.337;return}
    const h=10+14*sstep(0.07,0.52,r);
    if(g<h){
      gLab=h<14?'Cuboidal epithelium':'Columnar epithelium';
      colEpi(s,g,h,px,5.4,0,11,0.5);if(g<1.3)oE+=0.22*det(px,0.6,2.5);return}
    gLab='Lamina propria';lamina(x,y,px);return}
  if(g<tm+tmp){
    const v=sstep(-2.7,-1,u);
    ductWall(x,y,px,g-tm,tmp,o.outlet,tm,0.06*k,0.74+0.26*v);return}
  gLab='Adventitia';fibroL(s,g,px,0.45)}
