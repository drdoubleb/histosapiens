// Circumscribed foci of resorption in the diploë of the skull, a rib
// and the right ilium. The largest skull focus thins both tables.
// All distances are in µm. Ellipse axes follow the adjacent bone.
const mmDefects=[
  [2700,7650,2030,1860,1,0],
  [18200,7430,3200,2670,1,0],
  [31700,8660,2360,2110,0.98,0.199],
  [145780,514130,3550,5060,1,0],
  [-116000,867500,6800,4450,0.78,0.626],
  // Langerhans cell histiocytosis, left parietal bone (08histio_bone.js).
  // The centre lies near the outer table, which is therefore the wider hole.
  [23000,5400,7000,6400,0.998,0.06]
];
// Smooth irregularity at low power. The smaller scallops share the
// same arc coordinates as the osteoclasts on the eroded surface.
function mmBoneLevel(x,y,o){
  const dx=x-o[0],dy=y-o[1],u=(o[4]*dx+o[5]*dy)/o[2],v=(o[4]*dy-o[5]*dx)/o[3],r=mn(o[2],o[3]);
  let z=(1-hyp(u,v))*r;
  if(abs(z)<480)z+=203*(vnoise(x/1460,y/1390,4979)-0.53)+89*(vnoise(x/470,y/484,4970)-0.5)+40*(vnoise(x/127,y/131,4971)-0.5);
  return z
}
function mmLysis(x,y,px,dep,ct,shp){
  let n;
  if(gOrg==='Skull'&&y<11200&&x>200&&x<34800)n=x<9500?0:x<25000?1:2;
  else if(gOrg==='Rib'&&x>0&&abs(y-514130)<5400)n=3;
  else if(gOrg==='Ilium'&&x<0&&abs(y-867500)<7200)n=4;
  else return false;
  const o=mmDefects[n],d=mmBoneLevel(x,y,o);
  if(d< -150)return false;
  let room=1e9;
  // Keep the host's adipocytes whole where the lesion abuts marrow.
  if(d<=150&&dep>=ct&&trabN(x,y)>=0.07){
    voroB(x,y,78,0.9,36);
    if(mmBoneLevel(x-vDx,y-vDy,o)<0)return false;
  }else if(d<=150){
    // Share the same wall geometry with mmPlasmaField. It checks the
    // available space at the centre of each candidate plasma cell.
    mmRim.n=n;mmRim.shp=shp;mmRim.ct=ct;
    room=mmCutRoom(x,y,mmRim,px,d);
    if(room===-1e9)return true;
    if(room<=0)return false;
  }
  const h=oH;
  mmPlasmaField(x,y,px,room,false,mmRim);
  // Uneven basophilia in the sheets, still visible at scanning power.
  const t=0.26*(vnoise(x/469,y/363,4980)-0.5)+0.28*detL(px,42,212)*(vnoise(x/94,y/122,4981)-0.5);
  oH+=t*(oH-h);
  if(px>6)gLab='Myeloma · osteolytic lesion';
  return true
}
const mmRim={n:0,shp:null,ct:0};
function mmCutRoom(x,y,rim,px=0,d){
  const {n,shp,ct}=rim,o=mmDefects[n];
  if(d===undefined)d=mmBoneLevel(x,y,o);
  if(abs(d)>65)return d;
  const dx=x-o[0],dy=y-o[1],r=mn(o[2],o[3]),N=Math.round(TAU*r/64),
    a=atan2((o[4]*dy-o[5]*dx)/o[3],(o[4]*dx+o[5]*dy)/o[2]),
    t=N*(a/TAU+0.5),i=floor(t),f=h2(i,n,4972),
    arc=(t-i-0.5)*64,bay=mx(0,1-arc*arc/1024);
  const z=d+(5+7*f)*bay*bay;
  if(px<8&&f>0.55&&abs(arc)<30){
    // Accept a whole multinucleated cell only where its basal surface
    // rests on bone. Sample the wall at the centre of this scallop.
    const b=TAU*((i+0.5)/N-0.5),u=o[2]*cos(b),v=o[3]*sin(b),
      X=o[4]*u-o[5]*v,Y=o[4]*v+o[5]*u,
      k=1+mmBoneLevel(o[0]+X,o[1]+Y,o)/r,
      cx=o[0]+k*X,cy=o[1]+k*Y,l=shp?-sdf(shp,cx/1000,cy/1000):abs(sdf(S.cav,cx/1000,cy/1000)-4.3);
    if((shp?l<ct-0.09:l>1.59)||trabN(cx,cy)<0.016){
      const width=15.2+7.6*h2(i,n,4973),ht=9+3*h2(i,n,4974),
        edge=ht*(hyp(arc/width,(z-ht*0.82)/ht)-1);
      if(!px)return 0.87*mn(z,edge);
      if(edge<0&&z>0){
        // The brush border tracks the bottom of the resorption bay.
        const w=det(px,1.5,8);
        let H=0;
        for(let j=0;j<6;j++){
          if(h2(i,j,4978)<0.12)continue;
          const U=arc-width*((j%3)-1)*0.49+1.85*(h2(i,j,4976)-0.5),
            V=z-ht*(j<3?0.68:1.29)+1.45*(h2(i,j,4977)-0.5);
          H+=nucl(U,V,2.49+0.38*h2(i,j,4975),2.57,1,0,px,1.85,0.49)
        }
        oE+=0.73+w*(0.15*speck(x/1.1,y/1.1)+sstep(4,0,z)*(0.24+0.18*cos(arc*4.2)));
        oH+=mix(0.31,0.092+H,w);
        gLab=rim.tag||'Myeloma · osteoclast';
        return -1e9
      }
      return mn(z,edge)
    }
  }
  return px?z:0.87*z
}
