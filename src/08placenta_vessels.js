// Dilated maternal vessels beside the full-thickness defect. The long
// axes curve with the remaining muscle. Shorter profiles cut a second
// channel obliquely or cross a smaller, thick-walled artery.
// Centre along and across the wall, two radii, slope and bow (in um
// at one long radius), then 1 for an artery. Separate the two flanks.
const BED_VESSELS=[
  [[-7050,6690,1720,482,325,202],
   [-4950,7530,648,250,-99,114],
   [-9760,5730,1205,350,-402,106],
   [-8980,7390,471,299,-97,-36,1],
   [-7360,5360,576,304,158,55,1],
   [-9940,6960,327,229,75,42],
   [-7890,7490,220,162,70,4],
   [-11410,6260,205,193,16,-20,1],
   [-11675,5190,436,216,-157,74],
   [-6140,5850,221,202,-39,4]],
  [[7840,7040,1972,532,-292,-281],
   [5000,7440,661,313,-159,102],
   [10660,5555,1180,414,460,114],
   [8610,5520,449,333,-145,-29,1],
   [10590,7190,601,295,58,119],
   [6900,5860,314,224,137,-27],
   [9650,7430,255,184,-21,13,1],
   [12310,6200,268,197,-6,-24,1],
   [12820,5320,575,257,-185,71],
   [11690,6990,245,195,-104,-30]]
];

// Conservative clearance at the centre of an ordinary myometrial
// vessel. Leave its entire profile out if it might meet a larger one.
function bedVesselGap(s,z){
  const a=BED_VESSELS[s<0?0:1];
  let gap=1e5;
  for(let j=0;j<a.length;j++){
    const p=a[j],t=abs(s-p[0])-p[2];
    if(t>=gap)continue;
    const v=abs(z-p[1])-p[3]*1.36-abs(p[4])-abs(p[5]);
    gap=mn(gap,mx(t,v))
  }
  return gap
}

function bedVessel(x,y,px,s,z,o){
  const a=BED_VESSELS[s<0?0:1];
  for(let j=0;j<a.length;j++){
    const p=a[j],ds=s-p[0],w=p[2],R=p[3];
    if(abs(ds)>w)continue;
    const t=ds/w,h=z-p[1]-t*(p[4]+t*p[5]);
    if(abs(h)>1.36*R)continue;
    // Undulate the centre line and vary the calibre independently,
    // leaving both tips tangent to the returning wall.
    const artery=!!p[6],seed=1890+j,
      bend=(artery?0.10:0.29)*(vnoise(s/435,j,seed)-0.5),
      spread=1+(artery?0.08:0.28)*(vnoise(s/326,j,seed+21)-0.5)
        +0.066*(vnoise(s/151,z/156,seed+42)-0.5),
      u=t*R,v=(h-bend*R)/spread,r=hyp(u,v);
    if(r>=R)continue;
    // Measure wall thickness normal to the oval. Carry the nuclear
    // rows around a circle of the same perimeter. Two sine terms give
    // the arc coordinate the right scale at both ends of each axis,
    // keeping endothelial and muscle nuclei short along the long side.
    const wall=artery?0.284*R:12+0.059*R,
      d=(R-r)*r/(hyp(u*R/w,v/spread)||1);
    if(d>wall+1.2||r<0.5*R)blood(x,y,px);
    else{
      const L=0.5*(3*(w+R)-sqrt((3*w+R)*(w+3*R))),theta=atan2(v,u),
        a=theta-(w-R)/(4*L)*sin(2*theta)+(w+R-2*L)/(8*L)*sin(4*theta);
      vesselRing(x,y,px,cos(a),sin(a),L-d,L,wall,seed+78)
    }
    gLab=artery?'Myometrial artery':'Myometrial vein';
    return true
  }
  return false
}
