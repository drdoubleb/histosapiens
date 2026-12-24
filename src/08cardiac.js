// At a new cardiac surface, keep the ventricular and atrial blood
// on the same packedRed lattice as Normal. Ask whether each whole
// cell fits at its own centre before drawing any part of it.
function cardiacRed(x,y,px,fits,o,edge){
  const u=(0.8*x+0.6*y)/6.46,v=(0.8*y-0.6*x)/6.46,limit=4.48+0.88*px;
  let red=0;
  for(let j=floor(v)-1;j<=floor(v)+1;j++)for(let i=floor(u)-1;i<=floor(u)+1;i++){
    const h=hi(i,j,41);
    if((h>>>24)>=233)continue;
    const dx=(i+0.5+((h&4095)/4096-0.5)*0.65-u)*6.46,dy=(j+0.5+(((h>>>12)&4095)/4096-0.5)*0.65-v)*6.46;
    if(dx*dx+dy*dy>limit*limit)continue;
    if(!fits(x+0.8*dx-0.6*dy,y+0.6*dx+0.8*dy,h>>>24,o,edge))continue;
    red=mx(red,redFree(dx,dy,px,3.65,hi(i,j,43)))
  }
  return red
}
