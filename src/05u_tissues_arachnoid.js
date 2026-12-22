// Cranial arachnoid. The barrier follows the deep face of the dura,
// bridging the sulci. The pia follows the folds of the brain separately.
// z in µm increases towards the CSF. At the vertex a few small villi
// project outwards into the dura. Only their tips carry plump cap cells.
function arachnoidRise(x,y){
  if(y>23500)return 0;
  return gPl===0?
    132*bump(x,16635,224)+48*bump(x,16381,106)+102*bump(x,-9430,175)+95*bump(x,22260,160):
    123*bump(x,-11270,206)+80*bump(x,19230,168)
}
function cranialArachnoid(x,y,px,sh,z){
  const rise=arachnoidRise(x,y);
  if(z< -rise)return false;
  const s=sarc(sh,x/1000,y/1000)*1000;
  return arachnoidSheet(x,y,px,s,z+rise,rise)
}
function arachnoidSheet(x,y,px,s,z,rise){
  const cap=sstep(18,112,rise),width=21+9*(vnoise(s/68,0,8940)-0.5)+4*(vnoise(s/26,1,8940)-0.5)+cap*24;
  gOrg='Meninges';
  if(z<width){
    const f=det(px,1.1,5.5),p=sstep(0.9,0.5,z/width)*cap;
    gLab=p>0.36?'Arachnoid cap cells':'Arachnoid mater';
    let h=0;
    if(f){
      // Stagger the flattened nuclei in the outer barrier. Over the
      // dome their profiles broaden and the cells lie several deep.
      const q=z/width*4,row=floor(q),step=14+2.8*h2(row,2,8945),
        u=s+row*26.3+6*(vnoise(s/34,row,8946)-0.5),i=floor(u/step),seed=h2(i,row,8941);
      if(seed<0.63+0.24*cap){
        const a=4.85-1.17*p+1.18*(h2(i,row,8948)-0.5),b=1.18+1.62*p;
        h=nucl(u-(i+0.5)*step+4.2*(h2(i,row,8949)-0.5),(q-row-0.5)*width/4+width*0.095*(h2(i,row,8942)-0.5),a,b,1,0,px,1.69,0.26+0.37*p)
      }
      oE+=f*(0.125*speck(s/15,z/3)+0.047*cos(z*0.93+1.8*speck(s/20,z/7)))
    }
    oH+=0.091+mix(0.156+0.07*p,h,f);oE+=0.425+0.05*cap;return true
  }
  // Wisps of the loose connective core continue into the trabecular
  // side. Keep the CSF between strands transparent.
  if(z<width+rise+87){
    const depth=z-width,load=sstep(87,0,depth-rise),
      fibre=sstep(0.37,0.65,vnoise(s/23+depth/65,depth/47,8943))*load;
    if(fibre>0.025||z<rise){
      csf(x,y,px);
      if(z<rise)gLab='Arachnoid villus · connective tissue core';
      else if(fibre>0.39)gLab='Arachnoid trabecula';
      const f=det(px,1.4,6);
      let h=0;
      if(f){voro(x,y,29,0.72,8944);if(depth>5+vDy)h=nucl(vDx,vDy,4.9,1.47,-0.31,0.951,px,1.75,0.26)}
      oE+=fibre*(0.37+(f?0.13*f*speck(x/4,y/6):0));oH+=fibre*mix(0.03,h,f);return true
    }
  }
  return false
}
