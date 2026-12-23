// The arachnoid of the skull and of the spinal canal. The barrier follows the deep face of the dura,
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
  return arachnoidSheet(x,y,px,s,z+rise,rise,87,0,1,0.31)
}
// reach: how far the strands stand off the barrier. nx, ny: the unit normal towards the CSF, and t the lean of the strands along the sheet. Both only
// place and turn the cells of the strands. clear: the fluid round the strands is drawn without wisps.
function arachnoidSheet(x,y,px,s,z,rise,reach,nx,ny,t,clear){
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
    oH+=0.091+(0.147+0.07*p)*(1-f)*(1-0.55*f)+h*f*(1-0.12*(1-f)-0.1*sstep(0.7,2,px));oE+=0.425+0.05*cap-0.038*(1-f);return true   // (measured: the even tint and the cells give the same mean light at every magnification)
  }
  // Wisps of the loose connective core continue into the trabecular
  // side. Keep the CSF between strands transparent.
  if(z<width+rise+reach){
    const depth=z-width,load=sstep(reach,0,depth-rise),
      fibre=sstep(0.37,0.65,vnoise(s/23+depth/65,depth/47,8943))*load;
    if(fibre>0.025||z<rise){
      if(clear)gLab='Subarachnoid space';else csf(x,y,px);
      if(z<rise)gLab='Arachnoid villus · connective tissue core';
      else if(fibre>0.39)gLab='Arachnoid trabecula';
      const f=det(px,1.4,6);
      let h=0;
      if(f){voro(x,y,29,0.72,8944);if(depth>5+vDx*nx+vDy*ny)h=nucl(vDx,vDy,4.9,1.47,0.951*nx-t*ny,0.951*ny+t*nx,px,1.75,0.26)}
      oE+=fibre*(0.37-0.02*(1-f)+(f?0.13*f*speck(x/4,y/6):0));oH+=fibre*mix(0.012,h,f);return true
    }
  }
  return false
}
// The pia of the spinal cord and the brainstem. Flat cells lie a few deep on the outside, and collagen with sparse cells runs beneath them on the
// surface of the white matter. z: um below the outer surface; W: thickness; nx, ny: how z grows with x and y (used below 5.5 um per pixel).
// The cells are placed by position alone, each with its centre far enough from every edge to be whole, so that a surface needs no distance along it and
// one organ can take over from another. Ask for it from z = W + PIR up: a cell of the tissue beneath that lies at the deep face goes to the side its
// centre lies on, and where that is the tissue the answer is false. under: whose cells (0 white matter, 1 cerebral cortex, 2 cerebellar cortex,
// 3 hippocampus). On the brain (under > 0) the pia is thinner: a single layer of cells and a trace of collagen.
// Every cell is placed by the depth and the slope of the surface at its own centre. o: what gives that depth (a shape, or the cortex itself). Without
// it the surface is taken as straight over the width of a cell.
const PIR=5;
let pQ=0;
let pX=0;
let pY=1;
function piaSheet(x,y,px,z,W,nx,ny,under=0,o=null,d=0){
  if(z>W-PIR){
    let q=z;
    if(px<5.5&&W>2*PIR&&piaUnder(x,y,under))q=o?piaZ(x-vDx,y-vDy,under,o,d)+(under?1.5:0):z-vDx*nx-vDy*ny;
    if(q>W)return false}
  gLab='Pia mater';
  const c=under?sstep(10.5,7,z):sstep(14.5,9.5,z),f=det(px,1.1,5.5),lo=under?6:mn(10.8,W-1.2);
  let E=mix(0.53,0.45,c)-0.015*(1-f),H=0.03+0.05*c;
  if(px<14){
    const w=2.6*vnoise(x/64,y/64,8970)+4.3*vnoise(x/210,y/210,8971);
    E*=1+det(px,1.5,14)*(1-0.6*c)*0.62*(vnoise(z/2.5+w,3.1*w,8972)-0.5)}
  let h=0;
  if(f){
    // Sites of one lattice stay far enough apart for a nucleus to lie whole between its neighbours. The second stands half a step off the first, so that
    // a level or an upright surface meets cells of one or the other.
    if(z<12.5){
      for(let k=0;k<2;k++){voro(x+8.5*k,y+8.5*k,17,0.44,8973+k);if(vF<5&&h2(vI,vJ,8975+k)<0.86){piaAt(x,y,z,nx,ny,under,o,d);if(pQ>1.7&&pQ<lo)h=mx(h,piaCell(px,4.6,1.12,pX,pY))}}
    }else{voro(x,y,26,0.54,8977);if(vF<6&&h2(vI,vJ,8978)<0.6){piaAt(x,y,z,nx,ny,under,o,d);if(pQ>14&&pQ<W-1.8)h=piaCell(px,5.4,1.2,pX,pY)}}}
  oE+=E;oH+=H+mix(0.03,h,f);return true
}
// Is there a glial cell (or in the cerebral cortex a capillary) of the tissue beneath at this point? Its centre is left in vDx, vDy.
function piaUnder(x,y,under){
  if(!under){voro(x,y,17,0.9,117);return vF<4.7&&h2(vI,vJ,118)<0.4}
  if(under===2){voro(x,y,30,0.9,149);return vF<2.9&&h2(vI,vJ,150)<0.28}
  voro(x,y,130,0.9,121);if(vF<5&&h2(vI,vJ,122)<0.4)return true;
  voro(x,y,24,0.9,116);return vF<3.3&&h2(vI,vJ,120)<0.3
}
// depth (um) below the surface at a point: of a shape, of the cerebral cortex, of the cerebellar cortex, or outside the hippocampal sulcus
function piaZ(x,y,under,o,d){
  if(under===1)return 1000*cerDepth(x/1000,y/1000,o);
  if(under===2)return mix(cblUm(x,y,o),cblPia(x,y,o.pia),sstep(-0.08,-0.24,d));
  return under?1000*sdf(o,abs(x)/1000,y/1000):-1000*sdf(o,x/1000,y/1000)
}
// the depth pQ of the centre of the cell just found, and the direction (pX, pY) into the tissue there
function piaAt(x,y,z,nx,ny,under,o,d){
  if(!o){pQ=z-vDx*nx-vDy*ny;pX=nx;pY=ny;return}
  const a=x-vDx,b=y-vDy;
  pQ=piaZ(a,b,under,o,d);pX=piaZ(a+9,b,under,o,d)-piaZ(a-9,b,under,o,d);pY=piaZ(a,b+9,under,o,d)-piaZ(a,b-9,under,o,d)
}
// the pia under the outline of a shape, 30 um thick
function pia(x,y,px,d,sh){return piaSheet(x,y,px,-1000*d,30,0,1,0,sh)}
function piaCell(px,a,b,nx,ny){const l=hyp(nx,ny)||1;return nucl(vDx,vDy,a,b,-ny/l,nx/l,px,1.75,0.24)}
// In the spinal canal the strands are short in front of the cord and longer behind it, where the inner layer of the arachnoid folds towards the cord.
const ARF=62,ARB=112;
// The spinal canal in the coronal section: epidural fat, dura, arachnoid and the fluid. Above y 164 mm it holds only the fluid of the cranial
// cavity, and foramenC draws the lining. Distance along the arachnoid continues that of the skull down both sides. The two counts differ where they
// meet, so between the lowest point and u = -o.K the count runs backwards: it turns at both places and never jumps.
function sacC(x,y,px,d,o){
  const X=x/1000,Y=y/1000,k=sstep(164,167.5,Y);
  if(-d<0.45*k){gLab='Epidural fat';fat(x,y,px);return}
  if(-d<0.9*k){gOrg='Dura mater';gLab='Dense connective tissue';fibroP(x,y,px,0.8,o.sh,-d*1000);return}
  const z=-1000*(d+0.9);
  if(k===1&&z<150){
    const u=o.sh.L/2-sarc(o.sh,X,Y),back=u<0&&u>-o.K;let nx=0,ny=1;
    if(px<6&&z>12){sdfD(o.sh,X,Y,d);const l=-hyp(sgX,sgY);nx=sgX/l;ny=sgY/l}
    if(arachnoidSheet(x,y,px,1000*(back||u>=0?o.P-abs(u):o.P-2*o.K-u),z,0,87,nx,ny,back?-0.31:0.31))return}
  gOrg='Meninges';csf(x,y,px)
}
// The side of the foramen magnum in the coronal section. The dura and the arachnoid turn from the floor of the skull into the canal in one curve
// (o.lin: the face of the dura, right side), and the dura covers the bone down to where the epidural fat begins.
function foramenC(x,y,px,d,o){
  const X=x/1000,Y=y/1000,q=sdf(S.cav,X,Y),dc=-sdf(o.can,X,Y),side=x<0?-1:1;
  if(!curveAt(o.lin,X*side,Y))return false;
  const a=sstep(158,160,Y),m=cvN;let n=m,s=o.arc+cvS;if(x<0)s=S.cav.L-s;
  if(a<1){n=mix(q-0.25,n,a);s=mix(sarc(S.cav,X,Y),s,a)}
  n=mix(n,0.9-dc,sstep(166,168,Y));
  if(n<=0){
    if(n>-0.125){let nx=0,ny=-1;
      if(px<6){curveAt(o.lin,X*side+0.1,Y);nx=mix(0,(m-cvN)*10*side,a);curveAt(o.lin,X*side,Y+0.1);ny=mix(-1,(m-cvN)*10,a);const l=hyp(nx,ny);nx/=l;ny/=l}
      if(arachnoidSheet(x,y,px,1000*s,-1000*n,0,87,nx,ny,0.31))return}
    gOrg='Meninges';csf(x,y,px);return}
  const r=mx(0,0.8-abs(dc-1.2+q));   // (the edge of the bone is rounded where its two faces meet)
  if(dc>0?dc<0.45*sstep(164,167.5,Y):mx(dc,1.2-q)+r*r/3.2<=0)return false;
  gOrg='Dura mater';gLab='Dense connective tissue';
  // The woven bundles of the cranial dura give way to the long ones of the sac, bundle by bundle.
  let long=false;
  if(Y>163.6){let u=x,v=y;if(px<5){voro(x,y,36,0.9,909);u-=vDx;v-=vDy}long=vnoise(u/75,v/330,8961)<sstep(163.65,168,v/1000)*1.02}
  if(long)fibroP(x,y,px,0.8,o.can,dc*1000);else fibro(x,y,px,0.8,301)
}
