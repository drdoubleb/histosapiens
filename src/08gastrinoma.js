// Two small neuroendocrine tumors in the first part of the duodenum.
// The larger nodule lifts a valley between folds. Its smaller neighbour
// lies in the submucosal core of the fold towards the descending limb.
const GASTRINOMA='Duodenal gastrinoma · ';
function gastrinomas(duo){
  function nodule(sh,ext,band,small){
    const o=NEW({name:'Duodenum',sh,ext,fn:gastrinoma,path:'gastrinoma',duo,band,small});
    ORG.splice(ORG.indexOf(duo),0,o)
  }
  nodule(mkShape(crSpline([[10.68,667.69],[10.84,667.23],[11.14,667.06],[11.36,666.79],
    [11.84,666.78],[12.27,666.58],[12.68,666.66],[12.83,666.95],[13.21,667.02],
    [13.38,667.44],[13.1,667.81],[12.85,667.94],[12.52,668.33],[11.98,668.45],
    [11.59,668.32],[11.25,668.41],[10.86,668.17]],true,0.055),2.65,0.058),2.63,22,false);
  nodule(EL(8.52,668.44,0.44,0.32,-0.34,0.34),0.32,11,true)
}
function gastrinoma(x,y,px,d,o){
  const dep=-1000*d;
  if(dep<60){
    // Carry the villi, crypts, muscle and G cells together. On the deep
    // side this motion dies out before the muscularis propria.
    let u=x,v=y;
    if(!o.small){
      const dx=x-12000,dy=y-667430,t=0.986*dx-0.167*dy,z=0.167*dx+0.986*dy;
      if(abs(t)>2650||z<=-1130||z>=2760)return false;
      const lift=1540*(1-(t/2650)**2)**3*sstep(-1060,1150,z)*sstep(2760,2430,z);   // (to beyond the tips of the villi)
      u-=0.167*lift;v-=0.986*lift
    }
    // Bend the adjoining Brunner acini towards the advancing edge.
    // Decide which profiles survive at their centres, including the lumen.
    if(d<0.29){
      sdfD(o.sh,x/1000,y/1000,d);
      const pull=(o.small?69:78)*sstep(0.29,0,d);
      u-=pull*sgX;v-=pull*sgY
    }
    if(u===x&&v===y&&d>0)return false;
    let keep=dep<0;
    if(px<20&&abs(dep)<60){
      // (both halves of a tubule stay, or neither)
      voro(u,v,38,0.8,531);
      const i=vI,j=vJ,a=x-vDx,b=y-vDy;
      let out=sdf(o.sh,a/1000,b/1000)>0.014;
      if(out&&bruMate(i,j))out=sdf(o.sh,(x-u+bruMx)/1000,(y-v+bruMy)/1000)>0.014;
      if(out&&!keep){
        // Its stroma ends at the outline of the tumor, but the acinus is whole.
        const e=oE,h=oH,r=oR,was=tube(u,v,px,sdf(o.duo.sh,u/1000,v/1000),o.duo);
        if(gLab!=='Submucosa')return was;
        oE=e;oH=h;oR=r
      }
      bruOff=!out
    }
    if(keep){const was=tube(u,v,px,sdf(o.duo.sh,u/1000,v/1000),o.duo);bruOff=false;return was}
    bruOff=false
  }
  const depth=dep-panNetBand(x,y,o);
  if(depth<=0){
    gLab=GASTRINOMA+'fibrous stroma';
    fibro(x,y,px,0.52,17601);
    return
  }
  panNetTumor(x,y,px,depth,o)
}

// Winding ribbons alternate with broader nests. The capillary network
// separates some neighbouring profiles and runs through others.
function gastrinomaNests(x,y,cord){
  const u=1.17*x+26*sin(y/64)+13*(vnoise(x/29,y/21,17606)-0.5),
    v=0.78*y+44*sin(u/67)+19*(vnoise(x/32,y/33,17607)-0.5);
  unitBorder(u,v,128,0.98,17612,48,1);
  const w=vnoise(x/91,y/105,17608),gap=12*w-1.4,
    branch=1.67*isletVessel(x/1.67,y/1.67)+8.2-13*cord;
  pnLumen=mn(mix(vB,vBS,0.47)-gap,branch);
  return sMin(vBS-gap-3.4-3.4*w,branch-3.28,7)
}

// Sparse native G cells in proximal duodenal crypts. Use the
// columnar cell profile and its own nuclear counterstain.
function duodenalGCell(c,seed,f,dl,te,px){
  const h=h2(c,seed,17603);
  if(h>0.012||gPl||gY>706000)return;
  const base=dl/te,edge=hyp(f/3.24,(base-0.67)/0.34);
  if(edge>=1.13)return;
  const cover=sstep(1.13,0.84,edge)*det(px,2.6,6);
  oMarker=cover*chromogranin(gX,gY,px,0.86*nM,0.53+0.3*sstep(0.25,0.72,base)+13*h);
  if(cover>0.5)gLab='Gastrin-positive G cell'
}
