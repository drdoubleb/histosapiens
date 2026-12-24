// Cribriform-morular thyroid carcinoma in FAP. Five separate nodules,
// each specified by centre, two radii (µm) and a slight tilt.
const CMTC='CMTC · ';
const cmNodules=[[-22100,270000,7050,9200,0.09],[-20100,288500,2730,3260,-0.1],
  [22000,257000,2900,3970,-0.15],[23300,280000,4420,5130,0.16],[18500,270800,1840,2100,-0.15]];
function cmFocus(x,y){
  for(let i=x<0?0:2;i<(x<0?2:5);i++){
    const o=cmNodules[i],v=y-o[1];
    if(abs(v)<o[3]+1770&&hyp(x-o[0]+v*o[4],v*o[2]/o[3])<o[2]+1110)return o
  }
  return null
}
function cmGap(x,y,o){
  const v=y-o[1];
  return hyp(x-o[0]+v*o[4],v*o[2]/o[3])-o[2]+170*(vnoise(x/1250,y/1150,13600)-0.5)+24*(vnoise(x/236,y/264,13601)-0.5)
}
function cmBand(x,y){return 51+109*vnoise(x/430,y/490,13602)}
function cmCapsule(x,y,px,depth,o){
  gLab=CMTC+'fibrous capsule';
  // Undulating collagen with spindle nuclei tangential to the nodule.
  const w=det(px,3,18),k=det(px,1.6,5);
  oE=0.71;
  if(w){
    const u=depth+12*vnoise(x/77,y/61,13603)+3*speck(x/32,y/33);
    oE+=w*(0.34*(vnoise(u/5,(x+y)/95,13604)-0.5)+0.18*speck(x/9,y/8))
  }
  let n=0;
  if(k){
    voro(x,y,24,0.92,13605);
    if(vF<8&&h2(vI,vJ,13606)<0.72){
      const u=x-vDx,v=y-vDy,a=cmGap(u,v,o);
      if(a< -2&&a>2-cmBand(u,v)){
        const t=atan2(cmGap(u,v+6,o)-a,cmGap(u+6,v,o)-a)+0.44*(h2(vI,vJ,13607)-0.5);
        n=nucl(vDx,vDy,6.4,1.23,-sin(t),cos(t),px,1.91,0.24)
      }
    }
  }
  oH=mix(0.036,n,k)
}
// Anastomosing strands surround both slit-like branching spaces and
// rounded holes. Only occasional bridges contain a fibrovascular septum.
// The positive side of each gap is epithelial. cmWhorl is positive inside
// a morule, whose spindle cells turn about a common centre.
let cmSept=0,cmWhorl=0,cmTurn=0;
function cmPattern(x,y,solid){
  const u=x+22*vnoise(x/57,y/46,13608)+17*sin(y/57)+5*vnoise(x/12,y/17,13609),
    v=y+28*vnoise(x/61,y/42,13610)+19*sin(x/62)+5*vnoise(x/14,y/12,13611);
  unitBorder(u,v,316,0.91,13612,32,1);
  let sept=vBS+2.4-8.5*vnoise(x/85,y/115,13613);
  unitBorder(u,v,122,0.94,13614,27,1);
  const slit=vBS-10+23*solid-15*vnoise(x/94,y/102,13615),cx=vNx,cy=vNy;
  voro(u,v,82,0.93,13616);
  const hole=vF-9-33*h2(vI,vJ,13617)+17*solid;
  let space=sMin(slit,hole,11);
  cmTurn=hole<slit?atan2(vDy,vDx):atan2(cy,cx);
  // A whorl bulges into the spaces and diverts the thin septa around it.
  voro(x+0.23*(u-x),y+0.23*(v-y),172,0.98,13618);
  const i=vI,j=vJ,r=mn(24+33*h2(i,j,13619),cellInr(i,j,172,0.98,13618)-3);
  cmWhorl=h2(i,j,13620)<0.48?r-hyp(vDx,1.13*vDy):-80;
  if(cmWhorl> -26){
    sept=sMax(sept,cmWhorl+5,12);
    space=sMax(space,cmWhorl+0.9,8);
    if(cmWhorl>0)cmTurn=atan2(vDy,vDx)+1.41
  }
  cmSept=sept;
  return sMax(space,13-sept,12)
}
function cmSepta(x,y,px){
  gLab=CMTC+'fibrovascular stroma';
  const w=det(px,1.3,5);
  oE=0.51;oH=0.031;
  if(cmSept> -3.7&&vnoise(x/57,y/67,13621)>0.53){
    oE=0.11;oR=mix(0.31,w?rbcM(x,y,px,13622,0.64)*1.43:0,w)
  }else cellsN(x,y,px,14,0.53,2.2,1.83,0.26,13623)
}
function cmSolid(x,y){
  return 0.62*vnoise(x/543,y/606,13624)+0.38*vnoise((x+0.48*y)/311,(y-0.48*x)/276,13632)
}
function cmTumor(x,y,px,depth,o){
  const edge=depth-cmBand(x,y);
  if(edge<0)return cmCapsule(x,y,px,depth,o);
  const solid=cmSolid(x,y),detail=detL(px,6,69);
  gLab=CMTC+'cribriform growth';
  if(detail){
    const d=cmPattern(x,y,solid);
    if(cmSept<0)cmSepta(x,y,px);
    else if(d<0){
      gLab=CMTC+'cribriform space';oE=0.022;oH=0.009
    }else cmCells(x,y,px,d,edge,o)
  }
  if(detail<1){
    // Match transmitted light as the white spaces and blue nuclei
    // disappear. An unresolved positive nucleus needs less counterstain.
    const ihc=stainMode==='beta-catenin',grain=lowGrain(x,y);
    oE=mix(0.234+0.111*solid+0.11*grain,oE,detail)-0.053*detail*(1-detail);
    oH=mix((ihc?0.139:0.251)+0.202*solid+0.09*grain,oH,detail)-0.054*detail*(1-detail);
    oR*=detail;
    if(ihc)oMarker=mix(0.318+0.216*solid+0.105*grain,oMarker,detail)
  }
}
// Cache the geometry at the cell centre. A nucleus needs the same
// orientation and clearance on every tile, including in the immunostain.
const cmSites=new Float64Array(128*8);
function cmSite(i,j,k){
  const s=cmSites,h=hi(i,j,13625),
    x=(i+0.5+((h&65535)/65536-0.5)*0.63)*7.64,y=(j+0.5+((h>>>16)/65536-0.5)*0.63)*7.64,
    d=cmPattern(x,y,cmSolid(x,y)),room=mn(d,cmSept);
  s[k]=i;s[k+1]=j;s[k+2]=0;
  if(room<2.72)return;
  const m=cmWhorl>0,z=h2(i,j,13626),a=cmTurn+(h2(i,j,13627)-0.5)*(m?0.67:0.49+1.98*sstep(8,26,d));
  if(m&&z<0.17)return;
  // Preserve the elongated profiles of the columnar cells even where
  // the pitch narrows. Fit the ellipse along the normals to its neighbours.
  const ca=cos(a),sa=sin(a),ra=4.36+0.71*z,rb=(m?1.84:2.23)+0.59*h2(i,j,13628);
  let fit=1;
  for(let b=-1;b<=1;b++)for(let a=-1;a<=1;a++){
    if(!a&&!b)continue;
    const q=hi(i+a,j+b,13625),
      u=a+0.63*((q&65535)-(h&65535))/65536,v=b+0.63*((q>>>16)-(h>>>16))/65536,
      f=u*u+v*v;
    if(f<1.8)fit=mn(fit,3.89*f/hyp(ra*(u*ca+v*sa),rb*(v*ca-u*sa)))
  }
  fit=mn(mx(0.69,fit),(room-0.28)/ra);
  s[k+2]=fit*ra;s[k+3]=fit*rb;
  s[k+4]=ca;s[k+5]=sa;s[k+6]=(m?1.61:2.14)+0.48*h2(i,j,13629);
  s[k+7]=m&&h2(i,j,13630)<0.21?1.12:0
}
let cmCover=0;
function cmNucleus(x,y,px,i,j,dx,dy,edge,o){
  if(dx*dx+dy*dy>36)return 0;
  const k=((i+19*j)&127)*8,s=cmSites;
  if(s[k]!==i||s[k+1]!==j)cmSite(i,j,k);
  if(!s[k+2]||edge<11&&-cmGap(x-dx,y-dy,o)-cmBand(x-dx,y-dy)<s[k+2])return 0;
  const clear=s[k+7],v=nucl(dx,dy,s[k+2],s[k+3],s[k+4],s[k+5],px,s[k+6],0.35);
  cmCover=mx(cmCover,nM);
  if(clear&&nM){
    const q=aa(clear-hyp(dx-0.28,dy+0.27),px)*det(px,0.55,2);
    if(q>0.54)gLab=CMTC+'nuclear clearing';
    return v*(1-0.97*q)
  }
  return v
}
function cmCells(x,y,px,d,edge,o){
  const m=cmWhorl>0,band=abs(cmWhorl),w=det(px,1.16,5.1);
  if(m)gLab=CMTC+'squamoid morule';
  let n=0,cyt=0;
  cmCover=0;
  if(w){
    voro2(x,y,7.64,0.63,13625);
    const dx=vDx,dy=vDy,i=vI,j=vJ,u=wDx,v=wDy,a=wI,b=wJ,r=vF2-vF;
    cyt=0.154*speck(x/2,y/2)-0.156*line(r,0.72,px);
    n=cmNucleus(x,y,px,i,j,dx,dy,edge,o);
    n=mx(n,cmNucleus(x,y,px,a,b,u,v,edge,o))
  }
  oE=mix(m?0.51:0.411,(m?0.575:0.55)+cyt-0.311*cmCover-0.31*line(band,0.79,px)*(1-cmCover),w);
  oH=mix(m?0.295:0.642,(m?0.113:0.269)+n,w)-0.155*w*(1-w)-0.04*w*sstep(0.42,1.36,px);
  if(stainMode==='beta-catenin'){
    const base=(m?0.39:0.56)+0.25*(vnoise(x/27,y/34,13631)-0.5);
    oMarker=mix(m?0.523:0.703,base+(0.996-base)*cmCover,w);
    oH*=0.58+0.42*w
  }
}
