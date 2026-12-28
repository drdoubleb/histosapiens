// Classic follicular lymphoma. Compare the enlarged nodes with their
// native profiles in the same section. Each replaces the entire node.
function flNodes(){
  function node(name,x,y,a,b,angle,pitch,rim=0){
    NEW(add(name,EL(x,y,a,b,angle,1),rim,flNode,{path:'fl',pitch,hil:nodeHilum(x,y,b,angle)}))
  }
  node('Level II · Left upper jugular node',52.17,204,8.13,3.37,1.58,507,0.24);
  node('Level VB · Right supraclavicular node',-65,287.7,7.6,4.09,-0.22,471);
  // Expand cranially in axillary fat. As in the normal section,
  // the inferior tip of this node lies just behind a rib.
  NEW(add('Axillary lymph node',SP([[145.74,400.76],[146.34,397.38],[148.31,393.89],
    [151.24,391.38],[154.36,390.68],[157.16,391.96],[158.49,394.71],
    [158.39,397.91],[156.88,400.95],[153.84,403.35],[150.22,404.24],
    [147.64,403.71],[146.25,402.44]],1,false,0.1),0,flNode,
    {path:'fl',pitch:582,hil:[156.88,400.95,-0.78,-0.626]}));
  node('Inguinal lymph node',34.82,917.9,9.28,6.61,0.032,620);
}

// Adjacent follicles press on one another. The same field extends
// right through the former medulla. There is no light or dark pole.
// A narrow band of small lymphocytes separates most pairs. Some merge.
function flField(x,y,o,space){
  const u=x+129*(vnoise(x/507,y/495,3340)-0.5),v=y+146*(vnoise(x/474,y/498,3341)-0.5);
  unitBorder(0.8*u+0.6*v,0.8*v-0.6*u,o.pitch,0.8,3342,0.43*o.pitch,1);
  const r=o.pitch*(0.365+0.31*h2(vI,vJ,3343)),
    gap=74*vnoise(x/308,y/320,3344)-18+26*(vnoise(x/90,y/91,3345)-0.5);
  return sMin(sMin(vBS-gap,r-vF,95),space-43,89)
}
function flHilum(x,y,o){
  const q=hyp(x-o.hil[0]*1000,y-o.hil[1]*1000);
  return q-750+(q<1100?163*(vnoise(x/250,y/211,3360)-0.5):0)
}
function flRoom(x,y,o){
  return mn(-1000*sdf(o.sh,x/1000,y/1000)-58,flHilum(x,y,o))
}
const FL='Follicular lymphoma · ';

// A cell keeps the same phenotype in each stain. Small background T cells
// are common between follicles and scattered among the neoplastic B cells.
// The clone shows attenuated CD10 in the paratrabecular aggregates.
function flMark(dx,dy,r,i,j,px,kind,border=0){
  const mode=stainMode,bcell=kind!=='T',tumor=bcell&&kind!=='B',
    blast=kind==='centroblast',marrow=kind==='marrow';
  if(nuclearStain){
    // No proliferative pole in a neoplastic follicle. Larger centroblasts
    // cycle more often than the small cleaved cells.
    const cycling=blast?0.8:marrow?0.06:tumor?0.135:0.032;
    if(mode==='pax5'?bcell:mode==='ki67'&&h2(i,j,3363)<cycling)
      oMarker=mx(oMarker,nM*(0.9+0.1*h2(i,j,3364)));
    return
  }
  const positive=(mode==='cd3'||mode==='cd5')?!bcell:mode==='cd20'?bcell:mode==='cd10'?tumor:mode==='bcl2';
  if(!positive)return;
  if(lnDabProjection()){
    const edge=r+(blast?2.21:1.48)-hyp(dx,dy*1.06);
    oMarker=mx(oMarker,lnDab(dx,dy,r,blast?edge:sMin(edge,border+0.43,1.43),i,j,px));return
  }
  if(nM===1&&px<=1.3)return;
  // A thin rim for surface antigens. In crowded areas the rim flattens
  // against neighbouring cells.
  const a=h2(i,j,3365),offset=h2(i,j,3366)-0.5,
    outer=r+(blast?1.97:1.26)+0.39*a-hyp(dx+0.84*offset,(dy-0.5*offset)*(1.05+0.16*offset)),
    edge=(blast?outer:sMin(outer,border+0.22,1.48))+0.42*secFibre*speck(gX*0.57,gY*0.57),
    cd10=marrow?0.26+0.39*a:0.72+0.25*a,
    dab=mode==='cd10'?cd10*aa(edge,px+0.18)*(0.4+0.6*aa(0.81-edge,px+0.35)):
        surfaceDAB(edge,px,a);
  oMarker=mx(oMarker,dab)
}
// Average signal where the individual profiles no longer resolve.
function flMean(nodal,f){
  switch(stainMode){
    case 'cd20':return nodal?mix(0.066,0.358,f):0.368;
    case 'cd10':return nodal?0.28*f:0.154;
    case 'cd23':return nodal?0.102*f:0;
    case 'cd5':return nodal?mix(0.408,0.043,f):0.026;
    case 'cd3':return nodal?mix(0.34,0.035,f):0.022;
    case 'bcl2':return nodal?mix(0.506,0.523,f):0.472;
    case 'ki67':return nodal?mix(0.01,0.045,f):0.019;
    case 'pax5':return nodal?mix(0.053,0.266,f):0.265;
    default:return 0
  }
}

// Dense pockets of small cells alternate with looser ones within a
// follicle. Sample the same patches for whole cells and at low power.
const flStep=6.14;
function flCrowd(x,y){return vnoise(x/49,y/58,3367)-0.5}

// On both sides of a follicle's margin decide the phenotype at each
// cell's own centre. Keep the larger, pale nuclei on a separate, sparse
// lattice, making room for each whole profile among the small cells.
function flSmall(x,y,dx,dy,i,j,px,o,d,room,bx,by,br,border){
  if(br&&hyp(bx-dx,by-dy)<br+3.06)return 0;
  const t=h2(i,j,3347);
  if(t>0.98)return 0;
  const cx=x-dx,cy=y-dy;
  if(o.pitch?room<18&&flRoom(cx,cy,o)<3.75:!flBoneFits(i,j,o))return 0;
  const f=abs(d)<46?flField(cx,cy,o,flRoom(cx,cy,o)):d,
    inter=f<49*(h2(i,j,3348)-0.5),z=h2(i,j,3349);
  const crowd=o.pitch?flCrowd(cx,cy):0;
  if(inter){
    const r=nucFit(i,j,flStep,0.79,3346,3.04+0.53*z+0.36*crowd),
      n=nucl(dx,dy,r,r*0.95,1,0,px,2.32+0.51*z,0.095);
    if(nodeStain)flMark(dx,dy,r,i,j,px,t<0.185?'B':'T',border);
    return n
  }
  if(o.pitch&&t>0.882+0.14*crowd)return 0;
  // A narrow, often oblique indentation in one side of the nucleus.
  // Vary the depth and the orientation of the cleft with the section.
  const h=hi(i,j,3350),a=h&63,sign=h&64?1:-1,c=sign*redAngles[a+32],s=sign*redAngles[a],
    r=nucFit(i,j,o.pitch?flStep:6.62,0.79,3346,2.98+0.43*z+0.31*crowd),u=c*dx+s*dy,v=c*dy-s*dx,
    cut=abs(u+((h&1024)?-0.19:0.3)*v-0.06*r),
    dent=r*(o.pitch?0.05+1.24*t*t:0.1+0.96*t)*sstep(r*((h&512)?0.55:0.35),0,cut)*sstep(0,0.81*r,v),
    n=nucl(u,v+dent,r,r*(0.77+0.17*h2(i,j,3351)),1,0,px,(o.pitch?1.68:1.91)+0.42*z,0.38);
  // The least indented profiles include scattered small lymphocytes.
  const tumor=t>(o.pitch?0.086:0.05);
  if(nodeStain)flMark(u,v,r,i,j,px,!tumor?'T':o.pitch?'centrocyte':'marrow',border);
  if(nM>0.5&&px<1.6)gLab=tumor?FL+'centrocyte':FL+'small lymphocyte';
  return n
}
function flBlast(dx,dy,i,j,r,px){
  const a=h2(i,j,3353)*TAU,c=cos(a),s=sin(a),u=dx*c+dy*s,v=dy*c-dx*s;
  let h=nucl(u,v,r,r*0.92,1,0,px,1.66,0.69);
  if(nodeStain)flMark(u,v,r,i,j,px,'centroblast');
  // Two or three small marginal nucleoli against open chromatin.
  if(h>0&&px<2.4){
    const nu=mn(mn(hyp(u-0.63*r,v+0.11*r),hyp(u+0.44*r,v-0.42*r)),
      h2(i,j,3354)<0.58?hyp(u+0.22*r,v+0.56*r):10);
    h+=1.54*aa(0.68-nu,px)*nM*det(px,0.55,2.4);
    if(nM>0.5)gLab=FL+'centroblast'
  }
  return h
}

function flCells(x,y,px,o,d,room){
  const nodal=!!o.pitch,w=det(px,1.18,6.5),inside=sstep(-36,36,d);
  gLab=nodal?d>0?FL+'neoplastic follicle':FL+'interfollicular lymphocytes':FL+'paratrabecular infiltrate';
  // Match unresolved H&E to the transmitted light through each
  // population. Let the two populations intermingle at the edges.
  const crowd=nodal&&w<1?flCrowd(x,y):0;
  const h0=nodal?mix(0.825,0.48,inside)+0.145*crowd:0.397,e0=nodal?mix(0.162,0.197,inside):0.243;
  oY+=(1-w)*(nodal?mix(0.064,0.032,inside):0.038);
  if(px>2)oH+=(nodal?0.40:0.53)*h0*lowGrain(x,y);
  let hn=0;
  if(w){
    let bx=0,by=0,br=0;
    if(nodal){
      voro(0.8*x+0.6*y,0.8*y-0.6*x,80,0.62,3352);
      if(vF<14.7&&h2(vI,vJ,3355)<0.52){
        const i=vI,j=vJ,r=vF,u=0.8*vDx-0.6*vDy,v=0.8*vDy+0.6*vDx,
          sp=flRoom(x-u,y-v,o),f=flField(x-u,y-v,o,sp);
        if(f>9&&sp>9){
          bx=u;by=v;br=4.71+1.12*h2(i,j,3356);
          hn=flBlast(u,v,i,j,br,px)
        }else if(f< -12&&sp>18&&h2(i,j,3357)<0.68){
          bx=u;by=v;br=7.45;
          if(r<br){
            const wv=det(px,2,6.5);
            vesselRing(x,y,px,u,v,r,br,2.8,i+17*j);
            gLab=FL+'interfollicular vessel';
            oE=mix(e0,oE,wv);oH=mix(h0,oH,wv);oR*=wv;
            if(nodeStain)oMarker=flMean(true,inside)*(1-wv);
            return
          }
        }
      }
    }
    voro2(x,y,nodal?flStep:6.62,0.79,3346);
    const u=wDx,v=wDy,i=wI,j=wJ,f=vF2,border=0.5*(f-vF);
    hn=mx(hn,flSmall(x,y,vDx,vDy,vI,vJ,px,o,d,room,bx,by,br,border));
    if(f<4.8)hn=mx(hn,flSmall(x,y,u,v,i,j,px,o,d,room,bx,by,br,-border))
  }
  // Faint basophilia between nuclei in these crowded sheets. Fine
  // variation follows the slide, even where two nuclei touch.
  if(nodal&&w){
    const cyt=speck(0.29*x,0.27*y);
    oH+=w*mix(0.108,0.06,inside)*(1+cyt);
    oE+=w*0.065*cyt
  }
  oH+=mix(h0,hn*(1-0.14*sstep(0.42,1.3,px)-0.08*sstep(1.3,3.8,px)),w);
  if(nodeStain){
    // Neighbouring rims may abut a second nucleus. Spare the nuclei,
    // preserving some cytoplasm in a pixel that covers part of each.
    const wd=detL(px,0.54,5.85);
    if(stainMode==='cd23'&&nodal&&w)oMarker=lnMesh(x,y,px)*inside;
    if(!nuclearStain&&oMarker&&!lnDabProjection()){
      const cyt=1-sstep(0.09+0.2*(1-wd),1.1+0.4*(1-wd),hn);
      oMarker=mn(1,oMarker*cyt*(1+0.22*sstep(0.25,1.48,px)))
    }
    if(wd<1){
      const mean=flMean(nodal,inside);
      oMarker=mix(mean,oMarker,wd);
      // Where the marker and haematoxylin label the same nuclei,
      // match the mean transmitted light of their resolved profiles.
      if(nuclearStain)oH*=1-(1-wd)*((1.94+2.54*wd)*mean+0.024)
    }
  }
  oE+=mix(e0,nodal?0.208+0.023*inside:0.258+0.034*inside,w)
}

function flNode(x,y,px,d,o){
  if(d>=0){gOrg='Perinodal fat';fatLob(x,y,px,d*1000);return}
  const dep=-1000*d;
  if(dep<58){gLab='Capsule';fibroD(x,y,px,0.75,o,dep);return}
  const q=flHilum(x,y,o);
  if(q<0){lnHilum(x,y,px,q+750,o);return}
  const room=mn(dep-58,q);
  flCells(x,y,px,o,flField(x,y,o,room),room)
}

// A focal infiltrate along the trabeculae of the left iliac wing.
// As the distance from bone increases it breaks into irregular tongues
// with preserved haematopoietic marrow and fat between them.
function flFront(x,y,d,n=trabN(x,y)){
  const a=vnoise(x/453,y/417,3358),b=vnoise(x/206,y/235,3359);
  return mn(-1000*d+184*(b-0.5),1000*(0.171+0.14*(a-0.5)+0.07*(b-0.5)-n))+
    27*(vnoise(x/36,y/47,3361)-0.5)
}
// Keep the trabeculae and their lining. At the outer edge, decide
// separately for each adipocyte, megakaryocyte and marrow precursor.
// Lymphoma cells can insinuate themselves between residual adipocytes.
// Where an adipocyte has gone, its flat sides border on whatever lies in
// the next patch. sides: count these as an edge too (2: only close to the
// front). flRim: how far it is to marrow that has been spared.
let flRim=0;
function flBoneRoom(x,y,o,d=sdf(o.sh,x/1000,y/1000),front=flFront,sides=false){
  const n=trabN(x,y);
  if(n<0.07)return -1;
  let room=n<0.12?trabD(x,y,0.07,n)-liningWidth(x,y):1e3;
  if(room<0)return -1;
  const z=front(x,y,d,n);
  if(z< -230)return -1;
  flRim=z>16?1e3:mx(0,z*0.58);
  if(sides===2&&z>16)sides=0;
  if(mwRed!==o.red)mwSet(o.red);
  // gone: how far inside the place of a megakaryocyte that has been replaced
  let gone=0;
  if(n>0.09){
    voro(x,y,200,0.9,38);
    if(vF<26&&h2(vI,vJ,39)<0.9&&cellInr(vI,vJ,200,0.9,38)>23){
      const u=x-vDx,v=y-vDy,r=vF;
      if(trabN(u,v)>0.15&&fatRoom(u,v)>3){
        if(front(u,v,sdf(o.sh,u/1000,v/1000))>0)gone=mx(0,20.7-r);
        else if((room=mn(room,r-21))<0)return -1
      }
    }
  }
  voro(x,y,78,0.9,36);
  if(h2(vI,vJ,37)<MWP){
    const u=x-vDx,v=y-vDy,b=vF-mwRad(vI,vJ)-1.2;
    if(b<8){
      if(front(u,v,sdf(o.sh,u/1000,v/1000))<0){
        if(b<0){if(gone){mkGoneX=x;mkGoneY=y}return -1}
        room=mn(room,b)
      }else if(b<0){
        let q=mx(z,-b);
        if(sides){voroB(x,y,78,0.9,36);q=mn(vB,q)}
        if(z<=16)flRim=q;
        return mn(room,q)
      }
    }
  }
  if(gone){if(z<=16)flRim=mx(z,gone);return mn(room,mx(z,gone))}
  if(abs(z)<26)return marrowCordSide(x,y,o,z>0,front,false)?mn(room,mx(z*0.58-2,0)):-1;
  return z>0?room:-1
}
// At an irregular edge the field can be nearly level. Check that
// the entire nucleus fits instead of treating its value as a distance.
// Cache only this geometry, independent of magnification and anatomy.
let flMarrowSites=null;
function flBoneFits(i,j,o){
  if(!flMarrowSites)flMarrowSites=new Float64Array(256*3);
  const p=flMarrowSites,k=((i+19*j)&255)*3;
  if(p[k]!==i||p[k+1]!==j){
    const h=hi(i,j,3346),u=(i+0.5+((h&65535)/65536-0.5)*0.79)*6.62,
      v=(j+0.5+((h>>>16)/65536-0.5)*0.79)*6.62,b=flBoneRoom(u,v,o,undefined,undefined,true);
    p[k]=i;p[k+1]=j;
    p[k+2]=b>4||b>=0&&flBoneRoom(u-3.3,v,o)>=0&&flBoneRoom(u+3.3,v,o)>=0&&
      flBoneRoom(u,v-3.3,o)>=0&&flBoneRoom(u,v+3.3,o)>=0?1:0
  }
  return p[k+2]
}
// Between the nuclei the ground of the infiltrate passes into that of the
// marrow, over a few microns. e: the eosin of the former.
function flMarrowRim(px,e){
  if(px>=3||flRim>=9)return;
  const k=sstep(9,0,flRim)*det(px,1,3);
  oE+=k*(MGE-e);oH+=k*MGH*(1-c01(oH))
}
function flMarrow(x,y,px,d,o){
  const room=flBoneRoom(x,y,o,d,flFront,px<3?2:0),rim=flRim;
  if(room<0)return false;
  if(px<5){
    ocNear=0;
    if(trabN(x,y)<0.155&&osteoclast(x,y,px,0.07,null,1.5,4,0.85))return;
    if(ocNear&&ocClear(x,y)<3.6)return false
  }
  flCells(x,y,px,o,200,room);
  flRim=rim;flMarrowRim(px,0.292)
}
