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
// out: um outside the outline of the nucleus, if that is not simply round.
function flMark(dx,dy,r,i,j,px,kind,border=0,out=hyp(dx,dy*1.06)-r){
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
    const edge=(blast?2.21:1.48)-out;
    oMarker=mx(oMarker,lnDab(dx,dy,r,blast?edge:sMin(edge,border+0.43,1.43),i,j,px));return
  }
  if(nM===1&&px<=1.3)return;
  // A thin rim for surface antigens. In crowded areas the rim flattens
  // against neighbouring cells.
  const a=h2(i,j,3365),offset=h2(i,j,3366)-0.5,
    outer=kind==='centrocyte'||marrow?1.26+0.39*a-out-0.15*offset*(dx-dy):
      r+(blast?1.97:1.26)+0.39*a-hyp(dx+0.84*offset,(dy-0.5*offset)*(1.05+0.16*offset)),
    edge=(blast?outer:sMin(outer,border+0.22,1.48))+0.42*secFibre*speck(gX*0.57,gY*0.57),
    cd10=marrow?0.26+0.39*a:0.72+0.25*a,
    dab=mode==='cd10'?cd10*aa(edge,px+0.18)*(0.4+0.6*aa(0.81-edge,px+0.35)):
        surfaceDAB(edge,px,a);
  oMarker=mx(oMarker,dab)
}
// Average signal where the individual profiles no longer resolve.
function flMean(nodal,f){
  switch(stainMode){
    case 'cd20':return nodal?mix(0.069,0.383,f):0.378;
    case 'cd10':return nodal?0.28*f:0.154;
    case 'cd23':return nodal?0.121*f:0;
    case 'cd5':return nodal?mix(0.412,0.052,f):0.03;
    case 'cd3':return nodal?mix(0.34,0.041,f):0.022;
    case 'bcl2':return nodal?mix(0.508,0.572,f):0.507;
    case 'ki67':return nodal?mix(0.01,0.053,f):0.02;
    case 'pax5':return nodal?mix(0.053,0.325,f):0.322;
    default:return 0
  }
}

// Dense pockets of small cells alternate with looser ones within a
// follicle. Sample the same patches for whole cells and at low power.
const flStep=6.14;
function flCrowd(x,y){return vnoise(x/49,y/58,3367)-0.5}

// One small cell, decided once at its own middle and then the same at every magnification and in every stain. Its kind: 0 none here, 1 a T and
// 2 a B lymphocyte between the follicles, 3 a small lymphocyte among the lymphoma cells, 4 a small cleaved cell.
// Cleaved nuclei are angular, drawn out or twisted, and no two are alike: an ellipse along the widest way through the cell, with waves of three
// and four around the rim that give it corners and flat or hollow sides. In some the membrane folds in.
const flSlot=21;
let flTable=null,flAge=-1;
function flCell(i,j,o){
  if(!flTable){flTable=new Float64Array(2048*flSlot);flAge=-1;retainGeometry('fl',()=>{flTable=null})}
  const F=flTable,k=((i&255)+((j&7)<<8))*flSlot,size=o.pitch?flStep:6.62;
  if(flAge!==cellAge){F.fill(NaN);flAge=cellAge}
  if(F[k]===i&&F[k+1]===j&&F[k+2]===size)return k;
  F[k]=i;F[k+1]=j;F[k+2]=size;F[k+3]=0;
  const t=h2(i,j,3347);
  if(t>0.98)return k;
  const h=hi(i,j,3346),X=(h&65535)/65536,Y=(h>>>16)/65536,x=(i+0.5+(X-0.5)*0.79)*size,y=(j+0.5+(Y-0.5)*0.79)*size,z=h2(i,j,3349);
  let crowd=0,room=0,inter=false,br=0,bx=0,by=0;
  if(o.pitch){
    room=flRoom(x,y,o);crowd=flCrowd(x,y);
    if(room<3)return k;
    inter=flField(x,y,o,room)<49*(h2(i,j,3348)-0.5);
    if(!inter&&t>0.882+0.14*crowd)return k;
    // Leave room for a centroblast or a vessel.
    if(flLarge(x,y,o)){bx=flLx;by=flLy;br=flLr}
  }
  if(inter||t<=(o.pitch?0.086:0.05)){
    const r=nucFit(i,j,size,0.79,3346,3.04+0.53*z+0.36*crowd);
    if(br&&hyp(bx,by)<br+3.06||(o.pitch?room<3.75:!flWhole(x,y,r,r,1,0,o)))return k;
    F[k+3]=inter?t<0.185?2:1:3;F[k+4]=F[k+5]=r;F[k+6]=2.32+0.51*z;
    return k
  }
  const m=hi(i,j,3350),e=(m&255)/256,w=(m>>>8&255)/256,p=(m>>>16&255)/256,q=(m>>>24)/256,
    long=1.08+0.76*w*w+0.18*q;
  let a=sqrt(((o.pitch?6.5+1.5*crowd:6.1)+3.1*e)*long),b=a/long,c=1,s=0,fit=0;
  // Of six ways round, take the one that leaves most room between the neighbours.
  for(let n=0;n<6;n++){
    const g=(e+n)*PI/6,C=cos(g),S=sin(g);let f=1;
    for(let v=-1;v<=1;v++)for(let u=-1;u<=1;u++)if(u||v){
      const t=hi(i+u,j+v,3346),d=(u+((t&65535)/65536-X)*0.79)*size,l=(v+((t>>>16)/65536-Y)*0.79)*size;
      f=mn(f,0.53*(d*d+l*l)/hyp(a*(d*C+l*S),b*(l*C-d*S)))
    }
    if(f>fit){fit=f;c=C;s=S}
  }
  fit=mx(0.7,fit);a*=fit;b*=fit;
  if(br&&hyp(a*(bx*c+by*s),b*(by*c-bx*s))>(hyp(bx,by)-br-0.2)*hyp(bx,by))return k;
  if(!(o.pitch&&room>a+0.4)&&!flWhole(x,y,a,b,c,s,o))return k;
  F[k+3]=4;F[k+4]=a;F[k+5]=b;F[k+6]=(o.pitch?1.68:1.91)+0.42*z;F[k+7]=c;F[k+8]=s;
  // The waves. One long side is hollow in some, corners are blunt in the others.
  const bean=p>0.44&&p<0.56,t3=bean?0.11+0.07*q:0.016+0.062*q*(2-q),g3=bean?(w<0.5?0.5:1.5)*PI+0.9*(e-0.5):TAU*w,t4=0.01+0.028*e,g4=TAU*h2(i,j,3351);
  F[k+9]=t3*cos(g3);F[k+10]=t3*sin(g3);F[k+11]=t4*cos(g4);F[k+12]=t4*sin(g4);
  // Where the membrane folds in. 1: a narrow cleft, 2: a crease that only dents the outline, 3: a broad notch. Its inner end, the way out from there,
  // how far from that end it opens, how fast it widens (3: its radius) and how it bends.
  const fold=p<0.19?1:p<0.36?2:p<0.44?3:0,g=(w<0.5?1:-1)*PI/2+1.9*(h2(i,j,3353)-0.5),deep=h2(i,j,3354),l=(fold===1?0.1-0.65*deep:fold===2?-0.2-0.55*deep:1.32+0.25*deep)*b;
  F[k+13]=fold;F[k+16]=cos(g);F[k+17]=sin(g);
  F[k+14]=0.7*a*(q-0.5)+l*F[k+16];F[k+15]=l*F[k+17];
  F[k+18]=fold===1?0.4+0.5*w:0.72*b-l;F[k+19]=fold===1?0.05+0.13*e*e:fold===2?0.12:1+0.7*e;F[k+20]=0.34*(h2(i,j,3355)-0.5);
  return k
}
// Does the whole cell, with some cytoplasm around the nucleus, lie in the infiltrate?
function flWhole(x,y,a,b,c,s,o){
  const more=o.pitch?0.3:2,at=(u,v,whole)=>o.pitch?flRoom(u,v,o):flBoneRoom(u,v,o,undefined,undefined,whole),d=at(x,y,true);
  if(d<0||!o.pitch&&flClast(x,y,o)<a+0.5)return false;
  if(d>a+more+1&&d>8)return true;
  for(let n=0;n<8;n++){
    const u=(a+more)*cos(n*PI/4),v=(b+more)*sin(n*PI/4);
    if(at(x+u*c-v*s,y+u*s+v*c,false)<0)return false
  }
  return true
}
// The centroblast (1) or small vessel (2) nearest to a point, if it is close: its place in the lattice, the way from its middle and its radius.
let flLi=0,flLj=0,flLx=0,flLy=0,flLr=0;
function flLarge(x,y,o){
  voro(0.8*x+0.6*y,0.8*y-0.6*x,80,0.62,3352);
  if(vF>=14.7||h2(vI,vJ,3355)>=0.52)return 0;
  const i=flLi=vI,j=flLj=vJ,u=flLx=0.8*vDx-0.6*vDy,v=flLy=0.8*vDy+0.6*vDx,sp=flRoom(x-u,y-v,o),f=flField(x-u,y-v,o,sp);
  flLr=f>0?4.71+1.12*h2(i,j,3356):7.45;
  return f>9&&sp>9?1:f< -12&&sp>18&&h2(i,j,3357)<0.68?2:0
}
// The cleaved nucleus k at (dx,dy) from its middle. flOut: um outside its outline.
let flOut=0;
function flCleaved(k,dx,dy,px){
  const F=flTable,a=F[k+4],b=F[k+5],c=F[k+7],s=F[k+8],u=dx*c+dy*s,v=dy*c-dx*s,U=u/a,V=v/b,q=U*U+V*V,fold=F[k+13];
  let d=b,dark=0;
  if(q>0.02){
    const r=sqrt(q),C=(U*U-V*V)/q,S=2*U*V/q,c3=(U*C-V*S)/r,s3=(V*C+U*S)/r;
    d=(1+F[k+9]*c3+F[k+10]*s3+F[k+11]*(C*C-S*S)+F[k+12]*2*C*S-r)*r/hyp(U/a,V/b)
  }
  if(fold){
    const e=u-F[k+14],f=v-F[k+15];let g;
    if(fold<3){
      const along=e*F[k+16]+f*F[k+17],side=abs(f*F[k+16]-e*F[k+17]-F[k+20]*along*along),out=along-F[k+18];
      g=(out<0?hyp(out,side):side-F[k+19]*out)-0.05;
      if(along>0)dark=sstep(0.4+0.35*px,0.04,side)*mn(1,0.8*along)*det(px,0.45,1.8)
    }else g=hyp(e,f)-F[k+19];
    // The membrane turns in over rounded shoulders.
    const t=mx(0,0.95-abs(d-g));d=mn(d,g)-0.263*t*t
  }
  flOut=-d;
  return nucl(mx(0,b-d),0,b,b,1,0,px,F[k+6],0.38)+0.62*dark*nM
}

// Cell (i,j) at (dx,dy) from its middle. border: how far it is to the edge of its neighbour's territory.
function flSmall(dx,dy,i,j,px,o,border){
  const k=flCell(i,j,o),F=flTable,kind=F[k+3],r=F[k+4],far=1.2*r+px+(nodeStain&&!nuclearStain?3:0);
  if(!kind||dx*dx+dy*dy>far*far)return 0;
  if(kind<4){
    const n=nucl(dx,dy,r,r*0.95,1,0,px,F[k+6],0.095);
    if(nodeStain)flMark(dx,dy,r,i,j,px,kind===2?'B':'T',border);
    if(kind===3&&nM>0.5&&px<1.6)gLab=FL+'small lymphocyte';
    return n
  }
  const n=flCleaved(k,dx,dy,px);
  if(nodeStain)flMark(dx,dy,F[k+5],i,j,px,o.pitch?'centrocyte':'marrow',border,flOut);
  if(nM>0.5&&px<1.6)gLab=FL+'centrocyte';
  return n
}
// The nuclei at a point. In a stain of the cell surface, neighbours flatten each other: look at the three nearest cells that exist.
const flNear=new Float64Array(15);
function flPair(x,y,px,o){
  const size=o.pitch?flStep:6.62;
  if(!nodeStain||nuclearStain||px>2.4){
    voro2(x,y,size,0.79,3346);
    const i=wI,j=wJ,u=wDx,v=wDy,g=vF2,b=0.5*(g-vF),h=flSmall(vDx,vDy,vI,vJ,px,o,b+0.2);
    return g<5.4?mx(h,flSmall(u,v,i,j,px,o,0.2-b)):h
  }
  const N=flNear,a=x/size-0.5,b=y/size-0.5,r=7.8/size,w=r+0.395;
  N[4]=N[9]=N[14]=r*r;
  for(let n=floor(b-w)+1;n<=b+w;n++)for(let m=floor(a-w)+1;m<=a+w;m++){
    const h=hi(m,n,3346),p=a-m-((h&65535)/65536-0.5)*0.79,q=b-n-((h>>>16)/65536-0.5)*0.79,l=p*p+q*q;
    if(l>=N[14])continue;
    const k=flCell(m,n,o);
    if(!flTable[k+3])continue;
    let t=10;
    for(;t&&l<N[t-1];t-=5)for(let c=0;c<5;c++)N[t+c]=N[t+c-5];
    N[t]=m;N[t+1]=n;N[t+2]=p;N[t+3]=q;N[t+4]=l
  }
  const f=0.5*size*sqrt(N[4]);
  let h=0;
  for(let t=0;t<15&&N[t+4]<r*r;t+=5){
    const e=t?f-0.5*size*sqrt(N[t+4]):0.5*size*sqrt(N[9])-f;
    if(e<-2.1)break;
    h=mx(h,flSmall(size*N[t+2],size*N[t+3],N[t],N[t+1],px,o,e))
  }
  return h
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
  const h0=nodal?mix(0.825,0.48,inside)+0.145*crowd:0.433,e0=nodal?mix(0.162,0.197,inside):0.243;
  oY+=(1-w)*(nodal?mix(0.064,0.032,inside):0.038);
  if(px>2)oH+=(nodal?0.40:0.53)*h0*lowGrain(x,y);
  let hn=0;
  if(w){
    const large=nodal?flLarge(x,y,o):0,r=large?hyp(flLx,flLy):0;
    if(large===1&&r<flLr+4+px)hn=flBlast(flLx,flLy,flLi,flLj,flLr,px);
    else if(large===2&&r<flLr){
      const wv=det(px,2,6.5);
      vesselRing(x,y,px,flLx,flLy,r,flLr,2.8,flLi+17*flLj);
      gLab=FL+'interfollicular vessel';
      oE=mix(e0,oE,wv);oH=mix(h0,oH,wv);oR*=wv;
      if(nodeStain)oMarker=flMean(true,inside)*(1-wv);
      return
    }
    hn=mx(hn,flPair(x,y,px,o))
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
  mwClose(front,o,0);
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
// Is there room in the infiltrate for a round cell of radius r, all the way round? It also keeps clear of an osteoclast.
function flSeat(x,y,r,o,front){
  const d=flBoneRoom(x,y,o,undefined,front,true);
  if(d<0||flClast(x,y,o)<r+0.5)return false;
  if(d>8){voroB(x,y,78,0.9,36);if(vB>r)return true}   // (nor does a fat cell of the next patch reach it)
  for(let n=0;n<8;n++)if(flBoneRoom(x+r*cos(n*PI/4),y+r*sin(n*PI/4),o,undefined,front)<0)return false;
  return true
}
// How far it is to the osteoclast nearby, if there is one.
function flClast(x,y,o){
  if(trabN(x,y)>0.25)return 1e3;
  const e=oE,h=oH,l=gLab,k=ocNear;
  ocNear=0;osteoclast(x,y,9,0.07,null,1.5,4,o.red);
  const d=ocNear?ocClear(x,y):1e3;
  oE=e;oH=h;gLab=l;ocNear=k;
  return d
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
    if(trabN(x,y)<0.155&&osteoclast(x,y,px,0.07,null,1.5,4,0.85))return
  }
  flCells(x,y,px,o,200,room);
  flRim=rim;flMarrowRim(px,0.292)
}
