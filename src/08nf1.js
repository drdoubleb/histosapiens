// Localized dermal neurofibroma and plexiform expansion of the left sciatic
// nerve. The same mixture of spindle cells, loose ground substance, mast
// cells and wiry collagen appears in both, in different proportions.
const NF_SKIN='Cutaneous neurofibroma · ',NF_PLEX='Plexiform neurofibroma · ';
function addCutaneousNeurofibroma(){
  const outline=[[-251.62,490.68],[-251.05,490.74],[-250.68,491.12],[-250.49,491.75],
    [-250.61,492.22],[-250.45,492.93],[-250.59,493.88],[-250.94,494.31],
    [-251.43,494.4],[-251.97,493.94],[-252.06,493.22],[-251.99,492.69],
    [-252.03,491.97],[-251.71,491.57],[-251.79,491.14]];
  NEW(add('Skin',mkShape(crSpline(outline,true,0.09),0.25,0.045),0.105,nfDermal,
    {path:'cutaneous-neurofibroma',open:true}))
}
function nfDermal(x,y,px,d){
  // An unencapsulated nodule between hair follicles. Interdigitate with
  // the native collagen, leaving the papillary dermis and deep fat intact.
  const e=-1000*d+88*(vnoise(x/146,y/171,9800)-0.5)+27*(vnoise(x/49,y/57,9801)-0.5),
    load=sstep(-42,74,e);
  if(!load)return false;
  nfTissue(x,y,px,NF_SKIN,load,1e4,false);
  if(load<1){
    oH*=load;oE*=load;oY*=load;oR*=load;
    const h=oH,b=oE;
    fibro(x,y,px,0.74*(1-0.047*sstep(4,22,px)),219);
    oH=mix(oH,h,load);oE=mix(oE,b,load);
    if(load<0.5)gLab='Reticular dermis'
  }
}
// An elongated nucleus bends twice along its long axis. Occasional
// rounder cells have a central nucleus and coarse basophilic granules.
function nfCell(x,y,px,dx,dy,i,j,label,load,cross){
  const h=hi(i,j,9805),z=(h&65535)/65536,k=(h>>>16)/65536;
  // Decide whether the cell is present once for its entire profile.
  if(k>0.906){if(!cross)return 0}
  else if(k>0.45&&k>nfDensity(x-dx,y-dy,nfLoose(x-dx,y-dy,label===NF_PLEX)))return 0;
  const room=cellInr(i,j,14.6,0.78,9804);
  // Myelinated fibres persist among the tumour cells. In oblique sections
  // the pale myelin halo surrounds a much smaller eosinophilic axon.
  if(k>0.906){
    if(room<4.4)return 0;
    const r=mn(room,4.2+1.9*z),d=hyp(dx,dy*(1+0.15*z)),m=aa(r-d,px);
    if(!m)return 0;
    oE=mix(oE,0.045+0.44*aa(d-r+0.54,px)+0.83*aa(r*0.41-d,px),m*load);
    if(m>0.5)gLab=label+(d<r*0.41?'retained axon':'myelin sheath');
    return 0
  }
  if(k<0.05&&room>5.35){
    const r=mn(room,6.2+0.95*z),m=aa(r-hyp(dx,dy),px);
    if(!m)return 0;
    const q=nucl(dx+0.47,dy-0.9,3.28,2.85,1,0,px,1.86,0.42),
      g=speck(x*1.52,y*1.46)+0.4*speck(x*2.1+y,y*2.35-x),
      grain=mix(0.44,0.18+1.21*sstep(0.12,0.55,g),det(px,0.46,1.74));
    oE=mix(oE,0.42+0.13*g,m*load);
    if(m>0.49)gLab=label+'mast cell';
    return m*(q+grain*(1-nM))
  }
  const r=mn(room,4.5+2.2*z);
  if(r<2.8||hyp(dx,dy)>r+px*0.53)return 0;
  fibDir(x-dx,y-dy);
  const a=1.04*(k-0.45),ca=cos(a),sa=sin(a),c=fbC*ca-fbS*sa,s=fbS*ca+fbC*sa,
    u=c*dx+s*dy,v=c*dy-s*dx,turn=(h&1)?1:-1,
    curve=turn*(0.47+0.52*z)*sin((2.4+1.3*k)*u/r+1.72*k),
    n=nucl(u,v+curve,r,1.34+0.56*k,1,0,px,1.61+0.59*z,0.32);
  if(nM>0.42)gLab=label+'wavy spindle cell';
  oE=mx(0,oE-0.12*nM*load);
  return n
}
function nfLoose(x,y,plex){return sstep(0.22,0.81,vnoise(x/404,y/522,9802)+(plex?0.18:0))}
function nfDensity(x,y,loose){return 0.77+0.25*(vnoise(x/149,y/145,9803)-0.5)-0.19*loose}
function nfTissue(x,y,px,label,load,edge,cross){
  const plex=label===NF_PLEX,f=det(px,1.1,6),detail=det(px,3,17),loose=nfLoose(x,y,plex);
  gLab=label+(loose>0.67?'myxoid matrix':plex?'expanded fascicle':'dermal nodule');
  // Loose pink threads bend and coil in a pale myxoid background.
  oH=0.035+0.061*loose;
  oE=0.32-0.159*loose+0.087*(vnoise(x/33,y/41,9808)-0.5);
  if(detail){
    const t=fibTex(x,y),wire=sstep(0.57,0.84,t);
    oE=mx(0.036,oE+detail*(0.25*(t-0.5)+0.49*wire-0.098+0.055*speck(x/3,y/3)));
    if(px<12&&wire>0.47)gLab=label+'wiry collagen'
  }
  oE-=(1-detail)*(plex?0.036-0.017*loose:0.052-0.026*loose);
  if(px>4&&px<390)oE+=0.093*sstep(4,11,px)*lowGrain(x,y);
  const avg=0.105*nfDensity(x,y,loose);
  oH+=avg*(1-f);oY=0.009*(1-f);
  if(!f)return;
  const weight=f*sstep(0,11,edge);
  voro2(x,y,14.6,0.78,9804);
  const first=nfCell(x,y,px,vDx,vDy,vI,vJ,label,weight,cross),
    second=vF2<9?nfCell(x,y,px,wDx,wDy,wI,wJ,label,weight,cross):0;
  oH+=weight*mx(first,second)*(1-0.18*sstep(0.37,1.84,px))
}

// Enlarge three consecutive fascicles in the existing longitudinal cut.
// Their intervening septa spread to contain oblique profiles of further
// enlarged fascicles. The unaffected lateral edge of the nerve shifts as
// a unit, meeting the native fascicles exactly at both ends of the mass.
function addPlexiformNeurofibroma(sh){
  const field=mkShape([64,1052,88,1052,88,1129,64,1129],1,0.5);
  NEW(add('Sciatic nerve',field,0,nfPlexiform,{path:'plexiform-neurofibroma',native:{sh}}))
}
// Signed distance from one of the native interfascicular septa in nerve().
function nfSeptum(x,y,k){
  return x+120*(vnoise(y/2600,x/900,413)-0.5)-k*1150-(h2(k,0,414)-0.5)*300
}
function nfPlexiform(x,y,px,d,o){
  const v=y/1000-1090,
    a=3310*bump(v,-21,15)+3520*bump(v,3,13)+1800*bump(v,23,12),
    b=2010*bump(v,-17,13)+2930*bump(v,-2,12)+3660*bump(v,15,17),
    c=2640*bump(v,-8,17)+2010*bump(v,8,11)+3220*bump(v,23,14),
    g=4420*bump(v,-7,13),h=4010*bump(v,12,13),
    width=a+b+c+g+h;
  if(!width||nfSeptum(x,y,56)<44)return false;
  if(nfSeptum(x-width,y,59)>-44){
    const u=x-width,e=sdf(o.native.sh,u/1000,y/1000);
    if(e>=0)return false;
    return nerve(u,y,px,e,o.native)
  }
  let left=0;
  for(let k=56;k<59;k++){
    const rise=k===56?a:k===57?b:c,shift=left+rise,
      start=nfSeptum(x-left,y,k),end=-nfSeptum(x-shift,y,k+1),
      space=k===56?g:h;
    if(end>=44){
      const side=start<end,dist=mn(start,end);
      if(dist<70){
        perineurium(px,dist-44,26,y,0,side?1:-1);
        gLab=NF_PLEX+'perineurium';return
      }
      const t=sstep(0,540,rise),pos=x-left-rise*start/(start+end);
      if(!t){gLab='Nerve fascicle';axons(y,pos,px);return}
      nfTissue(x,y,px,NF_PLEX,t,dist-70,false);
      if(t<1){
        const e=oE,q=oH,lab=gLab;
        oH=oE=0;gLab='Nerve fascicle';axons(y,pos,px);
        oE=mix(oE,e,t);oH=mix(oH,q,t);oY*=t;
        if(t>0.5)gLab=lab
      }
      return
    }
    const right=nfSeptum(x-shift-space,y,k+1);
    if(right<44){
      const u=(-end+right)*0.5;
      return nfInter(x,y,px,u,k===56?v+7:v-12,space,44+mn(-end,-right))
    }
    left=shift+space
  }
}
function nfInter(x,y,px,u,v,space,sep){
  // A profile that leaves the section passes through the expanded
  // epineurium. It retains its own lamellar perineurial cuff.
  const t=v<0?v+3.29:v-2.41,r=v<0?1190:1390,
    a=u+175*sin(t*0.84),b=t*641,rho=hyp(a,b),dep=r-rho;
  if(dep>=0){
    if(dep<33){
      perineurium(px,dep,33,atan2(b,a),r,0);
      gLab=NF_PLEX+'perineurium';return
    }
    nfTissue(x,y,px,NF_PLEX,1,dep-33,true);return
  }
  const margin=mn(-dep,sep);
  gLab=NF_PLEX+'interfascicular epineurium';
  if(space>50&&px<30){
    fatSeed(x,y,10);
    if(vnoise(fcX/1120,fcY/1070,9811)>0.64+0.45*det(space,100,510)){
      const z=mx(0,19-abs(fcD-margin));
      fcD=mn(fcD,margin)-z*z/76;
      fatIn(x,y,px,NF_PLEX+'epineurial fat',epiF);fcS=0;return
    }
  }
  fibro(x,y,px,0.55,415);
  if(space>50&&px>=30){
    const w=0.03+0.28*c01((px-30)/80),c=0.86*sstep(0.64-w,0.64+w,vnoise(x/1120,y/1070,9811)-0.45*det(space,100,510));
    if(c>0){oE=mix(oE,FATE,c);oH=mix(oH,FATH,c);if(c>0.5)gLab=NF_PLEX+'epineurial fat'}
  }
}
