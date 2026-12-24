// Solitary cutaneous mastocytoma, left flank. Measure along the native
// skin arc in µm. Raise the epidermis and its follicles as a unit and
// leave the sweat coils and subcutis below the nodule in place.
const SMT_SKIN={x0:154,x1:160,y0:685,y1:696,wall:smtWall,
  relief(X,Y,dB){
    if(dB< -1.12||dB>1.61)return null;
    const h=smtRise(1000*sarc(S.body,X,Y));
    return h?dB-h/1000:null
  }};
const SMT='Mastocytoma · ';
function smtRise(s){
  const t=s-2077860,u=t/4680;
  if(abs(u)>=1)return 0;
  return sstep(1,0.37,abs(u))*(1390-270*u*u+83*sin(t/720)+36*sin(t/248)+17*sin(t/137))
}
function smtLoad(x,y,s,z,h){
  const top=z<280?z-skinProfile(s,y/1000,0,false,1):200,
    deep=z-h+680*(vnoise(x/491,y/613,13801)-0.5)+187*(vnoise(x/143,y/161,13802)-0.5),
    fold=0.79+0.41*vnoise(x/129,y/83,13803)+0.58*(vnoise(x/37,y/59,13804)-0.5);
  return sstep(19,401,h)*sstep(17,110,top)*sstep(997,281,deep)*sstep(1110,820,z-h)*mn(1,fold)
}
// A few thin-walled vessels traverse the diffuse infiltrate. Keep the
// native vessels in the papillae, above this deeper vascular plexus.
function smtVessel(x,y,px,draw){
  voro(x,y,154,0.84,13805);
  if(vF>35||h2(vI,vJ,13806)>0.52)return 1e3;
  const i=vI,j=vJ,dx=vDx,dy=vDy,X=(x-dx)/1000,Y=(y-dy)/1000,
    h=smtRise(1000*sarc(S.body,X,Y)),dep=-sdf(S.body,X,Y)*1000;
  if(h<307||dep+h<820||dep>546)return 1e3;
  const r=8.4+13.7*h2(i,j,13807),a=TAU*h2(i,j,13808),c=cos(a),s=sin(a),
    u=dx*c+dy*s,v=(dy*c-dx*s)*(1.13+0.83*h2(i,j,13809)),d=hyp(u,v);
  if(draw&&d<r){
    oH=oE=0;
    vesselRing(x,y,px,u,v,d,r,2.65,i+9*j);
    gLab=SMT+'small vessel'
  }
  return d-r
}
function smtCells(x,y,px){
  if(smtVessel(x,y,px,true)<0)return;
  voro2(x,y,9.83,0.81,13810);
  const i=vI,j=vJ,dx=vDx,dy=vDy,gap=(vF2-vF)*0.5,cx=x-dx,cy=y-dy,
    X=cx/1000,Y=cy/1000,s=1000*sarc(S.body,X,Y),h=smtRise(s),z=h-1000*sdf(S.body,X,Y);
  if(h2(i,j,13811)>=smtLoad(cx,cy,s,z,h))return;
  // Leave the fibroblast nuclei in the residual collagen bundles intact.
  voro(cx,cy,36,0.9,909);
  if(vF<11.9&&h2(vI,vJ,910)<0.45){
    fibDir(cx-vDx,cy-vDy);
    if(hyp(vDx*fbC+vDy*fbS,(vDx*fbS-vDy*fbC)*1.87)<11.9)return
  }
  const room=smtVessel(cx,cy,px,false);
  if(room<5.7)return;
  const q=h2(i,j,13812),a=TAU*h2(i,j,13813),ca=cos(a),sa=sin(a),u=dx*ca+dy*sa,v=dy*ca-dx*sa,
    fit=cellInr(i,j,9.83,0.81,13810)-0.12;
  if(fit<1.98)return;
  // Admit an eosinophil only where both lobes and all its granules fit.
  if(h2(i,j,13816)<0.034&&fit>3.92){
    const f=6.3/mn(fit,5.85),e=oE,b=oH;
    oH=oE=0;
    const c=leuko(f*u,f*v,f*hyp(u,v),px*f,0.956);
    oE+=e*(1-c);oH+=b*(1-c);
    if(c>0.5)gLab=SMT+'eosinophil';
    return
  }
  const ratio=1+0.17*q+0.56*sstep(0.66,1,h2(i,j,13814)),
    r=mn(3.02+1.08*h2(i,j,13815),fit),
    edge=mn(room,6.38+1.29*q)-hyp(u-1.33*q,v*ratio),
    c=aa(mn(edge,gap-0.055)+0.64*speck(x/2.4,y/2.1),px+0.48);
  if(!c)return;
  const n=nucl(u,v,r,r/(ratio+0.067),1,0,px,1.76+0.46*q,0.28+0.3*h2(i,j,13817)),
    grain=smGranules(x,y,px,0.29+0.66*q);
  oH=mix(oH,mx(n,immuneStain?0.035:0.112+0.23*grain),c);
  oE=mix(oE,0.322+0.108*speck(x/1.8,y/1.6)-0.113*nM,c);
  if(stainMode==='tryptase')oMarker=c*(1-nM)*c01(0.28+0.41*q+0.5*grain+0.32*speck(x/1.2,y/1.4));
  if(c>0.5)gLab=SMT+'mast cell'
}
function smtDepth(X,Y){return smtRise(1000*sarc(S.body,X,Y))-1000*sdf(S.body,X,Y)}
function smtWall(x,y,px,dB){
  const X=x/1000,Y=y/1000,s=1000*sarc(S.body,X,Y),h=smtRise(s),
    growth=sstep(0,458,h),z=-1000*dB;
  skPg=1+growth*(1.91+0.78*vnoise(x/84,y/133,13818));
  skTk=1+growth*0.47;skJz=1;skDp=z<490?smtDepth:null;
  skin(x,y,px,z,X,Y,0,S.body,2300);
  skJz=0;skPg=1;skDp=null;
  if(gLab==='Stratum basale'&&growth>0.5)gLab=SMT+'basal hyperpigmentation';
  if(gLab==='Papillary dermis'||gLab==='Reticular dermis'||gLab==='Dermis'){
    const load=smtLoad(x,y,s,z,h),w=det(px,1.4,6.6);
    if(load){
      if(load>0.43)gLab=SMT+'dermal infiltrate';
      const e=oE,b=oH;
      oE*=1-0.384*load;
      if(w)smtCells(x,y,px);
      oE=mix(e*(1-0.54*load),oE,w);
      oH=mix(b+(immuneStain?0.238:0.345)*load,oH,w);
      oR=mix(0.012*load,oR,w);
      if(stainMode==='tryptase')oMarker=mix(0.409*load,oMarker,w)*(1+0.084*w*sstep(0.96,2.38,px))
    }
  }
  skTk=1
}
