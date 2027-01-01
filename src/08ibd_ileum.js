// A small ileal aphtha interrupts the lining of one Peyer's dome. The
// sloping cup contains fibrin, nuclear debris and intact granulocytes.
// Below its floor the original mantle and germinal centre remain in place.
function ibdCup(u,g){
  return 242-hyp(0.86*u+11*sin(g/31),g+149)+14*(vnoise(u/42,g/54,9701)-0.5)
}
function ibdAphtha(t,g,px,u,z){
  if(z<0||abs(u)>323||g>142)return false;
  const d=ibdCup(u,g);
  if(d< -18)return false;
  const w=det(px,1.4,5.2),a=sstep(0,42,d);
  // As the infiltrate gives way to the intact dome keep the lymphoid
  // cells near the boundary on the same side as their centres.
  if(d<14){
    if(z<23){
      const v=(floor(t/6.4)+0.5)*6.4-t;
      if(ibdCup(u+v,15-gutRise(u+v))<0)return false
    }else if(w){
      voro(t,g,6.6,0.9,169);
      if(ibdCup(u-vDx,g-vDy)<0)return false
    }else if(d<0)return false
  }
  const rough=px<10?det(px,2,10)*(5*speck(t/12,g/11)+2*speck(t/3,g/4)):0,
    top=d-70+rough;
  if(mx(top,-z)+mx(0,39-abs(top+z))**2/156>0){gLab='Lumen';return true}
  gLab=d<27?'Aphthous ulcer':'Fibrinopurulent exudate';
  oE+=0.34+0.18*lowGrain(t,g)+0.20*a;
  oH+=0.065+mix(0.205-0.112*a,0,w);
  if(w){
    oE+=w*(0.15*speck(t/7,g/4)+0.13*speck(u/14,d/1.9));
    voro(t,g,11.4,0.69,9702);
    const n=h2(vI,vJ,9703),k=h2(vI,vJ,9704),r=cellInr(vI,vJ,11.4,0.69,9702),
      h=oH,e=oE,depth=ibdCup(u-vDx,g-vDy);
    if(depth>6&&depth<61&&g-vDy+gutRise(u-vDx)>5){
      if(n<0.69&&r>3.43){
        const q=6.3/mn(5.6,r),c=leuko(vDx*q,vDy*q,vF*q,px*q,k*0.59);
        oE=mix(e,oE-0.47*c,w);
        oH=mix(h,oH,w)
      }else{
        const l=0.72+1.36*k;
        oH+=w*nucl(vDx,vDy,l,0.78*l,1,0,px,2.54,0.14);
        if(k<0.7)oH+=w*nucl(vDx-2.1,vDy+1.5,0.82,0.98,1,0,px,2.32,0.12)
      }
    }
  }
  return true
}

// Two stretches of the ileum are inflamed. How far a place lies inside one (um along the lining, negative outside), and how severe the inflammation is there.
// Each stretch begins and ends at a crypt that always opens straight to the surface, so no villus stands across its border.
function ibdStretch(t){return mx(mn(t-4464,18600-t),mn(t-48360,59520-t))}
function ibdVilli(t){const b=ibdStretch(t);return b<=0?0:sstep(0,1488,b)*(0.34+0.66*vnoise(t/744,0,9705))}
// The villi there are short and broad (see vilNew). Neighbouring crypts bend together and stand unevenly. The domes of the Peyer's patch stay in register.
function ibdSlant(t,g){
  const b=ibdStretch(t);if(b<=0||g>=256)return t;
  const v=sstep(0,540,abs(t-10788)-3906)*sstep(256,167,g)*sstep(0,1488,b);
  return v?t+v*(11*sin(g/59+t/177)+6*sin(g/78-t/99)):t
}
// A neutrophil of the infiltrate, drawn as in blood. fit: the room it has. Returns the stain of its nucleus.
function ibdGranulocyte(fit,px,w){
  const c=6.3/fit,h=oH;
  oE-=0.26*w*aa(fit-vF,px);oH=0;
  leuko(vDx*c,vDy*c,vF*c,px*c,0.59*h2(vI,vJ,9712));
  const n=oH;oH=h;return n
}
function ibdIlealLabel(t,g,px){
  if(ibdStretch(t)<0)return;
  if(px>=30)gLab=gLab==='Mucosa'?'Ileitis':gLab;
  else if(gLab==='Villus epithelium'){if(vilR[vRec+36]>0.37)gLab='Blunted villus'}
  else if(gLab==='Villus core')gLab='Inflamed villus core';
  else if(gLab==='Lamina propria')gLab='Inflamed lamina propria';
  ibdLabel(IBD_CD)
}
