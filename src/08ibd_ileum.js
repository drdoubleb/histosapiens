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

// Short, broad villi and unevenly spaced crypts on both sides of a
// segment of terminal ileum. Use the normal crypt mouths and Paneth
// cells. Deflect adjacent crypts together and leave the domes in register.
function ibdIleum(x,y,px,t,g,o){
  if(g>=262)return false;
  const span=t=>mx(mn(t-4464,18600-t),mn(t-48360,59520-t)),b=span(t);
  if(b<0)return false;
  const edge=sstep(0,1488,b),
    v=sstep(0,540,abs(t-10788)-3906)*sstep(256,167,g)*edge;
  if(g< -o.height){gLab='Lumen';return true}
  const q=t+v*(11*sin(g/59+t/177)+6*sin(g/78-t/99)),j=floor(q/186),
    m=(j+0.5)*186,a=sstep(0,1488,span(m))*(0.34+0.66*vnoise(m/744,0,9705)),h=o.height*(1-a*(0.68+0.13*h2(j,0,9706))),   // (one height for each villus, from its middle)
    saved=tSc,cover=g<0?0.5*sstep(h,0.68*h,-g):1,
    detail=det(px,10.5,30);
  if(detail){
    const width=mix(saved,mx(0.71,saved*(1-0.29*a)),v*sstep(29,-61,g));
    tSc=width;mucSmall(q,g,px,x,y,300,h,o.gob*(1-0.72*a));
    tSc=saved;
    if(gLab==='Villus epithelium'&&a>0.37)gLab='Blunted villus';
    if(edge&&(gLab==='Villus core'||gLab==='Lamina propria'||gLab==='Plasma cell'||gLab==='Lymphocyte'||gLab==='Eosinophil')){
      const w=det(px,1.35,5.5),H=oH,E=oE,R=oR;
      oE=0.31+0.09*lowGrain(q,g);oR=0;oH=0;
      gLab=g<8?'Inflamed villus core':'Inflamed lamina propria';
      if(w){
        voro(q,g,9,0.41,9710);
        let fit;
        if(g<8){
          const f=h2(j,0,134),height=(0.74+0.26*f)*h,
            l=(q-vDx-(j+0.5)*186-(f-0.5)*14)*width,m=g-vDy;
          fit=mn(mn(8-m,villusSpace(l,m,height,j,0)),27-hyp(l,mx(0,50-height-m)))
        }else fit=laminaRoom(q-vDx,g-vDy,300,h);
        const r=cellInr(vI,vJ,9,0.41,9710);
        if(fit>3.42&&r>3.2&&h2(vI,vJ,9711)<0.29*a){
          const c=6.3/mn(fit,r);
          oE-=0.26*w*aa(mn(fit,r)-vF,px);
          leuko(vDx*c,vDy*c,vF*c,px*c,0.59*h2(vI,vJ,9712))
        }else if(fit>1.4)oH=mucosalCell(px,w,fit,r,false)
      }
      oH=mix(H,0.035+mix(0.158,oH,w),edge);oE=mix(E,oE,edge);oR=mix(R,oR,edge)
    }
  }else gLab=cover?'Ileitis':'Lumen';
  if(detail<1){
    oH=mix((o.mH+0.04*a)*cover,oH,detail);oE=mix(o.mE*cover,oE,detail);oR*=detail
  }
  return true
}
