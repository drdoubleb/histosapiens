// Serous tubal intraepithelial carcinoma. Follow 1.12 mm of the right
// fimbrial margin, from one normal cell boundary to another. The basal
// surface stays at a depth of 22 µm. All extra growth is luminal.
function sticHeight(t){
  return sstep(0,17,mn(t,1120-t))*(4.3+15.8*vnoise(t/53,0,7511))
}
function stic(t,z,px){
  if(t<0||t>=1120)return false;
  const height=sticHeight(t),edge=z+height+2.06*(vnoise(t/8,0,7512)-0.5);
  if(edge<0){gOrg='Peritoneum';gLab='Peritoneal cavity';return true}
  gLab='STIC · atypical tubal epithelium';
  const w=det(px,1.35,6),fine=det(px,0.42,1.62);
  let h=0,m=0,e=0;
  if(w){
    // Offset layers of cells at different pitches lose their polarity.
    // The outer layer is present only in the taller tufts.
    for(let j=0;j<3;j++){
      const count=115-6*j,pitch=1120/count,k=floor(t/pitch);
      for(let i=mx(0,k-1);i<=mn(k+1,count-1);i++){
        const c=(i+0.5+0.36*(h2(i,j,7513)-0.5))*pitch,u=t-c;
        if(abs(u)>8)continue;
        const a=sticHeight(c);
        if(j===2&&a<14.3)continue;
        const y=j===0?14.1:j===1?5.5-0.21*a:-6.75-0.44*(a-14.3),
          v=z-y-(j===0?2.8:3.7)*(h2(i,j,7514)-0.5);
        if(abs(v)>7.3)continue;
        const kind=h2(i,j,7515),size=h2(i,j,7516),b=h2(i,j,7517),axis=PI*h2(i,j,7518),
          ca=cos(axis),sa=sin(axis),dx=u*ca+v*sa,dy=v*ca-u*sa,
          r=mn(0.94*mn(c,1120-c),3.53+2.69*size),short=r*(0.6+0.31*b);
        if(kind<0.037&&i>0&&i<count-1){
          // Mitotic chromatin in two ragged groups.
          const n=speck(dx,dy*1.4),gap=abs(dx)-2.1+dy*dy*0.045-0.38*n,
            mass=aa(1.51-hyp(gap,dy*0.39)+0.78*n,px);
          if(mass>0.5)gLab='STIC · mitotic figure';
          h=mx(h,mass*3.2);
          continue
        }
        const kink=0.096*(cos(0.85*dx+3*b)+0.8*sin(dy+2*kind)),open=h2(i,j,7519),
          n=nucl(dx+0.32*dy*kink,dy-kink*dx,r*(1+kink),short,1,0,px,2.28+0.31*b,0.17+0.68*open);
        if(!nM)continue;
        const dot=fine*aa(0.57+0.76*open-hyp(dx-1.65*(kind-0.5),dy-1.29*(size-0.5)),px)*nM;
        h=mx(h,n*(1-0.57*dot)+0.33*dot);
        e=mx(e,dot*0.86);
        m=mx(m,nM*(0.88+0.11*b)*(1-0.25*dot))
      }
    }
  }
  // Match the average transmitted light as the nuclei become unresolved.
  oH+=0.102+mix(stainMode==='p53'?0.10:0.38,h*mix(0.83,1,fine),w);
  oE+=0.41+w*(e+0.15*(vnoise(t/9,z/10,7520)-0.5));
  if(stainMode==='p53')oMarker=mix(0.32,m*mix(0.88,1,fine),w);
  return true
}
