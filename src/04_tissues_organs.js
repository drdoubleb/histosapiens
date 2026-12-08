// ===== parenchymal organs =====
function portal(x,y,px,q){
  gLab='Portal tract';
  const edge=110-q;voroB(x,y,46,0.8,66);const b=vB,h=h2(vI,vJ,67),inr=cellInr(vI,vJ,46,0.8,66),th=atan2(vDy,vDx),sd=vI*7+vJ,r=vF;
  if(edge>14&&inr>13){
    if(h<0.3){if(b>3.5){gLab='Portal venule';oE+=0.05;oR+=rbcM(x,y,px,68,0.3)*1.3;return}if(b>2){gLab='Portal venule';oE+=0.5;oH+=0.4;return}}
    else if(h<0.62){if(b>12){gLab='Bile duct';oE+=0.03;return}if(b>3){gLab='Bile duct';oE+=0.5;oH+=0.08+mix(0.35,ringN(th,r,b,7,8,2.5,2.4,px,1.8,0.4,sd),det(px,1.5,5));return}}
    else if(h<0.8){if(b>14){gLab='Hepatic arteriole';oE+=0.06;oR+=1.3*aa(3.2-r,px);return}if(b>5){gLab='Hepatic arteriole';oE+=0.9;oH+=0.1+mix(0.2,ringN(th,r,b,9.5,7,1.4,4.2,px,1.8,0.3,sd),det(px,1.5,5));return}}
  }
  fibro(x,y,px,0.72,69);cellsN(x,y,px,11,0.14,2.3,2.1,0,70);
}
function liver(x,y,px,d){
  const dep=-d*1000;
  if(dep<40){gLab="Glisson's capsule";fibro(x,y,px,0.75,60);return}
  gLab='Hepatic parenchyma';
  let E=0.8,H=0.18;
  if(px>=500){oE+=E*(0.96+0.08*vnoise(x/9000,y/9000,61));oH+=H;return}
  voro3(x,y,1150,0.55,63);
  const r=vF||1e-3,q=vF3-vF,lx=vDx,ly=vDy,cv=34+26*h2(vI,vJ,64),z=2*r/(r+vF2);
  if(px<60){
    if(r<cv){gLab='Central vein';oE+=0.04;if(px<6)oR+=rbcM(x,y,px,65,0.12)*1.4;return}
    if(r<cv+2.2){gLab='Central vein';oE+=0.6;oH+=0.4;return}
    if(q<110){portal(x,y,px,q);return}
  }else{const cm=aa(cv-r,px),pm=aa(110-q,px);E=mix(E,0.05,cm);H=mix(H,0,cm);E=mix(E,0.7,pm);H=mix(H,0.32,pm)}
  E*=0.95+0.09*z;
  if(px<12){const w=det(px,3,12),rx=lx/r,ry=ly/r;
    voroB(x,y,23.5,0.85,71);
    const hb=h2(vI,vJ,73),cf=vF;let hn;
    if(hb<0.12){const a=hb*80,ox=3.7*cos(a),oy=3.7*sin(a);hn=mx(nucl(vDx-ox,vDy-oy,3.3,3.3,1,0,px,1.55,0.85),nucl(vDx+ox,vDy+oy,3.3,3.3,1,0,px,1.55,0.85))}
    else{const rr=3.4+0.9*h2(vI,vJ,74);hn=nucl(vDx,vDy,rr,rr*0.94,1,0,px,1.55,0.85)}
    let Ec=(0.92-0.14*line(vB,0.35,px)*det(px,0.8,3))*(0.95+0.09*z)*(1+0.13*(vnoise(x/1.7,y/1.7,72)-0.5)*det(px,0.6,2.5)),Hc=0.1+hn;
    // radial sinusoids that branch as the plates fan out from the central vein
    const lg=Math.log2(mx(r,46)/45),ko=floor(lg),fo=sstep(0.2,0.7,lg-ko),N2=18*(1<<ko);
    const a=atan2(ly,lx)/TAU*N2+0.6*(vnoise(x/34,y/34,78)-0.5),j=Math.round(a),lat=abs(a-j)*TAU*r/N2;
    const sm=line(lat,2.5,px)*(j&1?fo:1)*sstep(0.22,0.36,vnoise(r/70,j*7.31,79))*sstep(4.4,6.4,cf);
    if(sm>0){if(sm>0.5)gLab='Hepatic sinusoid';let sn=0,R=0;
      if(px<5){const qq=r/9+h2(j,ko,75)*9,jj=floor(qq),f=(qq-jj-0.5)*9,t=h2(jj,j+ko*977,76);
        if(t<0.2)R=1.4*aa(2.5-hyp(f,lat),px);else if(t<0.33)sn=nucl(f,lat-1.6,4.2,1,1,0,px,2,0.1)}
      Ec=mix(Ec,0.17,sm);Hc=mix(Hc,sn,sm);oR+=R*sm*w}
    E=mix(E,Ec,w);H=mix(H,Hc,w);
  }
  oE+=E;oH+=H;
}
function renalCortex(x,y,px){
  gLab='Renal cortex';
  if(px>150){oE+=0.76;oH+=0.2;return}
  voro(x,y,650,0.85,80);
  const gh=h2(vI,vJ,81),R=86+24*h2(vI,vJ,82),r=vF;
  if(gh<0.72&&r<R+8){const th=atan2(vDy,vDx),gi=vI,gj=vJ;
    if(px>22){const c=aa(R-r,px),sp=line(abs(r-(R+3)),2.5,px);oE+=mix(0.76,0.55,c)*(1-0.8*sp);oH+=mix(0.2,0.48,c)*(1-sp);gLab='Glomerulus';return}
    if(r>R+5.5){gLab="Bowman's capsule";oE+=0.6;oH+=0.15;const n=16,t=(th/TAU+0.5)*n,k=floor(t),f=t-k-0.5;
      if(h2(k,gi*5+gj,83)<0.6)oH+=nucl(f*TAU/n*r,r-(R+6.8),4,1,1,0,px,1.9,0.2);return}
    const lob=0.9+0.1*vnoise(cos(th)*2.6+gi,sin(th)*2.6+gj,84),ex=vDx-2.5*cos(gh*50),ey=vDy-2.5*sin(gh*50);
    if(hyp(ex,ey)>(R+1)*lob){gLab='Urinary space';oE+=0.02;return}
    gLab='Glomerular tuft';
    voroB(x,y,10.5,0.9,85);const c=h2(vI,vJ,86);
    const cl=c<0.5?aa(mn(3.9,vB-1.2)-vF*0.82,px):0;
    oE+=mix(0.62,0.08,cl);oH+=0.06*(1-cl);if(cl>0&&h2(vI,vJ,87)<0.5)oR+=1.4*aa(3-vF,px);
    if(c>=0.5&&h2(vI,vJ,89)<0.85)oH+=nucl(vDx,vDy,2.6,2.4,1,0,px,1.95,0.3);
    return}
  voroB(x,y,56,0.8,90);
  const b=vB,ti=vI,tj=vJ,tt=h2(ti,tj,93),th2=atan2(vDy,vDx),sd=ti*13+tj,rr=vF,w=det(px,1.5,5),wl=det(px,40,150),bnx=vNx,bny=vNy;
  const inr=cellInr(ti,tj,56,0.8,90)-1.1,wob=1+0.3*(vnoise(cos(th2)*1.6+ti,sin(th2)*1.6+tj,96)-0.5);
  let E,H=0;
  if(b<1.1){gLab='Interstitium';E=0.32;H=0.05}
  else if(tt<0.66){gLab='Proximal tubule';const rl=inr*0.36*wob;
    if(rr<rl){E=0.55*sstep(rl-5,rl,rr)*(0.55+0.5*vnoise(x/1.3,y/1.3,96))}
    else{E=1.0*(1+0.14*(vnoise(x/1.7,y/1.7,96)-0.5)*det(px,0.6,3));H=0.03+mix(0.16,ringN(th2,rr,-rr,-inr*0.74,5+floor(tt*4.5),2.7,2.7,px,1.6,0.5,sd),w)}}
  else{gLab=tt<0.9?'Distal tubule':'Collecting duct';const rl=inr*0.55*wob;
    if(rr<rl)E=0.02;else{E=0.6;H=0.04+mix(0.22,ringN(th2,rr,-rr,-(rl+(inr-rl)*0.5),8+floor(tt*3),2.4,2.3,px,1.7,0.45,sd),w)}}
  if(px<5&&b<4){const m=rbcOn(x,y,px,b,bnx,bny,1.2,95,0.25)*1.5;if(m>0){gLab='Peritubular capillary';oR+=m;E*=1-m*0.6;H*=1-m*0.6}}
  oE+=mix(0.76,E,wl);oH+=mix(0.2,H,wl);
}
function renalMedulla(x,y,px,o){
  gLab='Renal medulla';
  const u=x*o.mx+y*o.my;let v=-x*o.my+y*o.mx,E=0.52,H=0.15;
  E+=0.2*(vnoise(u/2500,v/110,97)-0.5)*det(px,30,220);
  if(px<25){const w=det(px,5,25);
    v+=60*(vnoise(u/900,v/300,98)-0.5);
    const W=34,k=floor(v/W),t=v-k*W,e0=(h2(k,0,99)-0.5)*9,e1=(h2(k+1,0,99)-0.5)*9,dl=t-e0,dr=W+e1-t,de=dl<dr?dl:dr,ty=h2(k,1,100);
    const wall=ty<0.35?7.5:ty<0.6?2.2:ty<0.75?1.6:8.5;let e,h=0.03;
    if(de<0.9){e=0.3;gLab='Medullary interstitium'}
    else if(de>0.9+wall){e=0.03;h=0;if(ty>=0.6&&ty<0.75){gLab='Vasa recta';oR+=(px<5?rbcM(x,y,px,123,0.75)*1.3:0.5)*w}}
    else{gLab=ty<0.35?'Collecting duct':ty<0.6?'Thin limb of Henle':ty<0.75?'Vasa recta':'Thick ascending limb';
      e=ty<0.35?0.45:ty<0.6?0.4:ty<0.75?0.5:0.85;
      if(px<5){const cw=ty<0.35?9:ty<0.6?22:ty<0.75?24:10,side=dl<dr?k*2:k*2+1,q=u/cw+h2(side,2,124),j=floor(q),f=(q-j-0.5)*cw;
        h+=wall>5?nucl(f,de-0.9-wall*0.5,2.5,2.5,1,0,px,1.8,0.4):(h2(j,side,125)<0.6?nucl(f,de-0.9-wall*0.5,4.5,0.9,1,0,px,1.9,0.2):0)}
      else h+=0.25}
    E=mix(E,e,w);H=mix(H,h,w);
  }
  oE+=E;oH+=H;
}
function kidney(x,y,px,d,o){
  const dep=-d*1000,X=x/1000,Y=y/1000,ds=sdf(o.sin,X,Y);
  if(ds<0){gLab='Renal sinus';
    if(ds<-3.2){gLab='Renal pelvis';return}
    if(ds<-3.08){gLab='Urothelium';oE+=0.45;oH+=0.2;cellsN(x,y,px,9,0.8,2.6,1.7,0.4,78);return}
    if(ds<-2.3){gLab='Pelvic wall';fibro(x,y,px,0.55,77);return}
    fatLob(x,y,px);return}
  if(dep<60){gLab='Renal capsule';fibro(x,y,px,0.75,78);return}
  const ang=atan2(Y-o.cy,X-o.cx),ct=6800+2600*sstep(0.3,0.7,vnoise(cos(ang)*2.4+7,sin(ang)*2.4+7,79));
  if(dep>ct)renalMedulla(x,y,px,o);else renalCortex(x,y,px);
}
function thyroid(x,y,px,d){
  const dep=-d*1000;
  if(dep<70){gLab='Thyroid capsule';fibro(x,y,px,0.7,101);return}
  {const lr=hyp(x+24500,y-279000),lim=1300+500*vnoise(x/900,y/900,301)+160*vnoise(x/260,y/260,313);if(lr<lim){ptc(x,y,px,lim-lr);return}}
  gLab='Thyroid follicles';
  if(px<300){voroB(x,y,4200,0.8,102);if(vB<14&&px<40){gLab='Interlobular septum';fibro(x,y,px,0.65,103);return}}
  if(px>140){oE+=0.6+0.08*(vnoise(x/5000,y/5000,104)-0.5);oH+=0.17;return}
  voroB(x,y,235,0.85,105);
  const b=vB,r=vF,th=atan2(vDy,vDx),fi=vI,fj=vJ,h=h2(fi,fj,106),h3=h2(fi,fj,107),inr=cellInr(fi,fj,235,0.85,105);
  const ov=mx(0,r-inr),rb=b-0.6*ov*ov/inr,ep=6.4+2.6*h,st=2.7,bnx=vNx,bny=vNy,wl=det(px,40,140);let E,H;
  if(rb<st){gLab='Interfollicular stroma';E=0.27;H=0.05;if(b>=st&&px<6){voro(x,y,13,0.9,108);if(h2(vI,vJ,109)<0.3)H+=nucl(vDx,vDy,2.3,1.3,1,0,px,1.9,0.2)}}
  else if(rb<st+ep){gLab='Follicular epithelium';
    const n=Math.max(6,Math.round(TAU*(inr*1.12-st-ep*0.5)/7.4)),tf=(th/TAU+0.5)*n,ff=tf-floor(tf);
    E=0.58-0.2*line(mn(ff,1-ff)*TAU/n*r,0.32,px)*det(px,0.6,2.5)+0.22*line(st+ep-rb,0.5,px)*det(px,0.6,3);
    H=0.14+mix(0.5,ringN(th,r,rb,st+ep*0.55,n,mn(2.9,ep*0.42),2.8,px,1.75,0.45,fi*31+fj),det(px,1.5,5))}
  else{gLab='Colloid';E=0.42+0.5*h3;H=0.03+0.05*h;const edge=rb-st-ep;
    if(h<0.4){const k=aa(edge-(1.5+5*vnoise(cos(th)*2+fi,sin(th)*2+fj,110)),px);E=mix(0.02,E,k);H*=k}
    if(px<5&&edge<11&&h3>0.35){voro(x,y,9.5,0.9,111);if(h2(vI,vJ,112)<0.5){const m=aa(3.3-vF,px);E=mix(E,0.02,m);H=mix(H,0,m)}}
    if(h3<0.14&&px<8){const a=h*9,m=sstep(0.1,0.04,abs(sin((x*cos(a)+y*sin(a))/6.5)));E=mix(E,0.03,m)}}
  if(px<5&&b<6){const m=rbcOn(x,y,px,b,bnx,bny,0.5,113,0.5,2.5)*1.5;if(m>0){gLab='Capillary';oR+=m;E*=1-m*0.6;H*=1-m*0.6}}
  oE+=mix(0.6,E,wl);oH+=mix(0.17,H,wl);
}
function lung(x,y,px,d){
  const dep=-d*1000;
  if(dep<35){gLab='Visceral pleura';oE+=0.62;oH+=0.1;return}
  gLab='Alveoli';
  if(px<1500){voro(x,y,5200,0.85,91);const h=h2(vI,vJ,92);
    if(h<0.78){const R=190+430*h,r=vF,th=atan2(vDy,vDx),sd=vI*17+vJ;
      if(r<R){
        const Rl=R*(0.58+0.07*sin(7*th+h*30));
        if(r<Rl){gLab='Bronchiole lumen';return}
        if(px>30){oE+=0.7;oH+=0.3;gLab='Bronchiole';return}
        if(r<Rl+20){gLab='Bronchiolar epithelium';oE+=0.55;oH+=0.1;const n=Math.round(TAU*Rl/6.4);oH+=mix(0.6,ringN(th,r,r-Rl,12.5,n,3.6,2.1,px,1.9,0.3,sd),det(px,1.5,6));
          if(r<Rl+2.2&&px<0.7)oE+=0.3*(0.5+0.5*sin(th*Rl/0.45));return}
        if(r<R*0.84){gLab='Bronchiolar smooth muscle';smusL(th*r,r,px);return}
        gLab='Peribronchiolar adventitia';fibro(x,y,px,0.5,125);
        const k=sstep(0.6,0.75,vnoise(x/45,y/45,93));if(k>0)oK+=k*2.2*(0.35+0.65*sstep(0.35,0.6,vnoise(x/3.2,y/3.2,126)));
        return}
      const a2=h*70,Ra=R*0.55,ax=vDx-(R+Ra+6)*cos(a2),ay=vDy-(R+Ra+6)*sin(a2),ra=hyp(ax,ay);
      if(ra<Ra){gOrg='Pulmonary artery';if(ra<Ra*0.62){blood(x,y,px);return}
        if(ra<Ra*0.62+2){gLab='Endothelium';oE+=0.4;oH+=0.5;return}
        gLab='Arterial wall';smusL(atan2(ay,ax)*ra,ra,px);return}
    }}
  let E=0.1,H=0.035,R=0.03;
  if(px<70){const wl=det(px,12,70);
    const xa=x+34*(vnoise(x/95,y/95,131)-0.5),ya=y+34*(vnoise(x/95,y/95,132)-0.5);
    voro(xa,ya,820,0.8,95);const duct=vF<240?1:0;
    voroB(xa,ya,215,0.95,94);const b=vB,bnx=vNx,bny=vNy;
    const open=duct&&b<22?0:1,m=line(b,2.7,px)*open;let e=0.7*m,hh=0.02*m,rr=0;
    if(px<6&&b<9&&open){const w=det(px,2,6);
      const rc=rbcOn(xa,ya,px,b,bnx,bny,1.3,96,0.42)*1.5*w;
      voro(xa,ya,11,0.9,97);let nn=0;if(h2(vI,vJ,127)<0.5&&abs(b+vDx*bnx+vDy*bny)<2.2)nn=nucl(vDx,vDy,2.7,2.3,1,0,px,1.9,0.3)*w;
      if(m>0.5||rc>0.3||nn>0.3)gLab='Alveolar septum';
      e=mx(e,0.5*c01(nn));hh+=nn;rr=rc*(1-c01(nn));e*=1-0.5*c01(rc)}
    else if(px<6&&b>14){voro(x,y,170,0.9,128);if(h2(vI,vJ,129)<0.13&&vF<8){gLab='Alveolar macrophage';const c=aa(7.5-vF,px);e=0.4*c;hh=nucl(vDx-1.5,vDy+1,3,2.6,1,0,px,1.6,0.6);oK+=c*0.9*sstep(0.55,0.7,vnoise(x/1.6,y/1.6,130))}}
    E=mix(E,e,wl);H=mix(H,hh,wl);R=mix(R,rr,wl);
  }
  oE+=E;oH+=H;oR+=R;
}
function cardL(u,v,px){
  let E=0.97,H=0.09;
  if(px<10){const d=det(px,2.5,10);v+=26*(vnoise(u/260,v/140,131)-0.5)+7*sin(u/90+3*vnoise(u/400,v/60,142));
    const W=17.5,k=floor(v/W),t=v-k*W,e0=(h2(k,0,132)-0.5)*5,e1=(h2(k+1,0,132)-0.5)*5,dl=t-e0,dr=W+e1-t,de=dl<dr?dl:dr;
    const gap=line(de,0.7,px)*(0.4+0.6*sstep(0.35,0.6,vnoise(u/40,k,133)));
    E=mix(E,0.2,gap*d);
    if(px<5){const w=det(px,2,5),Ls=64,q=u/Ls+h2(k,2,134),j=floor(q),f=(q-j-0.5)*Ls,mid=(dl-dr)*0.5;
      let hn=0;if(h2(j,k,135)<0.78){hn=nucl(f,mid,6.2,2.5,1,0,px,1.6,0.6);E=mix(E,0.6,sstep(13,7,abs(f))*sstep(4,2,abs(mid))*w)}
      H=mix(H,hn,w);
      if(px<1.4)E*=1+0.35*line(abs(abs(f)-Ls*0.5),0.45,px)*aa(de-1.5,px);        // intercalated discs
      if(px<0.9)E*=1+0.08*sin(u*TAU/2.2)*det(px,0.35,0.9);
      if(gap>0.4&&px<3)oR+=rbcM(u,v,px,136,0.25)*gap;
    }}
  oE+=E;oH+=H;
}
function cardX(x,y,px){
  let E=0.97,H=0.09;
  if(px<10){const d=det(px,2.5,10);voroB(x,y,17.5,0.8,137);E=mix(E,0.2,line(vB,0.65,px)*d);
    if(px<5){const w=det(px,2,5);let hn=0;if(h2(vI,vJ,138)<0.3){hn=nucl(vDx,vDy,2.7,2.6,1,0,px,1.6,0.6);E=mix(E,0.65,sstep(5,3,vF)*w)}
      H=mix(H,hn,w);E*=1+0.1*(vnoise(x/1.2,y/1.2,139)-0.5)*det(px,0.4,1.2)}}
  oE+=E;oH+=H;
}
function myocardium(x,y,px){
  gLab='Myocardium';
  const w=vnoise(x/2600,y/2600,101);
  if(px<40&&(abs(w-0.4)<0.0022||abs(w-0.7)<0.0022)){gLab='Perimysial septum';fibro(x,y,px,0.45,140);return}
  if(w<0.4)cardL(x*0.86+y*0.5,-x*0.5+y*0.86,px);
  else if(w<0.7)cardL(x*0.64-y*0.77,x*0.77+y*0.64,px);
  else cardX(x,y,px);
}
function heart(x,y,px,d){
  const dep=-d*1000;
  if(dep<25){gLab='Epicardium';oE+=0.55;oH+=0.2;return}
  if(dep<1400*(0.6+0.8*vnoise(x/9000,y/9000,141))){gOrg='Epicardial fat';fatLob(x,y,px);return}
  myocardium(x,y,px);
}
function chamber(x,y,px,d,o){
  if(d>0){gLab='Endocardium';oE+=0.5;oH+=0.12;return}
  gOrg=o.name;blood(x,y,px);
}
// ----- nervous system -----
function whiteM(x,y,px){
  gLab='White matter';
  let E=0.56,H=0.05;
  if(px<12){const d=det(px,2.5,12),w=vnoise(x/1800,y/1800,113);
    const n=w<0.5?vnoise(x/38,y/5,114):vnoise(x/5,y/38,114);E*=1+0.28*(n-0.5)*d;
    voro(x,y,17,0.9,117);
    if(h2(vI,vJ,118)<0.4){E=mix(E,0.22,sstep(4.6,3,vF)*det(px,1.5,5));H=mix(H,nucl(vDx,vDy,2.3,2.2,1,0,px,2.1,0.1),det(px,2,6))}else H*=1-det(px,2,6)}
  oE+=E;oH+=H;
}
function cortexG(x,y,px,dp){ // dp = um below the pia
  gLab='Cerebral cortex';
  let E=0.34,H=0.12;
  if(px<14){const w=det(px,3,14);E*=1+0.16*(vnoise(x/2.6,y/2.6,119)-0.5)*det(px,0.6,3);let hn=0;
    if(dp>230){voro(x,y,46,0.9,113);const h=h2(vI,vJ,114);
      if(h<0.62){const big=dp>900&&dp<2000?1.3:1,sz=(5+4.5*h2(vI,vJ,115))*big,th=atan2(vDy,vDx),rp=vF*(1+0.22*cos(3*th+h*20));
        const c=aa(sz-rp,px);if(c>0){gLab=sz>9?'Pyramidal neuron':'Neuron';E=mix(E,0.6,c*w);hn=0.3*c+nucl(vDx,vDy,mn(4.4,sz*0.55),mn(4.2,sz*0.52),1,0,px,1.25,1)}}}
    voro(x,y,24,0.9,116);const g=h2(vI,vJ,120);
    if(g<0.3){const rr=2.2+0.7*g*3;hn=mx(hn,nucl(vDx,vDy,rr,rr*0.92,1,0,px,2,0.15))}
    if(px<6){voro(x,y,130,0.9,121);if(h2(vI,vJ,122)<0.4&&vF<5){gLab='Capillary';if(vF>3.4){E=0.5;hn=0.4}else{E=0.05;oR+=1.2*aa(2.9-vF,px)*(h2(vI,vJ,143)<0.5?1:0)}}}
    H=mix(H,hn,w);
  }
  oE+=E;oH+=H;
}
function csf(x,y,px){gLab='Subarachnoid space';
  if(px<60){const n=vnoise(x/90,y/90,144);oE+=0.3*sstep(0.62,0.7,n)*det(px,10,60)}}
function cerebrum(x,y,px,d,o){
  const X=x/1000,Y=y/1000;let dep=-d;
  if(dep<0.45){csf(x,y,px);return}
  dep-=0.45;let dc=dep;
  if(o.fiss&&Y<56){const f=abs(X)-0.5;if(f<0){csf(x,y,px);return}if(f<dc)dc=f}
  if(dep<o.sh.band-3.5){
    const s=sarc(o.sh,X,Y),P=o.sP,k=floor(s/P),sj=(k+0.5)*P+(h2(k,0,111)-0.5)*P*0.45,dpS=6.5+9*h2(k,1,112),ds=abs(s-sj)*(1-dep/78);
    const q=dep<dpS?ds-(0.16+0.75*(1-dep/dpS)*(1-dep/dpS)):hyp(ds,dep-dpS)-0.16;
    if(q<0){csf(x,y,px);return}
    if(q<dc)dc=q;
  }else if(dc>3)dc=9;
  if(dc<0.012){gLab='Pia mater';oE+=0.5;oH+=0.25;return}
  if(dc<2.8)cortexG(x,y,px,dc*1000);else whiteM(x,y,px);
}
function purkinje(du,dv,px){ // du along the layer, dv across (um), centred on the soma
  const c=aa((1-hyp(du/8.5,dv/11))*8.5,px);if(c<=0)return 0;
  gLab='Purkinje cell';oE=mix(oE,0.66,c);oH=mix(oH,0.16+nucl(du,dv+1.5,4.7,4.5,1,0,px,1.2,1),c);return c;
}
function cerebellum(x,y,px,d,o){
  const X=x/1000,Y=y/1000,dx=(X-o.cx)*o.sg,dy=Y-o.cy,r=hyp(dx,dy),ds=-d;
  if(ds<0.03){gLab='Pia mater';oE+=0.45;oH+=0.2;return}
  const t0=atan2(dy,dx),th=t0+0.09*(vnoise(r/3.2,t0*4,145)-0.5);
  // fissures at six nested levels keep each folium a couple of millimetres wide
  let m=1e9,side=0;
  for(let l=0;l<6;l++){const N=6<<l,a=th*N/TAU,k=Math.round(a);if(l>0&&!(k&1))continue;
    const lat=abs(a-k)*TAU*r/N,st=1.7*N/TAU*(0.8+0.45*h2(k,l,146)),ml=r>st?lat:hyp(lat,st-r);
    if(ml<m){m=ml;side=(k*8+l)*2+(a>k?1:0)}}
  m-=0.04;let along=r*1000;
  if(ds-0.03<m){m=ds-0.03;along=th*r*1000;side=99999}
  if(m<0){gLab='Fissure';return}
  const um=m*1000;
  if(um<300){gLab='Molecular layer';oE+=0.4*(1+0.1*(vnoise(x/3,y/3,148)-0.5)*det(px,0.6,3));cellsN(x,y,px,30,0.28,2.2,1.9,0.2,149)}
  else if(um<610){gLab='Granular layer';oE+=0.26;
    if(px<12){voro(x,y,34,0.9,150);if(vF<7.5&&h2(vI,vJ,151)<0.6){oE+=0.12;oH+=0.05}else cellsN(x,y,px,6.5,0.86,2.45,2.25,0.1,152)}else oH+=1.05}
  else whiteM(x,y,px);
  if(px<7&&um>280&&um<325){const q=along/72+h2(side,3,153),j=floor(q);if(h2(j,side,154)<0.85)purkinje((q-j-0.5)*72,um-303,px)}
}
function brainstem(x,y,px,d){
  if(-d<0.03){gLab='Pia mater';oE+=0.45;oH+=0.2;return}
  const n=0.65*vnoise(x/3200,y/3200,155)+0.35*vnoise(x/1100+9,y/1100+4,159);
  if(n>0.58)cortexG(x,y,px,1200);else whiteM(x,y,px);
}
function ventricle(x,y,px,d){
  const g=d*1000;if(g<0){gLab='Lateral ventricle';return}
  gLab='Ependyma';oE+=0.5;oH+=0.1;cellsN(x,y,px,7,0.85,2.4,1.8,0.3,156);
}
// ----- lymphoid -----
function follicle(x,y,px,r,R,gc){ // lymphoid follicle of radius R, with or without a germinal centre
  if(gc&&r<R*0.55){gLab='Germinal centre';oE+=0.3;
    if(px<8){voro(x,y,85,0.9,157);if(vF<9&&h2(vI,vJ,158)<0.5){gLab='Tingible body macrophage';oE-=0.22;if(vF<3)oH+=1.5;return}}
    cellsN(x,y,px,8.2,0.8,3.1,1.35,0.6,159);return}
  gLab=gc?'Mantle zone':'Lymphoid follicle';oE+=0.25;cellsN(x,y,px,6.3,0.9,2.45,2.3,0.05,160);
}
function spleen(x,y,px,d){
  const dep=-d*1000;
  if(dep<110){gLab='Splenic capsule';fibro(x,y,px,0.78,161);return}
  const tr=abs(vnoise(x/2600,y/2600,162)-0.5);
  if(tr<0.012&&px<120){gLab='Trabecula';fibro(x,y,px,0.75,163);return}
  if(px<900){voro(x,y,1350,0.85,164);const h=h2(vI,vJ,165),R=230+190*h2(vI,vJ,166);
    if(h<0.72&&vF<R){gOrg='Spleen · white pulp';
      const ax=vDx-R*0.5*cos(h*40),ay=vDy-R*0.5*sin(h*40),ra=hyp(ax,ay);
      if(ra<20&&px<12){gLab='Central arteriole';if(ra<8)oR+=1.2*rbcM(x,y,px,167,0.8);else{oE+=0.85;oH+=0.25}return}
      if(px>40){oE+=0.26;oH+=1.05;return}
      follicle(x,y,px,vF,R,h<0.36);return}
    if(h<0.72&&vF<R+70){gLab='Marginal zone';oE+=0.3;oR+=0.2;cellsN(x,y,px,7.4,0.75,2.6,1.9,0.3,168);return}}
  gLab='Red pulp';
  if(px>8){oE+=0.3;oH+=0.4;oR+=0.52;return}
  const w=det(px,2.5,8);voro(x,y,8,0.92,169);const t=h2(vI,vJ,170);let H=0,R=0;
  if(t<0.5)R=1.4*aa(3.3-vF,px)*(0.7+0.3*sstep(0.1,0.8,vF/3.3));else if(t<0.84)H=nucl(vDx,vDy,2.6,2.4,1,0,px,2,0.25);
  oE+=0.3;oH+=mix(0.4,H,w);oR+=mix(0.52,R,w);
}
function lymphNode(x,y,px,d,o){
  const dep=-d*1000;
  if(dep<45){gLab='Capsule';fibro(x,y,px,0.75,171);return}
  if(dep<85){gLab='Subcapsular sinus';oE+=0.12;cellsN(x,y,px,14,0.3,2.6,1.6,0.5,172);return}
  if(dep<1500){voro(x,y,820,0.8,173);const h=h2(vI,vJ,174);
    if(h<0.8&&vF<300){if(px>40){oE+=0.26;oH+=h<0.5?0.85:1.05;gLab='Lymphoid follicle';return}follicle(x,y,px,vF,300,h<0.5);return}
    gLab='Paracortex';oE+=0.28;cellsN(x,y,px,6.8,0.85,2.5,2.1,0.15,175);return}
  const n=vnoise(x/260,y/260,176);
  if(n>0.5){gLab='Medullary sinus';oE+=0.12;cellsN(x,y,px,13,0.3,2.7,1.6,0.5,177)}
  else{gLab='Medullary cord';oE+=0.3;cellsN(x,y,px,6.8,0.85,2.5,2.1,0.2,178)}
}
// ----- exocrine/endocrine -----
function pancreas(x,y,px,d){
  const dep=-d*1000;
  if(dep<30){gLab='Capsule';fibro(x,y,px,0.6,179);return}
  if(px<400){voroB(x,y,2600,0.85,180);const b=vB;
    if(b<26){if(px<60){gLab='Interlobular septum';if(vnoise(x/300,y/300,181)>0.55)fat(x,y,px);else fibro(x,y,px,0.5,182);return}oE+=0.4;oH+=0.05;return}}
  gLab='Exocrine pancreas';
  if(px>180){oE+=0.74;oH+=0.4;return}
  voro(x,y,1150,0.9,183);const hi2=h2(vI,vJ,184),Ri=55+80*h2(vI,vJ,185);
  if(hi2<0.6&&vF<Ri){gLab='Islet of Langerhans';
    if(px>25){oE+=0.38;oH+=0.3;return}
    const cap=abs(vnoise(x/38,y/38,186)-0.5);
    if(cap<0.035){gLab='Islet capillary';oE+=0.1;if(px<5)oR+=rbcM(x,y,px,187,0.5)*1.3;return}
    oE+=0.4;oH+=0.04;cellsN(x,y,px,9.6,0.85,2.6,1.35,0.5,188);return}
  const wl=det(px,40,180);
  voroB(x,y,36,0.85,189);const b=vB,th=atan2(vDy,vDx),r=vF,sd=vI*11+vJ,dh=h2(vI,vJ,190);let E,H;
  if(dh<0.035&&cellInr(vI,vJ,36,0.85,189)>13){gLab='Intralobular duct';
    if(b>11){E=0.03;H=0}else if(b>3){E=0.45;H=0.08+mix(0.35,ringN(th,r,b,6.5,9,2.3,2.2,px,1.8,0.4,sd),det(px,1.5,5))}else{E=0.5;H=0.05}}
  else if(b<0.8){E=0.35;H=0.05}
  else{gLab='Pancreatic acinus';const basal=sstep(9.5,4,b);
    E=mix(1.05,0.55,basal)*(1+0.18*(vnoise(x/1.3,y/1.3,191)-0.5)*det(px,0.5,2.5));
    H=0.42*basal+mix(0.3,ringN(th,r,-r,-(cellInr(vI,vJ,36,0.85,189)*0.74),6+floor(dh*30)%2,2.5,2.5,px,1.8,0.4,sd),det(px,1.5,5));
    if(r<2.2){E=0.1;H=0}}
  oE+=mix(0.74,E,wl);oH+=mix(0.4,H,wl);
}
function adrenal(x,y,px,d,o){
  const dep=-d*1000;
  if(dep<55){gLab='Adrenal capsule';fibro(x,y,px,0.75,192);return}
  const X=x/1000,Y=y/1000,s=px<60?sarc(o.sh,X,Y)*1000:0;
  if(dep<190){gLab='Zona glomerulosa';oE+=0.5;oH+=0.2;
    if(px<12){voroB(s,dep,26,0.8,193);if(vB<1){oE-=0.25}else cellsN(x,y,px,8.2,0.85,2.5,1.8,0.3,194)}else oH+=0.45;return}
  if(dep<1150){gLab='Zona fasciculata';
    if(px>14){oE+=0.26;oH+=0.2;return}
    voroB(s*1.0,dep*0.62,15,0.75,195);const sinus=aa(0.4+2.2*sstep(0.45,0.9,abs(vNx))-vB,px);
    const fo=px<2?0.5+0.9*sstep(0.35,0.6,vnoise(x/2.1,y/2.1,196)):1;
    oE+=mix(0.3*fo,0.08,sinus);oH+=0.03+nucl(vDx,vDy/0.62,2.6,2.5,1,0,px,1.8,0.4)*(1-sinus);
    if(sinus>0.5&&px<4)oR+=rbcM(x,y,px,197,0.3);return}
  if(dep<1500){gLab='Zona reticularis';oE+=0.85;oH+=0.06;
    if(px<12){cellsN(x,y,px,11,0.9,2.5,1.8,0.3,198);oY+=0.5*sstep(0.6,0.75,vnoise(x/2,y/2,199))*det(px,0.8,4)}else oH+=0.25;return}
  gLab='Adrenal medulla';
  if(px<10){const v=abs(vnoise(x/120,y/120,200)-0.5);if(v<0.03){gLab='Medullary vein';oR+=rbcM(x,y,px,203,0.6)*1.2;oE+=0.05;return}}
  oE+=0.45*(1+0.2*(vnoise(x/2,y/2,204)-0.5)*det(px,0.6,3));oH+=0.3;cellsN(x,y,px,15,0.9,3.3,1.5,0.6,205);
}
function ptc(x,y,px,din){ // an incidental papillary microcarcinoma; din = um inside its edge
  gOrg='Thyroid · papillary microcarcinoma';
  if(din<170){gLab='Sclerotic stroma';fibro(x,y,px,0.9,302);return}
  if(px>40){gLab='Papillary carcinoma';oE+=0.33;oH+=0.4;return}
  voro(x,y,330,0.9,303);
  if(h2(vI,vJ,304)<0.3&&vF<17){gLab='Psammoma body';oH+=1.05+0.5*sin(vF*TAU/4.2)*det(px,0.8,3);oE+=0.25;return}
  const wx=x+44*(vnoise(x/170,y/170,305)-0.5),wy=y+44*(vnoise(x/170,y/170,306)-0.5),k=1/64,e=2.5;
  const n=vnoise(wx*k,wy*k,307)-0.5,gx=(vnoise((wx+e)*k,wy*k,307)-0.5-n)/e,gy=(vnoise(wx*k,(wy+e)*k,307)-0.5-n)/e;
  const dc=abs(n)/(hyp(gx,gy)+1e-5),core=5+4*vnoise(x/130,y/130,308);
  if(dc<core){gLab='Fibrovascular core';oE+=0.5;if(dc<2.4&&px<5)oR+=rbcM(x,y,px,309,0.5)*1.2;cellsN(x,y,px,16,0.3,2.2,1.9,0.2,310);return}
  if(dc<core+14.5){gLab='Optically clear, overlapping nuclei';oE+=0.5;oH+=0.06;
    voro(x,y,6.6,0.95,311);const a=h2(vI,vJ,312)*PI,ca=cos(a),sa=sin(a),u=(vDx*ca+vDy*sa)/4.3,v=(vDy*ca-vDx*sa)/3.1,q=hyp(u,v),m=aa((1-q)*3.1,px);
    let h=0.3+1.5*sstep(0.68,0.98,q);if(px<0.8&&abs(v)<0.085&&abs(u)<0.72)h=1.5;        // nuclear groove
    oH+=mix(0.55,h*m,det(px,1,4));return}
  gLab='Papillary carcinoma';oE+=0.03;
}
function parathyroid(x,y,px,d){
  const dep=-d*1000;
  if(dep<35){gLab='Capsule';fibro(x,y,px,0.7,314);return}
  if(px>60){oE+=0.3;oH+=0.62;gLab='Chief cells';return}
  voroB(x,y,72,0.9,315);
  if(h2(vI,vJ,316)<0.24&&vB>0.9){gLab='Stromal fat';oE+=0.03;return}
  voro(x,y,460,0.9,317);
  if(h2(vI,vJ,318)<0.35&&vF<95){gLab='Oxyphil cells';oE+=0.9*(1+0.15*(vnoise(x/1.5,y/1.5,319)-0.5)*det(px,0.5,2.5));cellsN(x,y,px,13,0.9,2.3,2,0.1,320);return}
  gLab='Chief cells';oE+=0.3;oH+=0.05;cellsN(x,y,px,8.4,0.92,2.5,1.9,0.3,321);
  if(px<6){voro(x,y,95,0.9,322);if(h2(vI,vJ,323)<0.4&&vF<5){gLab='Capillary';oR+=1.2*aa(3-vF,px)}}
}
