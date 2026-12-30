// ===== parenchymal organs =====
function livQ(x,y){voro3(x,y,1150,0.55,63);return vF3-vF} // liver lobules: small where three lobules meet, which is where the portal tracts sit
// A portal tract sits at a meeting of three lobules. Use the circumcentre
// of their three central veins, the point equidistant from all three. The
// same nine sites as livQ cover the current square and the rim needed for
// complete triads at its edges. Cache only the geometry, never the tissue.
const tractCache={i:1e9,j:1e9,groups:[]};
function tractGroups(){
  const t=tractCache,p=lobSites;
  if(t.i===siteI&&t.j===siteJ)return t.groups;
  t.i=siteI;t.j=siteJ;
  const pts=[];
  for(let i=0;i<14;i+=2)for(let j=i+2;j<16;j+=2)for(let k=j+2;k<18;k+=2){
    const a=p[j]-p[i],b=p[j+1]-p[i+1],c=p[k]-p[i],d=p[k+1]-p[i+1],det2=2*(a*d-b*c);
    if(abs(det2)<1e-6)continue;
    const u=a*a+b*b,v=c*c+d*d,x=p[i]+(u*d-v*b)/det2,y=p[i+1]+(a*v-c*u)/det2;
    if(x< -0.14||x>1.14||y< -0.14||y>1.14)continue;
    const r=hyp(x-p[i],y-p[i+1]);
    let valid=true;
    for(let m=0;m<18;m+=2)if(m!==i&&m!==j&&m!==k&&hyp(x-p[m],y-p[m+1])<r){valid=false;break}
    if(!valid)continue;
    const X=(x+t.i)*1150,Y=(y+t.j)*1150,h=hi(Math.round(X),Math.round(Y),66),ang=TAU*(h&255)/256;
    pts.push({x:X,y:Y,c:cos(ang),s:sin(ang),h})
  }
  // Near a four-way junction two vertices may share a single tract.
  return t.groups=pts.filter(a=>!pts.some(b=>(b.h<a.h||b.h===a.h&&b.x<a.x)&&hyp(a.x-b.x,a.y-b.y)<105))
}
// Keep each erythrocyte whole inside the lumen. The same radial coordinates
// describe the vessel wall and the permissible centres of cells in the pool.
function lobularBlood(u,v,px,R,sd,occ){
  const w=det(px,2,6);
  let red=0;
  if(w){
    voro2(u,v,8,0.42,sd);
    if(vF<5&&h2(vI,vJ,sd+1)<occ&&hyp(u-vDx,v-vDy)<R-4)
      red=redFree(vDx,vDy,px,3.4,hi(vI,vJ,sd+2));
    if(vF2<5&&h2(wI,wJ,sd+1)<occ&&hyp(u-wDx,v-wDy)<R-4)
      red=mx(red,redFree(wDx,wDy,px,3.4,hi(wI,wJ,sd+2)))
  }
  oR+=mix(0.32*occ,1.35*red,w);oE+=0.04
}
// Shared by local triads and the larger profiles beside the cut ducts.
function portalVenule(x,y,px,r,R,h){
  gLab='Portal venule';
  if(r<R-3){lobularBlood(x,y,px,R-3,h,0.38);return}
  oE+=0.51;
  const w=det(px,1.4,5);oH+=0.03+mix(0.18,w?wallRow(atan2(y,x),R-1.5,Math.round(R/3),r-R+1.5,0.15,4.8,0.97,px,1.72,0.24,h,0.88):0,w)
}
// The limiting plate is irregular, even when the underlying boundary
// between lobules is straight. Every group lies inside the inner margin.
function tractEdge(x,y,q){
  return q+7*speck(x/26,y/26)+3*speck(y/10,x/10)
}
function portal(x,y,px,dep,margin,o){
  gLab='Portal tract';
  for(const t of tractGroups()){
    const dx=x-t.x,dy=y-t.y;
    if(dx*dx+dy*dy>2500||(margin<150&&o.sheath(t.x,t.y)<55)||(dep<150&&sdf(o.sh,t.x/1000,t.y/1000)>-0.095))continue;
    // The largest, thin-walled profile is venous. An arteriole and a
    // cuboidal duct lie beside it in the same loose connective tissue.
    const h=t.h,u=t.c*dx+t.s*dy,v=(t.c*dy-t.s*dx)*(h&256?1:-1),w=det(px,1.4,5);
    const X=(u+16)*(1+0.25*((h>>>9)&31)/31),Y=v*(0.83+0.26*((h>>>14)&31)/31);
    const r=hyp(X,Y),R=22+4*((h>>>19)&15)/15;
    if(r<R)return portalVenule(X,Y,px,r,R,h);
    const a=u-24-3*h2(h,0,67),b=v-(v>0?1:-1)*(15.5+3*h2(h,1,67)),s=hyp(a,b);
    if(v>0&&s<13+2*((h>>>23)&15)/15){
      gLab='Bile duct';
      if(s<5){oE+=0.035;return}
      oE+=0.46;oH+=0.09+mix(0.29,ringN(atan2(b,a),s,s,9.5,9,2.45,2.18,px,1.85,0.39,h+3),w);return
    }
    if(v<=0&&s<13+2*(h>>>27)/31){
      gLab='Hepatic arteriole';
      if(s<6){oE+=0.05;if((h&7)!==0)oR+=mix(0.21,1.32*redFree(a-t.s,b-t.c,px,3.25,h),w);return}
      const th=atan2(b,a);
      oE+=s<8.5?0.46:0.89;
      oH+=0.065+mix(0.2,w?wallRow(th,7.2,3,s-7.2,0.1,3.5,0.9,px,1.8,0.22,h+5,1)+wallRow(th,10.95,5,s-10.95,0.6,4.6,1.16,px,1.82,0.28,h+7,0.96):0,w);
      if(pathOn('amyloid')&&s>8&&h2(h,1,4730)<0.69){
        const m=aa(s-8.45-1.4*vnoise(x/9,y/9,4731),px+0.65);
        amyloidDeposit(x,y,px,m);
        if(m>0.5)gLab='Amyloid · hepatic arteriole'
      }
      return
    }
  }
  fibro(x,y,px,0.72,69);
  // Keep the scattered round cells inside the tract and off the three
  // profiles. The clear margin is evaluated at each cell centre.
  const w=det(px,1.4,5);
  oH+=0.024*(1-w);
  if(w&&voro(x,y,11,0.75,70)<3&&h2(vI,vJ,71)<0.22){
    const u=vDx,v=vDy,X=x-u,Y=y-v;
    if(tractEdge(X,Y,livQ(X,Y))<100&&!tractGroups().some(t=>hyp(t.x-X,t.y-Y)<51))
      oH+=w*nucl(u,v,2.3,2.15,1,0,px,2.1,0.05)
  }
}
function centralVein(x,y,px,lx,ly,r,cv,sd){
  gLab='Central vein';
  if(r<cv-1.3){lobularBlood(lx,ly,px,cv-1.3,sd,0.17);return}
  const w=det(px,2,6),n=w?wallRow(atan2(ly,lx),cv+0.15,Math.round(TAU*cv/17),r-cv-0.15,0.12,5.2,1.09,px,1.82,0.23,sd,0.9):0;
  // Continue the adjacent sinusoid through the thin wall, sparing each
  // endothelial nucleus. Test the same mouth all the way across the rim.
  let open=0;
  if(px<12){
    const dx=lx*(cv+2.2)/r,dy=ly*(cv+2.2)/r,X=x-lx+dx,Y=y-ly+dy;
    const depth=sinusDepth(X,Y,dx,dy,cv+2.2,30,0,0);
    open=aa(-depth,px+1.32)*(1-c01(n))
  }
  if(n>0.69&&px<=2)gLab='Central vein endothelium';
  else if(open>0.48)gLab='Hepatic sinusoid';
  oE+=mix(0.54,0.1,open);oH+=0.055+mix(0.22,n,w)
}
// Keep the existing channels in place as the circumference grows. A new set opens
// gradually halfway between them. The displacement is shared by successive generations.
function sinusRun(lx,ly,r,bend){
  const l=Math.log2(mx(1,r/43)),k=floor(l),n=16<<k,pitch=TAU*r/n;
  const a=atan2(ly,lx)*n/TAU+bend/pitch,j=Math.round(a);
  // Keep measuring to the old branch until the new one is closer.
  // Otherwise the depth jumps at the midpoint and cuts off deposits.
  const d=abs(a-j)*pitch;
  if(!(j&1))return d;
  const f=1-sstep(0,0.64,l-k);
  return mn(pitch-d,d+pitch*f*f*f*f);
}
function sinusDepth(x,y,lx,ly,r,sep,wx,wy){
  const bend=12*speck(x*0.023,y*0.023)+2.94*speck(y*0.077+32,x*0.077);
  const w=2.85+1.62*speck(x*0.045+63,y*0.045);
  let depth=sinusRun(lx,ly,r,bend)-w;
  // Each lobule's channels can cross the divide a few microns. On either side the
  // same pair of channel walls meets, even when the nearest central vein changes.
  if(sep<24){
    const peer=sinusRun(wx,wy,r+sep,bend)-w+0.54*sep;
    const m=mx(0,1-abs(peer-depth)*0.4);
    depth=mn(depth,peer)-0.625*m*m;
  }
  const link=abs(speck(x*0.026+27,y*0.026))*32+5.5*speck(y*0.019+8,x*0.019);
  const c=mx(0,1-abs(link-depth)/3.6);
  return mn(depth,link)-0.9*c*c;
}
// Local samples of the same wall for fitting a cell. Only the two closest central
// veins can exchange places here. Portal tracts occupy the three-way junctions.
function sinusProbe(x,y,ax,ay,bx,by){
  const u=x-ax,v=y-ay,r=hyp(u,v),s=x-bx,t=y-by,r2=hyp(s,t);
  return r<=r2?sinusDepth(x,y,u,v,r,r2-r,s,t):sinusDepth(x,y,s,t,r2,r-r2,u,v);
}
const livCells=new Float64Array(16*16*12);
function sinusFit(i,j,k){
  const C=livCells,h=hi(i,j,76);
  C[k]=i;C[k+1]=j;C[k+2]=0;
  const a=(i+0.5)*10+((h&255)/256-0.5)*3.2,b=(j+0.5)*10+(((h>>>8)&255)/256-0.5)*3.2;
  let x=0.8*a-0.6*b,y=0.6*a+0.8*b;
  voro3(x,y,1150,0.55,63);
  if(vF3-vF<131||vF<43+26*h2(vI,vJ,64))return;
  const ax=x-vDx,ay=y-vDy,bx=x-wDx,by=y-wDy;
  let d=sinusDepth(x,y,vDx,vDy,vF,vF2-vF,wDx,wDy);
  const red=d<-0.88&&(h>>>16)<43000;
  if(!red&&((h>>>16)<27900||d>2.55||d< -2.3))return;
  // Project a lining nucleus onto the actual wall. Estimate its tangent there, including
  // where the channel turns or joins another. Red cells move towards the open side.
  let nx=0,ny=0,slope=0,travel=0;
  for(let p=0;p<2;p++){
    nx=sinusProbe(x+1.08,y,ax,ay,bx,by)-sinusProbe(x-1.08,y,ax,ay,bx,by);
    ny=sinusProbe(x,y+1.08,ax,ay,bx,by)-sinusProbe(x,y-1.08,ax,ay,bx,by);
    const l=hyp(nx,ny);slope=l/2.16;
    if(slope<0.24){
      if(!red)return;
      const f=1/hyp(x-ax,y-ay);nx=(y-ay)*f;ny=(ax-x)*f;
    }else{nx/=l;ny/=l}
    const shift=red?c01((d+2.58)/mx(0.82,slope))*1.02:(d-0.06)/slope;
    travel+=abs(shift);
    if(travel>2.55)return;
    x-=shift*nx;y-=shift*ny;
    d=sinusProbe(x,y,ax,ay,bx,by);
    if(red||abs(shift)<0.25)break;
  }
  if(red?d>-1.24:abs(d)>0.46)return;
  const z=hi(i,j,77),r=(z&255)/255;
  let skew=0,curve=0;
  if(!red){
    // Fit a single arc through the centre and two wall samples. Do not let a side
    // branch pull individual pixels of the nucleus onto a second wall.
    const u=2.72*ny,v=2.72*nx;
    const left=sinusProbe(x-u,y+v,ax,ay,bx,by),right=sinusProbe(x+u,y-v,ax,ay,bx,by);
    if(abs(left)>1.72||abs(right)>1.72)return;
    const f=1/mx(0.66,slope);
    skew=mx(-0.28,mn(0.28,(right-left)*f/5.44));
    curve=mx(-0.078,mn(0.078,(left+right-2*d)*f/14.7968));
    // Leave a pole out of a side branch. Keep or omit the nucleus whole.
    for(let t=-1;t<=1;t++){
      const sx=x+t*1.92*(ny-skew*nx),sy=y-t*1.92*(nx+skew*ny);
      const ix=sx-1.04*nx,iy=sy-1.04*ny;
      if(sinusProbe(ix,iy,ax,ay,bx,by)>-0.12||
         sinusProbe(sx+1.04*nx,sy+1.04*ny,ax,ay,bx,by)<0.05)return;
    }
  }
  // Only an occasional plump, lumen-facing cell where the sinusoid has room.
  // On routine H&E its position and profile suggest, but cannot prove, lineage.
  const kup=!red&&((z>>>16)&255)<44&&sinusProbe(x-3.3*nx,y-3.3*ny,ax,ay,bx,by)<-0.95;
  C[k+2]=red?1:kup?3:2;C[k+3]=x;C[k+4]=y;C[k+5]=nx;C[k+6]=ny;
  C[k+7]=red?z:3.21+0.98*r;C[k+8]=red?mn(1,0.64-0.12*d):0.89+0.43*((z>>>8)&255)/255;
  C[k+9]=skew;C[k+10]=curve;C[k+11]=1.74+0.42*(z>>>24)/255;
}
// Evaluate the full footprint of each nearby cell. Cache only the fit in section
// coordinates, so the same cell is drawn through tile edges and zoom changes.
function sinusCells(x,y,px,gap,histo){
  const C=livCells,a=0.8*x+0.6*y,b=0.8*y-0.6*x;
  const lastI=floor((a+4)/10),lastJ=floor((b+4)/10);
  let n=0,red=0,body=0;
  for(let j=floor((b-4)/10);j<=lastJ;j++)for(let i=floor((a-4)/10);i<=lastI;i++){
    const k=((i&15)+((j&15)<<4))*12;
    if(C[k]!==i||C[k+1]!==j)sinusFit(i,j,k);
    const kind=C[k+2];if(!kind)continue;
    const dx=x-C[k+3],dy=y-C[k+4];if(dx*dx+dy*dy>23)continue;
    // Leave out a cell that would lie across a parasitized macrophage.
    if(histo&&hcLivRoom(C[k+3],C[k+4],histo)<3.7)continue;
    const nx=C[k+5],ny=C[k+6],u=dx*ny-dy*nx,v=dx*nx+dy*ny;
    if(cellEdge&&x===gX&&!(kind===1?cellAsk(i,j,76,dx,dy,3.2,3.2,1,0):cellAsk(i,j,76,dx,dy,C[k+7],1,ny,-nx)))continue;
    if(kind===1){
      red=mx(red,redCut(u,v,px,3.37,C[k+7],C[k+8]));
    }else{
      const across=v+u*(C[k+9]+u*C[k+10]);
      if(kind===3){
        const m=aa(2.84-hyp(0.67*u,across+1.23),px+0.6);
        if(m>0){
          const grain=speck(1.22*x,1.22*y),w=m*det(px,1.6,4);
          body=mx(body,m);
          if(m>0.5&&px<=2)gLab='Probable Kupffer cell';
          oE+=w*gap*(0.27+0.18*grain);oY+=w*mx(0,grain-0.18)*0.48;
          n=mx(n,nucl(u-0.55,across+0.86,2.86,1.99,1,0,px,1.52,0.59)+0.13*m);
        }
      }else n=mx(n,nucl(u,across,C[k+7],C[k+8],1,0,px,C[k+11],0.25));
    }
  }
  if(red>0){
    const m=red*det(px,1.6,4)*sstep(-0.15,0.55,gap)*(1-c01(n))*(1-body);
    oR+=1.38*m;oY+=0.101*m;
  }
  return n*det(px,2,4);
}
// Fit nuclei into plates that already exist. Cache the chosen centre
// and radius in section coordinates so stains and zooms agree.
const livPlates=new Float64Array(16*16*7);
function plateRoom(x,y,r,ax,ay,bx,by){
  // Check the centre, then sample around the nucleus. A narrow
  // connecting sinusoid can cut through an otherwise roomy plate.
  if(sinusProbe(x,y,ax,ay,bx,by)<r+1.55)return false;
  const u=r*0.76,v=r*1.07;
  return sinusProbe(x-u,y-u,ax,ay,bx,by)>1.22&&sinusProbe(x+u,y-u,ax,ay,bx,by)>1.22&&
         sinusProbe(x-u,y+u,ax,ay,bx,by)>1.22&&sinusProbe(x+u,y+u,ax,ay,bx,by)>1.22&&
         sinusProbe(x-v,y,ax,ay,bx,by)>1.22&&sinusProbe(x+v,y,ax,ay,bx,by)>1.22&&
         sinusProbe(x,y-v,ax,ay,bx,by)>1.22&&sinusProbe(x,y+v,ax,ay,bx,by)>1.22
}
function plateFit(i,j,k){
  const C=livPlates;
  C[k]=i;C[k+1]=j;C[k+2]=0;
  const a=(i+0.5)*20,b=(j+0.5)*20,x=0.8*a-0.6*b,y=0.6*a+0.8*b;
  voro3(x,y,1150,0.55,63);
  const ax=x-vDx,ay=y-vDy,bx=x-wDx,by=y-wDy;
  const paired=h2(i,j,73)<0.17,single=3.26+0.9*h2(i,j,74);
  // Try several positions within each oblique square. A pair has
  // less room to move, so try changing its orientation too. Keep
  // 1.8 µm for cytoplasm and antialiasing on either side of the fit.
  for(let p=0;p<10;p++){
    const z=hi(i,j,71+19*p),two=paired&&p<8,r=two?3.3:single;
    const angle=two?(z&31)*0.1:0,du=two?3.7*cos(angle):0,dv=two?3.7*sin(angle):0;
    const u=((z&65535)/32768-1)*(8.2-r-abs(du)),v=((z>>>16)/32768-1)*(8.2-r-abs(dv));
    const X=x+0.8*u-0.6*v,Y=y+0.6*u+0.8*v,ox=0.8*du-0.6*dv,oy=0.6*du+0.8*dv;
    if(!plateRoom(X+ox,Y+oy,r,ax,ay,bx,by)||two&&!plateRoom(X-ox,Y-oy,r,ax,ay,bx,by))continue;
    C[k+2]=r;C[k+3]=X;C[k+4]=Y;C[k+5]=ox;C[k+6]=oy;return
  }
}
function liver(x,y,px,d,o){
  const dep=-d*1000,sh=o&&o.sheath?o.sheath(x,y):1e9;   // (o.sheath: um outside the connective tissue that carries the large ducts in from the porta)
  if(dep<40){gLab="Glisson's capsule";upperCapsule(x,y,px,0.75,o,dep);return}
  if(sh<0){gLab='Portal connective tissue';fibro(x,y,px,0.72,69);cellsN(x,y,px,11,0.14,2.3,2.1,0,70);return}
  gLab='Hepatic parenchyma';
  let E=0.8,H=0.18;
  if(px>=500){
    oE+=E*(0.96+0.08*vnoise(x/9000,y/9000,61));oH+=H;
    if(pathOn('amyloid'))amyLiver(x,y,px,0.7,0);
    return
  }
  const histo=activeDisease&&!gPl&&pathOn('histoplasmosis');
  if(histo&&hcLiver(x,y,px,o))return;
  voro3(x,y,1150,0.55,63);
  const r=vF||1e-3,q=vF3-vF,lx=vDx,ly=vDy,cv=34+26*h2(vI,vJ,64),z=2*r/(r+vF2),sep=vF2-r,wx=wDx,wy=wDy;
  // A longitudinal portal tract can run through an existing vascular
  // profile. Keep the entire central vein or leave that profile out.
  if(px<60){
    if(r<cv+2.2){
      if(sh<170&&o.sheath(x-lx,y-ly)<cv+5){
        gLab='Portal connective tissue';fibro(x,y,px,0.72,69);return}
      if(dep>=190||sdf(o.sh,(x-lx)/1000,(y-ly)/1000)< -(cv+44)/1000)
        return centralVein(x,y,px,lx,ly,r,cv,hi(vI,vJ,65))
    }
    if(q<120&&tractEdge(x,y,q)<110){portal(x,y,px,dep,sh,o);return}
  }else{
    // Replace unresolved profiles with the measured light of their
    // fine detail. Let each fade away before the whole-liver view.
    const f=det(px,60,500),b=1+px-60,cm=aa(cv+2.2-r,b)*f,pm=aa(110-q,b)*f;
    E=mix(mix(E,0.119,cm),0.58,pm);H=mix(mix(H,0.03,cm),0.052,pm);
    oY+=0.028*cm+0.015*pm
  }
  // More light reaches the field through the open channels. Carry
  // their contribution until the lobular pattern itself fades.
  E*=(0.95+0.09*z)*(1-0.06*det(px,32,160));
  if(px>4&&px<230){
    // Carry the wider portions of the sinusoids into the unresolved
    // plates. The sign and coordinates follow the width in sinusDepth.
    const width=px<32?speck(x*0.045+63,y*0.045)*det(px,14,32):0;
    E+=(0.14*lowGrain(x,y)-0.09*width)*sstep(4,14,px)*det(px,60,230)}
  if(px<12){const w=det(px,3,12);
    const depth=sinusDepth(x,y,lx,ly,r,sep,wx,wy),gap=aa(-depth,px+1.32);
    const lining=line(abs(depth-0.59),0.44,px+0.84);
    const cells=det(px,1.8,3.6);
    let hn=0,clear=10;
    if(cells&&depth>-2){
      const C=livPlates,i=floor((0.8*x+0.6*y)/20),j=floor((0.8*y-0.6*x)/20),k=((i&15)+((j&15)<<4))*7;
      if(C[k]!==i||C[k+1]!==j)plateFit(i,j,k);
      const rr=C[k+2];
      if(rr){
        const X=C[k+3],Y=C[k+4],hx=x-X,hy=y-Y,ox=C[k+5],oy=C[k+6],need=ox?9.5:5.6;
        // Keep the entire profile clear of the central vein, portal
        // tracts, capsule and any collections of infected macrophages.
        if((r>=cv+40||hyp(lx-hx,ly-hy)>cv+2.2+need)&&
           (q>=180||livQ(X,Y)>120+2*need)&&(sh>=40||o.sheath(X,Y)>need)&&
           (dep>=80||-1000*sdf(o.sh,X/1000,Y/1000)>40+need)&&
           (!histo||hcLivRoom(X,Y,o)>need)){
          clear=(ox?mn(hyp(hx-ox,hy-oy),hyp(hx+ox,hy+oy)):hyp(hx,hy))-rr;
          const ask=cellEdge&&x===gX&&clear<px+1;
          if(!ask||cellAsk(i,j,71,hx-ox,hy-oy,rr,rr,1,0))hn=nucl(hx-ox,hy-oy,rr,rr*0.94,1,0,px,1.55,0.85);
          if(ox&&(!ask||cellAsk(i,j,72,hx+ox,hy+oy,rr,rr,1,0)))hn=mx(hn,nucl(hx+ox,hy+oy,rr,rr*0.94,1,0,px,1.55,0.85))
        }
      }
    }
    let ec=(1.032+0.093*speck(x/20,y/20))*(0.95+0.09*z)-0.135*sstep(1.8,-1.6,clear)*cells;
    let hc=0.112+mix(0.11,hn,cells)+0.1*lining;
    if(gap>0.5)gLab='Hepatic sinusoid';
    ec=mix(ec,0.135,gap);hc=mix(hc,0.024,gap);
    if(px<4&&depth<7)hc+=sinusCells(x,y,px,gap,histo?o:null);
    oE+=mix(E,ec,w);oH+=mix(H,hc,w);
    if(pathOn('amyloid'))amyLiver(x,y,px,z,w,depth,clear,hc,cells);
    if(histo)hcKup(x,y,px,w,o);
    return;
  }
  oE+=E;oH+=H;
  if(pathOn('amyloid'))amyLiver(x,y,px,z,0)
}
// Renal pyramids. Around the sinus the medulla is divided into wedges, and the tubules of each run towards its papilla. They converge on a point
// set well behind the papilla, so that they narrow only gently on the way. Sets pyU (um along the tubules), pyV (um across them), pyS (how much
// wider than average they are here), pyK (which pyramid) and pyB (um to the nearest neighbouring pyramid).
let pyU=0,pyV=0,pyS=1,pyK=0,pyB=0;
function pyramid(o,x,y){
  const X=x/1000-o.sx,Y=y/1000-o.sy,N=o.pn,t=(atan2(Y,X)-o.p0)/TAU*N,k0=floor(t),k=t-k0<0.5+o.pj[((k0%N)+N)%N]?k0:k0+1,m=((k%N)+N)%N;
  pyB=hyp(X,Y)*1000*sin(mn(t-(k-0.5+o.pj[(m+N-1)%N]),k+0.5+o.pj[m]-t)*TAU/N);
  const dx=o.pc[m],dy=o.ps[m],qx=X+38*dx,qy=Y+38*dy,r=hyp(qx,qy);
  pyU=r*1000;pyV=atan2(dx*qy-dy*qx,dx*qx+dy*qy)*58000;pyS=r/58;pyK=m;
}
function kjQ(o,x,y,dep){ // cortex-medulla junction: how far (um) a point lies on the cortical side. Medullary rays make it finger in and out, and renal columns of cortex run down between the pyramids.
  // For the pixel itself only the band within 180 um matters. The first distance is
  // bounded by 6450-dep and 9750-dep. The other is at most 1800-pyB, and the smooth
  // maximum adds at most sqrt(600000)/2. Leave pyramid coordinates ready for the medulla.
  if(dep<6200)return 181;
  pyramid(o,x,y);
  if(dep>10400&&pyB>2400)return -181;
  const X=x/1000,Y=y/1000,ang=atan2(Y-o.cy,X-o.cx),ct=6800+2600*sstep(0.3,0.7,vnoise(cos(ang)*2.4+7,sin(ang)*2.4+7,79));
  const q=ct+700*(vnoise(pyV/330+pyK*37,pyU/5000,126)-0.5)+(dep===undefined?sdf(o.sh,X,Y)*1000:-dep),col=1500+600*vnoise(pyU/3000,pyK*5.3,127)-pyB;
  return 0.5*(q+col+sqrt((q-col)*(q-col)+6e5));
}
const RCE=0.735,RCH=0.09,RME=0.16,RMH=0.068,RMR=0.082;   // cortex and medulla from far off: the mean colour of their tubules at high power
const RCM=[0.062,0.025],RMM=[0.038,0.030];   // the same for the magenta of PAS and the black of silver
// Cache the current corpuscle. Coordinates run from its center towards the vascular pole and across it, in um. The transverse axis is compressed
// in an oblique cut. The tuft itself is laid out in 04b_tissues_tuft.js.
let glI=1e9,glJ=1e9,glC=0,glS=0,glFlat=1;
function glomShape(i,j,h){
  if(i===glI&&j===glJ)return;
  glI=i;glJ=j;glC=cos(h*50);glS=sin(h*50);
  glFlat=1+0.24*h2(i,j,89)}
// A section through the vascular pole cuts both arterioles and the returning
// tubule. Measure the distance to either vessel and the distal tubule in a frame
// pointing out of the tuft. The three profiles leave room for the lacis cells.
function glomPole(x,y,px,u,v,seed){
  const a=u-42,b=v+1,d=hyp(a,b),w=det(px,1.35,5);
  if(d<24){
    const th=atan2(b,-a),ad=abs(th),dense=ad<0.78;
    const lumen=11.3-3.5*sstep(1.03,0.48,ad)+0.61*speck(x/6,y/6);
    const cell=aa(d-lumen,px+0.7);
    gLab=dense&&d>lumen?'Macula densa':'Distal tubule';
    let n=0;
    if(w){
      // Seven closely packed, elongated nuclei face the arterioles.
      const t=dense?(th+0.78)*7/1.56:(ad-0.78)*6/(PI-0.78);
      const k=floor(t),f=h2(k,seed,91),arc=(t-k-0.5)*(dense?4.09:7.27);
      n=nucl(arc,d-(dense?14.8:17.3)-1.5*(f-0.5),dense?1.78:2.88,dense?3.75:2.81,1,0,px,dense?1.98:1.68,0.39)}
    oE+=0.04+0.61*cell+0.29*line(abs(d-23.5),0.47,px+0.48);
    oH+=0.035*cell+mix((dense?0.45:0.17)*cell,n,w);
    return -1}
  const aff=v>0,R=aff?12.6:9.8,rad=aff?7.2:5.4;
  const dx=u+12,dy=abs(v)-13,t=0.96*dx+0.28*dy,h=dy*0.96-dx*0.28;
  const r=hyp(h,t<0?t:t>24?t-24:0);
  // The inner end of either arteriole opens into the first capillary of the tuft.
  if(t<4&&r>rad&&r<R){
    tuftField(tfT,u+tfT.R,v);
    if(tfC< -0.5)return r-R+99}
  if(r<R){
    gLab=aff?'Afferent arteriole':'Efferent arteriole';
    const wall=aa(r-rad,px),burst=aff&&tfRule&&tfRule.vessels==='necrosis',glass=!burst&&tfRule&&tfRule.vessels&&(tfRule.vessels===true||aff&&h2(seed,5,2671)<0.8)?tfRule.vessels===true?2.3:3.9:0;   // how far (um) hyaline narrows the lumen
    if(r<rad&&glass<3&&!burst){
      const j=floor(t/8.1+0.5),f=h2(j,seed,aff?95:96),z=hi(j,seed,aff?97:98);
      const red=j>=0&&j<=3&&f<0.81?redCut(t-8.1*j,h+(f-0.4)*(aff?7:3),px,3.27,z,0.93):0;
      oR+=mix(0.55,1.48*red,w)}
    // Walk the circumference of the rounded profile by arc length.
    const len=48+TAU*R,arc=t<0?48+R*(TAU+atan2(t,h)):t>24?24+R*atan2(t-24,h):h>0?t:48+PI*R-t;
    const n=aff?15:11,m=n*arc/len,j=floor(m),gran=aff&&j>=7&&j<=10;
    nM=0;
    const hn=w?wallShare(m+n,n,len/n,r-(rad+R)*0.5,gran?0.3:0.6,gran?2.8:3.5,gran?2.24:1.37,px,1.8,0.34,seed+(aff?3:5),0.94):0;
    oE+=0.05+(0.56+0.16*w*speck(x,y))*wall;
    oH+=0.055*wall+mix((gran?0.25:0.14)*wall,hn,w);
    // Native control for the angiomyolipoma panel. Spare the luminal edge and nuclei.
    if(renalStain&&renalStain<3)oMarker=mx(line(abs(r-rad-0.3),0.35,px+0.3)*0.9,mx(line(abs(r-R+0.35),0.3,px+0.3)*0.8,wall*0.24))*(1-nM);
    if(stainMode==='sma')oMarker=aa(r-rad-0.74,px)*(w?mix(0.67,0.88*(1-nM),w):0.67)*(gran?0.48:1);
    if(gran&&r>rad&&px<4)gLab='Juxtaglomerular cells';
    if(burst&&tfT.sick)mhPole(x,y,px,r,R,t,seed);
    if(glass){
      // Glassy hyaline in the wall. It narrows the lumen from one side and takes the place of muscle cells.
      const t=0.5+0.5*sin(TAU*arc/len+seed*1.7),c=aa(mn(r-rad+glass*sstep(0.3,0.85,t),R-1.1-r),px+0.2)*sstep(0.12,0.4,t)*det(px,4,14);
      if(c>0){
        oE=mix(oE,1.06,c);oH=mix(oH,0.03,c);oR*=1-c;
        if(renalStain&&renalStain<3)oMarker=mix(oMarker,renalStain===1?0.82:0.10,c);
        if(c>0.5)gLab='Hyalinosis of the arteriole'}}
    if(pathOn('amyloid')){
      const q=amyKidneyGrade(glI,glJ),d=rad+(R-rad)*mx(0,0.58-0.55*q+0.31*sin(2*TAU*arc/len+seed));
      const deposit=aa(r-d,px)*(1-c01(1.54*hn*w));
      if(deposit>0.45)gLab='Amyloid · arteriolar wall deposit';
      amyloidDeposit(x,y,px,deposit)
    }
    return -1}
  if(hyp((u-5)*0.48,v)<11){
    gLab='Extraglomerular mesangium';oE+=0.43;oH+=0.045;
    const n=nucl(u-2,v+0.45,3.51,2.1,1,0,px,1.63,0.43)
      +nucl(u-12,v+4.4,3.24,2.28,0.94,-0.341,px,1.79,0.32)
      +nucl(u-11,v-3.7,3.25,2.32,0.97,0.243,px,1.82,0.37);
    oH+=mix(0.18,n,w);
    return -1}
  return mn(d-24,r-R)}
// At the other pole the parietal lining rises into the cuboidal proximal
// epithelium. Join the two lumina separately from their outer margins.
// The distal end of this short longitudinal cut turns out of the section.
function urinaryPole(x,y,px,u,v,cap,seed){
  const bend=(h2(seed,3,130)-0.5)*30;
  v-=bend*sstep(0,61,u);
  const len=46+7*h2(seed,7,131),d=hyp(mx(u-len,0),v),t=sstep(1,19,u);
  const rad=20+5*t+1.56*speck(x/20,y/20);
  const outside=sMin(cap,d-rad,10);
  if(outside>0)return d-rad;
  if(cap<-2.5||d>rad+8)return 1e6;
  const rim=1.46*speck(x*0.135,y*0.135)+1.69*speck(x*0.68,y*0.68)*secFibre;
  // Acute tubular injury flattens this lining like that of the other proximal tubules.
  const sick=tubMode===1?t*sstep(0.12,0.7,tubLoad(x,y)):0;
  const apex=sMin(cap+2.5,mix(d-11.4+t*(2.46+rim),d-rad+4.4+0.6*rim*(1-secFibre),sick),13);
  const brush=sstep(0,11,u)*(1-sick),cell=aa(apex,px+0.7+2*brush)*(1-0.32*sick);
  const basal=line(abs(outside+0.64),0.55,px+0.63);
  let hn=0;
  if(px<5){
    // Arc length around the turn keeps the last nuclei on the same row.
    const arc=u<len?(v>0?u-len:PI*17+len-u):17*atan2(u-len,v);
    const a=arc/11.4,k=floor(a),f=h2(k,seed,135);
    const mid=(k+0.5)*11.4;
    if(mid>7-len&&mid<PI*17+len-7)
      hn=f<0.25*sick?0:nucl(arc-mid,d-mix(16.7+2*(f-0.5),rad-2.3,sick),3.33,mix(2.95,1.5,sick),1,0,px,1.79,0.39)}
  oE+=0.036+(0.53+brush*(0.57+0.17*speck(x/8,y/8)))*cell+0.27*basal;
  oE+=0.28*line(abs(apex+0.97),1.65,px+1.44)*secFibre*brush;
  oH+=0.039*cell+mix(0.089*cell,hn,det(px,1.5,5));
  if(tubuleStain)oMarker=renalTubuleDAB(x,y,px,true,false,cell*brush,hn,0.52);
  // PAS shows the brush border as well as the basement membrane, silver only the membrane.
  if(renalStain&&renalStain<3)oMarker=mx(basal,renalStain===1?0.62*brush*line(abs(apex+0.3),1.25,px+0.8)*mix(0.7,1,secFibre):0);
  gLab=u<14?'Urinary pole':'Proximal tubule';
  return -1}
// A fitted profile beside a corpuscle may lose part of its wall to either
// pole. Keep a nucleus only if the whole nucleus fits at its own centre.
function besideGlom(x,y,r,pole,urinary,seed,more=0){ // more: further clearance, um
  const u=x*glC+y*glS,v=y*glC-x*glS;
  if(hyp(u,v*glFlat)<r+12+more-secDetail*(4+3.8*speck(x*0.029+27,y*0.029)))return false;
  if(urinary&&u<0){
    const m=-u-r,b=(h2(seed,3,130)-0.5)*30*sstep(0,61,m);
    if(hyp(mx(m-46-7*h2(seed,7,131),0),v-b)<31.5+more)return false}
  if(pole&&u>0){
    if(hyp(u-r-42,v+1)<28.6+more)return false;
    const dx=u-r+12,dy=abs(v)-13,t=0.96*dx+0.28*dy;
    if(hyp(dy*0.96-dx*0.28,t<0?t:t>24?t-24:0)<(v>0?17.1:14.3)+more)return false}
  return true}
// The inner border of the parenchyma follows the fat of the renal sinus, the wall
// of the pelvis and calyx, and the ureter as it leaves over the lower lip of the
// hilum. pelvicRoom is the distance from that wall and renalInner the depth from
// whichever is nearest, both in µm. renalTurn is how thick the capsule still is
// after it turns in over a lip. rnEdge holds the depth of the point being drawn.
let rnEdge=1e9;
function pelvicRoom(dp,du){return 1000*sMin(dp,du,1.5)-900-680*sstep(-1.5,1.5,dp-du)}
function renalTurn(dep){return 46*sstep(1350,280,dep)}
function hilarDepth(o,X,Y){ // negative in the fat of the sinus. The lip of the hilum is rounded off.
  const s=1000*sdf(o.sin,X,Y),dep=-1000*sdf(o.sh,X,Y);
  return dep<160+s?sMin(dep,s,160):s
}
function renalInner(o,x,y){
  const X=x/1000,Y=y/1000,low=Y-o.sy>7;
  return mn(1000*sdf(o.sin,X,Y)-renalTurn(-1000*sdf(o.sh,X,Y)),pelvicRoom(sdf(o.pel,X,Y),low?sdf(o.ureter.sh,X,Y):4)-(low?30:0))
}
function renalDepth(o,x,y){return tubMode===4?hnDepth(o,x,y):-sdf(o.sh,x/1000,y/1000)*1000}   // um below the capsule
function renalCortex(x,y,px,o,dep,jz){ // jz: near the medulla; a tubule or glomerulus then belongs to the cortex only if its own centre does (returns false otherwise)
  gLab='Renal cortex';
  if(px>150){oE+=RCE;oH+=RCH;if(tubMode)tubFar(x,y);if(tubuleStain)oMarker=renalCortexMean();else if(renalStain&&renalStain<3)oMarker=RCM[renalStain-1];return}
  if(tubMode===4&&px<40&&hnSmall(x,y)&&hnSmallGap()<0.5*px){hnSolid(x,y,px,hnsX,hnsY,hnSmallGap()+hnsR,hnsR,hnsI*7+hnsJ,1,0);return}
  voro(x,y,650,0.85,80);
  const gi=vI,gj=vJ,gh=h2(gi,gj,81),gDx=vDx,gDy=vDy;
  let r=vF,pole=false,urinary=false,u=0,v=0,pb=1e6;
  const seat=renalSeat(o,gi,gj,gh),art=RA[seat+6]>0;let R=RA[seat+4];
  if(art){ // a small artery and its vein
    const g=r<RA[seat+20]+0.5*px?raFind(seat,x,y):1e6;
    if(px>9){if(g<0.5*px){raFar(x,y,px,seat,g);return}}else if(g<0){raWall(x,y,px,seat);return}
    pb=g-4.6
  }else if(R){
    const reach=RA[seat+5];
    if(r<R+110){
      glomShape(gi,gj,gh);
      u=gDx*glC+gDy*glS;v=gDy*glC-gDx*glS;
      r=hyp(u,v*glFlat);
      // Most sections miss one or both poles. Keep either only if the
      // entire tubule fits on the cortical side of the junction.
      if(px<22&&reach>R+76){
        const z=h2(gi,gj,84);
        pole=z<0.22;
        urinary=reach>R+89&&(z<0.055||z>0.79);
        if((pole||urinary)&&(RA[seat+19]===2||dep<540&&renalDepth(o,x-gDx,y-gDy)<=R+200||
            dep>=5900&&kjQ(o,x-gDx,y-gDy)<=R+190))pole=urinary=false;
        if(pole&&u>R-28&&abs(v)<38){tuftAt(gi,gj,R,gh,pole);pb=glomPole(x,y,px,u-R,v,gi*5+gj);if(pb<0)return}
      }}}
  const r0=R;
  if(secDetail&&R>0&&r<R+110)R-=secDetail*(4+3.8*speck(gDx*0.029+27,gDy*0.029));
  if(urinary&&u<-r0+16&&abs(v)<47){
    pb=urinaryPole(x,y,px,-u-r0,v,r-R-8,gi*5+gj);
    if(pb<0)return}
  if(R>0&&r<R+8){const th=atan2(gDy,gDx),fate=RA[seat+19];
    if(fate===2){hnSolid(x,y,px,u,v,r,R+8,gi*5+gj,glC,glS);return}
    if(px>22){
      const c=aa(0.95*r0-r,px),sp=c01(aa(R+5.5-r,px)-c);
      if(renalStain&&renalStain<3)oMarker=(1-c-sp)*RCM[renalStain-1];
      tuftFar(x,y,px,gi,gj,'Glomerulus',c,1,RCE*(1-c-sp)+0.02*sp,RCH*(1-c-sp));
      return}
    if(fate&&r>R+0.5){hnCapsule(x,y,px,r-R-0.5,th,r,gi*5+gj);return}
    if(r>R+5.5){gLab="Bowman's capsule";oE+=0.6;oH+=0.15;const n=16,t=(th/TAU+0.5)*n,k=floor(t),f=t-k-0.5;
      if(renalStain&&renalStain<3)oMarker=line(abs(r-(R+7.55)),0.52,px+0.25);
      if(h2(k,gi*5+gj,83)<0.6){oH+=nucl(f*TAU/n*r,r-(R+6.8),4,1,1,0,px,1.9,0.2);oMarker*=1-0.5*nM}return}
    gLab='Glomerular tuft';
    if(px<9)tuftAt(gi,gj,r0,gh,pole);
    tuftLoops(x,y,px,r0,pole,u,v);return}
  if(tubMode&&secDetail)return sickCortex(x,y,px,o,dep,jz,R,r,r0,pole,urinary,pb,gDx,gDy,gi*5+gj,art?seat:-1);
  if(secDetail)profileUnit(x,y,90);else voroB(x,y,56,0.8,90);
  const b0=vB,ti=vI,tj=vJ,tdx=vDx,tdy=vDy,tt=h2(ti,tj,93),w=det(px,1.5,5);
  if(jz){
    const k=(90&15)*80;
    if((secDetail?kjQ(o,sides[k+78],sides[k+79]):kjQ(o,x-tdx,y-tdy))<0)return false;
  }
  if(secDetail){
    let b=mn(vBS,pb);
    if(R>0&&r<R+110)b=mn(b,r-R-8);
    if(dep<140)b=mn(b,dep-60);
    let e=0.376,h=0.047;
    if(b>0.82&&tt>=0.66&&pathOn('myeloma')&&mmHasCast(ti,tj,tt)){
      gLab=tt<0.9?'Distal tubule':'Collecting duct';
      const cast=mmCast(x,y,px,b,ti,tj);e=cast.e;h=cast.h
    }else if(b>0.82){
      const prox=tt<0.66;
      gLab=prox?'Proximal tubule':tt<0.9?'Distal tubule':'Collecting duct';
      const f=h2(ti,tj,94);
      let hn=profileN(90,prox?0:1,px);
      if(hn&&(R?r<r0+23||pb<12:pb<12)){profileSpot(x,y);if(R?!besideGlom(gDx-x+profU,gDy-y+profV,r0,pole,urinary,gi*5+gj):!raClear(seat,profU,profV))hn=0}
      // Short cuts through the brush border can be nearly closed. Distal lumens are clearer.
      // Carry the shape of the section into the opening. Protect the wall by the capsule.
      const radius=(prox?0.188+0.268*f:0.403+0.195*f)*profMean+(profWall-profMean)*(prox?0.641:0.762);
      const apex=mx(profR-radius+(prox?2.96:1.72)*speck(x*0.139,y*0.139),(prox?9:6)-b);
      const brush=prox?1.72*speck(x*0.68,y*0.68)*secFibre:0;
      const ap=aa(apex+brush,px+(prox?2.7:1.15)),basal=line(abs(b-1.46),0.49,px+0.7);
      const tint=speck(x*0.08+41,y*0.08);
      const u=0.19+0.59*profMean/mx(profR,3);
      const grain=secFibre?0.15*speck(profX*u+ti,profY*u+tj)+0.084*speck(x*0.47,y*0.47):0;
      e=0.055+ap*((prox?1.102:0.727)+0.22*tint+0.137*(f-0.5)+grain*secFibre)+0.28*basal;
      if(prox)e+=0.24*line(abs(apex+0.68*brush+0.91),1.65,px+1.44)*secFibre;
      if(tubuleStain)oMarker=renalTubuleDAB(x,y,px,prox,tt>=0.9,ap,hn,f);
      else if(renalStain&&renalStain<3)oMarker=mx(basal,prox&&renalStain===1?0.62*line(abs(apex+0.68*brush+0.2),1.25,px+0.8)*mix(0.7,1,secFibre):0);
      h=0.012+ap*(0.025+0.057*basal)+mix(0.072*ap,hn*sstep(-2.85,0.45,apex),w)*sstep(0.92,2.04,b);
    }else gLab='Interstitium';
    if(px<4&&b0<9.5&&b===vBS){
      // Locate occasional peritubular blood cells and endothelial nuclei at their own
      // centres. At the junction of three profiles the nearest wall changes across a cell.
      const i=floor(x/10),j=floor(y/10),c=hi(i,j,95);
      const dx=x-(i+0.5)*10-((c&255)/256-0.5)*2.3,dy=y-(j+0.5)*10-(((c>>>8)&255)/256-0.5)*2.3;
      if(dx*dx+dy*dy<14&&(c>>>16)<24800){
        profileUnit(x-dx,y-dy,90);
        if(vBS<1.25&&(rnEdge>90||betweenTubules(o))){
          const wt=det(px,1.7,4);
          if((c>>>16)<11300){
            const red=redCut(dy*vNx-dx*vNy,dx*vNx+dy*vNy,px,3.17,hi(i,j,96),0.91),m=redSection.mask*wt;
            if(m>0){gLab='Peritubular capillary';if(tubuleStain)oMarker*=1-m;oR+=1.36*red*wt;e*=1-m*0.62;h*=1-m*0.76}
          }else h+=wt*nucl(dx,dy,1.12,3.51,vNx,vNy,px,1.82,0.28);
        }
      }
    }
    oE+=e;oH+=h;return;
  }
  // At low power keep the lumen and average the stain of the surrounding cells.
  const th2=atan2(vDy,vDx),rr=vF,wl=det(px,40,150);
  const inr0=cellInr(ti,tj,56,0.8,90)-1.1,wob=1+0.3*(vnoise(cos(th2)*1.6+ti,sin(th2)*1.6+tj,96)-0.5);
  let E,H=0,b=mn(b0,pb),inr=inr0;
  if(R>0&&r<R+110){b=mn(b,r-(R+8));inr=mn(inr,hyp(gDx-tdx,gDy-tdy)-(R+9.1))}
  if(dep<140){b=mn(b,dep-60);inr=mn(inr,-sdf(o.sh,(x-tdx)/1000,(y-tdy)/1000)*1000-61.1)}
  if(b<1.1){gLab='Interstitium';E=0.32;H=0.05}
  else if(inr<5.5){gLab=tt<0.66?'Proximal tubule':tt<0.9?'Distal tubule':'Collecting duct';E=tt<0.66?1:0.6;H=0.1}
  else if(tt<0.66){gLab='Proximal tubule';const rl=inr*0.36*wob;
    if(rr<rl){E=0.55*sstep(rl-5,rl,rr)*(0.55+0.5*vnoise(x/1.3,y/1.3,96))}
    else{E=1;H=0.03+0.05}}
  else{gLab=tt<0.9?'Distal tubule':'Collecting duct';const rl=inr*0.55*wob;
    if(pathOn('myeloma')&&mmHasCast(ti,tj,tt)){
      const cast=aa(mn(0.74*inr*wob-rr,b-5),px);
      E=0.6+0.56*cast;H=0.11+0.054*cast;
      if(stainMode==='lambda')oMarker=0.68*cast*wl;
      if(cast>0.47)gLab='Myeloma · fractured cast'
    }else if(rr<rl)E=0.02;else{E=0.6;H=0.04+0.08}}
  if(renalStain&&renalStain<3)oMarker=RCM[renalStain-1];
  if(tubuleStain){
    const signal=b<1.1?0:renalTubuleDAB(x,y,px,tt<0.66,tt>=0.9,c01(E/(tt<0.66?1:0.6)),0,h2(ti,tj,94));
    oMarker=mix(renalCortexMean(),signal,wl)
  }
  oE+=mix(RCE,E,wl);oH+=mix(RCH,H,wl);
  if(tubMode)tubFar(x,y)
}
// Long sections share the same moving boundary with the next tubule. Select the strip
// after displacing its edges so a bend cannot cut off a nucleus on the neighbouring strip.
function medEdge(k,u,pk){
  return 34*k+9*(h2(k,pk,99)-0.5)+3.7*speck(u*0.022,k*7+pk);
}
function medOffset(x,y,u,v,pk){
  v+=60*(vnoise(u/900,v/300+pk,98)-0.5);
  return v+8.1*speck(u*0.009,v*0.006+pk)+1.45*speck(x*0.068,y*0.068)}
// Two sections parallel to the limbs of Henle in the central pyramid.
// A long loop turns in the inner medulla and ascends some way as a thin
// segment. On a short loop the thick epithelium begins before the turn.
// s measures distance along the lumen, from the descending limb round
// the bend into the ascending limb. b is across the two limbs, in µm.
function henleSection(x,y,px,b,t,deep){
  const r=hyp(mn(t,0),b)-17,d=abs(r);
  const s=t<0?17*atan2(-t,b):b>0?-t:17*PI+t;
  const prox=sstep(63970,64140,-s+(deep?51800:60400));
  const thick=sstep(deep?5940:-92,deep?6050:-46,s),cuboid=thick+prox;
  const side=r<0?1:-1;
  const grain=speck(s*0.047,side*13);
  const outer=10.42+4.86*cuboid+0.84*grain;
  const base=aa(outer-d,px+0.71),basal=line(abs(d-outer),0.46,px+0.62);
  const inner=outer-2.5-6.34*cuboid-prox*(1.4+1.66*speck(x*0.14,y*0.14)+1.4*secFibre*speck(x,y));
  const cell=aa(d-inner,px+0.64+1.65*prox);
  let hn=0;
  if(d>outer)gLab='Medullary interstitium';
  else if(t<0)gLab='Loop of Henle';
  else if(prox>0.5)gLab='Proximal straight tubule';
  else if(thick>0.5)gLab='Thick ascending limb';
  else gLab=b>0?'Thin descending limb':'Thin ascending limb';
  if(px<5){
    // The inner row of a hairpin is much shorter than the outer row.
    const arc=s-side*9*c01(s/(17*PI))*PI;
    const a=arc/11.14+(side>0?0.37:0),i=floor(a),z=h2(i,side,134);
    const along=(a-i-0.5+0.24*(z-0.5))*11.14;
    // Decide whether a nucleus is present at its own position along the
    // transition, even where the cells are changing height rapidly.
    const mid=s-along,fill=sstep(deep?5940:-92,deep?6050:-46,mid)+sstep(63970,64140,(deep?51800:60400)-mid);
    if(z<0.38+0.53*fill){
      const across=d-outer+1.49+2.71*cuboid;
      hn=nucl(along,across,4.18-1.21*cuboid,1.29+1.54*cuboid,1,0,px,1.82,0.22+0.2*cuboid)}
    if(!base&&t<0)hn+=nucl(b+1,t+40,4.83,1.71,0.95,-0.31,px,1.68,0.29)
      +nucl(b-4,t+56,4.47,1.63,0.48,0.88,px,1.75,0.26)}
  oE+=mix(0.332,mix(0.061,0.536+0.09*grain+0.24*thick+0.55*prox,cell),base)+0.19*basal;
  oH+=0.033*(1-base*(1-cell))+mix(0.086*base*cell,hn,det(px,1.65,5));
  // The bend includes nuclei from both walls and the adjacent interstitium.
  if(stainMode==='ini1')ini1Control(mn(0.97,hn),0.086*base*cell,det(px,1.65,5))}
// A disease may cut a profile short. Only nuclei and red cells with centers
// between these two places along it are drawn, so none is cut by the end.
let medLo=-1e9,medHi=1e9;
// Beside the renal sinus the tubules leave the plane one by one. medEnd is
// the distance to the border, which changes by medA and medB per µm along and
// across them. medTip is how near to it a red cell may lie.
let medEnd=1e9,medA=0,medB=0,medTip=0;
// Red cells in a long section. Stagger the sections within a vessel and
// between vessels, with locally changing fullness and independently oblique
// profiles. Map each small neighbourhood to the width at its own centre.
// This keeps whole discs inside the moving endothelium even near a papilla.
function vasaCells(u,dl,dr,k,pk,px,congestion){
  // Reserve 5.5 µm of interstitium and up to 2.1 µm of wall on each side.
  const span=dl+dr-15.2;
  if(span<=0)return 0;
  const across=(dl-dr)/span,phase=h2(k,pk,132),seed=k*317+pk;
  // Include the full profile, antialiasing and up to 2.7 µm of axial jitter.
  const limit=(congestion?7.5:4.22)+0.74*px,reach=limit+2.7;
  const first=floor((u-reach)/8.44-phase)+1,last=floor((u+reach)/8.44-phase);
  let m=0;
  for(let i=first;i<=last;i++){
    const cu=(i+phase)*8.44;
    if(cu<medLo+3||cu>medHi-3)continue;
    const half=(medEdge(k+1,cu,pk)-medEdge(k,cu,pk))*cu/116000-7.6;
    if(half<1.5)continue;
    const n=mx(1,floor((2*half+2.8*h2(i,seed,127))/8)),step=2*half/n;
    const rad=mn(3.36,half*0.89),edge=half-rad*1.12;
    const load=congestion?scdVasaLoad(cu,k):0;
    const fill=mix(0.52+0.46*h2(floor(i/5),seed,128),1,load);
    for(let j=0;j<n;j++){
      const h=hi(i,seed+j,123);
      if((h>>>16)>=65536*fill)continue;
      const dx=u-cu+5.4*((h&255)/256-0.5);
      const cy=(j+0.5)*step-half+(step-3)*0.71*(((h>>>8)&255)/256-0.5);
      const dy=across*half-mx(-edge,mn(edge,cy));
      if(dx*dx+dy*dy>limit*limit||medEnd<90&&medEnd-medA*dx-medB*dy<medTip)continue;
      // In a tight lumen keep the long axis aligned with the vessel.
      const turn=hi(i,seed+j,124);
      const stain=load&&rad>2.95&&(turn>>>24)<145*load?scdCrescent(dx,dy,px,turn):
        rad<3.36?redCut(dx,dy,px,3.36,turn,rad/3.36):redFree(dx,dy,px,rad,turn);
      // Resolve the front rim at a contact instead of fusing two profiles.
      if(m&&stain){
        const rim=line(abs(redSection.edge),0.27,px+0.17)*det(px,0.5,1.65);
        m=(stain+m*(1-0.78*redSection.mask))*(1-0.43*rim);
      }else m+=stain;
    }
  }
  return m;
}
function medSection(x,y,px,u,v,sc,pk,congestion){
  if(pk===0&&u>51701){
    // Open a space at a shared interstitial boundary. Move the surrounding
    // profiles with that boundary, including their wall nuclei and red cells.
    const deep=v>0,t=u-(deep?51800:60400),k=deep?28:-30;
    if(t>-99&&abs(v-34*k)<450){
      const b=v-medEdge(k,u,0),space=33.4*sstep(-99,-12,t);
      if(abs(b)*sc<space){henleSection(x,y,px,b*sc,t,deep);return}
      v-=(b<0?-1:1)*space/sc*sstep(440,45,abs(b))}}
  let k=floor(v/34),left=medEdge(k,u,pk),right=medEdge(k+1,u,pk);
  if(v<left){right=left;k--;left=medEdge(k,u,pk)}
  else if(v>=right){left=right;k++;right=medEdge(k+1,u,pk)}
  const dl=(v-left)*sc,dr=(right-v)*sc,ty=h2(k,pk+1,100);
  let d=mn(dl,dr);
  const narrow=ty>=0.35&&ty<0.75,vessel=narrow&&ty>=0.6;
  const side=(dl<dr?k*2:k*2+1)+pk*7,t=speck(u*0.049,side+14);
  const im=narrow?5.5:1.04,w=narrow?(vessel?1.6:2.2)+0.49*t:(ty<0.35?9:8.5)+1.74*t;
  const flank=d,ends=medEnd<90,tip=ends?6+17*h2(k,pk,1762):0;
  if(ends){d=sMin(d,medEnd-tip,narrow?7:11);medTip=tip+im+w+3.6}
  const base=aa(d-im,px+0.55),cell=aa(im+w-d,px+0.76);
  const e=ty<0.35?0.45:ty<0.6?0.4:vessel?0.5:0.85;
  if(d<im)gLab='Medullary interstitium';
  else if(d<im+w)gLab=ty<0.35?'Collecting duct':ty<0.6?'Thin limb of Henle':vessel?'Vasa recta':'Thick ascending limb';
  else if(vessel){
    gLab=congestion>0.5?scdLabel+'congested vasa recta':'Vasa recta';
    const red=0.57+0.31*congestion;
    if(px<5)oR+=mix(red,(1.56+0.28*congestion)*vasaCells(u,dl,dr,k,pk,px,congestion),det(px,1.5,5));
    else oR+=red;
  }
  let hn=0;
  if(px<5&&d>im-1.8&&d<im+w+1.8){
    const stride=narrow?22:10.8,q=u/stride+h2(side,2,124),j=floor(q),z=hi(j,side,125);
    const along=(q-j-0.5+0.34*((z&255)/256-0.5))*stride;
    const across=flank-im-w*(0.36+0.253*(((z>>>8)&255)/256));
    if((z>>>16)<(narrow?38400:55200)&&u-along>medLo&&u-along<medHi&&
        (!ends||medEnd-medA*along-medB*(dl<dr?across:-across)>tip+im+w*0.4+2.6)){
      const r=0.78+0.46*h2(j,side,126);
      hn=nucl(along,across,(narrow?4.2:2.89)*r,narrow?1.05:2.62*r,1,0,px,1.79/r,narrow?0.2:0.45);
    }
    if(ends&&!narrow&&!hn&&abs(medA)>0.45&&h2(k,pk,1763)<0.7){
      // The wall that closes a tubule often holds a nucleus.
      const b=(dl-dr)/2,a=(medEnd-tip-im-w*0.46-medB*b)/medA,l=hyp(medA,medB);
      hn=nucl((b*medA-a*medB)/l,(a*medA+b*medB)/l,2.9,2.5,1,0,px,1.8,0.45)
    }
  }
  oE+=mix(0.332,mix(0.068,e+0.149*t,cell),base)+0.112*line(abs(d-im),0.48,px+0.74);
  oH+=0.03*(1-base*(1-cell))+mix((narrow?0.07:0.092)*base*cell,hn,det(px,1.75,5));
  // Medullary epithelium and endothelium are internal nuclear controls
  // in both views. The red cells in the vasa recta have no nuclei.
  if(renalStain&&renalStain<3)oMarker=mix(RMM[renalStain-1],line(abs(d-im),0.42,px+0.4)*(narrow?0.62:1)*(1-0.6*(hn?nM:0)),det(px,2,12));
  if(stainMode==='ini1')ini1Control(hn?0.97*nM:0,(narrow?0.068:0.105)*base*cell,det(px,1.75,5));
  if(ductStain&&ty<0.35)oMarker=renalTubuleDAB(x,y,px,false,true,base*cell,hn,0.56+0.34*t);
  if(ty<0.35&&cell<1&&pathOn('myeloma'))mmDuctCast(x,y,px,u,k,pk,dl,dr,base*(1-cell));
}
function renalMedulla(x,y,px,o,prepared,congestion=0,shift=0){
  gLab='Renal medulla';
  if(!prepared)pyramid(o,x,y);
  const u=pyU,v=pyV,sc=pyS,pk=pyK*131;
  // A single set of strips resolves into the high-power ducts. Average to the
  // local stain as they get smaller than a pixel. Their walls occupy a greater
  // fraction near the tip, where the same ducts have converged.
  const w=detL(px,1.5,16);
  if(w){
    medSection(x,y,px,u,medOffset(x,y,u,v,pk)-shift,sc,pk,congestion);
    if(w===1)return}
  const packing=1.15-sc,grain=0.12*(vnoise(u/2500,v/110+pk,97)-0.5)*det(px,30,220);
  oE=mix(RME+packing*0.28+grain,oE,w);
  const h=RMH+packing*0.068;
  oH=mix(stainMode==='ini1'?0.45*h:h,oH,w);
  oR=mix(RMR,oR,w);
  if(stainMode==='ini1')oMarker=mix(0.042+0.054*packing,oMarker,w);
  if(renalStain&&renalStain<3)oMarker=mix(RMM[renalStain-1],oMarker,w);
  if(ductStain)oMarker=mix(stainMode==='ck7'?0.11+0.08*packing:0.018+0.012*packing,oMarker,w);
}
// Widen a collecting duct at the area cribrosa. Use the two edges of the
// same duct all the way to its opening and displace adjacent strips with it.
function terminalDuct(x,y,px){
  const u=pyU,sc=pyS,flare=sstep(48200,44800,u),extra=65*flare;
  const w=det(px,4,16),v=w?mix(pyV,medOffset(x,y,u,pyV,0),w):pyV;
  const l=w?mix(34,medEdge(1,u,0),w):34,r=w?mix(68,medEdge(2,u,0),w):68;
  const d=(mn(v-l,r-v)+extra)*sc;
  if(d<0){
    pyV-=(v<l?-1:1)*extra*sstep(1400,200,abs(v-51));
    return false}
  gLab='Papillary duct';
  const wall=9+7*flare,f=aa(wall+1-d,px+1),t=u/10.7+(v<51?0.5:0);
  const n=nucl((t-floor(t)-0.5)*10.7,d-1-wall*0.5,2.88,2.75+0.8*flare,1,0,px,1.85,0.4);
  oE+=0.055+0.45*f;oH+=0.03*f+mix(0.14*f,n,det(px,1.6,6));
  if(stainMode==='ini1')ini1Control(0.97*nM,0.13*f,det(px,1.6,6));
  if(ductStain)oMarker=renalTubuleDAB(x,y,px,false,true,f,n,0.59);
  return true}
// One pyramid per kidney is sectioned through its papilla and minor calyx.
// Work in mm along that pyramid. Carve a recess from the pelvis, then let
// the papilla project back into it, leaving a fornix around the tip.
function papillaDepth(u,v){return hyp(mn(u-8.3,0),v)-1.72-0.4*sstep(8.3,10.9,u)}
function papilla(x,y,px,o,u,v,edge){
  if(edge<0){gLab=u>5.68?'Minor calyx':'Renal pelvis';return true}
  // Keep the single cell layer around the lip as it turns into the fornix.
  if(papillaDepth(u,v)<0.024){
    pyramid(o,x,y);
    const gap=o.cx<0&&pathOn('scd')?scdPapillaGap(u,v):-1e6;
    const congestion=gap>-710?sstep(-710,-290,gap)*sstep(90,-70,gap):0;
    const duct=abs(v)<1.44&&u<10.2&&terminalDuct(x,y,px);
    if(!duct&&edge<0.014){
      gLab='Papillary epithelium';
      const t=sarc(o.pel,x/1000,y/1000)*1000/9,n=nucl((t-floor(t)-0.5)*9,edge*1000-9,2.72,3.27,1,0,px,1.8,0.38);
      oE+=0.48;oH+=0.046+mix(0.18,n,det(px,1.6,6));
      if(stainMode==='ini1')ini1Control(0.97*nM,0.17,det(px,1.6,6));
      if(ductStain)oMarker=renalTubuleDAB(x,y,px,false,true,1,n,0.52);
    }else if(!duct){
      renalMedulla(x,y,px,o,true,congestion);
      if(gLab==='Renal medulla')gLab='Renal papilla'}
    if(gap>-710)scdPapilla(x,y,px,gap,congestion);
    return true}
  if(edge>=0.9)return false;
  pelvicWall(x,y,px,o,edge,4,true);
  return true}
// Use the same two distances on both sides of the junction. The thinner
// lining of the collecting system deepens towards the ureter. The loose
// underlying tissue and thin muscle coat continue into its two layers.
function pelvicWall(x,y,px,o,dp,du,calyx){
  const diff=dp-du,ureter=diff>0;
  gOrg=ureter||du< -o.ureter.jm?'Ureter':'Kidney';
  const g=sMin(dp,du,1.5)*1000;
  if(g<0){gLab=gOrg==='Ureter'?'Lumen':'Renal pelvis';return}
  const k=sstep(-1.5,1.5,diff),coat=300+600*k;
  if(g>=900+680*k)return false;   // the kidney draws the fat of its sinus
  const sh=ureter?o.ureter.sh:o.pel;
  if(g<380){
    if(px>=20){gLab=ureter?'Mucosa':g<44?'Urothelium':calyx?'Calyceal wall':'Pelvic wall';oE+=0.48;oH+=0.05;if(immuneStain)uroBand(g,44+20*k,px);return}
    const scale=0.68+0.32*k;
    mucUro(g<64?sarc(sh,x/1000,y/1000)*1000:0,g/scale,px,x,y,380,ureter?o.ureter.lips:o.lips,1000*abs(diff));
    if(!ureter){
      if(gLab==='Lumen')gLab=calyx?'Minor calyx':'Renal pelvis';
      else if(gLab==='Lamina propria')gLab=calyx?'Calyceal wall':'Pelvic wall'}
    const w=det(px,7,20);
    if(w<1){oE=mix(0.48,oE,w);oH=mix(0.05,oH,w);oR*=w;if(immuneStain)uroBand(g,44+20*k,px)}
  }else if(g<380+coat)ureterMuscle(x,y,px,g-380,coat,o.ureter,380,sarc(sh,x/1000,y/1000)*1000);
  else{
    // Irregular collagen round the pelvis gives way to longitudinal
    // collagen in the outer coat of the ureter over a ragged zone.
    const t=ureter?sstep(-0.05,0.05,diff-1.15+0.6*(vnoise(x/230,y/230,1766)-0.5)):0;
    gLab='Adventitia';
    if(t<1)fibro(x,y,px,0.55,77);
    if(t>0){
      const e=oE,h=oH;oE=oH=0;
      fibroL(sarc(sh,x/1000,y/1000)*1000,g,px,0.45);
      oE=mix(e,oE,t);oH=mix(h,oH,t)}
  }
}
// The columns and pyramids have no capsule towards the renal sinus. Here each
// cortical tubule belongs to the kidney if its own center does, and each fat cell
// to the sinus. The fat is moulded to the outermost tubules, and a little loose
// connective tissue fills what is left. The tubules of the medulla close in turn
// as they leave the plane.
const rnKey=new Float64Array(512).fill(-1),rnOwn=new Uint8Array(512);
function sinusTubule(o,i,j){ // 1: a tubule of the cortex, 3: medulla, 0 and 2: beyond the border of either
  const n=(i*7+j*29)&511,key=(o.cx<0?1:0)+2*(i+32768+65536*(j+32768));
  if(rnKey[n]!==key){
    const h=hi(i,j,90),x=(i+0.5+((h&65535)/65536-0.5)*0.8)*56,y=(j+0.5+((h>>>16)/65536-0.5)*0.8)*56;
    rnKey[n]=key;
    rnOwn[n]=(kjQ(o,x,y)<0?2:0)+(renalInner(o,x,y)>12?1:0)
  }
  return rnOwn[n]
}
// Whether a peritubular cell centred on the present profile lies between two
// tubules of the kidney. Beside the sinus there may be none on its other side.
function betweenTubules(o){
  const u=vDx,v=vDy,i=vI,j=vJ,k=(90&15)*80;
  if(sinusTubule(o,i,j)!==1)return false;
  for(let r=1,p=k+6;r<=2;r++)for(let b=-r;b<=r;b++)for(let a=-r;a<=r;a++){
    if(abs(a)<r&&abs(b)<r)continue;
    if(sides[p+2]-sides[p]*u-sides[p+1]*v<6&&!(sinusTubule(o,i+a,j+b)&1))return false;
    p+=3
  }
  return true
}
// Room between a point of the sinus and the parenchyma, in µm. It is half the
// difference between the distances to the nearest patches on either side of the
// border, each a soft minimum, so that the fat cells keep their rounded outline.
// The medulla and the capsule end along the line itself. s is the depth from the
// fat of the sinus.
function sinusEnd(x,y){return 4+11*vnoise(x/37,y/41,1767)}
function sinusRoom(o,x,y,s,turn){
  profileUnit(x,y,90);
  const own=sinusTubule(o,vI,vJ),end=sinusEnd(x,y);
  if(own===1||own>1&&s-turn>end)return -1;
  const i=vI,j=vJ,f=vF,u=vDx,v=vDy;
  let fat=1,cortex=0,medulla=own>1?1:0;
  for(let r=1,p=(90&15)*80+6;r<=2;r++)for(let b=-r;b<=r;b++)for(let a=-r;a<=r;a++){
    if(abs(a)<r&&abs(b)<r)continue;
    const l=2*sides[p+2],q=(hyp(l*sides[p]-u,l*sides[p+1]-v)-f)/8;
    p+=3;
    if(q<9){
      const t=sinusTubule(o,i+a,j+b),z=exp(-q);
      if(t===1)cortex+=z;else{fat+=z;if(t>1)medulla+=z}}
  }
  const out=mn(cortex?-4*Math.log(cortex/fat):1e3,medulla?hyp(mx(0,-4*Math.log(medulla/fat)),mx(0,end-s)):1e3);
  return turn?mn(out,mx(0,-s)+46-turn):out
}
// How far a point of the sinus lies from what its fat cells are moulded to. w is
// its distance from the wall.
function sinusGap(o,x,y,w){
  const X=x/1000,Y=y/1000,s=hilarDepth(o,X,Y);
  return s< -90?w:mn(sinusRoom(o,x,y,s,renalTurn(-1000*sdf(o.sh,X,Y)))-3-5*vnoise(x/70,y/80,1764),w)
}
// Whether the last fat cell stays, decided at its center. 0: too near the
// parenchyma or the wall, 1: moulded to them, 2: at the tip of the lip, where the
// cells keep the shape they have in the fat outside the kidney.
const skKey=new Float64Array(256).fill(-1),skOwn=new Uint8Array(256);
function sinusKeeps(o){
  const n=(fcI*5+fcJ*17)&255,key=(o.cx<0?1:0)+2*(fcI+32768+65536*(fcJ+32768));
  if(skKey[n]!==key){
    const a=fcX/1000,b=fcY/1000,w=pelvicRoom(sdf(o.pel,a,b),b-o.sy>7?sdf(o.ureter.sh,a,b):4);
    skKey[n]=key;
    skOwn[n]=sdf(o.sh,a,b)> -0.12?2:w>12&&hilarDepth(o,a,b)< -14&&sinusGap(o,fcX,fcY,w)>11?1:0
  }
  return skOwn[n]
}
// Depth inside it, moulded to a gap: negative outside, 1e3 where the gap makes no
// difference.
function sinusCell(o,gap){
  const keep=sinusKeeps(o);
  if(keep===2)return 1e3;
  if(!keep||gap<=0)return -99;
  return gap>75||gap-fcD>16?1e3:sMin(fcD,gap,16)
}
// Whether a point lies in the parenchyma, by the tubule it belongs to.
function renalOwn(o,x,y){
  const near=renalInner(o,x,y);
  if(abs(near)>=90)return near>0;
  profileUnit(x,y,90);
  const own=sinusTubule(o,vI,vJ);
  return own===1||own>1&&near>sinusEnd(x,y)
}
// The loose tissue between them takes on the density of the wall beside it. It
// keeps a fibroblast only where the whole nucleus fits.
function sinusLoose(o,x,y){
  const X=x/1000,Y=y/1000,low=Y-o.sy>7,w=pelvicRoom(sdf(o.pel,X,Y),low?sdf(o.ureter.sh,X,Y):4);
  if(w<0)return !low;
  if(renalOwn(o,x,y))return false;
  const gap=sinusGap(o,x,y,w),own=fatLobule(x,y),b=vBS-13.5;
  if(b<0)return gap<=0;
  if(b<141.5)fatBank(x,y,own,b);else fatSeed(x,y);
  fcS=0;
  const d=sinusCell(o,gap);
  return (d===1e3?fcD:d)< -0.8
}
function looseSinus(x,y,px,o,w){
  const h=oH;
  gLab='Loose connective tissue';nM=0;
  fibro(x,y,px,0.42+(y/1000-o.sy>7?0.04:0.13)*sstep(55,0,w),1765);
  if(px<5&&nM>0){
    const a=x-vDx,b=y-vDy,c=fbC,s=fbS;
    for(let i=0;i<4;i++){
      const u=i<2?6.6-13.2*i:0,v=i<2?0:4.2*i-10.5;
      if(!sinusLoose(o,a+u*c-v*s,b+u*s+v*c)){oH=h+FIBH*(1-det(px,2,5));return}
    }
  }
}
// Let the interstitium of the kidney pass into the loose tissue over a share t.
function sinusBlend(x,y,px,o,w,t){
  if(t<=0||gLab!=='Interstitium'&&gLab!=='Medullary interstitium')return;
  const e=oE,h=oH,r=oR,part=gLab;
  oE=oH=0;looseSinus(x,y,px,o,w);
  oE=mix(e,oE,t);oH=mix(h,oH,t);oR=r*(1-t);
  if(t<0.5)gLab=part
}
// near is the depth from the border and w the distance from the wall, in µm.
function sinusEdge(x,y,px,o,near,w,dep){
  profileUnit(x,y,90);
  const own=sinusTubule(o,vI,vJ);
  if(own===1){
    let edge=11;
    for(let r=1,p=(90&15)*80+6;r<=2;r++)for(let b=-r;b<=r;b++)for(let a=-r;a<=r;a++){
      if(abs(a)<r&&abs(b)<r)continue;
      const l=sides[p+2]-sides[p]*vDx-sides[p+1]*vDy;
      p+=3;
      if(l<edge&&!(sinusTubule(o,vI+a,vJ+b)&1))edge=l
    }
    rnEdge=near;renalCortex(x,y,px,o,dep,kjQ(o,x,y,dep)<180);rnEdge=1e9;
    sinusBlend(x,y,px,o,w,sstep(11,1,edge));
    return
  }
  const depth=near-sinusEnd(x,y);
  if(own>1&&depth>0){
    const p=(renalInner(o,x+20,y)-renalInner(o,x-20,y))/40,r=(renalInner(o,x,y+20)-renalInner(o,x,y-20))/40;
    pyramid(o,x,y);
    const c=x/1000-o.sx+38*o.pc[pyK],e=y/1000-o.sy+38*o.ps[pyK],l=hyp(c,e);
    medEnd=depth;medA=(p*c+r*e)/l;medB=(r*c-p*e)/l;
    renalMedulla(x,y,px,o,true);
    medEnd=1e9;
    sinusBlend(x,y,px,o,w,sstep(13,0,depth));
    return
  }
  if(w<=0)return false;
  if(hilarDepth(o,x/1000,y/1000)>=w)looseSinus(x,y,px,o,w);
  else sinusFat(x,y,px,o,sinusGap(o,x,y,w),w)
}
// Fat of the sinus, moulded to a gap. w is the distance from the wall. From 30 µm
// per pixel fat is one tone, and no cell is looked up.
function sinusFat(x,y,px,o,gap,w){
  fatLob(x,y,px);
  if(px>=30||gLab!=='Adipose tissue'){
    if(gap<=0&&sdf(o.sh,x/1000,y/1000)< -0.12){oE=oH=0;looseSinus(x,y,px,o,w)}
    return
  }
  if(gap<=0&&sdf(o.sh,x/1000,y/1000)> -0.08)return;
  const d=sinusCell(o,gap);
  if(d===1e3||px>10&&d>-99)return;
  oE=oH=0;
  if(d=== -99){looseSinus(x,y,px,o,w);return}
  const soft=fcS;
  fcD=d;fcS=10;
  const c=fat(x,y,px,undefined,true);
  fcS=soft;
  oE+=c*FATSE;oH+=c*FATSH
}
function kidney(x,y,px,d,o){
  let dip=0;
  if(tubMode>3)hnKid=o;
  if(tubMode===4){if(d>-9){hnAt(o,x,y);dip=hnDip;if(-d*1000<dip)return false}}   // the capsule sinks in over a scar
  const dep=-d*1000-dip,X=x/1000,Y=y/1000,ds=sdf(o.sin,X,Y),a=X-o.sx,b=Y-o.sy,low=b>7;
  let near=1e9;
  if(ds<3||low&&(o.cx<0?-a:a)<2){
    const u=a*o.pc[0]+b*o.ps[0],v=b*o.pc[0]-a*o.ps[0],calyx=u>4&&abs(v)<6,s=dep<160+1000*ds?sMin(dep,1000*ds,160):1000*ds,
      dp=sdf(o.pel,X,Y),du=low?sdf(o.ureter.sh,X,Y):4,w=pelvicRoom(dp,du),turn=renalTurn(dep);
    near=mn(s-turn,w-(low?30:0));
    if(s>0&&s<turn&&dep>=60&&w>0){gLab='Renal capsule';fibroD(x,y,px,0.66,o.sin,1000*ds);return}
    if(px<40&&w> -40&&near<90&&near> -90&&dep>=60&&!(calyx&&papillaDepth(u,v)<0.024)&&
      sinusEdge(x,y,px,o,near,w,dep)!==false)return;
    if(calyx){if(papilla(x,y,px,o,u,v,dp))return}
    else if(w<0)return pelvicWall(x,y,px,o,dp,du,false);
    if(s<0){if(px<40&&(w<90||near> -130))sinusFat(x,y,px,o,w,w);else fatLob(x,y,px);return}
  }
  if(dep<60){gLab='Renal capsule';fibroD(x,y,px,0.75,o,dep);return}
  const q=kjQ(o,x,y,secDetail?dep:undefined); // > 0 on the cortical side of the junction
  if(q<-180||q<0&&px>40){renalMedulla(x,y,px,o,secDetail);return}
  rnEdge=near;
  const cortex=renalCortex(x,y,px,o,dep,q<180&&px<=40);
  rnEdge=1e9;
  if(cortex===false)renalMedulla(x,y,px,o);
}
// Bend the lobule over several follicles and broaden its septum at forks.
// Return clearance in µm for the follicles, droplets and stromal cells.
// In the septum itself the collagen and fibroblasts turn with the bend.
function thyLobule(x,y,px,graves=false){
  const u=x+85*(vnoise(x/299,y/299,1021)-0.5)+13*sin(y/56),
    v=y+85*(vnoise(x/299,y/299,1023)-0.5)+13*sin(x/61);
  unitBorder(u,v,4200,0.8,102,78,1);
  const width=graves?17:14;
  if(vBS>270)return vBS-width;   // beyond the reach of a follicle
  const hw=width+13*(vnoise(x/170,y/170,1025)-0.5)+2*speck(x/23,y/23);
  const room=vBS-hw;
  if(px&&room<0)septum(u,v,px,vB,vNx,vNy,graves?0.62:0.58,hw-1.2);
  return room
}
// Round the follicular wall where it meets a septum, keeping the
// interfollicular capillary on its own course up to the join.
function thyWall(b,bank,r,inr){
  const ov=mx(0,r-inr);
  return (bank<240?sMin(b,bank,22):b)-0.6*ov*ov/inr
}
// Half the width of the follicle about (X,Y), and how far a droplet in its colloid lies from the epithelium: both belong to a whole follicle or
// droplet and are found once, at its middle.
let thyO=null;
function thyInr(X,Y,i,j){
  let r=cellInr(i,j,235,0.85,105);
  const u=X/1000,v=Y/1000;
  const room=thyLobule(X,Y);
  if(room<18)return 1;   // no room for a lining and lumen at this site
  r=mn(r,room);
  r=mn(r,-1000*sdf(thyO.sh,u,v)-70);
  if(thyO.pt)for(const gland of thyO.pt)r=mn(r,1000*sdf(gland,u,v)-70);
  if(pathOn('ptc'))r=mn(r,ptcGap(X,Y));
  if(pathOn('nodules'))r=mn(r,noduleGap(X,Y));
  if(pathOn('cmtc')){const cm=cmFocus(X,Y);if(cm)r=mn(r,420+cmGap(X,Y,cm))}
  return mx(r,1)
}
function thyEdge(X,Y){
  const u=X/1000,v=Y/1000;
  const bank=thyLobule(X,Y),room=-1000*sdf(thyO.sh,u,v)-70;
  roundUnit(X,Y,235,0.85,105,51);
  const b=vB,s=vBS,r=vF,i=vI,j=vJ;
  if(room<b+3)return 0;
  const inr=unitOnce(i,j,105,sides[798],sides[799],thyInr);
  return thyWall(mn(b,s),bank,r,inr)-3.7-6-4.6*h2(i,j,106)
}
function thyroid(x,y,px,d,o){
  let dep=-d*1000,cs=o;
  thyO=o;
  if(o.pt)for(let i=0;i<o.pt.length;i++){const dq=sdf(o.pt[i],x/1000,y/1000)*1000;if(dq<dep){dep=dq;cs=o.pt[i]}}   // a parathyroid gland lies in a hollow of the lobe's surface, capsule against capsule
  if(dep<0)return false;
  if(dep<70){gLab='Thyroid capsule';fibroD(x,y,px,0.7,cs,dep);return}
  // Keep complete follicles along the sclerotic margin just as at the capsule.
  const beside=pathOn('ptc')&&abs(x+24500)<2600&&abs(y-279000)<2600;
  if(beside){
    const gap=ptcGap(x,y);
    if(gap<0){ptc(x,y,px,-gap);return}
    dep=mn(dep,70+gap)
  }
  const nodular=pathOn('nodules');
  if(nodular){const gap=noduleGap(x,y);
    if(gap<0){thyroidNodules(x,y,px,gap);return}
    dep=mn(dep,70+gap)}
  // Compress the native epithelium, colloid, septa and capillaries together.
  // At 1 mm from the capsule both displacement and its slope reach zero.
  const cm=pathOn('cmtc')?cmFocus(x,y):null;
  if(cm){
    const gap=cmGap(x,y,cm);
    if(gap<=0)return cmTumor(x,y,px,-gap,cm);
    if(gap<1000){
      const u=x-cm[0],v=y-cm[1],pull=420*(1-gap/1000)**2,f=pull/(gap+cm[2]);
      x-=u*f;y-=v*f;dep=mn(dep,70+gap+420-pull)
    }
  }
  const mtc=o.pt&&pathOn('mtc'),focus=mtc?mtcFocus(x,y):null;
  let room=-1e3;
  if(focus){
    // Deflect whole lobules, including their septa and capillaries.
    const a=x-focus[0],b=y-focus[1],r=hyp(a,b*focus[2]/focus[3]),
      shift=192*sstep(-930,285,focus[2]-r)/mx(1000,r);
    x-=a*shift;y-=b*shift;
    room=mtcRoom(x,y,focus);
    if(room>=0)return mtcTumor(x,y,px,room,focus)
  }
  gLab='Thyroid follicles';
  const sB=px<40?thyLobule(x,y,px):1e9;
  if(sB<0){gLab='Interlobular septum';return}
  if(px>=224){oE+=0.45+0.08*(vnoise(x/5000,y/5000,104)-0.5);oH+=0.085;return}
  if(secDetail)roundUnit(x,y,235,0.85,105,51);else voroB(x,y,235,0.85,105);
  const branch=secDetail?vB-vBS:0;
  // (X,Y): the middle of the follicle. One beside a septum shrinks to fit rather than being crossed by it.
  const X=secDetail?sides[798]:x-vDx,Y=secDetail?sides[799]:y-vDy,r=vF,th=atan2(vDy,vDx),fi=vI,fj=vJ,bnx=vNx,bny=vNy,bs=vBS;
  let b=vB;
  // A follicle near the surface fits inside the capsule, including its
  // reflection against an adjoining parathyroid gland. Use the distance
  // of the follicle centre for the fit and this point for the outer wall.
  const inr=sB<500||dep<500?unitOnce(fi,fj,105,X,Y,thyInr):cellInr(fi,fj,235,0.85,105);
  if(dep<500){const t=mx(0,32-abs(b-dep+70));b=mn(b,dep-70)-t*t/128}
  const h=h2(fi,fj,106),h3=h2(fi,fj,107);
  const base=thyWall(secDetail?mn(b,bs):b,sB,r,inr),ep=6+4.6*h,st=3.7,wl=detL(px,28,224);
  // Expanded C cells remain basal to a continuous follicular lining.
  const trapped=focus&&mtcDepth(X,Y,focus)>70;
  const thick=mtc&&!trapped?mtcCrescent(fi,fj,inr,th):0,rb=base-thick;
  if(thick&&base>=st&&rb<st)return mtcHyperplasia(x,y,px,fi,fj,inr);
  let E,H;
  if(rb<st){gLab='Interfollicular stroma';E=0.27;H=0.05;
    if(secDetail)E+=0.16*speck(x*0.052+y*0.068,y*0.26-x*0.19)*secDetail;
    if(b>st&&px<6){
      voro(x,y,13,0.8,108);
      if(vF<4&&h2(vI,vJ,109)<0.35){
        // Check clearance at the stromal nucleus itself. A linear projection
        // can slice its rim if the nearest follicular edge changes.
        const a=TAU*h2(vI,vJ,119),dx=vDx,dy=vDy;
        roundUnit(x-dx,y-dy,235,0.85,105,51);
        const side=vB,edge=vBS,dist=vF,rad=sB<500?unitOnce(vI,vJ,105,sides[798],sides[799],thyInr):cellInr(vI,vJ,235,0.85,105);
        const bank=sB<500?thyLobule(x-dx,y-dy):1e9;
        if(side>st+3&&bank>3.8&&thyWall(edge,bank,dist,rad)<st-3.5&&
          (room< -24||mtcRoom(x-dx,y-dy,focus)< -3.3))
          H+=nucl(dx,dy,2.3,1.3,cos(a),sin(a),px,1.9,0.2);
      }
    }
  }
  else if(rb<st+ep){gLab='Follicular epithelium';
    const n=Math.max(6,Math.round(TAU*(inr*1.12-st-ep*0.5)/7.4)),tf=(th/TAU+0.5)*n,ff=tf-floor(tf);
    if(stainMode==='beta-catenin'){
      const membrane=mn(mn(ff,1-ff)*TAU/n*r,mn(rb-st,st+ep-rb));
      oMarker=wl*mix(0.18,0.87*line(membrane,0.57,px),det(px,0.8,5))
    }
    E=0.58-0.2*line(mn(ff,1-ff)*TAU/n*r,0.32,px)*det(px,0.6,2.5)+0.22*line(st+ep-rb,0.5,px)*det(px,0.6,3);
    // A single basal row. Shorter cells over dense colloid have flatter nuclei.
    // Fit each profile to its own angular slot even where the ring turns tightly.
    H=0.14;
    if(px<5){
      const k=floor(tf)%n,sd=fi*31+fj,arc=TAU*r/n,u=(ff-0.5)*arc;
      const v=rb-st-ep*(0.46+0.08*(h2(k,sd,92)-0.5)),a=mn(2.9,ep*0.37);
      const shift=(h2(k,sd,91)-0.5)*mn(1.4,0.17*arc),bb=mx(0.5,mn(2.85,0.4*arc));
      H+=mix(0.43,nucl(v,u-shift,a,bb,1,0,px,1.79,0.45),det(px,1.5,5))
    }else H+=0.43;
    if(o.pt&&(stainMode==='calcitonin'||stainMode==='chga')&&!thick)
      mtcNative(x,y,px,fi,fj,floor(tf)%n,ff,(rb-st)/ep,px<5?nM:0.31)
  }
  else{gLab='Colloid';const density=0.66*h3+0.34*(1-h);E=0.42+0.5*density;H=0.03+0.05*h;const edge=rb-st-ep;
    if(h<0.4){const k=aa(edge-(1.5+5*vnoise(cos(th)*2+fi,sin(th)*2+fj,110)),px);E=mix(0.02,E,k);H*=k}
    if(px<5&&edge<13&&h>0.57){ // scalloping: resorption vacuoles, each a whole bubble sitting against the epithelium
      voro2(x,y,9.5,0.9,111);let m=0;
      const i=wI,j=wJ,f=vF2,a=x-wDx,c=y-wDy,size=(e,i,j)=>e>0.5&&e<6.5?mn(3.9,e+1.4)*(0.8+0.4*h2(i,j,114)):0;
      if(vF<4.7+px&&h2(vI,vJ,112)<0.5){const i=vI,j=vJ,f=vF;m=aa(size(unitOnce(i,j,111,x-vDx,y-vDy,thyEdge),i,j)-f,px)}
      if(f<4.7+px&&h2(i,j,112)<0.5)m=mx(m,aa(size(unitOnce(i,j,111,a,c,thyEdge),i,j)-f,px));
      E=mix(E,0.02,m);H=mix(H,0,m)}
    if(density>0.81&&px<8){ // dense colloid cracks under the knife: roughly parallel, uneven, broken lines, in the same direction in every follicle
      const a=0.55+0.2*(h-0.5),u=x*cos(a)+y*sin(a),v=y*cos(a)-x*sin(a),q=u/21+1.2*vnoise(u/70,v/50,115),k=Math.round(q);
      const m=aa(0.32+0.85*h2(k,fi*7+fj,117)-abs(q-k)*21,px)*sstep(0.45,0.62,vnoise(k*3.7+fi,v/60+fj,116));E=mix(E,0.03,m)}}
  // A capillary runs along the shared edge of adjacent follicles. Its
  // endothelium follows the tangent and the red cells lie in a pale channel.
  if(px<5&&b<5&&sB>6&&dep>110){
    const w=det(px,2,5)*sstep(6,22,sB)*sstep(110,130,dep)*sstep(0,-8,room),m=aa(3.1-b,px)*w;
    E=mix(E,0.09,m);H*=1-0.75*m;
    if(m>0.5)gLab='Capillary';
    if(stainMode==='beta-catenin')oMarker*=1-m;
    // At a junction the nearest tangent changes abruptly. A little clear plasma
    // is left there, as each cell of the joining branches is whole or absent.
    if(b>1.3&&branch<10){
      const t=(x*bny-y*bnx)/38,k=floor(t),u=38*(t-k-0.3-0.4*h2(k,fi+fj,521)),v=b-2.8,n=nucl(u,v,4.1,0.91,1,0,px,1.7,0.3)*w;
      if((n>0||cellTry)&&(px>=CELL_PX||cellAsk(k,fi+fj,521,u*bny-v*bnx,-u*bnx-v*bny,4.1,0.91,bny,-bnx,true))){
        if(n>0.4)gLab='Capillary endothelium';
        H+=n
      }
    }
    // The same tangent, whichever follicle is nearer. Use distance across
    // the lumen directly so a cell stays whole around a bend.
    if(branch<10){vB=b;vNx=bnx;vNy=bny;oR+=redFile(x,y,px,9,114,2.9,0.84,113)*1.4*w}
  }
  if(cm&&dep<430&&(gLab==='Colloid'||gLab==='Follicular epithelium'))gLab=CMTC+'compressed follicle';
  if(trapped&&(gLab==='Colloid'||gLab==='Follicular epithelium'))gLab=MTC+'entrapped follicle';
  // Recover the mean light of the fine field as small stromal spaces,
  // scallops and the thin clear cleft at the edge of the colloid disappear.
  E*=1-0.085*(1-detL(px,1,16));
  oE+=mix(0.45+0.08*(vnoise(x/5000,y/5000,104)-0.5),E,wl);oH+=mix(0.085,H,wl);
}
// A septum belongs to both its air spaces. Use a single tangent and origin whichever
// space wins the distance test, so the two halves of a capillary meet at its middle.
// The sides below are those of the roundUnit in lung, before its fine corrugations.
function septalDetail(x,y,px,e,h,ductX,ductY){
  const w=det(px,2,6),k=(94&15)*80,sx=sides[k+78],sy=sides[k+79],dx=x-sx,dy=y-sy;
  let next=1e9,j=0;
  for(let p=k+6;p<k+78;p+=3){
    if(sides[p]===vNx&&sides[p+1]===vNy)continue;
    const b=sides[p+2]-vDx*sides[p]-vDy*sides[p+1];
    if(b<next){next=b;j=p}}
  // At some corners a cuboidal type II cell nestles between the two walls.
  // Locate it from both sides together, independent of which one is closer.
  if(next<19){
    const ax=sides[j],ay=sides[j+1],cross=vNx*ay-vNy*ax,l=hyp(vNx+ax,vNy+ay);
    if(abs(cross)>0.55&&l>0.8){
      const a=vB-7.4,b=next-7.4,cx=vDx+(a*ay-b*vNy)/cross,cy=vDy+(b*vNx-a*ax)/cross;
      if(h2(floor((sx+cx)/2),floor((sy+cy)/2),963)<0.29&&hyp(dx-cx,dy-cy)<10){
        // A short third edge can steal part of this corner. Leave those vertices bare.
        let fits=true;
        for(let p=k+6;p<k+78;p+=3)if(p!==j&&(sides[p]!==vNx||sides[p+1]!==vNy)&&sides[p+2]-cx*sides[p]-cy*sides[p+1]<26){fits=false;break}
        if(fits&&hyp(ductX+cx-dx,ductY+cy-dy)>253){
          const nx=(vNx+ax)/l,ny=(vNy+ay)/l,u=(dx-cx)*ny-(dy-cy)*nx,v=(dx-cx)*nx+(dy-cy)*ny;
          const m=aa((1-hyp(u/5.6,(v-1)/6.6))*5.6,px);
          if(m>0){
            if(m>0.5)gLab='Type II pneumocyte';
            oE+=mix(e,0.54+0.16*speck(x,y),m*w);oH+=h+w*(0.09*m+nucl(u,v,3.45,3.2,1,0,px,1.9,0.65));return}
        }
      }
    }
  }
  const sign=vNx<0||vNx===0&&vNy<0?-1:1,nx=sign*vNx,ny=sign*vNy,d=(dx-vDx)*nx+(dy-vDy)*ny-vB*sign;
  const t=y*nx-x*ny,i=floor(t/21),z=Math.round(x*nx+y*ny-d),seed=hi(i,z,964);
  const u=t-(i+0.5)*21+5*((seed&255)/255-0.5);
  let r=0;
  if(abs(d)<8&&abs(u)<9){
    // Leave the whole profile clear of the duct rim and both vertices.
    let fits=hyp(ductX+u*ny-d*nx,ductY-u*nx-d*ny)>254;
    if(next<28){
      const cx=dx+u*ny-d*nx,cy=dy-u*nx-d*ny;
      for(let p=k+6;p<k+78;p+=3){
        const ax=sides[p],ay=sides[p+1];if(ax===vNx&&ay===vNy)continue;
        if(sides[p+2]-cx*ax-cy*ay<13*abs(ax*ny-ay*nx)){fits=false;break}}}
    if(fits){
      const side=seed&256?1:-1,kind=(seed>>>9)&7;
      if(kind<5){
        // Clear lumen, thin endothelial rim and occasional erythrocyte.
        const a=3.2+2.65*((seed>>>12)&255)/255,b=2.86;
        const q=hyp(u/a,d/b),m=aa((1-q)*b,px),rim=aa((1-q)*b+1.05,px);
        if(rim>0.5)gLab='Alveolar capillary';
        if(seed&1048576)r=1.5*w*redCut(u,d,px,2.62,hi(i,z,965),0.88)*m;
        e=mix(mx(e,0.55*rim*w),0.025,m*w);h*=1-m*w;
      }
      // Thin type I lining on the air side. The even flatter endothelial
      // nucleus lies against the blood side of a capillary wall.
      if(kind===5||kind===6||kind===0){
        const end=kind===0,v=side*d-(end?3.24:2.95),a=end?4.3:4.85,b=end?1.0:1.35;
        const m=aa((1-hyp(u/(a+2.5),(v+0.8)/(b+1.55)))*(b+1.55),px);
        e=mx(e,0.52*m*w);h+=w*nucl(u,v,a,b,1,0,px,1.95,0.24);
        if(m>0.5||nM>0.5)gLab=end?'Capillary endothelium':'Type I pneumocyte'}
    }
  }
  oE+=e;oH+=h;oR+=r;
}
function lung(x,y,px,d,o){
  const dep=-d*1000;
  const X=x/1000,Y=y/1000;
  // A narrow fluid film separates the two leaves. Only the visceral
  // leaf turns into a fissure, so its mouth remains open to the film.
  if(dep<0){
    gOrg='Pleura';
    if(dep>-16){gLab='Pleural cavity';return}
    pleuralLeaf(sarc(o.sh,X,Y)*1000,-dep-16,px,true,3193);return}
  if(o.fis)for(let k=0;k<o.fis.length;k++){const c=o.fis[k];
    if(curveAt(c,X,Y)&&cvS>0&&cvS<c.L){const f=abs(cvN)*1000,w=mx(45,px*0.5);
      if(f<w+px&&fissureNear(c,X,Y)){
        if(px<40){
          if(f<8){gLab='Fissure';return}
          if(f<43){pleuralLeaf(cvS*1000,f-8,px,false,cvN<0?5255:0);return}}
        else{const m=line(f,w,px);if(m>0.5)gLab='Visceral pleura';oE+=0.6*m;oH+=0.06*m}}}}
  if(dep<35){pleuralLeaf(sarc(o.sh,X,Y)*1000,dep,px,false,0);return}
  gLab='Alveoli';
  if(px<1500){voro(x,y,5200,0.85,91);const h=h2(vI,vJ,92);
    if(h<0.78&&!o.hidden[(vJ-55)*64+vI+32]){const R=190+430*h,r=vF,th=atan2(vDy,vDx),sd=vI*17+vJ;
      if(r<R)return crossBronchiole(x,y,px,r,th,R,h,sd);
      const a2=h*70,Ra=R*0.55,ax=vDx-(R+Ra+6)*cos(a2),ay=vDy-(R+Ra+6)*sin(a2),ra=hyp(ax,ay);
      if(ra<Ra){
        // Small muscular pulmonary artery. A relatively wide lumen, thin
        // concentric media and collagenous sleeve next to the bronchiole.
        gOrg='Pulmonary artery';
        const media=Ra*0.87,wall=Ra*0.12+2;
        if(ra>=media){gLab='Tunica adventitia';fibro(x,y,px,0.51,125);return}
        gLab=ra<media-wall+1.2?'Endothelium':'Tunica media';
        vesselRing(x,y,px,ax,ay,ra,media,wall,sd);return}
    }}
  if(activeDisease&&(pathOn('uip')&&uipLung(x,y,px,o)||pathOn('nsip')&&nsipLung(x,y,px,dep,o.sh)))return;
  normalAlveoli(x,y,px)
}
function normalAlveoli(x,y,px){
  let E=0.021,H=0.004,R=0;   // from far off: the mean light of the thin septa over the air they enclose (measured), which is close to glass
  if(px<128){const wl=detL(px,10,128);
    const xa=x+34*(vnoise(x/95,y/95,131)-0.5),ya=y+34*(vnoise(x/95,y/95,132)-0.5);
    voro(xa,ya,820,0.8,95);const rim=vF-240,ductX=vDx,ductY=vDy;
    if(secDetail)roundUnit(xa,ya,215,0.95,94,9);else voroB(xa,ya,215,0.95,94);
    const b=secDetail?mx(0,vBS):vB;
    // Round the free septal ends where alveoli open into a duct. A
    // small cuff of smooth muscle is cut across at the mouth.
    const half=secDetail?2.6+1.45*secDetail*speck(x*0.11,y*0.11):2.7;
    const m=px<6&&abs(rim)<12?mn(line(b,half,px),aa(sMin(half-b,rim,6),px)):line(b,half,px)*aa(rim,px);
    let e=0.7*m,hh=0.02*m,rr=0;
    if(m>0.5)gLab='Alveolar septum';
    if(px<16&&abs(rim)<14&&b<14){
      const tip=aa(5.7-hyp(b,rim),px)*det(px,5,16);
      if(tip>0){
        if(tip>0.5)gLab='Smooth muscle at alveolar opening';
        e=mix(e,0.74,tip);hh=mix(hh,mix(0.11,nucl(b,rim,2,2,1,0,px,1.7,0.3),det(px,1.5,5)),tip)}}
    if(px<6&&b<17&&rim>0){septalDetail(xa,ya,px,e,hh,ductX,ductY);return}
    if(px<6&&b>=17){
      voro(x,y,170,0.9,128);
      if(vF<9&&h2(vI,vJ,129)<0.13){
        // Test clearance at the centre, so the wall never slices through a dust cell.
        const dx=vDx,dy=vDy,c=aa(7.5-vF,px)*det(px,2,6);
        const cx=x-dx,cy=y-dy;
        roundUnit(cx+34*(vnoise(cx/95,cy/95,131)-0.5),cy+34*(vnoise(cx/95,cy/95,132)-0.5),215,0.95,94,9);
        if(vBS>32&&c>0){if(c>0.5)gLab='Alveolar macrophage';e=0.4*c;hh=c*nucl(dx-1.5,dy+1,3,2.6,1,0,px,1.6,0.6);oK+=c*0.9*sstep(0.55,0.7,vnoise(x/1.6,y/1.6,130))}}}
    E=mix(E,e,wl);H=mix(H,hh,wl);R=mix(R,rr,wl);
  }
  oE+=E;oH+=H;oR+=R;
}
const CME=0.9,CMH=0.03;   // heart muscle from far off: the mean colour of its fibres, the clefts between them and their nuclei
function cardL(u,v,px,grade,big){   // big: the wide fibers of a hypertrophied ventricle (08lvh.js)
  let E=CME,H=CMH,deposit=0,cap=0,scar=0;
  if(px>3&&px<390)E+=0.091*sstep(3,10,px)*lowGrain(u*0.21,v);
  if(px<10){
    const d=det(px,2.5,10);
    v+=1.1*speck(u*0.056,v*0.092)+26*(vnoise(u/260,v/140,131)-0.5)+7*sin(u/90+3*vnoise(u/400,v/60,142));
    // Locate the actual fibre after displacing the shared borders. The same
    // capillary must be visible from both sides of the endomysial cleft.
    const W=big?25.5:17.5,J=big?8:5;
    let k=floor(v/W),t=v-k*W,l=(h2(k,0,132)-0.5)*J,r=W+(h2(k+1,0,132)-0.5)*J;
    if(t<l){k--;t+=W;r=l+W;l=(h2(k,0,132)-0.5)*J}
    else if(t>r){k++;t-=W;l=r-W;r=W+(h2(k+1,0,132)-0.5)*J}
    const left=t-l<r-t,b=left?k:k+1,vb=left?t-l:t-r,de=abs(vb);
    const c=vnoise(u/49,b,133);cap=sstep(0.68,0.905,c);
    const gap=line(de,0.72+1.94*cap,px)*sstep(0.21,0.46,c);
    E=mix(E,mix(1.022,0.22,gap),d);
    if(grade)deposit=amyRibbon(u,b,de,(r-l)*0.5,cap,px,grade);
    if(big)scar=amyRibbon(u,b,de,(r-l)*0.5,cap,px,big);
    if(px<5){
      const w=det(px,2,5),mid=t-(l+r)*0.5;
      // Stagger successive cell ends along each fibre. A short lateral step
      // joins the transverse portions of each intercalated disc.
      const q=u+64*h2(k,2,134),j=floor(q/64+0.5),f=q-64*j;
      const end=21*(h2(j,k,139)-0.5)+3.3*(sstep(-0.55,0.55,mid+5*h2(j,k,140)-2.5)-0.5);
      const a=f<end?j-1:j,z=f+(a===j?-32:32)+14*(h2(a,k,141)-0.5);
      let n=0;
      if(abs(z)<13&&h2(a,k,135)<0.78){
        n=big?lvNucleus(z,mid,a,k,px):nucl(z,mid,6.2,2.5,1,0,px,1.6,0.6);
        if(n*w>0.6)gLab=big?'Enlarged cardiomyocyte nucleus':'Cardiomyocyte nucleus';
        E=mix(E,0.59,sstep(13,big?10:7,abs(z))*sstep(big?6:4,big?3:2,abs(mid))*w)
      }
      H=mix(H,n,w);
      if(px<1.7){
        const disc=line(abs(f-end),0.6,px)*aa(de-0.9,px)*(1-gap)*det(px,0.65,1.7);
        E+=0.37*disc;H+=0.24*disc;
        if(disc>0.45)gLab='Intercalated disc';
        if(px<0.9)E*=1+0.087*sin(u*TAU/2.18+6*h2(k,1,135))*det(px,0.35,0.9)
      }
      if(cap>0&&gap>0){
        const t=u/13+h2(b,1,136),i=floor(t),h=hi(i,b,136);
        const m=cap*gap*w;
        if(m>0.52)gLab='Myocardial capillary';
        if((h&255)<145)oR+=m*1.28*redCut((t-i-0.5)*13+((h>>>16&255)/255-0.5)*3,vb,px,3.95,h,0.56);
        const p=u/81+h2(b,2,136);
        H+=m*nucl((p-floor(p)-0.5)*81,vb-(b&1?1.99:-1.99)*(grade?1-0.56*grade:1),5.3,0.81,1,0,px,1.8,0.19)
      }
    }
  }
  oE+=E;oH+=H;
  if(grade)amyHeart(px,grade,deposit,false,cap);
  if(big)lvCollagen(mix(big*(0.18+0.30*big),scar,det(px,2.5,10)),u,v,px)
}
function cardX(x,y,px,grade,big){
  let E=CME,H=CMH,deposit=0,scar=0;
  if(px>3&&px<390)E+=0.079*sstep(3,10,px)*lowGrain(x,y);
  if(px<10){const d=det(px,2.5,10);
    roundUnit(x,y,big?25.5:17.5,0.8,137,big?3.9:2.7);
    if(grade)deposit=amyCuff(px,grade);
    if(big)scar=amyCuff(px,big);
    const gap=line(mx(0,vBS),0.54+0.46*speck(x*0.18,y*0.18),px);
    E=mix(E,mix(0.91+0.15*h2(vI,vJ,135),0.19,gap),d);
    if(px<5){const w=det(px,2,5);let hn=0;if(h2(vI,vJ,138)<(big?0.36:0.3)){hn=big?lvRound(px):nucl(vDx,vDy,2.7,2.6,1,0,px,1.6,0.6);if(hn*w>0.6)gLab=big?'Enlarged cardiomyocyte nucleus':'Cardiomyocyte nucleus';E=mix(E,0.65,sstep(big?8:5,big?5:3,vF)*w)}
      H=mix(H,hn,w);E*=1+0.1*(vnoise(x/1.2,y/1.2,139)-0.5)*det(px,0.4,1.2)}}
  oE+=E;oH+=H;
  if(grade)amyHeart(px,grade,deposit,true);
  if(big)lvCollagen(mix(mn(0.81,big*(0.42+0.52*big)),scar,det(px,2.5,10)),x,y,px)
}
function myocardium(x,y,px){
  gLab='Myocardium';
  const w=vnoise(x/2600,y/2600,101);
  if(px<40&&(abs(w-0.4)<0.0022||abs(w-0.7)<0.0022)){gLab='Perimysial septum';fibro(x,y,px,0.45,140);return}
  const grade=pathOn('amyloid')&&gOrg==='Heart'?amyHeartGrade(x,y):0;let big=0;
  if(lvOn){
    const f=lvField(x,y);   // a thin septum divides the hypertrophied muscle from the rest
    if(px<40&&abs(f)<7){gLab='Perimysial septum';fibro(x,y,px,0.45,140);return}
    if(f>0)big=0.05+0.42*lvScar(x,y)}
  if(w<0.4)cardL(x*0.86+y*0.5,-x*0.5+y*0.86,px,grade,big);
  else if(w<0.7)cardL(x*0.64-y*0.77,x*0.77+y*0.64,px,grade,big);
  else cardX(x,y,px,grade,big);
}
// Free walls only. At the roots of the great vessels the sac tapers out of this
// plane. A narrow potential space lies between two facing mesothelial sheets.
function pericardialWall(x,y,px,dep,o){
  const k=o.grv?sstep(433000,440000,y):sstep(396000,406000,y),vis=dep>=0;
  let g=dep;
  if(!vis){
    if(!k||-dep>k*(350+100*vnoise(x/4200,y/4200,1240)))return false;
    gOrg='Pericardium';g=-dep-34*k;
    if(g<0){gLab='Pericardial cavity';oE+=0.014;return}}
  const s=sarc(o.sh,x/1000,y/1000)*1000;
  if(g<3&&px<3.5){
    gLab=vis?'Visceral mesothelium':'Parietal mesothelium';
    const u=s/23+(vis?0:0.45),i=floor(u),du=(u-i-0.5)*23+5*(h2(i,0,1241)-0.5);
    oE+=0.42;oH+=nucl(du,g-1.5,4.2,1,1,0,px,1.9,0.2);return}
  gLab=vis?'Epicardium':g<25?'Parietal pericardium':'Fibrous pericardium';
  fibroL(s,g,px,g<25?0.5:0.72)
}
function heart(x,y,px,d,o){
  const dep=-d*1000;
  if(dep<25)return pericardialWall(x,y,px,dep,o)
  let ft=1400*(0.6+0.8*vnoise(x/9000,y/9000,141));
  if(o.grv&&dep<8000){const G=o.grv,X=x/1000,Y=y/1000;   // o.grv: the grooves between atria and ventricles, where the fat under the epicardium is deep and the coronary vessels run in it. Each: a point of the surface (mm), how deep (um), how wide (mm)
    for(let i=0;i<G.length;i++){const g=G[i],r2=mx(0,(X-g[0])*(X-g[0])+(Y-g[1])*(Y-g[1])-dep*dep*1e-6)/(g[3]*g[3]);if(r2<6)ft+=g[2]*exp(-r2)}}   // (by how far to the side of that point: straight under it the fat is deepest)
  if(dep<ft){gOrg='Epicardial fat';fatLob(x,y,px,dep-25);return}
  myocardium(x,y,px);
}
// The lining of a ventricle (o.pk). Under the endothelium lies the endocardium proper, a layer of dense collagen and elastic fibres. Between it and the
// myocardium, in bands with none between, run the Purkinje fibres of the conducting system: cells much larger than those of the working myocardium,
// pale because they hold glycogen and few myofibrils, the myofibrils they have pushed out to the rim, a round nucleus (sometimes two) in the middle.
// A Purkinje cell is kept or left out whole, by where its own centre lies in the layer.
// PKF: the mean of the layer the Purkinje fibres lie in, cells and the loose tissue between them (E, H, R; measured from the detail).
const PKF=[0.475,0.026,0.017];
function pkT(o,s){const a=s/(o.sh.L*1000)*TAU,q=o.sh.L*1000/TAU/1100,e=s<o.sh.L*1000-s?s:o.sh.L*1000-s;   // how thick the layer of Purkinje fibres is at s um along the wall; none where the count along the wall starts again
  return 240*sstep(0.5,0.64,vnoise(q*cos(a)+7.3,q*sin(a)+3.1,1040))*sstep(60,360,e)}
let pkI=1e9,pkJ=1e9,pkO=null,pkOk=0;
function heartEndothelium(s,g,px){
  oE+=0.45;const k=floor(s/22),f=s-(k+0.5)*22;if(h2(k,3,1041)<0.7&&(!cgOn||cgR>=cgA*f+cgB*(g-1.4)))oH+=nucl(f,g-1.4,5,1.1,1,0,px,1.9,0.2)}
function endocard(x,y,px,g,o){
  const s=sarc(o.sh,x/1000,y/1000)*1000,T=o.pk?pkT(o,s):0;if(g>(T>0?T+66:52))return false;
  if(g<3&&px<3.5){gLab='Endothelium';heartEndothelium(s,g,px);return}
  if(g<52){gLab='Endocardium';fibroL(s,g,px,0.62);return}
  const gp=g-52;gLab='Subendocardium';
  if(px>=8){const k=det(px,40,90);   // from far off the layer is too thin to show, and takes the colour of the myocardium behind it rather than run round the wall as a broken line
    if(gp<T||k<1){if(k>0.5)gLab='Purkinje fibres';else{gOrg='Heart';gLab='Myocardium'}oE+=mix(CME,PKF[0],k);oH+=mix(CMH,PKF[1],k);oR+=PKF[2]*k}else fibroL(s,g,px,0.4);return}
  const e0=oE,h0=oH;
  voroB(s/1.25,gp,34,0.75,1042);const i=vI,j=vJ,b=vB,dx=vDx*1.25,dy=vDy,r=hyp(dx,dy);
  if(i!==pkI||j!==pkJ||o!==pkO){pkI=i;pkJ=j;pkO=o;const h=hi(i,j,1042),sc=(i+0.5+((h&65535)/65536-0.5)*0.75)*34*1.25,gc=(j+0.5+((h>>>16)/65536-0.5)*0.75)*34;pkOk=gc>15&&gc<pkT(o,sc)-15?1:0}
  if(!pkOk){fibroL(s,g,px,0.36);return}
  gLab='Purkinje fibres';
  const w=det(px,2,6),rim=sstep(7,3,b),h=h2(i,j,1043);
  let E=mix(0.3,0.82,rim)*(1+0.12*(vnoise(s/3,gp/3,1044)-0.5)*w)-0.25*line(b,0.5,px)*w,H=0.03;   // a pale middle, pink myofibrils at the rim, a fine line between cells
  if(h<0.62){const two=h<0.12?5.2:0,n=mx(nucl(dx-two,dy,4.2,3.7,1,0,px,1.25,0.55),two?nucl(dx+two,dy,4,3.6,1,0,px,1.25,0.55):0);H=mix(H,n,w);E=mix(E,0.45,sstep(7.5,5,hyp(dx,dy))*w*(two?0:1))}
  oE+=E;oH+=H;
  if(px>4){const k=det(px,4,8);oE=e0+mix(PKF[0],oE-e0,k);oH=h0+mix(PKF[1],oH-h0,k);oR+=PKF[2]*(1-k)}
}
function chamber(x,y,px,d,o){
  if(lvOn&&o.lvh)d=lvWall(x/1000,y/1000,d);
  if(d>0)return endocard(x,y,px,d*1000,o);
  gOrg=o.name;blood(x,y,px);
}
// A mouth can affect only the first 0.36 mm beyond the reach of the lining (0.22 mm).
function atriumTile(o,X,Y,R){
  const list=o.mouths;list.length=0;
  for(const v of o.ports)if(sdf(v.sh,X,Y)<R+0.6)list.push(v)}
// The atrium and each of its mouths draw the side nearer their own lumen. The two depths meet
// in a rounded corner (at most 90 um beyond either outline). Leave the blood inside each outline
// to its own organ, including where the vena cava is in front of the right atrium.
function atrium(x,y,px,d,o){
  if(d<=0){blood(x,y,px);return}
  let b=2,v=null;
  if(o.mouths)for(let i=0;i<o.mouths.length;i++){
    const p=o.mouths[i],e=sdf(p.sh,x/1000,y/1000);if(e<d)return false;
    if(e<b){b=e;v=p}}
  return atrialWall(x,y,px,o,v,d,b)}
// Keep the ordinary vessel renderer for tiles away from the atrium. The widest wall is 0.6 mm
// and the transition reaches another 1.1 mm beyond it.
function inletTile(o,X,Y,R){
  const sh=o.atr.sh,r=R+2;
  o.fn=X<sh.bx0-r||X>sh.bx1+r||Y<sh.by0-r||Y>sh.by1+r?vessel:inlet}
function inlet(x,y,px,d,o){
  if(d<=0){if(o.w)return vessel(x,y,px,d,o);blood(x,y,px);return}
  const a=o.atr,b=sdf(a.sh,x/1000,y/1000);if(b<=d)return false;
  if(b-d>=1.1)return o.w?vessel(x,y,px,d,o):endocard(x,y,px,d*1000,o);
  return atrialWall(x,y,px,a,o,b,d)}
// g: depth under the shared surface, u: difference of depths (positive on the side of the
// vein or AV opening). The atrial lining thins to the intima of the vein, or continues into
// the ventricular inlet as a sheet of collagen. Purkinje fibres belong to the ventricles alone.
function atrialWall(x,y,px,a,v,da,dv){
  const g=sMin(da,dv,0.36)*1000;if(g<0){blood(x,y,px);return}
  if(da<=dv&&g>=114)return false;
  const u=(da-dv)*1000,t=sstep(0,1100,u),vein=u>0&&v.w>0,cv=vein&&v.w>=600?1:0,iv=cv?9:5;
  // Teaching ranges in um, including the loose tissue at the muscle. Even at the thickest
  // part of the left atrium the wall and rounding fit inside the 220 um search band.
  const n=vnoise(x/540,y/540,1045),h=a.left?80+34*n:50+24*n,ti=mix(h,vein?iv:52,t);
  if(g>=ti){
    if(!vein)return false;
    // Each layer tapers to nothing at the atrium, leaving just the lining. A straight stretch
    // of vein here, clear of all other branches: no change of pattern or vessel type in vsTex.
    const w=ti+(v.w-iv)*t,med=ti+(v.w*(cv?0.2:0.3)-iv)*t;if(g>=w)return false;
    if(px>=13){vsFar(g,v,false,0,cv,ti,med);oE+=vfE;oH+=vfH;return}
    vjN=0;vjTp=0;vjDp=1;vsTex(x,y,px,v,vsS(v,x/1000,y/1000),g,false,0,cv,ti,med,w);return}
  const q=1-t,z=g/ti,loose=q*sstep(0.56,0.82,z),X=x/1000,Y=y/1000;
  const surface=g<(vein?3-0.6*t:3)&&px<3.5;
  gLab=surface?'Endothelium':vein?'Tunica intima':loose>0.5?'Subendocardium':'Endocardium';
  // As the section grain disappears, keep the mean light of the lining at high power.
  const amt=(mix(vein?0.5:0.62,0.58,q)-0.2*loose)*(1-q*0.048*(px>=16?1:1-secFade));
  const m=q*(a.left?1:0.3)*sstep(0.13,0.28,z)*sstep(0.67,0.48,z);
  // At the bend the fibres turn with the surface. Use the same gate as at a branching vessel:
  // blend the collagen across the line, keeping a nucleus whole on the side containing its centre.
  if(abs(u)<22&&px<20){
    const sa=vsS(a,X,Y),sv=vsS(v,X,Y),k=sstep(-22,22,u);
    let dx=0,dy=0;
    if(px<5){
      sdfD(a.sh,X,Y,da);const ax=sgX,ay=sgY;sdfD(v.sh,X,Y,dv);
      dx=ax-sgX;dy=ay-sgY;const wa=0.5-u/720;   // derivative of the smooth minimum above
      vgX=sgX+wa*dx;vgY=sgY+wa*dy;
      cgOn=1;vsGate(a,X,Y,sa,-u,-dx,-dy)}
    atrialLining(sa,g,px,amt,m,surface,false);
    const e=oE,b=oH;oE=0;oH=0;
    if(cgOn)vsGate(v,X,Y,sv,u,dx,dy);
    atrialLining(sv,g,px,amt,m,surface,v.w>0);cgOn=0;
    oE=mix(e,oE,k);oH=mx(b,oH);return}
  if(!surface&&px<5&&(g<10||ti-g<7)){   // keep the flattened fibroblast nuclei clear of either face
    cgOn=1;cgA=0;cgB=g<ti/2?1:-1;cgR=cgB>0?g-6:ti-g-3}
  atrialLining(px<20?vsS(u>0?v:a,X,Y):0,g,px,amt,m,surface,vein);cgOn=0}
function atrialLining(s,g,px,amt,m,surface,vein){
  if(surface)return vein?vsEndothelium(s,g,px):heartEndothelium(s,g,px);
  fibroL(s,g,px,amt);
  // A few strands of smooth muscle and fine wavy elastic fibres, most conspicuous on the left.
  if(m>0){
    if(px>=20){oE=mix(oE,0.78,0.24*m);oH=mix(oH,0.055,0.24*m);return}
    const f=sstep(0.54,0.76,vnoise(s/165,g/14,1046));
    const w=m*mix(0.24,f,det(px,5,20));
    if(w>0){const e=oE,b=oH;oE=0;oH=0;smusL(s,g,px,0);oE=mix(e,oE,w);oH=mix(b,oH,w)}
    if(px<5){const j=floor(g/14),r=g-(j+0.5)*14-2.1*sin(s/18+3*vnoise(s/95,j,1047));
      oE+=0.31*m*(1-f)*line(abs(r),0.56,px)*det(px,1,5)}}
}
// ----- nervous system -----
// The brain from far off is the colour its cells and fibres come to at high power, measured: a tissue of dark nuclei on a pale ground passes more
// light than the same stain spread evenly would. WME, WMH: white matter, with the pale halos and the nuclei of its oligodendrocytes.
const WME=0.541,WMH=0.028;
let wmIn=0;
// A tumor that grows between the cells of the brain or cord sets natFew, the share of them that is left. Each that is left is as dark as any. How far a
// point then lies in one is the larger of cxCov and wmIn, both cleared beforehand (see natGround).
let natFew=1;
function natGround(px,few){natFew=px<6?few:1;cxCov=wmIn=0;if(px<CELL_PX)cellEdge=true}
function natShare(px,few){natFew=1;return px<6?few+(1-few)*mx(cxCov,wmIn):few}   // the share of the native stain at this point
function whiteM(x,y,px,few=1){ // few: the share of its glial cells that are there, where it borders on the cortex (see cerebrum). wmIn: how far the point is then in one
  gLab='White matter';
  let E=WME,H=WMH;
  if(px<12){const d=det(px,2.5,12),w=vnoise(x/1800,y/1800,113);
    const n=w<0.5?vnoise(x/38,y/5,114):vnoise(x/5,y/38,114);E=mix(WME,0.56,det(px,1.5,5))*(1+0.28*(n-0.5)*d);
    voro(x,y,17,0.9,117);
    if(h2(vI,vJ,118)<0.4*few*natFew&&gliaStands(x)&&(few>=1||wmClear(x,y))&&(!dgOn||vF>4.7||dgGlia(x,y))){const rim=sstep(4.6,3,vF)*det(px,1.5,5);
      wmIn=rim;
      E=mix(E,0.22,rim);H=mix(H,nucl(vDx,vDy,2.3,2.2,1,0,px,2.1,0.1),det(px,2,6))}else H*=1-det(px,2,6)}
  if(px>4&&px<390)E+=0.063*sstep(4,8,px)*lowGrain(x,y);
  oE+=E;oH+=H;
}
// May the glial cell of the white matter that voro has just found stand, with its pale rim, where its tissue ends nearby?
function gliaStands(x){
  if(!cellEdge||x!==gX||vF>4.7&&!cellTry)return true;
  const r=mn(4.6,cellInr(vI,vJ,17,0.9,117));
  return cellAsk(vI,vJ,117,vDx,vDy,r,r,1,0)
}
function wmClear(x,y){ // is it clear of the last neurons of the cortex?
  if(vF>4.7)return true;
  const a=vI,b=vJ,c=vDx,d=vDy,f=vF,ok=cxClear(x-c,y-d,4.8);
  vI=a;vJ=b;vDx=c;vDy=d;vF=f;return ok
}
let cxL=0;   // set to 1 by the cerebrum while it draws its six-layered cortex; 0 everywhere else that uses this grey matter
let cxO=null;
let cxOc=0.62;
let cxS0=5;
let cxS1=4.5;
let cxM=0;   // how far the cortex at a point is motor cortex, 0 to 1, and
let cxV=0;   // how far it is visual cortex: both ease in over a few millimetres, so no line separates one kind of cortex from the next
let cxNo=0;  // set by a caller to leave out the neuron of this lattice cell
let ncX=0;
let ncY=0;
const CXN=['','Layer I · molecular','Layer II · external granular','Layer III · external pyramidal','Layer IV · internal granular','Layer V · internal pyramidal','Layer VI · multiform'];
function cxReg(o,X,Y){const ax=abs(X);cxM=o.motor?sstep(38,31,Y)*sstep(3,8,ax)*sstep(36,28,ax):0;cxV=o.calc?sstep(4.4,2.4,sdf(o.calc,X,Y)):0}
// Is this point within reach of the neuron that its cell of the grey-matter lattice may hold? If so (ncX,ncY) is that neuron's centre. A boundary inside
// grey matter is then decided at the centre for every pixel of the neuron, which keeps the neuron whole on one side of it.
function nearCell(x,y,occ=0.62){voro(x,y,46,0.9,113);if(h2(vI,vJ,114)<occ&&vF<13){ncX=x-vDx;ncY=y-vDy;return true}return false}
// Small crowded cells in the granular layers II and IV, pyramids growing larger from III to V, spindle cells in VI; motor cortex has almost no IV and
// giant cells in V; visual cortex has a wide IV. Sets how many lattice cells hold a neuron and how large the neurons are at a depth (um), and returns the layer.
function cxLay(dp){const b4=1430-200*cxM+320*cxV,ly=dp<230?1:dp<480?2:dp<1150?3:dp<b4?4:dp<2020+180*cxV?5:6;
  if(ly===2){cxOc=0.9;cxS0=3.9;cxS1=1.5}else if(ly===3){cxOc=0.6;cxS0=5.8;cxS1=3.6}else if(ly===4){cxOc=0.92;cxS0=3.8;cxS1=1.4}
  else if(ly===5){cxOc=0.5;cxS0=8.3+0.6*cxM;cxS1=4.6+1.2*cxM}else if(ly===6){cxOc=0.66;cxS0=5;cxS1=3}else cxOc=0;
  if(cxV>0&&dp>1385&&dp<1470)cxOc=mix(cxOc,0.15,cxV);   // few cell bodies in the stripe of Gennari
  return ly}
// The layer and local direction to the pia belong to the centre of a soma.
// Keep the last few lattice sites so tracing a dendrite needs no more
// distances to the folded surface. The organ in the key distinguishes planes.
const cxSites=Array.from({length:128},()=>({}));
// The cortex gives way to the white matter dq mm below the pia, along an uneven line and over a third of a millimetre: from -1, all cortex, to 1.
function cxEnd(x,y,dq,px){return (dq-2.8-0.3*(vnoise(x/420,y/420,117)-0.5)-0.14*(vnoise(x/95,y/95,118)-0.5)*det(px,20,60))/0.16}
function cxSite(i,j){
  const a=cxSites[(i+19*j)&127];
  if(a.o===cxO&&a.i===i&&a.j===j&&a.age===cellAge)return a;
  a.i=i;a.j=j;a.o=cxO;a.age=cellAge;a.reach=0;
  const h=hi(i,j,113),X=(i+0.5+((h&65535)/65536-0.5)*0.9)*0.046,Y=(j+0.5+((h>>>16)/65536-0.5)*0.9)*0.046;
  cxReg(cxO,X,Y);
  const dq=cerDepth(X,Y,cxO),ly=cxLay(1000*dq);
  if(h2(i,j,114)>=cxOc)return a;
  if(dq>2.4&&h2(i,j,1161)<sstep(-1,1,cxEnd(X*1000,Y*1000,dq,0.5)))return a;   // (towards the white matter they thin out one by one)
  if(cxO.ad&&adLost(i,j,X,Y,ly))return a;
  const room=cellInr(i,j,46,0.9,113)-0.6;
  if(room<4.3)return a;
  const z=h2(i,j,115),b=h2(i,j,123),t=h2(i,j,124),f=h2(i,j,125);
  // Only occasional large pyramids in motor V are Betz cells. A section
  // through a pyramid can miss its apex and leave a rounder profile.
  a.betz=ly===5&&cxM>0.55&&z>0.84&&room>17;
  a.pyr=a.betz||((ly===3||ly===5)&&b>0.21);
  a.spindle=ly===6&&b>0.28;
  a.r=mn(room*(a.pyr?0.77:0.86),a.betz?16+4*t:cxS0+cxS1*z);
  a.base=mn(room,a.r*(a.pyr?1.72:a.spindle?1.54:1.14));
  if(!pvClear(X*1000,Y*1000,a.base,PVC))return a;   // (it would touch a vessel)
  a.reach=a.base;
  let theta=b*TAU;
  if(a.pyr||a.spindle){
    const x=cerDepth(X-0.02,Y,cxO)-cerDepth(X+0.02,Y,cxO),y=cerDepth(X,Y-0.02,cxO)-cerDepth(X,Y+0.02,cxO);
    theta=atan2(y,x)+(t-0.5)*(a.pyr?0.75:1.8)}
  a.x=cos(theta);a.y=sin(theta);a.lean=f-0.5;a.tint=h2(i,j,126);
  if(a.pyr){
    // A neighbour close to the base need not shorten the apical dendrite.
    // Trace both edges of its path up to the next cell's territory.
    const slot=(113&15)*80,l=0.38*a.lean,dx=a.x-l*a.y,dy=a.y+l*a.x,w=0.23*a.r;
    unitSides(slot,i,j,46,0.9,113);
    const len=mn(contourRay(slot,dx,dy,-w*a.y,w*a.x),contourRay(slot,dx,dy,w*a.y,-w*a.x));
    a.reach=mx(a.reach,mn(len-0.6,a.r*(1.6+1.15*f)))}
  a.width=(a.spindle?0.51:a.pyr?0.61:0.68)+0.31*h2(i,j,127);
  a.n=mn(a.betz?6.3:5.1,a.r*(ly===2||ly===4?0.63:a.spindle?0.44:0.44+0.1*t));
  a.cut=h2(i,j,128);
  return a}
// A single cut through a neuron may miss the apical dendrite or most of
// the basal processes. Keep the orientation and section profile fixed
// at its centre, including when crossing a tile or changing magnification.
const gmSites=Array.from({length:256},()=>({}));
function gmSite(i,j,big,ca){
  const a=gmSites[(i+17*j)&255];
  if(a.i===i&&a.j===j&&a.big===big&&a.ca===ca&&a.age===cellAge)return a;
  a.i=i;a.j=j;a.big=big;a.ca=ca;a.reach=0;a.age=cellAge;
  const h=h2(i,j,ca?473:115),k=h2(i,j,691),b=h2(i,j,692),l=h2(i,j,693);
  a.cut=b;a.lean=l-0.5;a.tint=h2(i,j,694);
  let angle=TAU*k;
  if(ca){
    const z=hi(i,j,472),x=(i+0.5+((z&65535)/65536-0.5)*0.85)*0.022,
      X=abs(x),Y=(j+0.5+((z>>>16)/65536-0.5)*0.85)*0.022,
      d=curveBand(ca,X,Y),s=cvS,t=s/ca.L,w=hipW(t);
    if(d>=w||h2(i,j,476)>=hipOcc(t)*sstep(w,w*0.8,d))return a;
    a.field=t<0.17?'Subiculum':t<0.58?'CA1':t<0.68?'CA2':t<0.86?'CA3':'CA4';
    // The normal towards the radiatum reverses around the bend and
    // across the midline. Hilar profiles are less uniformly oriented.
    curveAt(ca,X+0.04,Y);const sx=cvS-s;
    curveAt(ca,X,Y+0.04);const sy=cvS-s;
    angle=atan2(-sx,x>0?sy:-sy)+(k-0.5)*(t>0.86?3.8:0.95);
    const room=cellInr(i,j,22,0.85,472);
    if(room<3.5)return a;
    a.pyr=b>(t>0.86?0.57:0.24);a.multi=t>0.86&&!a.pyr;
    a.r=mn((8.4+3.2*h)*(t>0.58&&t<0.86?1.12:1),room*1.33);
    a.width=0.53+0.27*h2(i,j,695);a.base=mn(14,a.r*1.48);
    a.reach=a.pyr?mn(19,a.r*(1.62+0.87*l)):a.base;
    a.n=mn(room*0.67,mn(5.2,a.r*mn(a.width*0.74,0.38+0.13*k)));
  }else{
    // In the deep nuclei, brainstem and cord, vary oval and multipolar
    // profiles without imposing the polarity of a cortical pyramid.
    const room=mn(12.95,cellInr(i,j,46,0.9,113)-0.3);
    if(room<4)return a;
    a.pyr=false;a.multi=b>(big>1?0.22:0.55);
    a.r=mn(room*0.94,(5.2+4.4*h)*big);
    a.base=mn(room,a.r*1.55);
    const z=hi(i,j,113);
    if(!dgClear((i+0.5+((z&65535)/65536-0.5)*0.9)*46,(j+0.5+((z>>>16)/65536-0.5)*0.9)*46,a.base,PVC))return a;   // (it would touch an arteriole)
    a.reach=a.base;
    a.width=0.68+0.29*h2(i,j,695);
    a.n=mn(5.5,a.r*(0.45+0.14*k))
  }
  a.x=cos(angle);a.y=sin(angle);
  return a}
// A smooth union rounds the origins of the few proximal processes in the cut.
function cxJoin(a,b){const h=mx(0,0.25-abs(a-b));return mx(a,b)+h*h}
let cxE=0,cxH=0,cxBody=0;
function cxSoma(a,px,E,ad=false){
  const r=a.r,u=(vDy*a.x-vDx*a.y)/r,v=(vDx*a.x+vDy*a.y)/r,
    j=a.lean,k=a.tint,grain=det(px,0.5,2.5),b=a.cut,
    end=(v>0?a.reach:a.base)-vF,
    margin=(a.ca?mn(end,0.48*(vF2-vF)):end)/r;
  if(margin<=0)return;
  let d;
  if(a.ca&&a.hilar)d=hilProfile(a,u,v,margin);
  else if(a.ca&&a.pyr){
    // A CA soma tapers into a single apical stem. Usually only the
    // origins of one or two basal dendrites are in the same thin cut.
    const tip=u-0.31*j*v,wide=a.width*mx(0.24,1-(0.33+0.16*k)*v);
    d=1-hyp(tip/wide,v*(v<0?1.18+0.24*b:0.68+0.19*k));
    if(v>0)d=cxJoin(d,mn(0.23-0.07*v,margin*0.38)-abs(tip+0.045*sin(4*v+6*k)));
    if(v<0&&b>0.46){
      const x=abs(u),w=u<0?0.18+0.05*j:0.12+0.08*k;
      d=cxJoin(d,mn(w-0.14*x,margin*0.34)-abs(v+0.22+x*(u<0?0.47+k:0.77-j)))}
  }else if(a.pyr){
    const w=mx(0.38,1-(0.21+0.31*j)*v),tip=u-0.38*j*v;
    d=1-hyp((u-0.26*j*v*v)/(a.width*w),v*(v<0?1.12+0.3*b:0.92+0.19*k));
    // A taper towards the pia and two unequal basal roots. Fade them
    // before the nearest neighbour, even in a crowded field.
    if(v>0)d=cxJoin(d,mn(0.29-0.079*v,margin*0.38)-abs(tip+0.055*sin(4*v+k*6)));
    if(v<0){
      const x=abs(u),l=u<0?0.19+0.91*k:0.67-0.94*j;
      const base=u<0?0.32-b*0.19:0.125+0.17*b;
      d=cxJoin(d,mn(base-0.2*x,margin*0.33)-abs(v+l*x))}}
  else{
    d=1-hyp((u-0.29*j*v*v)/a.width,v*(a.spindle?0.73:1.06));
    if(a.multi){
      const q=mn(0.23-0.09*abs(v),0.4*margin);
      d=cxJoin(d,q-abs(u-j*v*v*0.6));
      if(u>0||b>0.87)d=cxJoin(d,mn(0.21-0.11*abs(u),0.4*margin)-abs(v+0.17-(k-0.5)*1.8*u))
    }
  }
  const edge=r*d+mn(1,margin*3)*grain*(1.15*speck(gX*0.17,gY*0.17)+0.42*speck(gX*0.41,gY*0.41));
  if(isMode&&neuronDies(a)){deadNeuron(a,u,v,px,E,edge,margin);return}
  const c=aa(edge,px+0.68)*sstep(0,0.24,margin);
  if(c<=0)return;
  gLab=a.betz?'Betz cell':a.pyr?'Pyramidal neuron':'Neuron';
  const body=sstep(2.22,0.45,vF/r),nissl=grain?speck(gX*0.54,gY*0.54)+0.53*speck(gY*1.2,gX*1.2):0;
  let e=0.52+0.11*body,h=(0.19+0.18*k+grain*(0.17*nissl+0.42*sstep(0.26,0.81,nissl)))*body+0.065*(1-body);
  if(a.ca){e+=0.065*body;h+=(0.08+0.07*k)*body}
  // Vesicular nucleus with an eccentric nucleolus. The plane can graze
  // the nucleus and miss the nucleolus, especially in the smaller profiles.
  const n=a.n,x=r*u-0.45*n*j,y=r*v+(a.pyr?0.3*b:0.13)*n,q=hyp(x,y*(1.11-0.22*k)),m=aa(n-q,px+0.25);
  if(m>0){
    const dot=b<(a.pyr?0.24:0.62)&&!a.betz?0:aa(n*(0.16+0.11*b)-hyp(x+0.63*n*j,y+0.63*n*(k-0.5)),px);
    e=mix(e,0.29,m);
    h=mix(h,0.15+0.38*sstep(4.6,2.5,n)+0.3*sstep(0.75,1,q/n)+0.14*nissl+1.8*dot,m)}
  cxE=mix(E,e,c);cxH=h*c;cxBody=c*(1-m);cxCov=c;
  if(ad&&a.pyr)adTangle(a,u,v,px,c,E);
  if(lbMode)lewySoma(a,u,v,px,c)
}
// Is there room for a cell of radius r beside the arterioles of the deep nuclei?
let dgOn=0;   // 1 while the deep nuclei are drawn
function dgClear(x,y,r,least){
  if(gPl)return true;
  const g=pvFind(x,y);
  return g>r+PVR||PV[pvN+2]!==3||g>r+mx(least,0.6+pvEdge(pvN,pvT,pvU))
}
function dgGlia(x,y){const a=vI,b=vJ,c=vDx,d=vDy,f=vF,ok=dgClear(x-c,y-d,4.8,0);vI=a;vJ=b;vDx=c;vDy=d;vF=f;return ok}
function gmClear(x,y,r,dp,big,ca){
  if(snOn)return snClear(x,y,r);
  if(ca&&ca.dg){voro(x,y,48,0.93,731);const a=hilSite(vI,vJ,ca);return !a.reach||vF>mx(a.base,a.reach)+r}
  if(ca)voro(x,y,22,0.85,472);
  else{
    if(dp<=230)return true;
    if(!dgClear(x,y,r,0))return false;
    voro(x,y,46,0.9,113);
    if(vF>=13+r||h2(vI,vJ,114)>=0.62)return true
  }
  const a=gmSite(vI,vJ,big,ca);
  return !a.reach||vF>(a.pyr&&vDx*a.x+vDy*a.y>0.7*vF?a.reach:a.base)+r}
function cxClear(x,y,r){
  if(!pvClear(x,y,r))return false;
  voro(x,y,46,0.9,113);
  const a=cxSite(vI,vJ);
  return !a.reach||vF>a.reach+r||vF>a.base+r&&vDx*a.x+vDy*a.y<0.7*vF}
// Grey matter from far off: its ground of neuropil, glia and capillaries (GME, GMH), and what the bodies of its neurons add, in proportion to how
// many there are and how large (GNE, GNH for each unit of gmLoad). cxKp: the share of the lattice's neurons a caller keeps, where it leaves some out.
const GME=0.340,GMH=0.012,GNE=1.6e-4,GNH=3.6e-4;
let cxKp=1;
function gmLoad(occ,s0,s1,big){return occ*big*big*(s0*s0+s0*s1+s1*s1/3)}
let gfE=0,gfH=0;
function gmFar(dp){const L=dp>230?gmLoad(0.62,5,4.5,dp>900&&dp<2000?1.3:1)*cxKp:0;gfE=GME+GNE*L;gfH=GMH+GNH*L}   // (grey matter that is not cortex, as cortexG draws it at this depth)
let cxCov=0,cxFew=1;   // how far the last point drawn lies in a cell, or a capillary, of the cortex; the share of its glial cells that are there
function neuronStands(x,a){return !cellEdge||x!==gX||cellAsk(vI,vJ,113,vDx,vDy,a.base,a.base,1,0)}
function cortexG(x,y,px,dp,ca=null){ // dp = um below the pia
  gLab='Cerebral cortex';cxCov=0;
  let E=0.34,H=0,occ=0.62,s0=5,s1=4.5,big=dp>900&&dp<2000?1.3:1,gen=0;
  if(cxL){cxReg(cxO,x/1000,y/1000);const ly=cxLay(dp);gLab=CXN[ly];big=1;occ=cxOc;s0=cxS0;s1=cxS1;
    if(cxV>0){gen=sstep(1350,1385,dp)*(1-sstep(1470,1505,dp))*cxV;E=mix(E,0.52,gen);if(gen>0.5)gLab='Stripe of Gennari'}}   // visual cortex: a band of myelinated fibres within layer IV
  // Far stain per unit of neuronal area. Open cortical nuclei transmit
  // more light than the compact ones in the granular layers.
  const L=dp>(cxL?200:230)?gmLoad(occ,s0,s1,big)*cxKp:0,
    eF=mix(GME,0.52,gen)+(cxL?1.2e-4:GNE)*L,hF=GMH+(cxL?(s0<5?3.9e-4:2.4e-4):GNH)*L;
  if(px<14){const w=det(px,3,14);E*=1+0.16*(vnoise(x/2.6,y/2.6,119)-0.5)*det(px,0.6,3);let hn=0;
    if(dp>(cxL?200:230)&&!cxNo){voro(x,y,46,0.9,113);const h=h2(vI,vJ,114);
      if(natFew<1&&h2(vI,vJ,1162)>=natFew){}
      else if(cxL){const a=cxSite(vI,vJ);
        if(vF<a.reach&&neuronStands(x,a)){cxE=E;cxH=0;cxSoma(a,px,E,cxO.ad);E=cxE;hn=cxH}}
      else if(h<occ&&vF<13){const a=gmSite(vI,vJ,big,null);
        if(vF<a.reach&&neuronStands(x,a)){cxE=E;cxH=0;cxSoma(a,px,E);E=cxE;hn=cxH}}}
    voro(x,y,24,0.9,116);const g=h2(vI,vJ,120);
    if(g<0.3*cxFew*natFew){const rr=2.2+0.7*g*3,dx=vDx,dy=vDy;
      if(vF<rr+px*0.5||cellTry){
        const i=vI,j=vJ,r=cellEdge&&x===gX?mn(rr,cellInr(i,j,24,0.9,116)):0;
        if((cxL?cxClear(x-dx,y-dy,rr):gmClear(x-dx,y-dy,rr,dp,big,ca))&&(!r||cellAsk(i,j,116,dx,dy,r,r,1,0))){hn=mx(hn,nucl(dx,dy,rr,rr*0.92,1,0,px,2,0.15));cxCov=mx(cxCov,nM)}}}
    if(px<6){voro(x,y,130,0.9,121);if(h2(vI,vJ,122)<0.4&&vF<5){
      const dx=vDx,dy=vDy,f=vF,i=vI,j=vJ;
      if((cxL?cxClear(x-dx,y-dy,5):gmClear(x-dx,y-dy,5,dp,big,ca))&&(cxFew>=1||!cellEdge||x!==gX||cellAsk(i,j,121,dx,dy,5,5,1,0))){gLab='Capillary';cxCov=1;if(f>3.4){E=0.5;hn=0.4}else{E=0.05;if(h2(i,j,143)<0.5)oR+=1.2*redFree(dx,dy,px,2.9,hi(i,j,144))}}}}
    E=mix(eF,E,w);H=hF*(1-w)*(1-w)+hn*w;   // (the even tint comes in late: nuclei half faded still take most of the light they did)
  }else{E=eF;H=hF}
  if(px>6&&px<390)E+=0.067*sstep(6,14,px)*lowGrain(x,y);
  oE+=E;oH+=H;
}
// Merge the sulci with the outer surface once at plane set-up. A rounded
// lip at each opening lets the pia, all six layers and the white core of a
// gyrus turn together. Store only one depth grid for the folded surface.
// Distances are negative in tissue, as for any other organ. The separate
// outer outline still includes the CSF. The calcarine groove is also kept
// by the sagittal section so that the visual stripe follows its banks.
function sulcus(pts,R){return mkShape(strokeP(pts,R,0.55),6,0.16)}
function foldedPia(outline,grooves,lat){
  const p=mkShape(outline,6,0.16,false,lat),h=p.h;
  for(let i=0;i<p.d.length;i++)p.d[i]+=0.45;
  for(const c of grooves){
    const x0=mx(0,floor((c.bx0-6-p.x0)/h)),x1=mn(p.nx-1,Math.ceil((c.bx1+6-p.x0)/h)),
      y0=mx(0,floor((c.by0-6-p.y0)/h)),y1=mn(p.ny-1,Math.ceil((c.by1+6-p.y0)/h));
    // Round the lips more than the deep junctions to preserve narrow cores.
    for(let j=y0;j<=y1;j++)for(let i=x0;i<=x1;i++){
      const k=j*p.nx+i,a=p.d[k],b=-sdf(c,p.x0+i*h,p.y0+j*h),r=mx(1.35,mn(3.6,3.25+0.4*(a+b))),t=mx(0,r-abs(a-b));
      p.d[k]=mx(a,b)+t*t/(4*r)
    }
  }
  return p
}
function cerDepth(X,Y,o){
  const d=-(swOn&&o===S.cortex?piaAway(X,Y):sdf(o.pia,X,Y));
  return o.ad?adDepth(X,Y,d):d
}
// What a case adds to the cortex once it is drawn (dc: mm below the pia). cxCase: 1 Lewy bodies, 2 amyloid angiopathy, 0 none.
let cxCase=0;
function cortexCase(x,y,px,dc){if(cxCase===1)lewyCortex(x,y,px,dc);else if(cxCase===2)caaCortex(x,y,px,dc)}
function cerebrum(x,y,px,d,o){cerebrumV(x,y,px,d,o,cerebrumT)}
// The vessels that enter from the meninges, with their space, lie over everything else (tissue: what draws it).
function cerebrumV(x,y,px,d,o,tissue){
  const g=px<PVX?pvFind(x,y):1e9;
  if(g>PVR+px){tissue(x,y,px,d,o);return}
  const n=pvN,t=pvT,u=pvU,e=oE,h=oH,r=oR;
  oE=oH=oR=0;
  if(g>-2||px>1.5)tissue(x,y,px,d,o);
  pvDraw(x,y,px,g,n,t,u);
  oE+=e;oH+=h;oR+=r
}
function cerebrumT(x,y,px,d,o){
  const X=x/1000,Y=y/1000,dc=cerDepth(X,Y,o);cxCov=0;
  if(dc<0){csf(x,y,px);return}
  if(dc<0.023&&px<CELL_PX)cellEdge=true;
  if(dc<0.017&&piaSheet(x,y,px,dc*1000,12,0,1,1,o))return;
  if(dc<2.3){cxL=1;cxO=o;cortexG(x,y,px,dc*1000);cxL=0;if(cxCase)cortexCase(x,y,px,dc);return}
  if(dc>3.4){whiteM(x,y,px);return}
  // Where the cortex gives way to the white matter the ground of one passes into that of the other, but each cell of either is there or not.
  const s=cxEnd(x,y,dc,px),t=sstep(-1,1,s);
  if(abs(s)<1.07&&px<CELL_PX)cellEdge=true;
  if(t<=0){cxL=1;cxO=o;cortexG(x,y,px,dc*1000);cxL=0;if(cxCase)cortexCase(x,y,px,dc);return}
  if(t>=1){whiteM(x,y,px);return}
  const e0=oE,h0=oH;cxL=1;cxO=o;cxCov=0;cxFew=1-t;cortexG(x,y,px,dc*1000);cxL=0;cxFew=1;
  const ce=oE-e0,ch=oH-h0,lab=gLab;oE=e0;oH=h0;wmIn=0;whiteM(x,y,px,t);
  const k=(t+(1-t)*wmIn)*(1-cxCov);
  oE=e0+mix(ce,oE-e0,k);oH=h0+mix(ch,oH-h0,k);if(k<0.5)gLab=lab;
  if(cxCase)cortexCase(x,y,px,dc)
}
// A pear-shaped soma at the junction of the two cortical layers. The
// broad base faces the granules. Often only the root of the dendrite
// towards the molecular layer is in the plane of the section.
function purkinje(x,y,px,o){
  const X=abs(x),a=o.pk;
  for(let j=floor((y-37)/210);j<=floor((y+37)/210);j++)
    for(let i=floor((X-37)/210);i<=floor((X+37)/210);i++)
      for(let k=o.pkHead[i+j*o.pkN];k;k=a[k+4]){
        const dx=X-a[k],dy=y-a[k+1];
        if(dx*dx+dy*dy>37*37||natFew<1&&(h2(k,7,154)>=natFew||x===gX&&cellEdge&&!cellAsk(k,x<0?1:2,1152,dx,dy,10,10,1,0)))continue;
        const ca=a[k+2],sa=a[k+3],h=h2(k,x<0?1:2,152),b=h2(k,3,154),r=10.4+3*h;
        const u=(dx*sa-dy*ca)/r,v=(dx*ca+dy*sa)/r,lean=(b-0.5)*0.4;
        let d=1-hyp((u-lean*v)/(0.94-0.21*v),v*0.79);
        if(v>0.6&&b>0.19)d=cxJoin(d,mn(0.29-0.09*v,(1.57+0.84*h-v)*0.5)-abs(u-lean*v-0.063*sin(4*v+4*h)));
        if(isMode&&purkinjeDies(k,x<0?1:2)){if(deadPurkinje(x,y,px,k,u-lean*v,v,d*r,r))return;continue}
        const c=aa(d*r+det(px,0.5,2.5)*speck(x*0.19,y*0.19),px+0.35)*det(px,3,7);
        if(c<=0)continue;
        const f=hyp(u-lean,v+0.16)*r,n=5.1+1.45*h,w=aa(n-f,px),grain=det(px,0.65,2.5)*speck(x*0.5,y*0.5);
        const H=mix((0.24+0.16*b+0.23*grain)*sstep(2.1,0.83,v),0.14+0.21*sstep(n-1.7,n,f)+0.11*grain+
          1.95*aa(1.38-r*hyp(u-lean*0.7,v+0.19+0.15*(h-0.5)),px),w);
        gLab='Purkinje cell';oE=mix(oE,mix(0.6,0.28,w),c);oH=mix(oH,H,c);cxCov=mx(cxCov,c);return
      }
}
const CGH=0.497,CGY=0.058;   // the granular layer from far off (measured)
// The end of a fissure spans just a few samples of the distance grid.
// Interpolate the two edges of its pial lining with continuous slopes.
// Only this thin strip needs the wider stencil. Leave the outer contour
// and the depths used to place the Purkinje row and granule cells alone.
function cblCubic(a,b,c,d,t){
  return b+0.5*t*(c-a+t*(2*a-5*b+4*c-d+t*(3*(b-c)+d-a)))}
function cblPia(x,y,p){
  const u=(abs(x)/1000-p.x0)/p.h,v=(y/1000-p.y0)/p.h,n=p.nx,
    i=floor(u),j=floor(v),k=i+j*n,d=p.d,f=u-i;
  return -1000*cblCubic(
    cblCubic(d[k-n-1],d[k-n],d[k-n+1],d[k-n+2],f),
    cblCubic(d[k-1],d[k],d[k+1],d[k+2],f),
    cblCubic(d[k+n-1],d[k+n],d[k+n+1],d[k+n+2],f),
    cblCubic(d[k+2*n-1],d[k+2*n],d[k+2*n+1],d[k+2*n+2],f),v-j)}
function cerebellum(x,y,px,d,o){
  let um=cblUm(x,y,o);
  if(um> -30&&um<42&&d< -0.08)um=mix(um,cblPia(x,y,o.pia),sstep(-0.08,-0.24,d));
  if(um<0){gLab='Fissure';return}
  if(um<18&&px<CELL_PX)cellEdge=true;
  if(um<17&&piaSheet(x,y,px,um,12,0,1,2,o,d))return;
  if(!gPl&&x>28000&&pathOn('lhermitte')&&dysplasticFolia(x,y,px,um,o))return;
  cerebellarLayers(x,y,px,um,o)
}
function cerebellarLayers(x,y,px,um,o){
  if(um>640){whiteM(x,y,px);return}
  gLab=um<303?'Molecular layer':um<612?'Granular layer':'White matter';
  let E=mix(0.4*(1+0.1*(vnoise(x/3,y/3,148)-0.5)*det(px,0.6,3)),0.26,sstep(297,311,um)),H=0;
  if(um<303){ // sparse stellate and basket cells; beside the Purkinje layer each is placed by its own centre
    if(um<290||px>=5.5)cxCov=cellsN(x,y,px,30,0.28*natFew,2.2,1.9,0.2,149);
    else{voro(x,y,30,0.9,149);const cx=vDx,cy=vDy,ci=vI,cj=vJ;
      if(h2(ci,cj,150)<0.28*natFew&&cblUm(x-cx,y-cy,o)<297){const rr=2.2*(0.85+0.3*h2(ci,cj,151));H+=nucl(cx,cy,rr,rr*0.88,1,0,px,1.9,0.2);cxCov=nM}}}
  if(um>312){ // granule cells, with pale glomeruli between them; the edge towards the white matter is ragged, cell by cell
    const gw=sstep(312,324,um)*(1-sstep(602,620,um));
    if(px<12){voro(x,y,34,0.9,150);const isl=h2(vI,vJ,151)<0.6,near=vF<15;
      if(isl){const c=aa(7.5-vF,px)*gw;E+=0.12*c;H+=0.05*c}
      const w=det(px,1.5,5.9),inside=um>327&&um<596;
      voro2(x,y,6.5,0.9,152);const d2=vF2,bx=wDx,by=wDy,bi=wI,bj=wJ;
      let h=granN(x,y,vDx,vDy,vI,vJ,px,o,inside,near);
      if(d2<3.5)h=mx(h,granN(x,y,bx,by,bi,bj,px,o,inside,near));
      H+=mix(CGH*gw,h,w);oY+=CGY*gw*(1-w)}
    else{H+=CGH*gw;oY+=CGY*gw}}   // from far off the layer is what its crowded nuclei and the pale glomeruli between them come to: lighter, and a little less blue, than one even stain
  const ww=sstep(598,626,um);
  if(ww>0){const e0=oE,h0=oH;whiteM(x,y,px);const we=oE-e0,wh=oH-h0;oE=e0;oH=h0;if(um>=612)gLab='White matter';E=mix(E,we,ww);H+=wh*ww}
  oE+=E;oH+=H;
  if(isMode===1&&um>268&&um<330)bergmannGlia(x,y,px,um,o);
  if(px<7&&um>260&&um<335)purkinje(x,y,px,o);
}
// The brainstem of the coronal section, level by level from above: midbrain with the red nuclei; pons, whose base is transverse fibres and pontine nuclei
// in alternating bands with bundles of corticospinal fibres running down through them; medulla with the pyramids beside the midline and the folded
// ribbon of each inferior olive; then the spinal cord, cut along its grey columns.
function brainstemC(x,y,px,o){
  let qx=x,qy=y;if(px<14&&nearCell(x,y)){qx=ncX;qy=ncY}   // where a neuron lies, its centre stands in for the pixel
  const X=qx/1000,ax=abs(X),Y=qy/1000+1.2*(vnoise(qx/3000,qy/3000,490)-0.5)+0.9*(vnoise(qx/650,qy/650,498)-0.5);
  const grey=(n,depth=1200)=>{cortexG(x,y,px,depth);if(gLab==='Cerebral cortex')gLab=n;else if(gLab==='Pyramidal neuron')gLab='Neuron'},white=n=>{whiteM(x,y,px);gLab=n};
  const tegm=()=>{const n=0.65*vnoise(qx/3200,qy/3200,155)+0.35*vnoise(qx/1100+9,qy/1100+4,159);if(n>0.58)grey('Reticular formation');else white('White matter')};
  if(Y<112){gOrg='Midbrain';if(hyp(ax-3.2,Y-104.6)<2.6){grey('Red nucleus');return}tegm();return}
  if(Y<138){gOrg='Pons';
    if(px>400){oE+=0.46;oH+=0.035;gLab='Base of the pons';return}
    if(vnoise(qx/800,qy/5200,492)>1-0.4*sstep(2,4.2,ax)*sstep(10.5,8,ax)){white('Corticospinal fibres');return}   // (the bundles thin out towards the midline and the sides, with no straight limit)
    const t=qy/1300+1.7*vnoise(qx/2100,qy/2600,491)+0.5*vnoise(qx/700,qy/900,497);if(t-floor(t)<0.4+0.22*vnoise(qx/1500,qy/1500,507))   // bands that wander, merge and vary in width
      {whiteK(x,y,px,1);gLab='Transverse pontine fibres'}else grey('Pontine nuclei');return}
  // In the caudal medulla, the section leaves the anterior cleft to
  // enter the ependyma-lined canal. The section passes out again at C2.
  if(y>160000&&y<186100&&abs(x)<76){
    const over=y<161000?y-161000:mx(0,y-186000),r=hyp(x,over);
    if(r<66){gOrg=Y<166?'Medulla oblongata':'Spinal cord';
      if(r<50){gLab='Central canal';return}
      ependymaEnd(px,r-50,x,y<173000?161000-y+over:y-186000-over,abs(over));return}
    if(px<CELL_PX)cellEdge=true}
  if(Y<166){gOrg='Medulla oblongata';
    {const fw=0.14*sstep(138,143,Y)*sstep(160.5,157,Y),fc=c01((fw-ax)*1000/mx(px,1)+0.5);   // the fissure: a slit that narrows to a faint line from far off, and does not appear from one zoom level to the next
      if(fc>=1){gLab='Anterior median fissure';return}
      if(fc>0){const e0=oE,h0=oH;white('Pyramid');oE=e0+(oE-e0)*(1-fc);oH=h0+(oH-h0)*(1-fc);if(fc>0.5)gLab='Anterior median fissure';return}}
    if(Y>158&&ax<(2.6+0.25*vnoise(qy/1400,3,493))*sstep(158,166,Y)){grey('Grey matter');return}
    if(ax<3.1){white('Pyramid');return}
    if(Y>147&&Y<163){
      const d=sdf(o.olive,ax+0.09*(vnoise(qx/450,qy/520,500)-0.5),0.78*qy/1000+0.22*Y);
      if(d<0.49){
        gOrg='Inferior olive';
        if(abs(d)<0.19&&!(ax<4.4&&abs(qy/1000-154.8)<0.95)){grey('Olivary nucleus',600);return}
        white(d<0?'Olivary hilum':'Amiculum of the olive');return}}
    tegm();return}
  gOrg='Spinal cord';
  // (the section leaves the cord forwards: past the central canal and the grey matter, to end in the white matter either side of the anterior median fissure)
  if(y>=186200&&px<40){const a=cordFis(x,y),k=fisK;   // a narrow cleft lined by pia, opening towards the surface
    if(a<0){gLab='Anterior median fissure';oE+=0.06*sstep(193300,192700,y);return}
    if(a<14*k+10&&px<CELL_PX)cellEdge=true;
    if(a<14*k+PIR&&piaSheet(x,y,px,a,14*k,x<0?-1:1,0)){gOrg='Meninges';return}
    if(qx!==x&&cordFis(qx,qy)<14*k+14)cxNo=1}   // (no neuron stands so near that the pia would cut it)
  if(ax<(2.5+0.4*vnoise(qy/1500,3,493))*sstep(191,184,Y))grey('Grey matter');else white('White matter (funiculus)');
  cxNo=0
}
// um outside the anterior median fissure of the coronal section
let fisK=0;
function cordFis(x,y){const v=y/1000;fisK=sstep(186.2,187.5,v);return abs(x)-1000*fisK*(0.012+0.035*sstep(188.5,193,v))}
// The brainstem in the midline, front to back. Midbrain: cerebral peduncle, substantia nigra, tegmentum, then the colliculi behind the aqueduct. Pons: a
// base of pontine nuclei with the transverse fibres cut across as round bundles and corticospinal fibres running down, and the tegmentum behind. Medulla:
// the pyramid in front.
// The midsagittal brainstem, painted region over region with soft edges, as the transverse sections are (tvP, tvBody). X runs back from the
// front and Y down; both are bent a little by noise so that no boundary is a ruled line.
let bsO=null,bsProjection=null;
function brainstemSK(qx,qy,o){
  const X0=qx/1000,Y0=qy/1000,X=X0+0.8*(vnoise(qy/1500,5,499)-0.5)+0.5*(vnoise(qx/520,qy/520,500)-0.5),Y=Y0+1.2*(vnoise(qx/3000,qy/3000,494)-0.5)+0.9*(vnoise(qx/650,qy/650,498)-0.5),e=0.3;
  tvT=sstep(0.48,0.68,0.65*vnoise(qx/3200,qy/3200,155)+0.35*vnoise(qx/1100+9,qy/1100+4,159));tvM=0;tvK=0;tvLg='Reticular formation';tvLw='White matter';
  bsO=Y<105?'Midbrain':Y<129?'Pons':'Medulla oblongata';
  if(Y<105.5){const m=sstep(105+e,105-e,Y);
    // Follow the changing slope of the aqueduct through the tectum.
    const t=Y-90,axis=17.6+0.855*t-0.020*t*t;
    tvP(m*sstep(-e,e,X-axis-0.9),1,Y<97.55?'Superior colliculus':'Inferior colliculus',0);
    tvP(m*sstep(3.3,2.9,abs(X-axis)),1,'Periaqueductal grey',0);
    tvP(m*tvE(hyp((X-18.2)/0.85,(Y-95.6)/2.15),0.14),1,'Oculomotor nucleus',1);
    const base=X-0.25*(Y-96);
    snC=sstep(11.7,12.15,base+0.35*(vnoise(qx/540,qy/540,8757)-0.5));
    tvP(m*sstep(13+e,13-e,base),1,'Substantia nigra',3);
    tvP(m*sstep(11+e,11-e,base),0,'Cerebral peduncle',0)}
  if(Y>104.5&&Y<129.5){const m=sstep(105-e,105+e,Y)*sstep(129+e,129-e,Y)*sstep(13.5+e,13.5-e,X);   // the base of the pons
    if(m>0){tvP(m,1,'Pontine nuclei',0);
      voroB(qx,qy,1500,0.8,496);if(h2(vI,vJ,497)<0.62){const R=cellInr(vI,vJ,1500,0.8,496)*0.82;tvP(m*sstep(R+60,R-60,vF),0,'Transverse pontine fibres',2)}
      tvP(m*sstep(0.6,0.66,vnoise(qx/800,qy/5200,495)),0,'Corticospinal fibres',0)}}
  if(Y>128.5)tvP(sstep(129-e,129+e,Y)*sstep(12.8+e,12.8-e,X),0,'Pyramid',0);
  // The locus coeruleus, a slender column beside the floor of the rostral part of the fourth ventricle.
  if(Y0>102&&Y0<117)tvP(sstep(0.68,0.46,segD(X,Y,22.4,104.6,23.35,114.2)),1,'Locus coeruleus',5);
  // Paramedian motor nuclei along the floor of the fourth ventricle.
  if(Y0>116&&Y0<126)tvP(tvE(hyp((X-23.8)/0.95,(Y-121)/2.15),0.18),1,'Abducens nucleus',1);
  if(Y0>126&&Y0<141)tvP(tvE(hyp((X-19.5+0.72*(Y-132))/0.95,(Y-132)/4.9),0.18),1,'Hypoglossal nucleus',1);
  if(Y0>146){const c=sstep(146.5,154.5,Y0);tvT=mix(tvT,sstep(2.17,1.87,abs(X0-16)),c);if(c>0.5){tvLg='Grey matter';tvLw='White matter (funiculus)'}}   // towards the cord the scattered grey gathers into its central column
}
function brainstemS(x,y,px,o){
  if(y>139500&&abs(x-16000)<76&&px<CELL_PX)cellEdge=true;
  if(y>139500&&abs(x-16000)<66){gOrg='Medulla oblongata';
    if(abs(x-16000)<50){gLab='Central canal';return}
    ependyma(px,abs(x-16000)-50,y+(x<16000?1e5*EPW:0),16);return}
  tvBody(x,y,px,o,brainstemSK);gOrg=tvM===3&&gLab!==tvLw?'Substantia nigra':bsO;
  // Keep the projected parent when a soma, nucleus or capillary takes
  // over its label. A neighbouring white tract can override the grey.
  if((tvM===1||tvM===3||tvM===5)&&gLab!==tvLw)bsProjection=tvLg;
}
// Incomplete pial septa carry small vessels between the pineal lobules.
// Use the same curved, slope-corrected channel as in the islet at a wider spacing.
function pinealSand(x,y,sh){
  voro(x,y,640,0.8,501);
  if(vF>190||h2(vI,vJ,502)>=0.32)return 1e3;
  const r=Math.min(60+110*h2(vI,vJ,503),cellInr(vI,vJ,640,0.8,501)-16,-1000*sdf(sh,(x-vDx)/1000,(y-vDy)/1000)-56);
  return vF-r+18*(vnoise(x/63,y/63,509)-0.5)+6*(vnoise(x/18,y/18,510)-0.5)}
// The 40 µm pial capsule tapers into the 12 µm pia of the stalk.
// Where the gland and stalk meet there is no capsule between them.
function pinealCoat(o,x,y){
  const t=c01(1-(sdf(o.stalk,x/1000,y/1000)+0.012)/0.1);
  return 40*(1-t*t)
}
function pinealN(x,y,dx,dy,i,j,px,o,edge){
  if(dx*dx+dy*dy>29||h2(i,j,505)>0.86)return 0;
  const cx=x-dx,cy=y-dy;
  if(edge){
    // Leave room for the whole nucleus against the capsule or the bare attachment.
    const d=sdf(o.sh,cx/1000,cy/1000);
    if(d>-0.005||d>-0.046&&-1000*d<pinealCoat(o,cx,cy)+6||pinealSand(cx,cy,o.sh)<6)return 0}
  const z=isletVessel(cx/6,cy/6)*6,h=h2(i,j,506);
  if(z<3.8){
    if(z<1.5)oR+=1.46*det(px,1.5,4)*redCut(dx*islCos+dy*islSin,dy*islCos-dx*islSin,px,3.25,hi(i,j,507),0.84);
    return 0}
  if(z<10||h<0.11){
    const a=PI*h2(i,j,507),f=nucl(dx,dy,3.6,z<5.5?0.95:1.8,z<10?islCos:cos(a),z<10?islSin:sin(a),px,2.5,0.14);
    if(nM>0.5&&px<2)gLab=z<5.5?'Capillary endothelium':'Interstitial nucleus';
    return f}
  const r=2.74+h,s=nucl(dx,dy,r,r*0.89,1,0,px,1.69,0.72);
  return h<0.48?s+1.13*aa(0.76-hyp(dx+0.9,dy-0.43),px)*det(px,0.6,2):s}
function pineal(x,y,px,d,o){
  const dep=-d*1000;
  if(dep<40&&dep<pinealCoat(o,x,y)){gLab='Capsule';fibroD(x,y,px,0.7,o,dep);return}
  const sand=px<96?pinealSand(x,y,o.sh):1e3;
  if(sand<0){ // Irregular lamellae pick up the outline of each concretion.
    const w=detL(px,24,96);
    gLab='Corpus arenaceum (brain sand)';oE+=0.25;
    oH+=mix(0.235,1.014+det(px,3,14)*(0.31*sin(sand/4.7)+0.16*sin(sand/2.2)+0.16*speck(x/3,y/3)),w);return}
  gLab='Pinealocytes';
  const w=detL(px,2,8),t=detL(px,6,24);
  let H=0,sept=0,vessel=0;
  if(t){
    const z=isletVessel(x/6,y/6)*6;
    sept=sstep(18,7,z)*t;vessel=aa(4-z,px)*t;
    if(sept>0.5)gLab=vessel>0.5?'Capillary':'Vascular septum';
    if(w){
      voro2(x,y,10.6,0.82,504);
      const edge=dep<57||sand<20;
      H=pinealN(x,y,vDx,vDy,vI,vJ,px,o,edge);
      if(vF2<5.5)H=mx(H,pinealN(x,y,wDx,wDy,wI,wJ,px,o,edge))}}
  oE+=0.36-0.03*(1-w)+0.2*sept-0.45*vessel;
  // Keep the stain of the unresolved nuclei through the 4 µm level.
  oH+=0.055+0.16*(1-w)*(1-0.5*w)+H*w*mix(1,0.81,sstep(0.4,2.1,px));
}
function brainstem(x,y,px,d,o){
  if(o.sag&&y>155100)return false;   // below the foramen magnum it is the spinal cord, drawn with the vertebral column
  // The pia stops at the diencephalon, where the cerebral peduncle is
  // one with the white matter above it, and where the pons continues
  // directly into the white core of a cerebellar hemisphere.
  if(-d<0.035){
    const internal=o.sag?y<102000&&(sdf(o.forebrain,x/1000,y/1000)<0||sdf(o.stalk,x/1000,y/1000)<0||sdf(o.hypothalamus,x/1000,y/1000)<0):
      y<106800||o.cb&&y>115000&&y<137000&&cblUm(x,y,o.cb)>640;
    if(!internal&&!(o.cor&&y>190000&&px<40&&cordFis(x,y)<-1000*d)&&pia(x,y,px,d,o.sh))return}   // (the fissure is open at the surface)
  if(o.cor){brainstemC(x,y,px,o);return}
  if(o.sag){brainstemS(x,y,px,o);return}
  const n=0.65*vnoise(x/3200,y/3200,155)+0.35*vnoise(x/1100+9,y/1100+4,159);
  if(n>0.58)cortexG(x,y,px,1200);else whiteM(x,y,px);
}
// Deep grey matter. o.k: 0 thalamus, 1 striatum, 2 globus pallidus, 3 claustrum
let dgW=0;      // set by a nucleus's own o.pt(X,Y,depth): how much of this point is a lamina of white matter,
let dgL=null;   // the lamina's name,
let dgN=null;   // and the name of the part of the nucleus around it
// The deep nuclei with the arterioles that perforate them.
function deepGrey(x,y,px,d,o){if(gPl||px>=PVX)deepGreyT(x,y,px,d,o);else{dgOn=1;cerebrumV(x,y,px,d,o,deepGreyT);dgOn=0}}
function deepGreyT(x,y,px,d,o){
  const k=o.k,f=k===2?0.6:k===0?0.31:k===1?0.04:0;   // the share of each that is myelinated fibres (as they are drawn at high power: measured)
  if(px>80){
    gmFar(k===1?600:1200);const fr=o.sh?c01(0.8+3.5*d):0;   // (fr: how much of the nucleus's frayed edge is white matter, this far in)
    if(o.pt){o.pt(x/1000,y/1000,-d);const w=1-(1-dgW)*(1-fr);oE+=mix(mix(gfE,WME,f),WME,w);oH+=mix(mix(gfH,WMH,f),WMH,w);gLab=dgW>0.5?dgL:dgN;return}
    oE+=mix(mix(gfE,WME,f),WME,fr);oH+=mix(mix(gfH,WMH,f),WMH,fr);gLab='Grey matter';return}
  let qx=x,qy=y,dq=-d,lw=0,fr=0;cxNo=0;
  if(px<14&&nearCell(x,y)){qx=ncX;qy=ncY;if(o.sh){dq=-sdf(o.sh,qx/1000,qy/1000);if(dq<0.014||o.fornix&&sdf(o.fornix,qx/1000,qy/1000)<0.014)cxNo=1}}   // a neuron too near the edge of the nucleus to fit inside it is left out
  // Fibers and grey matter interlock along uneven lines. Close to these lines each glial cell is there whole or not at all (within a cell's reach of a
  // neuron the line follows the neuron, so allow for that).
  const near=px<CELL_PX;
  if(o.sh&&-d<0.3){   // the edge of a nucleus frays into the white matter around it: strand by strand, and from 30 um a pixel by the share of white at each depth
    if(px>=30)fr=c01(0.8+3.5*d);
    else{const n=vnoise(qx/95,qy/95,465)-0.3+0.7*d/0.3+(d>-0.05?0.8*sstep(0.036,0.012,0.021*(vnoise(qx/33,qy/33,468)-0.5)-d):0);   // (no grey reaches the outline itself)
      if(near&&abs(n)<0.25)cellEdge=true;
      if(n>0){whiteM(x,y,px);gLab='White matter';cxNo=0;return}}}
  if(o.pt){o.pt(qx/1000,qy/1000,dq);   // a nucleus in parts: its laminae interlock with the grey at high power and blend with it at low power
    if(dgW>0){if(px>=14)lw=dgW;
      else{if(near&&dgW<1)cellEdge=true;
        if(dgW>0.97||dgW>0.03&&sstep(0.2,0.8,vnoise(qx/95,qy/95,467))<dgW){whiteM(x,y,px);gLab=dgL;cxNo=0;return}}}}
  if(k===1){ // striatum: small neurons, crossed by slender bundles of myelinated fibres on their way to and from the internal capsule
    voroB(qx,qy,950,0.8,461);
    if(h2(vI,vJ,462)<0.5){const r=70+150*h2(vI,vJ,463)-vF;if(near&&abs(r)<20)cellEdge=true;if(r>0){whiteM(x,y,px);gLab='Fibre bundle';cxNo=0;return}}}
  else if(k===0||k===2){const n=vnoise(qx/170,qy/170,464+k)-(k===2?0.44:0.62),hard=n>0?1:0;if(near&&abs(n)<0.14)cellEdge=true;
    if(px<25){if(hard){whiteM(x,y,px);gLab='Myelinated fibres';cxNo=0;return}}
    else{const wf=mix(f,hard,det(px,25,60));lw=1-(1-wf)*(1-lw)}}   // at low power the fibres are too fine to draw one by one: their share is mixed in
  const e0=oE,h0=oH;cortexG(x,y,px,k===1?600:1200);cxNo=0;
  if(lw>0){oE=e0+mix(oE-e0,WME,lw);oH=h0+mix(oH-h0,WMH,lw)}
  if(gLab==='Cerebral cortex')gLab=o.pt?(lw>0.5?dgL:dgN):'Neuropil';else if(gLab==='Pyramidal neuron')gLab='Neuron';
  if(fr>0){oE=e0+mix(oE-e0,WME,fr);oH=h0+mix(oH-h0,WMH,fr);if(fr>0.5)gLab='White matter'}
}
// Hippocampus, cut across: the pyramidal layer of Ammon's horn curls from the subiculum round the ventricular side and in to end (CA4) inside the dentate
// gyrus, whose band of granule cells clasps that end. o.ca and o.dg are the two curves, shared by the two sides.
function curveBand(c,X,Y){
  if(!curveAt(c,X,Y)||cvN>=c.band){cvS=0;return 9e3}
  return cvN*1000
}
// Both curves wind in the same direction. The inner side faces the
// radiatum in Ammon's horn and the hilus in the dentate gyrus.
// Called only within the distance grid, clear of the layer itself.
function hipInner(c,X,Y){return c.inner[Math.round((Y-c.y0)/c.h)*c.nx+Math.round((X-c.x0)/c.h)]}
// Broad subicular transition, CA1, narrow compact CA2, CA3 and the looser
// pyramidal cells at the hilar end (CA4). Measure along the curved sheet.
function hipW(s){return (455-150*sstep(0.1,0.23,s)-135*sstep(0.55,0.61,s)+80*sstep(0.64,0.71,s)+60*sstep(0.83,0.9,s))*sstep(0,0.05,s)*sstep(1,0.97,s)}
function hipOcc(s){return sstep(0,0.21,s)*sstep(1,0.85,s)*(0.82+0.14*sstep(0.55,0.61,s)-0.1*sstep(0.64,0.71,s)-0.36*sstep(0.83,0.9,s))}
// The polymorphic layer lies inside the two granule-cell blades.
// Let it thin out at the open ends and leave the CA4 ribbon distinct.
function hilusLoad(n,s,L,gap){
  return sstep(110,165,n)*sstep(930,720,n)*sstep(0.12,0.54,mn(s,L-s))*sstep(48,125,gap)
}
// Use a coarser, independent distribution than the pyramidal layer.
// Test membership at the soma centre so a blade cannot slice a cell.
const hilSites=Array.from({length:64},()=>({hilar:true}));
function hilSite(i,j,o){
  const a=hilSites[(i+9*j)&63];
  if(a.i===i&&a.j===j&&a.ca===o)return a;
  a.i=i;a.j=j;a.ca=o;a.reach=0;
  const z=hi(i,j,731),X=abs((i+0.5+((z&65535)/65536-0.5)*0.93)*0.048),
    Y=(j+0.5+((z>>>16)/65536-0.5)*0.93)*0.048,
    n=curveBand(o.dg,X,Y),s=cvS;
  if(n<=110||n>=930||!hipInner(o.dg,X,Y))return a;
  const gap=curveBand(o.ca,X,Y)-hipW(cvS/o.ca.L);
  if(h2(i,j,732)>=0.63*hilusLoad(n,s,o.dg.L,gap))return a;
  const room=cellInr(i,j,48,0.93,731);
  if(room<7)return a;
  // Smaller inhibitory interneurons are scattered among the mossy
  // cells and more frequent along the subgranular edge. The model
  // knows the type independently of how the cut crosses the soma.
  const small=h2(i,j,733)<0.24+0.31*sstep(335,120,n),angle=TAU*h2(i,j,734);
  a.field=small?'Hilar interneuron':'Hilar mossy cell';
  a.x=cos(angle);a.y=sin(angle);
  a.cut=h2(i,j,735);a.lean=h2(i,j,736)-0.5;a.tint=h2(i,j,737);
  a.r=mn(room*0.89,(small?6.8:10.5)+h2(i,j,738)*(small?2.5:4));
  a.width=(small?0.55:0.73)+0.18*h2(i,j,739);
  a.n=mn(small?4.2:5.9,a.r*mn(0.48,a.width*0.7));
  a.base=mn(21,(1.26+0.62*h2(i,j,740))*a.r);
  a.reach=mn(23,(1.53+0.44*h2(i,j,741))*a.r);
  a.spindle=small&&a.cut>0.27;
  a.multi=!small&&a.cut>0.12;
  return a}
// Unequal proximal dendrites in the plane of section. The mossy cell
// has several origins around its soma, without a dominant apical stem.
function hilProfile(a,u,v,margin){
  const j=a.lean,k=a.tint,b=a.cut;
  let d=1-hyp((u-0.28*j*v*v)/a.width,v*(a.spindle?0.74:0.98+0.12*j));
  if(a.spindle||a.multi){
    const width=(a.multi?0.37:0.24)-abs(v)*(v>0?0.11+0.12*k:0.19+0.09*j);
    d=cxJoin(d,mn(width,margin*0.45)-abs(u-0.55*j*v*v-0.13*v))}
  if(a.multi){
    const w=mn(0.32+0.07*j-(0.15+0.07*k)*abs(u),margin*0.42);
    if(u>0&&b>0.26||u<0&&b>0.77)d=cxJoin(d,w-abs(v+0.19+(k-0.5)*u*1.37));
    if(u<0&&k>0.23)d=cxJoin(d,w-abs(v-0.19+u*(0.57+j)))}
  return d}
// Mean stain per unit of pyramidal coverage, matched to resolved somata.
const HPE=0.11,HPH=0.305,HIE=0.009,HIH=0.017;
const HDH=0.70,HDY=0.085;   // the granule cell band of the dentate gyrus once its nuclei cannot be told apart (measured)
function hippocampus(x,y,px,d,o){
  const X=abs(x)/1000,Y=y/1000;
  // Let the lining of the hippocampal sulcus meet that of the ambient
  // cistern. Its mouth is open through the medial edge on either side.
  if(X<26){const f=sdf(o.cleft,X,Y);
    if(X<23.7){const m=-sdf(S.cortex.pia,x/1000,Y);if(m<0.012&&m<f)return false}
    if(f<0){csf(x,y,px);gLab='Hippocampal sulcus';return}
    if(f<0.022&&px<CELL_PX)cellEdge=true;
    if(f<0.017&&piaSheet(x,y,px,f*1000,12,0,1,3,o.cleft))return}
  // The alveus lies immediately beneath the ventricular lining and
  // thickens towards the fimbria. It does not enclose the subiculum.
  const al=c01(((0.32-0.14*sstep(26,33,X))*sstep(23.8,25,X)*sstep(101.87,100.95,Y)-sdf(o.horn,X,Y))*1000/mx(px,1)+0.5);
  if(al>=1){whiteM(x,y,px);gLab='Alveus';return}
  const nA=curveBand(o.ca,X,Y),sA=cvS/o.ca.L,nD=curveBand(o.dg,X,Y),LD=o.dg.L,sD=cvS,wA=hipW(sA),wD=85*sstep(0,0.45,cvS)*sstep(LD,LD-0.45,cvS);   // the granule layer narrows to a point at each end
  const keep=o.ad?adSurvival(sA):1,sub=X<24.5&&Y>101.6,hil=nD<950&&sD>0.05&&sD<LD-0.05&&hipInner(o.dg,X,Y),
    load=hil?hilusLoad(nD,sD,LD,nA-wA):0;
  if(px>40){const cD=line(nD,wD,px),cA=0.42*hipOcc(sA)*keep*line(nA,wA*0.9,px),e0=oE,h0=oH;oE+=GME+HPE*cA+HIE*load;
    if(hil&&px<120)oE+=0.067*lowGrain(x,y)*det(px,40,120);
    oH+=GMH+0.9*HDH*cD+HPH*cA+HIH*load;oY+=0.9*HDY*cD*(1-al);gLab=sub?'Subiculum':nD<wD?'Dentate gyrus':nA<wA?'Pyramidal layer':'Hippocampus';
    if(al>0){oE=e0+mix(oE-e0,WME,al);oH=h0+mix(oH-h0,WMH,al);if(al>0.5)gLab='Alveus'}return}
  if(al>0.5){whiteM(x,y,px);gLab='Alveus';return}
  // Granule cells of the dentate gyrus. Each nucleus is kept or dropped whole, by where its own centre lies, so the band has a cell-by-cell edge.
  {const wq=det(px,1.7,6.7),hM=HDH*sstep(wD+3,wD*0.8,nD);let hN=0;
    if(wq>0&&nD<wD+9){voro(x,y,6.9,0.9,471);const hh=h2(vI,vJ,474),dx=vDx,dy=vDy,nC=curveBand(o.dg,abs(x-dx)/1000,(y-dy)/1000),wC=85*sstep(0,0.45,cvS)*sstep(LD,LD-0.45,cvS);
      if(nC<wC*(0.84+0.3*hh)&&h2(vI,vJ,475)<0.95)hN=nucl(dx,dy,2.8,2.6,1,0,px,2.6,0.25)}
    const hg=mix(hM,hN,wq);if(hg>0.02||nD<wD*0.8){gLab='Dentate gyrus · granule cell layer';oE+=0.33;oH+=hg;oY+=HDY/HDH*hM*(1-wq);return}}
  // Pyramidal neurons, likewise whole, thinning out towards the edges of their layer; the layer has no tint of its own.
  const P=nA<wA?sstep(wA,wA*0.8,nA):0,cov=0.42*hipOcc(sA)*keep*P,w=det(px,3,14);
  if(w>0&&nA<wA+21){
    voro2(x,y,22,0.85,472);
    const a=gmSite(vI,vJ,1,o.ca);
    if(vF<a.reach&&(!o.ad||adSurvives(a))){
      cxE=GME;cxH=0;cxBody=0;cxSoma(a,px,GME,o.ad);
      if(cxH>0||cxBody>0){
        if(gLab!==(o.ad?adNFT:ISN))gLab=a.field+' · pyramidal neuron';
        oE+=mix(GME+HPE*cov,cxE,w);oH+=mix(GMH+HPH*cov,GMH+cxH,w);return
      }
    }
  }
  if(w>0&&hil&&nD>86&&nA>wA+24){
    voro2(x,y,48,0.93,731);
    const a=hilSite(vI,vJ,o);
    if(a.reach&&vF<mx(a.base,a.reach)){
      cxE=GME;cxH=0;cxBody=0;cxSoma(a,px,GME);
      if(cxH>0||cxBody>0){
        if(gLab!==ISN)gLab=a.field;oE+=mix(GME+HIE*load,cxE,w);oH+=mix(GMH+HIH*load,GMH+cxH,w);return
      }
    }
  }
  cortexG(x,y,px,100,nA<wA+30?o.ca:hil?o:null);
  oE+=(1-w)*(HPE*cov+HIE*load);oH+=(1-w)*(HPH*cov+HIH*load);
  if(sub)gLab='Subiculum';
  else if(nA<wA)gLab='Stratum pyramidale';
  else if(hil)gLab='Dentate gyrus · hilus';
  else if(nD<420)gLab='Dentate gyrus · molecular layer';
  else if(nA<1150&&sA>0.12&&sA<0.84)gLab=hipInner(o.ca,X,Y)?'Stratum radiatum':'Stratum oriens';
  else gLab='Hippocampus';
}
const CPE=0.065,CPH=0.04,CPR=0.057;   // the plexus at low power: the mean colour of its fronds and the fluid between them
// Choroid plexus: fronds with a fibrovascular core under a cuboidal epithelium, bathed in cerebrospinal fluid. It comes into focus by degrees. From far
// off it is a tint: the mean of the fronds and the fluid between them where fronds stand, of the base along the tela, and clear fluid at the margins.
// Closer, each frond is a soft disc of its own mean colour; closer still, its cells.
const CBE=0.4,CBH=0.013,CBR=0.02,FRE=0.345,FRH=0.1,FRR=0.15;   // what the base, and a single frond, come to when their cells cannot be told apart
// Distance into the fluid from the attachment, in µm. In the fourth
// ventricle the ependymal surface clips the tela, so measure inwards
// from that surface. Elsewhere the exposed tela gives the attachment.
function plexusDepth(o,X,Y){return sdf(o.at,X,Y)*(o.inward?-1000:1000)}
function choroid(x,y,px,d,o){
  if(px<=40)return choroidD(x,y,px,d,o);
  let da=1e9,cb=0;
  if(o.at){da=plexusDepth(o,x/1000,y/1000);if(da<0)return false;cb=aa(130+130*vnoise(x/230,y/230,485)-da,px)}
  const cf=(1-cb)*aa(-d*1000-45,px)*aa(da-300,px),E=cb*CBE+cf*CPE,H=cb*CBH+cf*CPH,R=cb*CBR+cf*CPR;
  if(px<160){const w=detL(px,40,160);choroidD(x,y,px,d,o);oE=mix(E,oE,w);oH=mix(H,oH,w);oR=mix(R,oR,w)}else{oE+=E;oH+=H;oR+=R}
  gLab=cb+cf>0.5?'Choroid plexus':'Cerebrospinal fluid';
}
function choroidD(x,y,px,d,o){
  // o.at: the outline of the tela choroidea the plexus hangs from. Along it runs the base of the plexus, a bumpy layer of the same loose, vascular stroma
  // under the same epithelium; the fronds stand off it in the fluid.
  let base=-1e9;
  if(o.at){const da=plexusDepth(o,x/1000,y/1000);
    if(da<0)return false;   // (the tela itself)
    base=130+130*vnoise(x/230,y/230,485)-da;
    if(base>0){
      if(base<9.5){gLab='Choroid epithelium';oE+=0.68;oH+=0.07;cellsN(x,y,px,9,0.9,2.3,1.8,0.3,486);return}
      gLab='Fibrovascular core';voro(x,y,95,0.9,487);
      if(vF<11*(0.6+0.8*h2(vI,vJ,488))&&base>26){if(vF>11*(0.6+0.8*h2(vI,vJ,488))-1.6){gLab='Capillary';oE+=0.4;oH+=0.4}else oR+=rbcM(x,y,px,483,0.75)*1.3;return}
      oE+=0.42;cellsN(x,y,px,24,0.3,2.4,1.8,0.2,484);return}}
  voroB(x,y,170,0.85,481);const r=vF,th=atan2(vDy,vDx),inr=cellInr(vI,vJ,170,0.85,481),sd=vI*7+vJ;
  const R=inr*0.97*(0.8+0.24*vnoise(cos(th)*2.5+vI*1.3,sin(th)*2.5+vJ*1.7,482)),g=R-r;
  // A frond is there only if the whole of it lies inside the plexus and clear of its base: none is cut off at an edge.
  const cX=(x-vDx)/1000,cY=(y-vDy)/1000,wd=det(px,6,20);   // (wd: how far the frond's cells are drawn; the rest of it is the soft disc)
  gLab='Cerebrospinal fluid';
  if(g<-px*0.5||-sdf(o.sh,cX,cY)*1000<inr+4||o.at&&plexusDepth(o,cX,cY)<266+inr)return;
  if(wd<1){const c=aa(g,px)*(1-wd);oE+=c*FRE;oH+=c*FRH;oR+=c*FRR;if(c>0.25)gLab='Choroid plexus'}
  if(wd<=0||g<0)return;
  const e0=oE,h0=oH,r0=oR;
  if(g<9.5){gLab='Choroid epithelium';oE+=0.68;oH+=0.07+mix(0.3,ringN(th,r,-r,-(R-4.8),mx(6,Math.round(TAU*R/9.5)),2.4,2.5,px,1.8,0.3,sd),det(px,1.5,5))}
  else{gLab='Fibrovascular core';
    if(r<R*0.42){if(r>R*0.42-1.6){gLab='Capillary';oE+=0.4;oH+=0.4}else oR+=rbcM(x,y,px,483,0.75)*1.3}
    else{oE+=0.42;cellsN(x,y,px,24,0.3,2.4,1.8,0.2,484)}}
  if(wd<1){oE=e0+(oE-e0)*wd;oH=h0+(oH-h0)*wd;oR=r0+(oR-r0)*wd}
}

function ventricle(x,y,px,d,o){
  const g=d*1000,tall=o.tall||12;if(g<0){gLab=o.lum||'Lateral ventricle';return}
  if(g>tall){if(px<CELL_PX)cellEdge=true;return false}   // (the tissue below: none of its cells is cut by the lining)
  ependyma(px,g,ependymaS(o.sh,x,y),tall)
}
// The lining of the ventricles and the central canal: one row of cuboidal cells, each with a whole nucleus.
// q: um from the fluid. s: um along the row of nuclei. tall: height of the cells.
const EPW=7.42;
function ependyma(px,q,s,tall=12){
  gLab='Ependyma';oE+=0.47+0.16*line(abs(q-1.3),0.82,px);
  const w=det(px,1.5,5),far=tall<14?0.37:0.3;   // (far: the row as one tone, measured)
  if(!w){oH+=far;return}
  const i=floor(s/EPW),z=h2(i,floor(tall),552),t=h2(i,1,552);
  oH+=mix(far,0.1+nucl(s-(i+0.5+0.18*(t-0.5))*EPW,q-4.7-3*z-0.6*(tall-12),2.35+0.4*t,2.93,1,0,px,1.98,0.36),w)
}
// The distance along an outline, stretched a little so that a whole number of cells goes round it.
function ependymaS(sh,x,y){return sarc(sh,x/1000,y/1000)/sh.L*EPW*Math.round(1000*sh.L/EPW)}
// The central canal in cross-section (um from its axis), and the rounded end of a canal cut lengthwise, over um beyond its straight part, along um from there.
function ependymaRing(x,y,px,r){ependyma(px,r-50,49*EPW*(0.5+atan2(y,x)/TAU),16)}
function ependymaEnd(px,q,side,along,over){ependyma(px,q,(along+59*(atan2(over,abs(side))-PI/2))+(side<0?1e5*EPW:0),16)}
// ----- lymphoid -----
// Irregular channels in red pulp. Use the same field for the low-power tints
// and the cells. In a sinus, red cells predominate. Cords retain a mixed
// population. Near a wall the elongated lining nuclei follow its tangent.
function spFlow(x,y){
  return 69*(vnoise(x/64,y/64,388)-0.5)+19*(vnoise(x/27,y/27,389)-0.5);
}
// Store the signed distance and wall tangent at the centre of each cell
// in a small direct-mapped cache. They are independent of zoom and sex.
const spFits=new Float64Array(5*128).fill(1e9);
function spRed(dx,dy,i,j,px,wp,t){
  const k=((i&31)+((j&3)<<5))*5,C=spFits;
  if(C[k]!==i||C[k+1]!==j){
    const h=hi(i,j,393),x=(i+0.5+((h&65535)/65536-0.5)*0.63)*6.6,y=(j+0.5+((h>>>16)/65536-0.5)*0.63)*6.6;
    const d=7.4-abs(spFlow(x,y));
    C[k]=i;C[k+1]=j;C[k+2]=sstep(-2.5,2.5,d);C[k+3]=2;
    if(abs(d)<1.9&&t>0.57){
      const a=spFlow(x+2,y)-spFlow(x-2,y),b=spFlow(x,y+2)-spFlow(x,y-2),l=hyp(a,b);
      if(l>0.6){C[k+3]=b/l;C[k+4]=-a/l}}}
  if(C[k+3]!==2&&wp<0.5){
    const lining=nucl(dx,dy,3.85,1.27,C[k+3],C[k+4],px,1.9,0.36);
    if(nM>0.55&&px<=2)gLab='Splenic sinus endothelium';
    return lining}
  const ch=C[k+2];
  const red=(0.27+0.48*ch)*(1-wp);
  if(t<red){lyR=1.43*redFree(dx,dy,px,3.59,hi(i,j,172));return 0}
  if(t>red+mix(0.55-0.53*ch,0.8,wp))return 0;
  return nucl(dx,dy,2.7,2.5,1,0,px,2,0.27);
}
// Leave room for the whole follicle and the eccentric arterial sleeve,
// even where the capsule, hilar vessels or a trabecula pass through a
// candidate site. On each lattice square the collagen field has its
// extrema at corners, including any grid line crossing the tested box.
const spSizes=new Float64Array(3*128).fill(1e9);
function spSpace(X,Y,r){
  const s=vnoise(X,Y,162)<0.5?-1:1;
  for(let j=-1;j<=1;j++)for(let i=-1;i<=1;i++){
    const x=i?X+r*i:Math.round(X),y=j?Y+r*j:Math.round(Y);
    if(!i&&abs(x-X)>r||!j&&abs(y-Y)>r)continue;
    if(s*(vnoise(x,y,162)-0.5)<0.012)return false}
  return true
}
function spSize(i,j,o){
  const k=((i&31)+((j&3)<<5))*3,C=o.sizes||spSizes;
  if(C[k]===i&&C[k+1]===j)return C[k+2];
  const h=hi(i,j,164),x=(i+0.5+((h&65535)/65536-0.5)*0.85)*1350,y=(j+0.5+((h>>>16)/65536-0.5)*0.85)*1350;
  const d=mn(-1000*sdf(o.sh,x/1000,y/1000)-110,o.sheath?o.sheath(x,y)-165:1e9);
  let R=mn(230+190*h2(i,j,166),mn(cellInr(i,j,1350,0.85,164)*0.7,(d-24)/1.26));
  while(R>=125&&!spSpace(x/2600,y/2600,(1.26*R+24)/2600))R*=0.78;
  C[k]=i;C[k+1]=j;return C[k+2]=R>=125?R:0
}
// Scattered pale macrophages in the cords. Test the centre against the
// sinus, keep adjacent cells clear and occasionally show an ingested RBC.
const spCords=new Float64Array(3*16).fill(1e9);
function spMacro(x,y,px,w,o){
  const i=floor(x/48),j=floor(y/48),h=hi(i,j,1896);
  const X=48*i+15+18*(h&65535)/65536,Y=48*j+15+18*(h>>>16)/65536,dx=x-X,dy=y-Y;
  if(abs(dx)>15||abs(dy)>15)return 0;
  const k=3*((i&7)+((j&1)<<3)),C=spCords;
  if(C[k]!==i||C[k+1]!==j){
    C[k]=i;C[k+1]=j;C[k+2]=abs(spFlow(X,Y))>=14&&abs(vnoise(X/2600,Y/2600,162)-0.5)>=0.022&&
      sdf(o.sh,X/1000,Y/1000)<-0.124&&(!o.sheath||o.sheath(X,Y)>=179)?1:0}
  if(!C[k+2])return 0;
  if(LY.f> -165&&(LY.sleeve-hyp(LY.ax-dx,LY.ay-dy)>-104||LY.R*lyO(X,Y)-hyp(LY.Lx-dx,LY.Ly-dy)>-104))return 0;
  LY.mOn=true;LY.mX=dx;LY.mY=dy;
  const a=(h>>>6)&63,c=redAngles[a+32],s=redAngles[a],u=dx*c+dy*s,v=dy*c-dx*s;
  const r=hyp(u,1.13*v);
  if(r>11)return 0;
  const m=aa(9.4-r+0.9*speck(x/4,y/4),px);
  if(m>0.55&&px<=2)gLab='Red pulp macrophage';
  oE+=m*w*(0.09+0.13*speck(x/2,y/2));
  if(h2(i,j,1897)<0.1)oR+=w*0.88*redFree(u-4.2,v+0.6,px,3.14,h);
  return nucl(u+2.64+0.9*exp(-v*v/3),v,2.93,4.23,1,0,px,1.42,0.78)
}
function spleen(x,y,px,d,o){
  const dep=-d*1000,sh=o.sheath?o.sheath(x,y):1e9;
  if(sh<0)return false;
  if(sh<165){gLab='Hilar trabecula';fibro(x,y,px,0.75,163);return}
  if(dep<110){gLab='Splenic capsule';upperCapsule(x,y,px,0.78,o,dep);return}
  const trv=abs(vnoise(x/2600,y/2600,162)-0.5);
  if(trv<0.012){
    gLab='Trabecula';fibro(x,y,px,0.75,163);
    if(px>82){const w=det(px,82,310);oE=mix(0.17,oE,w);oH=mix(0.2,oH,w);oR+=0.347*(1-w)}
    return}
  let f=-1e9,gc=1e9,Lx=0,Ly=0,R=0,ax=1e9,ay=1e9,ai=0,aj=0;
  if(px<900){voro(x,y,1350,0.85,164);const h=h2(vI,vJ,165);ai=vI;aj=vJ;
    if(h<0.88&&(R=spSize(vI,vJ,o))>0){Lx=vDx;Ly=vDy;f=R*lyO(x,y)-vF;if(h<0.44)gc=R*0.45;
      ax=Lx-R*0.86*cos(h*40);ay=Ly-R*0.86*sin(h*40)}}
  const ar=hyp(ax,ay),sleeve=mn(105,R*0.31),pals=sleeve-ar;
  if(pals>0)gc=1e9;
  f=mx(f,pals);
  if(f>0)gOrg='Spleen · white pulp';
  if(px<32&&ar<20){
    gLab=px<24?'Central arteriole':'Periarteriolar lymphoid sheath';
    const fine=det(px,2,7),th=atan2(ay,ax);
    if(ar<8)oR+=1.2*mix(0.46,rbcM(x,y,px,167,0.8),fine);
    else{
      oE+=0.85;
      oH+=mix(0.25,0.08+(fine?wallRow(th,9.6,6,ar-9.6,0.15,3.4,0.97,px,1.8,0.32,hi(ai,aj,167),0.92)+wallRow(th,15.6,9,ar-15.6,1.7,4.1,1.46,px,1.72,0.4,hi(ai,aj,168),0.93):0),fine)}
    // Let the surrounding sleeve take over as the vessel falls below two pixels.
    if(px>10){const k=det(px,10,32);
      oE=mix(0.18,oE,k);oH=mix(0.568+0.185*lowGrain(x,y),oH,k);oY+=0.062*(1-k);oR*=k}
    return}
  const wp=sstep(-75,5,f),g2=sstep(gc-15,gc+15,f);
  const channel=f<0&&px<24?(sstep(-3,3,7.4-abs(spFlow(x,y)))-0.32)*det(px,6,24)*(1-wp):0;
  if(o.emh&&f< -50){
    if(f> -120){LY.Lx=Lx;LY.Ly=Ly;LY.R=R;LY.ax=ax;LY.ay=ay;LY.sleeve=sleeve}
    mpnSplenicPulp(x,y,px,o,channel,f,trv,dep,sh);return
  }
  // Mean transmitted light measured over each compartment. The dense
  // mantle in particular needs all three stains to retain its blue.
  const u=wp*wp,w=det(px,1.5,5),E=0.24+0.05*g2;
  const mH=mix(0.2,mix(0.6,0.31,g2),u)-0.27*channel-0.032*sstep(-8,22,pals);
  const eF=0.17+0.01*u+0.066*g2-0.1*u*(1-u),rF=(0.347-0.14*u)*(1-u)+0.39*channel;
  const mY=u*(0.062-0.047*g2);
  oY+=mY*(1-w);
  gLab=pals>0?'Periarteriolar lymphoid sheath':f>gc?'Germinal centre':f>0?(gc<1e8?'Mantle zone':'Lymphoid follicle'):f>-70?'Marginal zone':px>12?'Red pulp':channel>0?'Splenic sinus':'Splenic cord';
  if(px>4&&px<390)oH+=0.185*sstep(4,8,px)*lowGrain(x,y);
  if(px>380){
    const k=det(px,380,900);
    oE+=mix(0.177,eF,k);oH+=mix(0.22,mH,k);oR+=mix(0.317,rF,k);oY-=mY*(1-k);return}
  if(!w){oE+=eF;oH+=mH;oR+=rF;return}
  LY.f=f;LY.near=f>-150&&(f<70||abs(f-gc)<50);LY.Lx=Lx;LY.Ly=Ly;LY.R=R;LY.gc=gc;LY.ax=ax;LY.ay=ay;LY.sleeve=sleeve;LY.tr=trv<0.02;LY.cap=dep<125;LY.sh=o.sh;LY.sheath=sh<180?o.sheath:null;
  LY.mOn=false;
  const hm=f< -50?spMacro(x,y,px,w,o):lyMacro(x,y,px,f);
  voro2(x,y,6.6,0.63,393);const d2=vF2,bx=wDx,by=wDy,bi=wI,bj=wJ;
  let H=spAt(x,y,vDx,vDy,vI,vJ,px),Rr=lyR;
  if(d2<4.4){const h=spAt(x,y,bx,by,bi,bj,px);if(h>H)H=h;if(lyR>Rr)Rr=lyR}
  // During the handover to a mean stain, half-covered dark cells would
  // dim the field twice. Compensate only at those intermediate levels.
  const tint=1-0.058*sstep(0.4,1.2,px)-0.079*sstep(1,2,px);
  oE+=mix(eF,E-0.093*channel,w);oH+=mix(mH,(H+hm)*tint,w);oR+=mix(rF,Rr*tint,w);
}
// The node has a hilum where its outline says so (o.hil: the point, and the direction inwards). Towards it the zones count depth as greater than it is,
// so the medulla comes up to the surface there and the follicles stop short; at the hilum itself, connective tissue with the node's artery and vein
// and an efferent lymphatic. The medullary cords are strands along the edges of a bent lattice, of uneven width and broken here and there.
// High endothelial venules stand in the paracortex, each whole, and the lymphocytes make room for them.
// A tumor that presses on the node shifts its zones (lnBend: from a place on the slide to the place in the node's own layout, lnX and lnY). The
// cells and venules are scattered on the slide itself, so that they keep their shape, and each asks at its centre in which zone it lies.
let lnHI=1e9,lnHJ=1e9,lnHO=null,lnHV=0,lnBend=null,lnX=0,lnY=0;
function lnZone(x,y){if(lnBend)lnBend(x,y);else{lnX=x;lnY=y}}
const lnKI=new Float64Array(4).fill(1e9),lnKJ=new Float64Array(4),lnKV=new Float64Array(4);
function lnHil(q){return 1900*sstep(3000,900,q)}   // what the hilum adds to depth, q um from it
function lnCord(x,y){ // um inside a medullary cord (negative: in a sinus)
  // Round the corners of each sinus at three-way junctions. Keep the
  // rounding at all scales so a cord does not split in two on zoom.
  unitBorder(x+115*sin(y/175+1.3*sin(x/265)),y+115*sin(x/195+1.1*sin(y/240+2)),400,0.9,349,85,1);
  // Where a cord tails away the sinuses on its two sides communicate.
  const gap=sstep(0.42,0.23,vnoise(x/223,y/223,1877)),cord=20+81*vnoise(x/560,y/560,176)-vBS-112*gap;
  if(!LY.guest||cord>25)return cord;
  // Beside a deposit the sinuses are squeezed shut.
  return mix(cord,25,sstep(85,22,LY.guest.room(LY.guest,x,y)))}
// A follicle belongs to the cortex as a whole. Allow room on the
// superficial side for the subcapsular sinus, and on the deep side
// for paracortex even where the medulla bends towards the hilum.
const lnF={i:0,j:0,o:null,r:0,depth:0};
function lnRadius(i,j,o){
  if(lnF.i===i&&lnF.j===j&&lnF.o===o)return lnF.r;
  const seed=hi(i,j,173),pitch=o.reactive?938:820,jit=o.reactive?0.59:0.8,limit=o.reactive?2250:1390,
    x=(i+0.5+((seed&65535)/65536-0.5)*jit)*pitch,y=(j+0.5+((seed>>>16)/65536-0.5)*jit)*pitch;
  lnF.i=i;lnF.j=j;lnF.o=o;
  const dep=lnF.depth=-sdf(o.sh,x/1000,y/1000)*1000;
  let room=mn(dep-119,limit-dep);
  if(o.hil){
    const q=hyp(x-o.hil[0]*1000,y-o.hil[1]*1000);
    // Bound the extra depth across the whole follicle, including
    // the steeper part of the slope (at most 1.36 um per um).
    if(q<(o.reactive?3540:3390))room=mn(room,(limit-dep-lnHil(q))/2.36)}
  if(LY.guest)room=mn(room,LY.guest.room(LY.guest,x,y)-15);
  const r=mn(o.reactive?424:306,0.78*mn(room,cellInr(i,j,pitch,jit,173)));
  return lnF.r=r>95?r:0}
function lnPara(cx,cy,m,o){ // is this point in the paracortex, with m um to spare from the follicles, the sinus under the capsule, the medulla and the hilum
  const ds=-sdf(o.sh,cx/1000,cy/1000)*1000;let dh=ds;
  if(o.hil){const q=hyp(cx-o.hil[0]*1000,cy-o.hil[1]*1000);if(q<760+m)return false;dh+=lnHil(q)}
  if(ds<100+m||dh+180*(vnoise(cx/300,cy/300,179)-0.5)>(o.reactive?2320:1460)-m)return false;
  if(LY.guest&&LY.guest.room(LY.guest,cx,cy)<m+4)return false;
  voro(cx,cy,o.reactive?938:820,o.reactive?0.59:0.8,173);
  if(o.reactive||h2(vI,vJ,174)<0.8){const R=lnRadius(vI,vJ,o);if(R&&R*lyO(cx,cy)-vF>-m-12)return false}
  return true}
function lnHEV(x,y,px,o){ // a high endothelial venule: cuboidal endothelium whose plump nuclei bulge into a small lumen. True where the point is in one
  LY.hOn=false;
  voro(x,y,230,0.85,329);if(h2(vI,vJ,330)>=0.6)return false;
  const hx=vDx,hy=vDy,r=vF,R=13+4*h2(vI,vJ,331);
  if(vI!==lnHI||vJ!==lnHJ||o!==lnHO){lnHI=vI;lnHJ=vJ;lnHO=o;lnZone(x-hx,y-hy);lnHV=lnPara(lnX,lnY,R+8,o)?1:0}   // (judged once for each cell of the lattice)
  if(!lnHV||cellEdge&&!cellAsk(lnHI,lnHJ,329,hx,hy,R,R,1,0))return false;
  LY.hOn=true;LY.hX=hx;LY.hY=hy;LY.hR=R;
  if(r>=R)return false;
  gLab='High endothelial venule';const Rl=R-7.5,sd=lnHI*5+lnHJ,e0=oE,h0=oH,k=det(px,2.5,6);
  if(r<Rl){oE+=0.1;if(h2(lnHI,lnHJ,353)<0.55)oH+=nucl(hx-0.3*Rl,hy+0.2*Rl,2.3,2.2,1,0,px,2.1,0.15)}   // (a lymphocyte on its way through, in some)
  else{oE+=0.5+0.25*line(R-r,0.5,px)*det(px,0.6,2.5);oH+=0.05+(k?wallRow(atan2(hy,hx),R-3.9,mx(5,Math.round(TAU*(R-3.9)/8.2)),r-R+3.9,0.7,2.9,2.55,px,1.6,0.55,sd,1):0)}
  if(k<1){oE=e0+mix(0.28,oE-e0,k);oH=h0+mix(0.44,oH-h0,k)}   // (too small to make out from a little further off: it sinks into the paracortex round it)
  return true}
function lnHilum(x,y,px,q,o){ // the connective tissue of the hilum, with the node's artery and vein and an efferent lymphatic
  const H=o.hil,u=x-H[0]*1000,v=y-H[1]*1000,a=u*H[2]+v*H[3],b=v*H[2]-u*H[3];   // a: um inwards from the hilum; b: um along the surface
  let dx=a-360,dy=b+270,r=hyp(dx,dy);
  if(r<85){gLab='Hilar artery';vesselRing(x,y,px,dx,dy,r,85,30,359);return}
  dx=a-430;dy=b-160;r=hyp(dx,dy);
  if(r<130){gLab='Hilar vein';vesselRing(x,y,px,dx,dy,r,130,16,365);return}
  dx=a-195;dy=b+25;r=hyp(dx,dy);
  if(r<108){gLab='Efferent lymphatic vessel';
    if(r>102){oE+=0.7;oH+=0.12;return}
    oE+=0.05;if(r<93){const h0=oH;cellsN(x,y,px,24,0.22,2.6,2,0.2,366);if(px<6.24&&hyp(dx-vDx,dy-vDy)>88)oH=h0}return}   // (lymph: a few lymphocytes, none cut by the wall. Only while the cells are drawn, px < 2.4 times their radius: further off cellsN adds their mean and looks up no cell, and vDx, vDy would be those of whatever was sampled last)
  gLab='Hilar connective tissue';fibro(x,y,px,0.52,367);
}
// Histiocytes in the sinuses, plasma cells in the medullary cords. Test the centre once for the
// entire profile, including the space reserved by lnAt in the lymphocyte bed.
function lnResident(x,y,px,o){
  voro(x,y,41,0.34,390);
  if(vF>14.5||h2(vI,vJ,391)>0.42)return 0;
  const seed=hi(vI,vJ,392),a=(seed&255)*TAU/256;
  const u=vDx,v=vDy;
  lnZone(x-u,y-v);
  const cx=lnX,cy=lnY,ds=-sdf(o.sh,cx/1000,cy/1000)*1000;
  let dh=ds;
  if(o.hil){const q=hyp(cx-o.hil[0]*1000,cy-o.hil[1]*1000);if(q<765)return 0;dh+=lnHil(q)}
  if(ds<56||LY.guest&&LY.guest.room(LY.guest,cx,cy)<14)return 0;
  if(ds>77){
    if(dh+180*(vnoise(cx/300,cy/300,179)-0.5)<(o.reactive?2390:1530))return 0;
    const cd=lnCord(cx,cy);
    if(cd>14){
      LY.mOn=true;LY.mX=u;LY.mY=v;LY.mR=7.65;
      return plasmaCell(u,v,px,det(px,1.5,5),5,a)}
    if(cd>-19)return 0}
  LY.mOn=true;LY.mX=u;LY.mY=v;LY.mR=10.5;
  const ca=cos(a),sa=sin(a),b=u*ca+v*sa,c=v*ca-u*sa;
  const size=6.8+1.6*((seed>>>8)&255)/255,bend=0.105*((seed>>>16)&255)/255;
  const r=hyp(b,c*(1.05+0.28*(seed>>>24)/255)),grain=speck(x*0.84,y*0.84),m=aa(size-r+grain,px+0.78);
  if(m<=0)return 0;
  if(m>0.5&&px<=2)gLab='Sinus histiocyte';
  oE+=m*(0.24+0.18*grain)*det(px,1.5,5);
  const n=nucl(b+1.24,c-bend*b*(b+3.1),3.63,2.95-4.4*bend,1,0,px,1.49,0.65);
  if(immuneStain&&stainMode==='cd163')oMarker=m*(1-nM)*(0.62+0.24*grain)*det(px,1.5,5);
  return n+m*(0.078+0.39*mx(0,grain-0.32));
}
// Close to a deposit (cellEdge) a cell is there as a whole, with its mark in an immunostain, or not at all.
function lnWhole(x,y,dx,dy,i,j,px){
  lnFlat=false;const m=oMarker,h=lnAt(x,y,dx,dy,i,j,px);
  if((h>0||oMarker!==m||cellTry)&&!(lnFlat?cellAsk(i,j,169,dx,dy,3.6,1.2,lnFC,lnFS):cellAsk(i,j,169,dx,dy,2.9,2.8,1,0))){oMarker=m;return 0}
  return h
}
// The same for the larger cell that lyMacro, lnResident or lnActivated has just drawn. Without it the lymphocytes keep their places.
function lnStands(x,y,e,m,g){
  if(!LY.mOn||cellAsk(floor(x-LY.mX),floor(y-LY.mY),157,LY.mX,LY.mY,LY.mR-1.6,LY.mR-1.6,1,0))return true;
  LY.mOn=false;oE=e;oMarker=m;gLab=g;return false
}
// A deposit within the node (o.guest) keeps whole follicles, vessels and cells clear
// of its front. guest.room gives the distance to it in µm, and guest.share the part of
// the lymphocytes that remain near it. Forget the last few cells when it comes or goes.
function lnGuest(g){LY.guest=g;lnKI.fill(1e9);lnF.o=lnHO=null}
function lymphNode(x,y,px,d,o){
  const guest=o.guest&&pathOn(o.guest.path)?o.guest:null;
  if(guest!==LY.guest)lnGuest(guest);
  const dep=-d*1000;
  if(dep<45){gLab='Capsule';fibroD(x,y,px,0.75,o,dep);return}
  let dh=dep;LY.hil=o.hil||null;
  if(o.hil){const q=hyp(x-o.hil[0]*1000,y-o.hil[1]*1000);if(q<750){lnHilum(x,y,px,q,o);return}dh+=lnHil(q)}
  let f=-1e9,gc=1e9,Lx=0,Ly=0,R=0,pole=0;
  // In reactive nodes secondary follicles expand across a wider cortex.
  // The medullary cords and open sinuses still lead into the hilum.
  const offset=o.reactive?860:0;
  if(dh<1440+offset){
    voro(x,y,o.reactive?938:820,o.reactive?0.59:0.8,173);const h=h2(vI,vJ,174);
    if((o.reactive||h<0.8)&&(R=lnRadius(vI,vJ,o))>0){
      Lx=vDx;Ly=vDy;f=R*lyO(x,y)-vF;
      if(h<(o.reactive?0.96:0.5)&&R>122){
        // The light pole faces the capsule, with a cap of mantle cells.
        // Project onto local depth, also in mirrored and oblique sections.
        pole=(dep-lnF.depth)/R;gc=R*((o.reactive?0.254:0.45)-0.19*pole)}}}
  const med=sstep(1470+offset,1530+offset,dh+180*(vnoise(x/300,y/300,179)-0.5)),cd=med>0?lnCord(x,y):0;
  // From far off the cords are no longer told from the sinuses: the medulla takes the share of each.
  const em=mx(5,0.5*px),sin=mx(mix(1-sstep(-em,em,cd),0.62,sstep(160,420,px))*med,1-sstep(84,94,dep));   // (the edge of a cord is as soft as the scale makes it)
  const wp=sstep(-25,15,f),g2=sstep(gc-15,gc+15,f),dark=sstep(-0.21,0.29,pole);
  // Match the transmitted colour of the resolved cells. In particular
  // the mantle keeps its blue as the nuclear profiles disappear.
  const mH=mix(mix(mix(0.365,0.46,wp),0.187+0.195*dark,g2),0.032,sin);
  const E=mix(0.28-0.03*wp+0.05*g2,0.12,sin),w=det(px,1.5,5);
  oY+=(0.045+0.019*wp-0.042*g2)*(1-sin)*(1-w);
  const e=mix(mix(0.23-0.032*wp+0.06*g2,0.12,sin),E,w);
  gLab=dep<88?'Subcapsular sinus':med>0.5?(cd<0?'Medullary sinus':'Medullary cord'):f>gc?'Germinal centre':f>0?(gc<1e8?'Mantle zone':'Lymphoid follicle'):'Paracortex';
  if(f>gc&&abs(pole)>0.14)gLab=pole<0?'Germinal centre · light zone':'Germinal centre · dark zone';
  if(px>4)oH+=0.4*mH*sstep(4,8,px)*lowGrain(x,y);
  LY.rx=!!o.reactive;
  const mean=nodeStain&&w<1?lnMeanDAB(wp,g2,dark,sin,med):0;
  // The positive fraction already obscures most nuclear blue at high
  // power. Correct for the same lost counterstain in unresolved tissue.
  const meanH=LY.share*(mean&&nuclearStain?
    mH-mean*(0.75-0.22*g2):mH);
  if(px>=6){oMarker=mean;oE+=e;oH+=meanH;return}
  LY.depth=R?lnF.depth:0;LY.f=f;LY.near=R>0&&f>-150&&(f<70||abs(f-gc)<50);LY.Lx=Lx;LY.Ly=Ly;LY.R=R;LY.gc=gc;LY.sh=o.sh;LY.hOn=false;LY.cd=cd;
  const cx=lnBend?gX:x,cy=lnBend?gY:y;
  LY.x=x;LY.y=y;
  if(med<0.5&&f<-10&&dep>100&&lnHEV(cx,cy,px,o)){oMarker=mean*(1-w);return}
  if(!w){oMarker=mean;oE+=e;oH+=meanH;return}
  const e1=oE,m1=oMarker,g1=gLab;
  let hm=lyMacro(cx,cy,px,f,o);
  if(cellEdge&&!lnStands(cx,cy,e1,m1,g1))hm=0;
  let resident=dep<100||med>0?lnResident(cx,cy,px,o):
    o.reactive&&f<0&&!LY.mOn?lnActivated(cx,cy,px,o,w):0;
  if(cellEdge&&!hm&&!lnStands(cx,cy,e1,m1,g1))resident=0;
  voro2(cx,cy,6.6,0.9,169);const d2=vF2,bx=wDx,by=wDy,bi=wI,bj=wJ;
  let H=cellEdge?lnWhole(cx,cy,vDx,vDy,vI,vJ,px):lnAt(cx,cy,vDx,vDy,vI,vJ,px);
  if(d2<3.7){const h=cellEdge?lnWhole(cx,cy,bx,by,bi,bj,px):lnAt(cx,cy,bx,by,bi,bj,px);if(h>H)H=h}
  // A partially covered nucleus attenuates the light disproportionately
  // at intermediate powers. Taper this correction in the paler centres.
  const tint=1-(0.08*sstep(0.4,1.2,px)+0.09*sstep(1,2,px))*(1-0.56*g2);
  if(nodeStain){
    // Partially resolved nuclear stain and hematoxylin represent the
    // same profile. Avoid counting both at full strength in edge pixels.
    if(nuclearStain){
      const edge=sstep(0.32,1.87,px)*(stainMode==='pax5'?1:0.72);
      H*=1-0.30*edge*wp;
      oMarker*=1-0.12*edge
    }
    if(stainMode==='cd23'&&g2>0)
      oMarker=lnMesh(x,y,px)*g2*(1-0.44*dark)*(1-0.63*sstep(0.1,1.05,H+hm));
    oMarker=mix(mean,oMarker,w)
  }
  oE+=e;oH+=mix(meanH,(H+hm+resident)*tint,w);
}
// ----- exocrine/endocrine -----
const PNE=0.69,PNH=0.3;   // the exocrine pancreas from far off: the mean colour of its acini
function pancreas(x,y,px,d,o){
  // The main duct is drawn first. Let the common bile duct draw as
  // far as its actual adventitia here: rounding the two lips carries
  // it beyond the thickness of the straight wall at their union.
  let nearDuct=false;
  if(o.bile){
    const db=sdf(o.bile.sh,x/1000,y/1000);
    if(db<o.bile.ext&&tube(x,y,px,db,o.bile)!==false)return;
    // Allow 0.1 mm beyond either wall for the whole acinus. The
    // thinner duct only shares this coat within 2.5 mm of the join.
    const rim=o.bile.ext+0.1;
    nearDuct=db<rim||db<3.4&&sdf(o.main.sh,x/1000,y/1000)<rim
  }
  const dep=-d*1000;
  if(dep<30){gLab='Capsule';fibroD(x,y,px,0.6,o,dep);return}
  let sb=1e9,snx=0,sny=0;
  if(px<400){voroB(x,y,2600,0.85,180);sb=vB;snx=vNx;sny=vNy;
    if(sb<26){gLab='Interlobular septum';if(px<60){septum(x,y,px,sb,snx,sny,0.5,26);return}oE+=0.4;oH+=0.05;return}}
  gLab='Exocrine pancreas';
  if(px>180){oE+=PNE;oH+=PNH;return}
  voro(x,y,1150,0.9,183);const Ix=vDx,Iy=vDy,rI=vF,Ri=mn(55+80*h2(vI,vJ,185),cellInr(vI,vJ,1150,0.9,183)-20);
  // Ask once for the whole islet. The closest septum at the centre need
  // not be the same one as at its edge. Keep the ducts clear as well.
  let isl=h2(vI,vJ,184)<0.6&&Ri>40&&rI<Ri+60;
  if(isl){
    const cx=(x-Ix)/1000,cy=(y-Iy)/1000;
    if(sb<rI+Ri+50){voroB(x-Ix,y-Iy,2600,0.85,180);isl=vB>Ri+50}
    if(dep<400&&-1000*sdf(o.sh,cx,cy)<Ri+70||sdf(o.main.sh,cx,cy)<0.56+Ri/1000||
       o.bile&&!o.ductRoom(cx,cy,Ri+10))isl=false
  }
  const rEdge=isl?isletEdge(Ix,Iy,Ri):Ri;
  if(isl&&rI<rEdge){islet(x,y,px,Ix,Iy,Ri);return}
  const wl=det(px,40,180);
  if(secDetail)profileUnit(x,y,189);else voroB(x,y,36,0.85,189);
  // Continue the fibres of the adventitia into the spaces left by
  // acini whose centres lie less than one acinar width from the wall.
  if(nearDuct){
    const k=(189&15)*80,cx=secDetail?sides[k+78]:x-vDx,cy=secDetail?sides[k+79]:y-vDy;
    if(!o.ductRoom(cx/1000,cy/1000,38)){
      const X=x/1000,Y=y/1000,wall=sdf(o.main.sh,X,Y)<sdf(o.bile.sh,X,Y)?o.main:o.bile;
      gLab='Periductal connective tissue';
      fibroL(sarc(wall.sh,X,Y)*1000,mrgG(o.main,o.bile,375,X,Y),px,0.45);return}}
  if(secDetail){
    let depth=mn(vBS,sb-26);
    if(isl&&rI<Ri+60)depth=mn(depth,rI-rEdge-1);
    if(dep<75)depth=mn(depth,dep-30);
    let duct=false;
    if(h2(vI,vJ,190)<0.035){
      const k=(189&15)*80,cx=sides[k+78],cy=sides[k+79],inr=cellInr(vI,vJ,36,0.85,189);
      if(inr>13&&sb+snx*(x-cx)+sny*(y-cy)>inr+26){
        const dx=Ix+cx-x,dy=Iy+cy-y;
        duct=(!isl||hyp(dx,dy)>isletEdge(dx,dy,Ri)+1+inr)&&(dep>75||-sdf(o.sh,cx/1000,cy/1000)*1000>inr+30);
      }
    }
    acinarSection(x,y,px,depth,189,duct,false,o);return;
  }
  // At low power retain the ducts and acinar outlines with their average nuclear stain.
  const b0=vB,r=vF,ai=vI,aj=vJ,adx=vDx,ady=vDy,dh=h2(ai,aj,190),inr0=cellInr(ai,aj,36,0.85,189);
  let b=mn(b0,sb-26),inr=mn(inr0,sb+snx*adx+sny*ady-26),E,H;
  if(isl&&rI<Ri+60){b=mn(b,rI-rEdge-1);inr=mn(inr,hyp(Ix-adx,Iy-ady)-Ri-1)}
  if(dep<75){b=mn(b,dep-30);inr=mn(inr,-sdf(o.sh,(x-adx)/1000,(y-ady)/1000)*1000-30)}
  if(dh<0.035&&inr0>13&&inr>=inr0){gLab='Intralobular duct';
    if(b>11){E=0.03;H=0}else if(b>3){E=0.45;H=0.08+0.35}else{E=0.5;H=0.05}}
  else if(b<0.8){E=0.35;H=0.05}
  else{gLab='Pancreatic acinus';const basal=sstep(9.5,4,b);
    E=mix(1.05,0.55,basal);H=0.42*basal+(inr>5.5?0.13:0.12);
    if(r<2.2&&inr>5.5){E=0.1;H=0}}
  oE+=mix(PNE,E,wl);oH+=mix(PNH,H,wl);
}
// ----- cells in clusters -----
// A lattice of cells grouped into clusters (cords, nests): a cell belongs to whichever cluster its own centre lies in, as idf says of that centre. For a
// point this gives its cell, as voroB does (vF, vDx, vDy, vI, vJ, vB, vNx, vNy), and besides clD, its distance from the nearest border with a cell of
// another cluster if that is under lim (otherwise 1e9), with that border's normal (clNx, clNy). clId is the cluster of the point's own cell. Clusters
// are numbered in groups (the bits of the number above the 22nd): only a border between two clusters of one group counts.
let clD=1e9,clNx=1,clNy=0,clId=0;
const clSX=new Float64Array(9),clSY=new Float64Array(9);
function cellsCl(x,y,size,jit,seed,lim,idf){
  const qx=x/size,qy=y/size,ix=floor(qx),iy=floor(qy),fx=qx-ix,fy=qy-iy;
  let best=1e9,bx=0,by=0,bi=0,bj=0,k=0;
  for(let j=-1;j<=1;j++)for(let i=-1;i<=1;i++){
    const h=hi(ix+i,iy+j,seed);
    const cx=i+0.5+((h&65535)/65536-0.5)*jit-fx,cy=j+0.5+((h>>>16)/65536-0.5)*jit-fy;
    clSX[k]=cx;clSY[k++]=cy;   // (kept: most of the cells round the nearest one are among these nine)
    const d=cx*cx+cy*cy;if(d<best){best=d;bx=cx;by=cy;bi=ix+i;bj=iy+j}
  }
  const id=idf(bi,bj,x+bx*size,y+by*size),L2=lim*lim/(size*size),ou=bi-ix,ov=bj-iy,ox=ou-fx,oy=ov-fy,sx=bx-ox,sy=by-oy,hj=jit*0.5,bl=sqrt(best);
  // Distances to borders are compared squared, and their square roots taken only for the ones that are kept.
  let m2=1e9,mx_=1,my_=0,mr=1,c1=1e9,c1x=1,c1y=0,c1r=1,c2=1e9,c2x=1,c2y=0,c2r=1;   // the nearest border; the two nearest borders with another cluster (see below)
  for(let ring=1;ring<=2;ring++){
    if(ring===2){const t=2*(sqrt(m2>L2?m2:L2)+bl);if(t<2-jit)break;   // (no cell of the outer ring can be near enough to matter)
      for(let j=-2;j<=2;j++)for(let i=-2;i<=2;i++){
        if(i>-2&&i<2&&j>-2&&j<2)continue;
        const ax=abs(i+0.5-sx)-hj,ay=abs(j+0.5-sy)-hj,lx=ax>0?ax:0,ly=ay>0?ay:0;if(lx*lx+ly*ly>t*t)continue;   // (too far for any border of its to matter: see voroB)
        const h=hi(bi+i,bj+j,seed),rx=ox+i+0.5+((h&65535)/65536-0.5)*jit-bx,ry=oy+j+0.5+((h>>>16)/65536-0.5)*jit-by,rr=rx*rx+ry*ry,p=(bx+rx*0.5)*rx+(by+ry*0.5)*ry,d2=p*p/rr;
        if(d2<m2){m2=d2;mx_=rx;my_=ry;mr=rr}
        if(d2<L2&&d2<c2){const n=idf(bi+i,bj+j,x+(bx+rx)*size,y+(by+ry)*size);
          if(n!==id&&(n>>>22)===(id>>>22)){if(d2<c1){c2=c1;c2x=c1x;c2y=c1y;c2r=c1r;c1=d2;c1x=rx;c1y=ry;c1r=rr}else{c2=d2;c2x=rx;c2y=ry;c2r=rr}}}}
      break}
    for(let j=-1;j<=1;j++)for(let i=-1;i<=1;i++){
      if(i===0&&j===0)continue;
      const u=ou+i,v=ov+j;let rx,ry;
      if(u>=-1&&u<=1&&v>=-1&&v<=1){const q=(v+1)*3+u+1;rx=clSX[q]-bx;ry=clSY[q]-by}
      else{const h=hi(bi+i,bj+j,seed);rx=ox+i+0.5+((h&65535)/65536-0.5)*jit-bx;ry=oy+j+0.5+((h>>>16)/65536-0.5)*jit-by}
      const rr=rx*rx+ry*ry,p=(bx+rx*0.5)*rx+(by+ry*0.5)*ry,d2=p*p/rr;
      if(d2<m2){m2=d2;mx_=rx;my_=ry;mr=rr}
      if(d2<L2&&d2<c2){const n=idf(bi+i,bj+j,x+(bx+rx)*size,y+(by+ry)*size);
        if(n!==id&&(n>>>22)===(id>>>22)){if(d2<c1){c2=c1;c2x=c1x;c2y=c1y;c2r=c1r;c1=d2;c1x=rx;c1y=ry;c1r=rr}else{c2=d2;c2x=rx;c2y=ry;c2r=rr}}}}
  }
  const md=sqrt(m2),ml=sqrt(mr),nx=mx_/ml,ny=my_/ml;let cd=1e9,cnx=1,cny=0;
  // The line midway to another cell is a border only where the two cells really meet. Where it passes behind the nearest border instead (the foot of
  // the perpendicular to it lies beyond that border), the cell it belongs to is not a neighbour here, and it does not count.
  if(c1<1e8){const l=sqrt(c1r),d=sqrt(c1),ax=c1x/l,ay=c1y/l;
    if(md-d*(ax*nx+ay*ny)>=-0.02){cd=d;cnx=ax;cny=ay}
    else if(c2<1e8){const l2=sqrt(c2r),e=sqrt(c2),bx2=c2x/l2,by2=c2y/l2;if(md-e*(bx2*nx+by2*ny)>=-0.02){cd=e;cnx=bx2;cny=by2}}}
  vF=bl*size;vDx=-bx*size;vDy=-by*size;vI=bi;vJ=bj;vB=md*size;vNx=nx;vNy=ny;clD=cd<1e8?cd*size:1e9;clNx=cnx;clNy=cny;clId=id;
}
// ----- adrenal gland -----
// Depth below the capsule decides the zone, and is stretched a little from place to place (by position, not by distance along the capsule, which
// turns too fast near the middle of a limb's rounded end) so that the zones meet along uneven fronts. From the zona
// fasciculata inwards the gland is one lattice of cells: each is a cell of the fasciculata, the reticularis or the medulla according to where its own
// centre lies, so no cell is cut where two zones meet. Cells are grouped into cords (fasciculata: long, at right angles to the capsule), an
// anastomosing network (reticularis) or nests (medulla), with a sinusoid along every border between two such groups of one zone. The zona
// glomerulosa, of smaller cells in rounded clusters, has a lattice of its own, laid along the capsule.
const ADZ1=60,ADZ2=210,ADZ3=1400,ADZ4=1780;   // um below the surface: where the capsule, the glomerulosa, the fasciculata and the reticularis end
const ADGE=0.40,ADGH=0.218,ADGR=0.03,ADFE=0.268,ADFH=0.098,ADFR=0.078,ADRE=0.46,ADRH=0.092,ADRR=0.203,ADME=0.313,ADMH=0.329,ADMR=0.061;   // each zone before its cells can be told apart: eosin, haematoxylin and red that give the mean colour of its cells and sinusoids
let adO=null,adZ=0,adC=0,adVI=1e9,adVJ=1e9,adVA=0;
const adKI=new Float64Array(8).fill(1e9),adKJ=new Float64Array(8),adKN=new Float64Array(8),adKZ=new Float64Array(8),adKO=new Array(8).fill(null);
function adDep(o,x,y){return -sdf(o.sh,x/1000,y/1000)*1000*(1+0.12*(vnoise(x/300,y/300,208)-0.5))} // zone depth at a point
// Sinusoids and adrenal cells use the same border geometry as voroB.
// Reuse the perpendicular bisectors for all points in a given cell.
// Keys include the lattice seed, which uniquely selects pitch and jitter.
// Each of 64 slots holds the site key and 24 (normal, distance)
// triples. soft (um) rounds the corners with the same soft minimum as in voroB: 5 for a sinusoid of the adrenal.
const adPlanes=new Float64Array(64*75);
function adBorder(x,y,size,jit,seed,soft){
  voro(x,y,size,jit,seed);
  const I=vI,J=vJ,t=adPlanes,k=((I+13*J+seed)&63)*75;
  if(t[k]!==I||t[k+1]!==J||t[k+2]!==seed){
    t[k]=I;t[k+1]=J;t[k+2]=seed;
    let p=k+3;
    const c=hi(I,J,seed);
    for(let j=-2;j<=2;j++)for(let i=-2;i<=2;i++){
      if(i===0&&j===0)continue;
      const h=hi(I+i,J+j,seed),a=(i+((h&65535)-(c&65535))*jit/65536)*size,
        b=(j+((h>>>16)-(c>>>16))*jit/65536)*size,r=sqrt(a*a+b*b);
      let q=p;   // (nearest first)
      for(;q>k+3&&t[q-1]>r*0.5;q-=3){t[q]=t[q-3];t[q+1]=t[q-2];t[q+2]=t[q-1]}
      t[q]=a/r;t[q+1]=b/r;t[q+2]=r*0.5;p+=3}}
  const dx=vDx,dy=vDy;
  let best=1e9,nx=0,ny=0,sum=0;
  const near=3*soft,rate=soft?1/soft:0;
  for(let p=k+3;p<k+75&&t[p+2]-vF<=mx(best,near);p+=3){
    const a=t[p],b=t[p+1],d=t[p+2]-a*dx-b*dy;
    if(d<best){best=d;nx=a;ny=b}
    if(d<near&&soft)sum+=exp(-rate*d)-0.049787}
  vNx=nx;vNy=ny;vB=best;
  return sum>0?mn(best,-soft*Math.log(sum*1.052396)):best}
// Deeper than the rounded clusters of the glomerulosa,
// sinusoids run radially between fasciculata cords, then surround networks
// of reticularis cells and the larger chromaffin nests. Curve the capillaries
// separately from the cell grid, so the channels can round a corner.
function adChannel(x,y,z){
  if(z===2){
    const s=sarc(adO.sh,x/1000,y/1000)*1000,L=adO.sh.L*1000,period=L/Math.round(L/29);
    const t=s/period+0.45*(vnoise(x/65,y/65,203)-0.5);
    return abs(t-floor(t)-0.5)*period}
  return adBorder(x,y,z===3?38:63,0.82,205-z,5)}
function adHalfWidth(z){return z===2?2.6:z===3?2.35:2.65}
function adCell(i,j,cx,cy){
  const k=(i*31+j)&7;
  if(adKI[k]!==i||adKJ[k]!==j||adKO[k]!==adO){
    const dc=adDep(adO,cx,cy),z=dc>=ADZ4?4:dc>=ADZ3?3:dc>=ADZ2?2:0;
    adKI[k]=i;adKJ[k]=j;adKO[k]=adO;adKZ[k]=z;
    adKN[k]=z?mn(adChannel(cx,cy,z)-adHalfWidth(z),cellInr(i,j,14,0.85,214)-0.2):0}
  adZ=adKZ[k];return adKN[k]}
// A profile covers many pixels. Cache its type and tangent, never its
// stain, and key by gland and zone as well as lattice site.
const adBloodSites=new Float64Array(64*6),adBloodOrg=new Array(64).fill(null);
// Choose each red cell and endothelial nucleus by the depth at its
// centre so that an entire profile follows one tangent, even at a bend.
function adBlood(x,y,dx,dy,i,j,px,z,hw){
  if(dx*dx+dy*dy>21)return;
  const sites=adBloodSites,k=(i+13*j)&63,p=6*k;
  if(adBloodOrg[k]!==adO||sites[p]!==i||sites[p+1]!==j||sites[p+2]!==z){
    const cx=x-dx,cy=y-dy,d=adChannel(cx,cy,z);
    adBloodOrg[k]=adO;sites[p]=i;sites[p+1]=j;sites[p+2]=z;
    if(d>hw+0.9||d>hw-0.65&&h2(i,j,231)>0.22){sites[p+3]=0;return}
    sites[p+3]=d<hw-0.65?1:2;
    if(z===2){sdfD(adO.sh,cx/1000,cy/1000,sdf(adO.sh,cx/1000,cy/1000));sites[p+4]=sgX;sites[p+5]=sgY}
    else{sites[p+4]=vNy;sites[p+5]=-vNx}}
  const kind=sites[p+3],ca=sites[p+4],sa=sites[p+5];
  if(!kind)return;
  const w=det(px,1.6,4);
  if(kind===1){
    const h=redCut(dx*ca+dy*sa,dy*ca-dx*sa,px,3.18,hi(i,j,230),0.74);
    if(stainMode==='chga')oMarker*=1-w*redSection.mask;
    oR+=1.68*w*h;if(h*w>0.4)gLab='Sinusoid'}
  else{
    const h=nucl(dx,dy,3.45,0.95,ca,sa,px,1.96,0.2);
    if(stainMode==='chga')oMarker*=1-w*nM;
    oH+=h*w;if(nM*w>0.5)gLab='Sinusoidal endothelium'}}
function adGId(i,j,cs,cd){ // a cell of the zona glomerulosa, in the capsule's coordinates: its cluster, or none (0) if its centre is outside the zone
  if(cd<ADZ1+4||cd>ADZ2+10)return 0;
  voro(cs,cd,46,0.75,204);return 4194304+(((vI&2047)<<11)|(vJ&2047))}
// Capillaries between cords or nests of cells: 5 in the parathyroid, 6 in its hyperplasia, 7 in the carotid body. They bend a little, round the corners
// and in the parathyroid lie collapsed in places. capWay: um from the middle of the nearest one. capHalf: half its width here.
function capWay(x,y,z){
  if(z===7){voroB(x,y,62,0.88,819,3.2);return vBS}
  return adBorder(x+3.4*speck(x/19,y/23),y+3.4*speck(y/21+9,x/18),z===5?34:42,0.85,z===5?325:14703,1.6)}
function capHalf(x,y,z){return z===7?2.65:0.3+1.55*sstep(0.4,0.68,vnoise(x/31,y/31,329))}
// Red cells pass in single file, and here and there a flat nucleus bulges from the wall. Each has a site of its own in a grid and is placed once, on the
// course the capillary takes at that place, so that none is cut where the channel turns or branches. None lies across the capsule, a septum, a fat cell
// or an oxyphil cell (capFree). capO: the organ at hand.
const CAPS=5.9,capS=new Float64Array(512*8).fill(1e9);
let capO=null;
function capOrgan(o){if(capO!==o){capO=o;capS.fill(1e9);ptS.fill(1e9)}}
function capFree(x,y,z){
  if(z===7)return glomusClear(x,y)&&sdf(capO.sh,x/1000,y/1000)<-0.0376;
  if(sdf(capO.sh,x/1000,y/1000)*1000>(z===5?-38.5:-50.5))return false;
  cellsCl(x,y,72,0.9,315,4.5,z===5?ptFatId:menParaFatId);
  if(clId!==4194304?ptFatIn()>-4:clD<2.6)return false;
  if(z===6)return menParaEdge(x,y)>4.8;
  voro(x,y,460,0.9,317);return h2(vI,vJ,318)>=0.35||vF>107
}
function capSite(i,j,z,k){
  const h=hi(i,j,330),q=h2(i,j,332),x=(i+0.08+0.84*(h&65535)/65536)*CAPS,y=(j+0.08+0.84*(h>>>16)/65536)*CAPS,t=capS;
  t[k]=i;t[k+1]=j;t[k+2]=z;t[k+3]=0;
  const d=capWay(x,y,z),a=capHalf(x,y,z);
  if(d>a+1.1&&d>3)return;
  const wall=q<0.14,to=wall?mx(0,a-0.15):mn(d,mx(0,a-1.6));
  if(wall?abs(d-a)>1.1:a<1.2||d>3||vNx<0||vNx===0&&vNy<0)return;   // (red cells from one side of the middle only, or they would lie two abreast)
  const cx=x+vNx*(d-to),cy=y+vNy*(d-to),e=capWay(cx,cy,z);
  const c=vNy,n=-vNx;
  if(e>to+0.9||!capFree(cx,cy,z))return;
  t[k+3]=wall?2:1;t[k+4]=cx;t[k+5]=cy;t[k+6]=c;t[k+7]=n
}
function capBlood(x,y,px,z,lab){
  const w=det(px,1.6,4),ix=floor(x/CAPS),iy=floor(y/CAPS),t=capS,r=3.5+px;
  if(!w)return;
  for(let j=iy-1;j<=iy+1;j++)for(let i=ix-1;i<=ix+1;i++){
    const k=((i+89*j)&511)*8;
    if(t[k]!==i||t[k+1]!==j||t[k+2]!==z)capSite(i,j,z,k);
    if(!t[k+3])continue;
    const dx=x-t[k+4],dy=y-t[k+5],c=t[k+6],n=t[k+7];
    if(dx*dx+dy*dy>r*r)continue;
    let m=0;
    if(t[k+3]===1){oR+=1.62*w*redCut(dx*c+dy*n,dy*c-dx*n,px,3.05,hi(i,j,331),z===7?0.72:0.6);m=redSection.mask}
    else{oH+=w*nucl(dx,dy,3.4,0.95,c,n,px,1.95,0.2);m=nM}
    if(stainMode==='chga')oMarker*=1-w*m;
    if(m*w>0.5)gLab=lab}
}
function adVein(x,y,px,dep){ // a vein of the medulla: thin-walled, with a cushion of muscle on one side. True where the point is in one
  voro(x,y,620,0.7,208);
  if(vI!==adVI||vJ!==adVJ){adVI=vI;adVJ=vJ;adVA=0;   // (each cell of the lattice is judged once: a vein must lie whole within the medulla)
    if(h2(vI,vJ,209)<0.62){const A=45+85*h2(vI,vJ,210);if(adDep(adO,x-vDx,y-vDy)>ADZ4+A+45)adVA=A}}
  if(adVA<=0)return false;
  const A=adVA,B=A*(0.55+0.3*h2(vI,vJ,211)),ph=PI*h2(vI,vJ,212),c=cos(ph),s=sin(ph),u=vDx*c+vDy*s,v=vDy*c-vDx*s,q=hyp(u/A,v/B),din=(1-q)*B,th=atan2(v,u);
  const pad=22*Math.pow(0.5+0.5*cos(th-TAU*h2(vI,vJ,213)),2),wl=7+pad;
  if(din<-wl)return false;
  gLab='Medullary vein';
  if(din>0){if(din<1.6&&px<6){oE+=0.5;oH+=0.3;return true}blood(x,y,px);gLab='Medullary vein';return true}
  if(-din<6||px>=8){oE+=0.78;oH+=0.07;return true}
  smusX(x,y,px);gLab=px<4?'Longitudinal smooth muscle':'Medullary vein';return true}   // (the cushion: bundles of muscle that run along the vein, cut across here)
// Chromogranin A in secretory granules of normal and neoplastic
// chromaffin cells. Leave the nucleus clear for the counterstain.
function chromogranin(x,y,px,n,amount){
  const fine=det(px,0.46,2.1),grain=fine?0.37*fine*speck(x*1.31,y*1.13):0;
  return (1-n)*c01(amount+grain)
}
function adrenal(x,y,px,d,o){
  const dep0=-d*1000;
  if(dep0<ADZ1-5){gLab='Adrenal capsule';fibroD(x,y,px,0.75,o,dep0);return}
  const dep=px<60?dep0*(1+0.12*(vnoise(x/300,y/300,208)-0.5)):dep0;
  if(dep<ADZ1){gLab='Adrenal capsule';fibroD(x,y,px,0.75,o,dep0);return}
  adO=o;
  gLab=dep<ADZ2?'Zona glomerulosa':dep<ADZ3?'Zona fasciculata':dep<ADZ4?'Zona reticularis':'Adrenal medulla';
  if(dep>ADZ4+30&&px<60&&adVein(x,y,px,dep))return;
  const w=det(px,2,6);
  if(px>2&&px<390)oE+=0.16*(1-w)*lowGrain(x,y);
  if(w<=0){const wF=sstep(ADZ2-25,ADZ2+25,dep),wR=sstep(ADZ3-25,ADZ3+25,dep),wM=sstep(ADZ4-25,ADZ4+25,dep);
    if(stainMode==='chga')oMarker=0.56*wM;
    oE+=mix(mix(mix(ADGE,ADFE,wF),ADRE,wR),ADME,wM);oH+=mix(mix(mix(ADGH,ADFH,wF),ADRH,wR),ADMH,wM);oR+=mix(mix(mix(ADGR,ADFR,wF),ADRR,wR),ADMR,wM);return}
  // The lattice and vessels share a mild displacement. Each nucleus fits
  // both its own cell and the space left clear by the nearest sinusoid.
  let E=0,H=0,z=0;
  const X=x+5.4*speck(x/24,y/24),Y=y+5.4*speck(y/24-8,x/24+54);
  let inr=0,ci=0,cj=0,cF=0,cx=0,cy=0,cb=0;
  if(dep>ADZ2-17){
    if(px>=2.5)voro(X,Y,14,0.85,214);
    else adBorder(X,Y,14,0.85,214,0);
    ci=vI;cj=vJ;cF=vF;cx=vDx;cy=vDy;cb=px>=2.5?0:vB;
    inr=adCell(ci,cj,X-cx,Y-cy);z=adZ}
  if(z===0){ // zona glomerulosa: small cells in rounded clusters, thin septa between
    gLab='Zona glomerulosa';
    const s=sarc(o.sh,x/1000,y/1000)*1000;cellsCl(s,dep,8.8,0.8,215,1.4,adGId);
    const cd=dep-vDy;
    if(clId===0){oE+=0.66;oH+=0.05;return}   // (no cell here: the stroma under the capsule, or between the last clusters and the fasciculata)
    const sp=aa(0.8-clD,px);
    E=0.43+0.12*line(vB,0.3,px)*det(px,0.6,2);H=0.13;
    if(cd<ADZ2-9){const rn=mn(2.4,cellInr(vI,vJ,8.8,0.8,215)-1.1);if(rn>1.5)H+=nucl(vDx,vDy,rn,rn*0.9,1,0,px,1.9,0.25)}
    E=mix(E,0.7,sp);H=mix(H,0.04,sp);
    oE+=mix(ADGE,E,w);oH+=mix(ADGH,H,w);oR+=ADGR*(1-w);return}
  const hc=h2(ci,cj,216),hw=adHalfWidth(z),bd=adChannel(X,Y,z),sm=aa(hw-bd,px);
  let mE=0,mH=0,mR=0;const r0=oR,y0=oY;
  if(z===2){ // zona fasciculata: large cells whose cytoplasm is a foam of lipid droplets, in long cords
    gLab='Zona fasciculata';mE=ADFE;mH=ADFH;mR=ADFR;
    E=0.345;if(px<1.6){let f=0.47;if(cF>3.6){voro(x,y,3,0.9,217);f-=0.36*aa(1.12-vF,px)}E=mix(E,f,det(px,0.8,1.6))}   // (the droplets, clear of the nucleus; their mean from a little further off)
    E+=0.22*line(cb,0.3,px)*det(px,0.7,2.5);H=0.03;
    const rn=mn(2.9,inr);if(rn>1.7){H+=nucl(cx,cy,rn,rn*0.93,1,0,px,1.7,0.55);if(nM>0.5&&px<1.5)gLab='Spongiocyte'}}
  else if(z===3){ // zona reticularis: smaller-looking, deeply eosinophilic cells in a network of cords, with lipofuscin
    gLab='Zona reticularis';mE=ADRE;mH=ADRH;mR=ADRR;
    E=0.82+0.1*line(cb,0.3,px)*det(px,0.7,2.5);H=0.05;
    const rn=mn(2.6,inr);if(rn>1.6)H+=nucl(cx,cy,rn,rn*0.92,1,0,px,1.85,0.3);
    if(px<4&&hc<0.6&&cF>3.3&&cF<7){const a=TAU*h2(ci,cj,218);if(cx*cos(a)+cy*sin(a)>0.2*cF){voro(x,y,2.5,0.9,219);oY+=0.81*aa(0.7-vF,px)*det(px,2,4)*(1-sm);if(vF<0.7&&px<1.5&&sm<0.5)gLab='Lipofuscin'}}
    if(px>=2)oY+=0.02*(1-det(px,2,4))}
  else{ // medulla: chromaffin cells, basophilic and finely granular, in nests
    gLab='Adrenal medulla';mE=ADME;mH=ADMH;mR=ADMR;
    E=(0.4+0.08*(hc-0.5))*(1+0.2*(vnoise(x/1.8,y/1.8,204)-0.5)*det(px,0.6,3))+0.1*line(cb,0.3,px)*det(px,0.7,2.5);H=0.25+0.1*hc;
    const rn=mn(3.4,inr);if(rn>1.8){H+=nucl(cx,cy,rn,rn*0.9,1,0,px,1.5,0.6);if(nM>0.5&&px<0.65)gLab='Chromaffin cell'}
    if(stainMode==='chga')oMarker=mix(0.56,(1-sm)*chromogranin(x,y,px,rn>1.8?nM:0,0.73+0.17*hc),w)
  }
  if(sm>0){E=mix(E,0.2,sm);H=mix(H,0.01,sm);if(sm>0.5)gLab='Sinusoid'}
  // Partial coverage along a sinusoid mixes stains before transmission,
  // darkening the field as the channels narrow to a pixel. Offset this
  // loss of light until the field gives way to the mean of each zone.
  if(px>0.65)E*=1-(z===3?0.15:0.105)*(1-det(px,0.65,2.25));
  if(px>=1.6)oR+=mR*(1-det(px,1.6,4));
  if(px<4&&bd<9){
    voro2(X,Y,7.4,0.81,229);
    adBlood(X,Y,vDx,vDy,vI,vJ,px,z,hw);
    if(vF2<4.7)adBlood(X,Y,wDx,wDy,wI,wJ,px,z,hw)}
  oE+=mix(mE,E,w);oH+=mix(mH,H,w);oR=r0+mix(mR,oR-r0,w);oY=y0+(oY-y0)*w;
}
// Open chromatin and uneven peripheral condensation. A groove follows only part of the long axis in
// some nuclei. Look at the second nucleus too where the section takes two overlapping profiles.
function papN(dx,dy,i,j,px){
  const h=h2(i,j,312),z=h2(i,j,313),a=h*PI,ca=cos(a),sa=sin(a);
  const u=(dx*ca+dy*sa)/(3.98+0.54*z),v=(dy*ca-dx*sa)/(2.71+0.64*h);
  const t=speck(gX*0.64,gY*0.64),q=hyp(u,v)+0.087*t,m=aa((1-q)*3.05,px);
  if(!m)return 0;
  const rim=sstep(0.67,0.95,q+0.071*t);
  let f=0.22+0.16*z+0.14*t+0.13*speck(gX*1.82,gY*1.82)+rim*(0.57+0.71*z);
  // Occasional intranuclear cytoplasmic pseudoinclusion with a thin chromatin rim.
  if(z>0.986){
    const r=hyp(4*(u-0.16),3*(v+0.08)),k=det(px,0.4,1.8);
    f=mix(f,0.05,aa(1.27-r,px)*k)+0.93*line(abs(r-1.34),0.2,px)*k
  }else if(z>0.61){
    const groove=abs(v+0.15*u*u+(h-0.5)*0.39+0.052*t);
    f+=0.99*line(groove*3,0.21,px)*sstep(0.83,0.45,abs(u+0.14))*det(px,0.33,1.3);
  }
  return m*f;
}
// A section catches some papillae along the stalk and others across a
// branch. Grow the long axes first. Shorter side branches and transverse
// cuts take the space left between them. All distances are in µm.
let papTrees=null;
// Bins 64 µm wide, with the origin in the middle of the grid.
const papBin=(i,j)=>i+48+96*(j+48);
function papTree(site,node){
  const grid=[],ox=[-24500,-13050,-53590][site],oy=[279000,296910,267720][site],
    width=[1950,1440,1010][site],height=[1950,1730,1450][site];
  let serial=0;
  const rand=()=>h2(++serial,site,307);
  function add(x,y,u,v,r,end,stone=0){
    const dx=u-x,dy=v-y,pad=mx(r,end)+49,
      l=hyp(dx,dy)||1,e={x,y,dx,dy,q:1/(l*l),c:dx/l,s:dy/l,r,dr:end-r,stone};
    for(let j=floor((mn(y,v)-pad)/64);j<=floor((mx(y,v)+pad)/64);j++)
      for(let i=floor((mn(x,u)-pad)/64);i<=floor((mx(x,u)+pad)/64);i++){
        const k=papBin(i,j);
        (grid[k]||(grid[k]=[])).push(e)
      }
  }
  // Keep a cleft between adjacent tips. At a fork the bases are shared.
  function room(x,y){
    const list=grid[papBin(floor(x/64),floor(y/64))];
    let best=100;
    if(list)for(const e of list){
      const a=x-e.x,b=y-e.y,t=c01((a*e.dx+b*e.dy)*e.q);
      best=mn(best,hyp(a-t*e.dx,b-t*e.dy)-e.r-e.dr*t)
    }
    return best
  }
  function grow(x,y,a,r,n){
    for(let k=0;k<n;k++){
      a+=0.97*(rand()-0.5);
      const l=53+45*rand(),u=x+l*cos(a),v=y+l*sin(a),
        end=k===n-1?7+11*rand():mx(6.5,r*(0.65+0.51*rand()));
      if(abs(u)>width+100||abs(v)>height+100||room(u,v)<end+24||room((u+x)/2,(v+y)/2)<end+1)break;
      add(x,y,u,v,r,end);
      if(k&&rand()<0.86)grow(x,y,a+(rand()<0.5?-1:1)*(0.72+rand()*0.83),mn(11,r),1+floor(k*rand()));
      x=u;y=v;r=end
    }
  }
  // The broad stalk beneath the nuclear finding and its calcified tip.
  if(!site){
    add(-82,18,28,2,20,16);
    add(28,2,114,6,16,12);
    add(114,6,177,-29,12,9);
    add(177,-29,240,-17,9,21,16);
    grow(114,6,1.23,10,4);
    grow(114,6,-1.35,8,3);
    grow(-82,18,3.1,20,7);
    grow(-82,18,-1.35,13,4)
  }else{
    const a=site===1?0.55:-0.63;
    add(0,28,0,65,17,13);
    grow(0,28,a,17,6);grow(0,65,PI+a,13,4)
  }
  const count=width*height/280;
  for(let i=0;i<count;i++){
    const x=(2*rand()-1)*width,y=(2*rand()-1)*height,r=7+12*rand(),a=TAU*rand();
    if(room(x,y)<r+27)continue;
    if(i<count*0.4){
      grow(x,y,a,r,3+floor(6*rand()));
      grow(x,y,a+PI,r,1+floor(4*rand()))
    }else{
      const l=rand()**2*46,u=x+l*cos(a),v=y+l*sin(a);
      if(room(u,v)>r+24){
        let stone=rand()<0.04?9+10*rand():0;
        if(stone&&ptcBase(ox+u,oy+v,node)<68)stone=0;
        // A nearly transverse cut has almost no length to taper over.
        const tip=mx(0.76*r,stone+4);
        add(x,y,u,v,r,mx(r-0.3*l,mn(tip,r+0.3*l)),stone)
      }
    }
  }
  return {grid,ox,oy}
}
// Fuse the stroma at a fork before covering it in epithelium. The
// capillary follows the tapering axis. Calcification stays round.
let papChannel=0,papStone=0,papC=0,papS=0;
function papDepth(tree,x,y){
  const a=x-tree.ox,b=y-tree.oy,u=a+18*(vnoise(a/60,b/60,305)-0.5),v=b+18*(vnoise(a/60,b/60,306)-0.5),
    list=tree.grid[papBin(floor(u/64),floor(v/64))];
  let best=100,cap=100,stone=100;
  if(list)for(let k=0;k<list.length;k++){
    const e=list[k],dx=u-e.x,dy=v-e.y,t=c01((dx*e.dx+dy*e.dy)*e.q),
      f=hyp(dx-t*e.dx,dy-t*e.dy),r=e.r+t*e.dr;
    best=sMin(best,f-r,7);
    const m=f-mn(4.5,0.34*r);
    if(m<cap){cap=m;papC=e.c;papS=e.s}
    if(e.stone)stone=mn(stone,hyp(a-e.x-e.dx,b-e.y-e.dy)-e.stone)
  }
  papChannel=mx(cap+2.8*(vnoise(x/29,y/27,314)-0.48),2-stone);papStone=stone;
  return sMin(best+4.5*(vnoise(x/21,y/20,316)-0.5),stone-3,6)
}
// Red cells follow the vessel, narrowing over the finest twigs.
function papRed(x,y,i,j){
  if(h2(i,j,303)>0.81||papDepth(redO,x,y)>-4||papStone<4||papChannel> -1.15)return 0;
  redC=papC;redS=papS;
  return mn(3.15,-papChannel)
}
function papHeight(x,y){return 14.3+11*vnoise(x/75,y/64,308)+5*(vnoise(x/18,y/15,315)-0.5)}
// Decide on a nucleus at its centre, set back from the vascular core. Cache the decision
// by lattice site so a magnified nucleus takes just one extra papillary distance test.
const papSites=new Int32Array(256),papKeep=new Uint8Array(256);
function papFits(tree,i,j,cx,cy,node,base){
  const slot=(i+31*j)&255,key=(i<<16)|(j&65535);
  if(papSites[slot]!==key){
    // The sample lies within 6 µm of this centre. Even at the steepest
    // margin (slope < 4), a rim over 50 µm away cannot reach the cell.
    let d=papDepth(tree,cx,cy);
    if(base<50)d=mn(d,ptcBase(cx,cy,node));
    papSites[slot]=key;
    papKeep[slot]=d>4.65&&d<papHeight(cx,cy)-2.2?1:0;
  }
  return papKeep[slot];
}
function ptcGap(x,y){
  return hyp(x+24500,y-279000)-1300-500*vnoise(x/900,y/900,301)-160*vnoise(x/260,y/260,313)
}
// Where the papillae spring from the fibrous rim, their epithelium
// turns onto it. Measure that boundary at each cell's own centre too.
function ptcBase(x,y,node){
  return node?ptcNodeDepth(x,y,node,sdf(node.sh,x/1000,y/1000))-45:-ptcGap(x,y)-170
}
// Papillary microcarcinoma and its smaller lymph node deposits. The
// primary has a much thicker rim of sclerosis. din = µm inside the edge.
function ptc(x,y,px,din,node){
  gOrg=node?node.ptcSite.name:'Thyroid · papillary microcarcinoma';
  const base=din-(node?45:170);
  if(base<0){gLab='Sclerotic stroma';fibro(x,y,px,0.9,302);return}
  // Resolve the fronds into the mean light of the whole field as a
  // pixel grows wider than a core. Blend with the local compartments
  // below to retain some texture through intermediate powers.
  const detail=detL(px,8,64);
  if(!detail){gLab='Papillary carcinoma';oE+=0.25;oH+=0.227;oY+=0.024;return}
  ptcFronds(x,y,px,base,node);
  if(detail<1){
    const loss=detail*(1-detail);
    oE=mix(0.25,oE,detail)-0.058*loss;
    oH=mix(0.227,oH,detail)-0.012*loss;
    oY=mix(0.024,oY,detail)
  }
}
function ptcFronds(x,y,px,base,node){
  if(!papTrees){papTrees=[];retainGeometry('ptc',()=>{papTrees=null})}
  const site=!node?0:node.level==='VI'?1:2,tree=papTrees[site]||(papTrees[site]=papTree(site,node)),
    d=mn(base,papDepth(tree,x,y)),channel=papChannel,stone=papStone;
  if(stone<0){gLab='Psammoma body';oH+=1.35+0.53*sin(stone*TAU/4.2)*det(px,0.8,3);oE+=0.28;return}
  const height=papHeight(x,y);
  let top=0,second=0,cell=0;
  const w=det(px,1,4);
  if(w&&d> -6&&d<35){
    // Visit every centre that can contribute. The nearest two alone can trim
    // a third overlapping rim. Let a little cytoplasm follow the free edge.
    const size=5.05,ix=floor(x/size),iy=floor(y/size);
    for(let j=iy-1;j<=iy+1;j++)for(let i=ix-1;i<=ix+1;i++){
      const h=hi(i,j,311),cx=(i+0.5+((h&65535)/65536-0.5)*0.69)*size,cy=(j+0.5+((h>>>16)/65536-0.5)*0.69)*size;
      const dx=x-cx,dy=y-cy,r2=dx*dx+dy*dy;
      if(r2>33||!papFits(tree,i,j,cx,cy,node,base))continue;
      const nu=papN(dx,dy,i,j,px);
      second=mx(second,mn(top,nu));top=mx(top,nu);
      cell=mx(cell,aa(5.02-sqrt(r2),px));
    }
  }
  if(d<0&&top===0){
    gLab='Fibrovascular core';
    const fine=det(px,1.5,5);
    oE+=mix(0.44,0.5,fine);oH+=0.026*(1-fine);oY+=0.026*(1-fine);
    if(fine){
      const m=aa(-channel,px+1.2)*fine;
      oE+=0.38*(fibTex(x,y)-0.5)*secFibre-0.22*m;
      if(channel<2.6&&base>1){
        redO=tree;
        oR+=redRow(x,y,px,6.7,0.58,309,3.15,papRed)*1.55*fine*sstep(1,7,base);
        redO=null
      }
      // Keep stromal nuclei whole as well. A site needs headroom
      // on the core side of the same papillary boundary.
      voro(x,y,16,0.86,310);
      if(vF<5&&h2(vI,vJ,311)<0.65){
        const cx=x-vDx,cy=y-vDy,depth=papDepth(tree,cx,cy);
        if(depth< -4&&papChannel>0&&papStone>4&&(base>=50||ptcBase(cx,cy,node)>6)){
          fibDir(cx,cy);
          oH+=nucl(vDx,vDy,4,1.45,fbC,fbS,px,1.84,0.24)*fine
        }
      }
    }
    return
  }
  if(d<height||cell>0){
    const cov=d<height?1:cell*w;
    gLab=cov>0.5?'Optically clear, overlapping nuclei':'Papillary carcinoma';
    oE+=0.03+mix(0.36,0.47,w)*cov-0.14*w*c01((top+second)*3);
    oH+=0.06*cov+mix(0.427*cov,top+0.31*second,w)-0.13*w*(1-w)*cov;return;
  }
  gLab='Papillary carcinoma';oE+=0.03+0.015*(1-w);oH+=0.018*(1-w);
}
function parathyroid(x,y,px,d,o){
  const dep=-d*1000;
  if(dep<35){gLab='Capsule';fibroD(x,y,px,0.7,o,dep);return}
  if(px<120){capOrgan(o);capD=dep;parathyroidD(x,y,px)}
  if(stainMode==='chga'&&px>30)oMarker=mix(0.43,oMarker,detL(px,30,120));
  if(px>30){const w=detL(px,30,120);oE=mix(0.243,oE,w);oH=mix(0.208,oH,w);oR=mix(0.087,oR,w);if(px>60)gLab='Chief cells'}   // (from far off, the mean colour of the gland as drawn at high power)
}
// Chief cells are one lattice of small polygonal cells. Capillaries run between the cords they form. The fat cells of the stroma and the oxyphil cells of a
// nodule (a lattice of larger cells) are drawn over them, each whole. The nucleus of a chief cell stands clear of all of these, or is left out.
const PTCE=0.268,PTCH=0.242,PTCR=0.086,PTOE=0.866,PTOH=0.113,PTOR=0.03;   // chief cells with their capillaries, and oxyphil cells, before they can be told apart (measured from the cells)
let ptNX=0,ptNY=0,ptNR=0;
let capD=0;   // depth of the point at hand below the surface of the gland
function ptFat(i,j,cx,cy){return h2(i,j,316)<0.24&&(capD>140||sdf(capO.sh,cx/1000,cy/1000)<-0.081)}   // (none reaches into the capsule)
function ptFatId(i,j,cx,cy){return ptFat(i,j,cx,cy)?4194305+(((i&1023)<<10)|(j&1023)):4194304}               // fat cells are each their own; all other cells of that lattice are one
function ptOxId(i,j,cx,cy){return hyp(cx-ptNX,cy-ptNY)<ptNR?4194305+(((i&1023)<<10)|(j&1023)):4194304}      // likewise the oxyphil cells of the nodule at hand
function ptFatIn(){const inr=cellInr(vI,vJ,72,0.9,315),ov=mx(0,vF-inr);return mn(vB-0.6*ov*ov/inr-1,inr*1.22-vF)}   // um inside the fat cell of the lattice cell just looked up: its Voronoi cell, rounded off towards a circle
// The nucleus of the fat cell just looked up lies flat against its membrane. Its place is found once, on a stretch of the outline that is straight enough.
const ptFS=new Float64Array(64*7).fill(1e9);
function ptFatNucleus(x,y,px){
  const w=det(px,2,4),i=vI,j=vJ,cx=x-vDx,cy=y-vDy,t=ptFS,k=((i+11*j)&63)*7;
  if(!w)return;
  if(t[k]!==i||t[k+1]!==j){
    t[k]=i;t[k+1]=j;t[k+2]=0;
    const depth=function(u,v){voroB(u,v,72,0.9,315);return vI===i&&vJ===j?ptFatIn():-1};
    for(let n=0;n<6&&!t[k+2];n++){
      const a=TAU*h2(i*8+n,j,324),c=cos(a),s=sin(a);
      let lo=0,far=60;
      for(let m=0;m<9;m++){const r=(lo+far)/2;if(depth(cx+c*r,cy+s*r)>2.5)lo=r;else far=r}
      const u=cx+c*lo,v=cy+s*lo,gx=depth(u+0.5,v)-depth(u-0.5,v),gy=depth(u,v+0.5)-depth(u,v-0.5),l=hyp(gx,gy)||1,tx=-gy/l,ty=gx/l;
      if(depth(u+5.6*tx,v+5.6*ty)>1&&depth(u-5.6*tx,v-5.6*ty)>1){t[k+2]=1;t[k+3]=u;t[k+4]=v;t[k+5]=tx;t[k+6]=ty}}}
  if(t[k+2])oH+=w*nucl(x-t[k+3],y-t[k+4],5.8,1.35,t[k+5],t[k+6],px,1.86,0.2)
}
function ptRoom(cx,cy,r,ox,fat){ // can a nucleus of radius r centred here be drawn whole: clear of the fat cells and (ox) of the oxyphil cells of the nodule at hand
  cellsCl(cx,cy,72,0.9,315,r+1,fat);
  if(clId!==4194304){if(ptFatIn()>-(r+0.8))return false}
  else if(clD<r-0.2)return false;
  if(ox){cellsCl(cx,cy,13.5,0.8,326,r+1,ptOxId);if(clId!==4194304||clD<r+0.3)return false}
  return true}
// The nucleus of a chief cell: its radius ptR (0: none) and how far (ptX,ptY) it stands from the middle (cx,cy) of its cell. Where a capillary takes part of
// the cell the nucleus moves away from it, as far as leaves it the most room. Settled once for each cell. mode: what else to keep clear of.
// r: its radius where there is room. free: further limits (hyperplasia).
let ptR=0,ptX=0,ptY=0;
const ptS=new Float64Array(1024*6).fill(1e9);
function ptCell(i,j,cx,cy,z,mode,r,fat,free){
  const t=ptS,k=((i+61*j)&1023)*6;
  if(t[k]!==i||t[k+1]!==j||t[k+2]!==z*8+mode){
    t[k]=i;t[k+1]=j;t[k+2]=z*8+mode;t[k+3]=t[k+4]=t[k+5]=0;
    const half=capHalf(cx,cy,z)+0.35;
    let d=capWay(cx,cy,z),u=0,v=0;
    if(d<half+r){
      const nx=vNx,ny=vNy;let best=d-half;
      for(let s=0.8;s<4;s+=0.8){
        const X=cx-nx*s,Y=cy-ny*s;
        if(z===5)voroB(X,Y,8.6,0.8,327);else voroB(X,Y,7.8,0.63,14709);
        if(vI!==i||vJ!==j)break;
        const room=mn(vB-0.35,capWay(X,Y,z)-half);
        if(room>best){best=room;u=-nx*s;v=-ny*s}
        if(best>=r)break}
      r=mn(r,best)}
    if(r>1.45&&(!free||free(cx+u,cy+v,r))&&(!mode||ptRoom(cx+u,cy+v,r,mode===2,fat))){t[k+3]=r;t[k+4]=u;t[k+5]=v}}
  ptR=t[k+3];ptX=t[k+4];ptY=t[k+5]
}
function ptFree(x,y,r){return sdf(capO.sh,x/1000,y/1000)*1000<-35.3-r}
function parathyroidD(x,y,px){
  voro(x,y,72,0.9,315);
  if(ptFat(vI,vJ,x-vDx,y-vDy)){voroB(x,y,72,0.9,315); // a fat cell of the stroma: rounded, empty but for its membrane and a nucleus flattened against it
    const rb=ptFatIn();
    if(rb>0){gLab='Stromal fat';oE+=0.03+(px<12?0.55*line(rb-0.8,0.6,px):0);
      ptFatNucleus(x,y,px);
      return}}
  voro(x,y,460,0.9,317);
  const nod=h2(vI,vJ,318)<0.35,nd=vF,w=det(px,4,8);ptNR=0;
  if(nod&&nd<112){ptNX=x-vDx;ptNY=y-vDy;ptNR=95;
    if(w<=0){if(nd<95){gLab='Oxyphil cells';oE+=PTOE;oH+=PTOH;oR+=PTOR;if(stainMode==='chga')oMarker=0.27;return}}
    else{voroB(x,y,13.5,0.8,326);   // oxyphil cells: larger, their cytoplasm deeply eosinophilic and granular, the nucleus small and dark
      const cx=x-vDx,cy=y-vDy;
      if(hyp(cx-ptNX,cy-ptNY)<95){gLab='Oxyphil cells';
        const dx=vDx,dy=vDy,bd=vB,rn=mn(2.2,cellInr(vI,vJ,13.5,0.8,326)-1.2);
        let E=0.92*(1+0.15*(vnoise(x/1.5,y/1.5,319)-0.5)*det(px,0.5,2.5))+0.16*line(bd,0.3,px)*det(px,0.7,2.5),H=0.03;
        const nucleus=rn>1.5&&(px>=3||ptRoom(cx,cy,rn,false,ptFatId));
        if(nucleus)H+=nucl(dx,dy,rn,rn*0.92,1,0,px,2,0.1);
        if(stainMode==='chga')oMarker=mix(0.27,chromogranin(x,y,px,nucleus?nM:0,0.3),w);
        oE+=mix(PTOE,E,w);oH+=mix(PTOH,H,w);oR+=PTOR*(1-w);return}}}
  gLab='Chief cells';
  if(w<=0){oE+=PTCE;oH+=PTCH;oR+=PTCR;if(stainMode==='chga')oMarker=0.5;return}
  voroB(x,y,8.6,0.8,327);
  const ci=vI,cj=vJ,dx=vDx,dy=vDy,bd=vB,r0=oR;
  // From a little further off a nucleus cut by a fat cell cannot be made out, and the question is not asked.
  ptCell(ci,cj,x-dx,y-dy,5,px>=3?0:ptNR>0?2:1,mn(2.5,cellInr(ci,cj,8.6,0.8,327)-0.7),ptFatId,ptFree);
  const way=capWay(x,y,5),sm=way<2+px?aa(capHalf(x,y,5)-way,px):0;
  let E=0.27+0.09*h2(ci,cj,328)+0.14*line(bd,0.3,px)*det(px,0.7,2.5),H=0.07,n=0;
  if(ptR>0){H+=nucl(dx-ptX,dy-ptY,ptR,ptR*0.93,1,0,px,1.9,0.3);n=nM}
  if(stainMode==='chga')oMarker=mix(0.5,menParaGranules(x,y,px,ci,cj,n,sm),w);
  if(sm>0){E=mix(E,0.2,sm);H=mix(H,0.01,sm);if(sm>0.5)gLab='Capillary'}
  if(way<4.2+px)capBlood(x,y,px,5,'Capillary');
  if(px>1.6)oR+=0.05*(1-det(px,1.6,4));   // (the red cells, when they can no longer be told apart)
  oE+=mix(PTCE,E,w);oH+=mix(PTCH,H,w);oR=r0+mix(PTCR,oR-r0,w);
}
// ----- lymphoid tissue -----
// One lattice of cells for the whole organ. Each cell takes its kind (red cell, small lymphocyte, centroblast, sinus cell) from the fields
// at its own centre, so follicles, marginal zones, sinuses and trabeculae have ragged cell-by-cell edges and no cell is cut by an outline.
const LY={x:0,y:0,guest:null,share:1,rx:false,depth:0,f:0,near:false,Lx:0,Ly:0,R:0,gc:1e9,ax:1e9,ay:1e9,sleeve:0,tr:false,cap:false,sh:null,mR:10.5,sq:1,mOn:false,mX:0,mY:0,hil:null,hOn:false,hX:0,hY:0,hR:0,cd:0};
let lyR=0;
function lyO(x,y){return 0.74+0.36*vnoise(x/260,y/260,166)+0.16*vnoise(x/90,y/90,167)} // irregular outline of a follicle, as a multiple of its nominal radius
// Only lymph nodes supply a polar axis (-1 for cells outside a secondary follicle).
function lyCell(dx,dy,i,j,fs,gc,px,rp,dark){ // fs: um inside the follicle outline at this cell's centre; gc: depth at which the germinal centre starts; rp: red pulp (1) or paracortex (0) outside
  const t=h2(i,j,170),fz=fs+14*(h2(i,j,171)-0.5);lyR=0;
  if(fz<=0){
    if(rp)return spRed(dx,dy,i,j,px,sstep(-75,5,fz),t);
    if(t>0.86)return 0;
    const r=nucFit(i,j,6.6,0.9,169,2.8),h=nucl(dx,dy,r,r*0.94,1,0,px,2.1,0.15);
    if(nodeStain&&dark!==undefined)lnMark(dx,dy,i,j,px,0,0,r);
    return h}   // lymphocytes lie nucleus to nucleus
  if(fz>gc){
    if(dark>=0)return lnGC(dx,dy,i,j,px,t,dark);
    if(t>0.84)return 0;const r=nucFit(i,j,6.6,rp?0.63:0.9,rp?393:169,3);return nucl(dx,dy,r,r*0.92,1,0,px,1.35,0.6)}
  if(t>0.95)return 0;
  const r=nucFit(i,j,6.6,rp?0.63:0.9,rp?393:169,2.8),h=nucl(dx,dy,r,r*0.95,1,0,px,2.3,0.05);
  if(nodeStain&&dark!==undefined)lnMark(dx,dy,i,j,px,1,0,r);
  return h
}
// A spectrum across the germinal centre. More large open nuclei with
// marginal nucleoli at the deep pole, smaller cleaved ones near the cap.
function lnGC(dx,dy,i,j,px,t,dark){
  if(t>0.69+0.29*dark)return 0;
  const seed=hi(i,j,1436),a=seed&63,c=redAngles[a+32],s=redAngles[a];
  const u=dx*c+dy*s,v=dy*c-dx*s;
  if((seed>>>24)<46+158*dark){
    const r=nucFit(i,j,6.6,0.9,169,3.55);
    let h=nucl(u,v,r,r*0.94,1,0,px,1.63,0.69);
    if(nodeStain)lnMark(u,v,i,j,px,2,dark,r);
    if(h>0&&px<1.5)h+=nM*det(px,0.55,1.5)*(1.12*aa(0.58-hyp(u-0.52*r,v+0.18*r),px)+
      (seed&256?0.92*aa(0.48-hyp(u+0.43*r,v-0.32*r),px):0));
    return h}
  const r=nucFit(i,j,6.6,0.9,169,2.66),dent=seed&128?mx(0,1-abs(u/r)*2.45)*sstep(0,r,v):0;
  const h=nucl(u,v+1.45*dent,r,r*0.89,1,0,px,1.68,0.47);
  if(nodeStain)lnMark(u,v,i,j,px,2,dark,r);
  return h
}
function lyMacro(x,y,px,f,node){ // a pale tingible body macrophage, with fragments of ingested nuclei
  LY.mOn=false;LY.mR=10.5;if(f<LY.gc-25)return 0;
  voro(x,y,85,0.9,157);
  if(vF>15||h2(vI,vJ,158)>=0.5||cellInr(vI,vJ,85,0.9,157)<15)return 0;
  const dx=vDx,dy=vDy;
  lnZone(x-dx,y-dy);
  const X=lnX,Y=lnY,gc=node?(node.reactive?0.254:0.45)*LY.R+0.19*(LY.depth+sdf(node.sh,X/1000,Y/1000)*1000):LY.gc;
  if(LY.R*lyO(X,Y)-(lnBend?hyp(LY.Lx-LY.x+X,LY.Ly-LY.y+Y):hyp(LY.Lx-LY.sq*dx,LY.Ly-dy))<gc+18)return 0;
  LY.mOn=true;LY.mX=dx;LY.mY=dy;
  if(vF>11)return 0;
  const seed=hi(vI,vJ,1437),a=(seed>>>22)&63,c=redAngles[a+32],s=redAngles[a];
  const u=(seed&128?-1:1)*(dx*c+dy*s),v=dy*c-dx*s;
  const grain=speck(x*0.48,y*0.48),r=hyp(u,v*(1.04+0.18*(seed>>>24)/255)),m=aa(8.93+0.92*grain-r,px);
  if(m>0.5&&px<=2)gLab='Tingible body macrophage';
  oE-=m*det(px,1.5,5)*(0.135-0.102*grain);
  const n=nucl(u+2.96+0.73*sstep(2,0,abs(v)),v,2.88,3.62,1,0,px,1.25,0.76);
  const frag=2.41*aa(1.38-hyp(u-2.1,v+2.6),px)+2.35*aa(0.78-hyp(u-4.84,v+1.65),px)+
     2.18*aa(1.08-hyp(u-3.73,v-1.82),px)+(seed&512?2.52*aa(0.89-hyp(u-0.36,v-4.73),px):0);
  return n+m*(0.04+mx(0,grain-0.38)*0.38+frag)
}
function spAt(x,y,dx,dy,i,j,px){ // one cell of the spleen
  const sx=x-dx,sy=y-dy;lyR=0;
  if(LY.tr&&!spSpace(sx/2600,sy/2600,4/2600))return 0;
  const ar=hyp(LY.ax-dx,LY.ay-dy);
  if(ar<24||LY.mOn&&hyp(LY.mX-dx,LY.mY-dy)<10.5)return 0;
  if(LY.cap&&-sdf(LY.sh,sx/1000,sy/1000)*1000<114)return 0;
  if(LY.sheath&&LY.sheath(sx,sy)<169)return 0;
  const f=LY.near?mx(LY.sleeve-ar,LY.R*lyO(sx,sy)-hyp(LY.Lx-dx,LY.Ly-dy)):LY.f;
  return lyCell(dx,dy,i,j,f,LY.gc,px,1);
}
// Discontinuous flattened profiles follow the capsule or the contour of a cord.
let lnFlat=false,lnFC=1,lnFS=0;   // whether the cell just drawn is one of them, and its direction
function lnLining(dx,dy,px,gx,gy){
  const l=hyp(gx,gy);if(l<0.01)return 0;
  lnFlat=true;lnFC=-gy/l;lnFS=gx/l;
  const h=nucl(dx,dy,3.54,1.12,-gy/l,gx/l,px,1.85,0.26);
  if(nM>0.5&&px<=2)gLab='Lymphatic sinus lining';
  return h}
function lnAt(x,y,dx,dy,i,j,px){ // one cell of a lymph node
  lnZone(x-dx,y-dy);
  const sx=lnX,sy=lnY,ds=-sdf(LY.sh,sx/1000,sy/1000)*1000,t=h2(i,j,170);
  if(ds<47.6||LY.mOn&&hyp(LY.mX-dx,LY.mY-dy)<LY.mR||LY.hOn&&hyp(LY.hX-dx,LY.hY-dy)<LY.hR+3.2)return 0;
  if(LY.guest){const q=px<3.5?LY.guest.share(LY.guest,i,j,sx,sy):LY.share;if(q<1&&t>0.86*q)return 0}
  let dh=ds;if(LY.hil){const q=hyp(sx-LY.hil[0]*1000,sy-LY.hil[1]*1000);if(q<753)return 0;dh+=lnHil(q)}   // (dh: depth as the zones count it, greater towards the hilum)
  if(ds<88){
    if(ds<53&&t<0.4){
      sdfD(LY.sh,sx/1000,sy/1000,-ds/1000);
      return lnLining(dx,dy,px,sgX,sgY)}
    return t<0.07?nucl(dx,dy,2.6,2.3,1,0,px,1.6,0.5):0}
  if(dh+180*(vnoise(sx/300,sy/300,179)-0.5)>(LY.rx?2360:1500)){                                               // medulla: cords and sinuses
    // Cord or sinus is settled once for each cell, at its own centre, and kept while the samples stay near it. From a little further off, where a
    // cell is no more than a pixel or two, the sample's own place decides instead.
    let cv=LY.cd;
    if(px<3.5){const k=(i&1)|((j&1)<<1);
      if(lnKI[k]!==i||lnKJ[k]!==j){lnKI[k]=i;lnKJ[k]=j;const h=hi(i,j,169);lnZone((i+0.5+((h&65535)/65536-0.5)*0.9)*6.6,(j+0.5+((h>>>16)/65536-0.5)*0.9)*6.6);lnKV[k]=lnCord(lnX,lnY)}
      cv=lnKV[k]}
    if(cv<0){
      if(cv>-8&&t<0.33&&px<3.5)return lnLining(dx,dy,px,lnCord(sx+3,sy)-cv,lnCord(sx,sy+3)-cv);
      return t<0.07?nucl(dx,dy,2.7,2.4,1,0,px,1.6,0.5):0}
    if(t>0.86)return 0;
    const r=nucFit(i,j,6.6,0.9,169,2.8),h=nucl(dx,dy,r,r*0.94,1,0,px,2.1,0.2);
    if(nodeStain)lnMark(dx,dy,i,j,px,3,0,r);
    return h}
  const fs=LY.near?LY.R*lyO(sx,sy)-(lnBend?hyp(LY.Lx-LY.x+sx,LY.Ly-LY.y+sy):hyp(LY.Lx-dx,LY.Ly-dy)):LY.f;
  let gc=LY.gc,dark=-1;
  if(gc<1e8&&fs>0){
    const p=(ds-LY.depth)/LY.R;
    gc=LY.R*((LY.rx?0.254:0.45)-0.19*p);dark=sstep(-0.21,0.29,p)}
  return lyCell(dx,dy,i,j,fs,gc,px,0,dark);
}
// The major fissures separate lobules. Along the walls and the convex
// surface shorter cuts approach the white stalk from opposite sides.
// Measure depth once, in mm, including the rounded mouths of the clefts.
function cerebellarFolds(outline,cuts,sag){
  const p=mkShape(outline,2.4,0.07),{d,nx,ny,x0,y0,h}=p;
  function cleft(pts,r){
    const small=r<0.1,c=mkCurve(crSpline(pts,false,0.2),small?1.5:2.55,h);
    // A narrow cleft opens out a little at the fundus. Keep the cap
    // broader than the grid step even in the finest fissures.
    const tip=small?0.083+0.03*h2(floor(pts[0][0]*4),floor(pts[0][1]*4),147):0.17;
    for(let j=0;j<c.ny;j++){
      const v=Math.round((c.y0+j*h-y0)/h);
      if(v<0||v>=ny)continue;
      for(let i=0;i<c.nx;i++){
        const u=Math.round((c.x0+i*h-x0)/h);
        if(u<0||u>=nx)continue;
        const k=v*nx+u,a=d[k],q=j*c.nx+i,n=abs(c.n[q]);if(small&&n>1.4)continue;
        const b=mix(r,tip,sstep(c.L-0.52,c.L,c.s[q]))-n;
        // Round the folial crown and carry its curve into the deeper
        // layers instead of letting the two flanks meet at a point.
        const w=mx(a,b),z=mx(0,mn(0.68,1.25+w)-abs(a-b));
        d[k]=w+z*z/2.72
      }
    }
  }
  for(const cut of cuts)cleft(cut,0.125);
  function surface(depth,step,visit){
    const loops=contour(k=>d[k]+depth,nx,ny,x0,y0,h,(f,st)=>{
      for(let k=1;k<d.length;k++)if(d[k-1]>=-depth&&d[k]<-depth)st.push(k-1)});
    let n=0;
    for(const P of loops){
      let t=step*0.45;
      for(let i=0;i<P.length;i+=2){
        const x=P[i],y=P[i+1],dx=P[(i+2)%P.length]-x,dy=P[(i+3)%P.length]-y,l=hyp(dx,dy);
        while(t<l){
          const X=x+t*dx/l,Y=y+t*dy/l;
          visit(X,Y,n++);
          t+=step*(0.77+0.46*h2(n,1,145))
        }
        t-=l
      }
    }
  }
  const sites=[];
  surface(0.08,1.74,(X,Y,j)=>{
    if((!sag&&X<15.4&&Y>117&&Y<136)||(sag&&Y>106&&Y<123&&X<0.58*Y-30))return;
    const a=atan2(sdf(p,X,Y-0.15)-sdf(p,X,Y+0.15),sdf(p,X-0.15,Y)-sdf(p,X+0.15,Y))+(h2(j,1,146)-0.5)*0.64;
    const dx=cos(a),dy=sin(a),L=1.5+1.75*h2(j,2,146);
    let len=0;
    for(let t=0.1;t<L+0.90;t+=0.1){
      const x=X+dx*t,y=Y+dy*t;
      if(-sdf(p,x,y)<mn(2.3,t*0.85)||(!sag&&hyp((x-23)/10,(y-126)/4)<1))break;
      len=t
    }
    len-=0.77;
    if(len>0.82)sites.push([[X-0.18*dx,Y-0.18*dy],[X+dx*len,Y+dy*len]])
  });
  for(const q of sites){
    let k=0;
    for(let t=0.38;t<=1;t+=0.04){
      const x=mix(q[0][0],q[1][0],t),y=mix(q[0][1],q[1][1],t);
      if(sdf(p,x,y)>-mn(1.5,t*1.32))break;
      k=t
    }
    if(k>0.62){const a=q[0],dx=k*(q[1][0]-a[0]),dy=k*(q[1][1]-a[1]),b=(h2(floor(a[0]*4),floor(a[1]*4),149)-0.5)*0.22;
      cleft([a,[a[0]+dx*0.5+b*dy,a[1]+dy*0.5-b*dx],[a[0]+dx,a[1]+dy]],0.054+0.019*h2(floor(a[0]*4),floor(a[1]*4),148))}
  }
  // Walk the Purkinje row in arc length. Keep soma centres and outward
  // normals in local bins so even at a turn a neuron remains whole.
  const pkN=2+Math.ceil(p.bx1/0.21),pkHead=new Int32Array(pkN*(2+Math.ceil(p.by1/0.21))),pk=[0];
  surface(0.303,0.067,(X,Y,j)=>{
    if(h2(j,5,153)>0.88)return;
    const dx=sdf(p,X+0.032,Y)-sdf(p,X-0.032,Y),dy=sdf(p,X,Y+0.032)-sdf(p,X,Y-0.032),l=hyp(dx,dy);
    if(l<0.038)return;
    const k=floor(X/0.21)+pkN*floor(Y/0.21);
    pk.push(X*1000,Y*1000,dx/l,dy/l,pkHead[k]);pkHead[k]=pk.length-5
  });
  return {pia:p,pkN,pkHead,pk:new Float32Array(pk)}
}
function cblUm(x,y,o){return -1000*sdf(o.pia,abs(x)/1000,y/1000)}
function granN(x,y,dx,dy,i,j,px,o,inside,near){ // one granule cell: present if its own centre lies in the granular layer and clear of a glomerulus
  if(h2(i,j,153)>=0.93*natFew)return 0;
  // A glomerulus near a boundary may be the one closest to the nucleus
  // but not the one closest to this pixel. Retain or drop the entire cell.
  if(near&&voro(x-dx,y-dy,34,0.9,150)<9.3&&h2(vI,vJ,151)<0.6)return 0;
  if(!inside){const us=cblUm(x-dx,y-dy,o);if(us<317.5+5*h2(i,j,156)||us>610+14*(h2(i,j,155)-0.5))return 0}
  const rr=2.6*(0.85+0.3*h2(i,j,154)),h=nucl(dx,dy,rr,rr*0.88,1,0,px,2.25,0.1);
  if(cellEdge&&(h>0||cellTry)&&x===gX&&!cellAsk(i,j,152,dx,dy,rr,rr*0.88,1,0))return 0;
  cxCov=mx(cxCov,nM);return h
}
function isletEdge(dx,dy,r){
  const f=3.6/(hyp(dx,dy)||1);
  return r*(0.889-0.108*speck(dx*f+7,dy*f-19))
}
// Distance to the middle of a winding capillary. Use the local slope of
// the noise so a shallow spot cannot turn the lumen into a large lake.
let islCos=0,islSin=0;
function isletVessel(x,y){
  const i=floor(x/38),j=floor(y/38),u=x/38-i,v=y/38-j,s=u*u*(3-2*u),t=v*v*(3-2*v),
    a=h2(i,j,186),b=h2(i+1,j,186)-a,c=h2(i,j+1,186)-a,d=h2(i+1,j+1,186)-a-b-c,
    dx=(b+d*t)*6*u*(1-u),dy=(c+d*s)*6*v*(1-v),m=hyp(dx,dy)||1e-6;
  islCos=-dy/m;islSin=dx/m;
  return abs(a+b*s+c*t+d*s*t-0.5)*38/(0.11+0.85*m)
}
function islet(x,y,px,Ix,Iy,Ri){
  // A pale cord with round nuclei, alternating with narrow vascular
  // spaces. Ordinary H&E alone does not identify the hormone produced.
  gLab='Islet of Langerhans';
  const w=det(px,0.8,5),k=detL(px,7,32);
  if(k<=0){
    const u=detL(px,32,180);
    oH+=mix(PNH,0.158,u);oE+=mix(PNE,0.313,u);oY+=0.017*u;
    if(stainMode==='chga')oMarker=0.24*u;
    return
  }
  const z=isletVessel(x,y),cap=aa(4.1-z,mn(4,px));
  if(cap>0.5)gLab='Islet capillary';
  let H=0,E=0.4,mask=0;
  if(w){
    voro2(x,y,9.7,0.69,188);
    const b=vF2-vF;
    E+=w*(0.14*(h2(vI,vJ,194)-0.5)+0.085*speck(x/3,y/3)-0.064*line(b,0.65,px));
    H=islN(x,y,vDx,vDy,vI,vJ,px,Ix,Iy,Ri,w);
    if(H)mask=nM;
    if(vF2<5){
      const n=islN(x,y,wDx,wDy,wI,wJ,px,Ix,Iy,Ri,w);
      if(n)mask=mx(mask,nM);
      H=mx(H,n)
    }
  }
  if(stainMode==='chga'){
    // Endocrine cells vary in granule content. Spare their nuclei and
    // the intervening capillaries, including the endothelial lining.
    const q=w?h2(vI,vJ,197):0,
      m=w?chromogranin(x,y,px,mask,0.14+0.68*q*q):0;
    oMarker=mix(0.24,aa(z-5.3,px+0.9)*mix(0.31,m,w),k)
  }
  oH+=mix(0.158,0.046-0.021*cap+0.152*(1-cap)*(1-w)*(1-w)+H*w,k);
  oE+=mix(0.313,mix(E,0.1,cap),k);oY+=0.017*(1-w)
}
function islN(x,y,dx,dy,i,j,px,Ix,Iy,Ri,w){
  if(dx*dx+dy*dy>25||hyp(Ix-dx,Iy-dy)>isletEdge(Ix-dx,Iy-dy,Ri)-4)return 0;
  const z=isletVessel(x-dx,y-dy),a=h2(i,j,189);
  if(z<1.2){
    if(a<0.84)oR+=1.4*w*redCut(dx*islCos+dy*islSin,dy*islCos-dx*islSin,px,3.31,hi(i,j,191),0.88);
    return 0
  }
  if(z<6.9){
    if(z<3.2||z>5.3||a>0.65)return 0;
    const h=nucl(dx,dy,4.1,1.14,islCos,islSin,px,1.85,0.23);
    if(nM*w>0.5)gLab='Islet capillary endothelium';
    return h
  }
  if(a>=0.875)return 0;
  const r=2.93*(0.86+0.28*h2(i,j,190)),h=nucl(dx,dy,r,0.93*r,1,0,px,1.56,0.55);
  if(nM*w>0.5)gLab='Islet cell';
  return h
}
// A valve's centre line, extended through its round ends so the fibres do not
// turn back on themselves there. The same spline and sampling as strokeP.
function valveAxis(pts){
  const p=crSpline(pts,false,1.2),n=p.length;
  p.push(2*p[n-2]-p[n-4],2*p[n-1]-p[n-3]);
  p.unshift(2*p[0]-p[2],2*p[1]-p[3]);
  return mkCurve(p,0.9,0.15)}
function valveLeaflet(x,y,px,d,o){
  if(o.ext&&pathOn('lupus')&&px<390&&lupusValve(x,y,px,d*1000,o))return;
  if(d>=0)return false;
  // A flattened endothelium covers both surfaces and turns over the free edge.
  if(valveSurface(o,x,y,px,d))return;
  curveAt(o.axis,x/1000,y/1000);
  // From the collagen-rich fibrosa through looser ground substance to the
  // elastic inflow face. On the AV valves a thin ventricular layer also
  // covers the opposite face. The joins wander but share one fibre field.
  const s=1000*cvS,g=o.inflow*1000*cvN,t=g/mx(60,abs(g)-d*1000);
  const z=t+0.15*(vnoise(s/330,g/120,631)-0.5),a=sstep(-0.16,0.08,z),b=sstep(0.34,0.60,z),
    v=o.av?sstep(-0.76,-0.93,z):0,loose=a-b;
  // Draw the layers together at the attachments and at the free margins.
  // Keep their different tones when zoomed out. Fading them all to the
  // same collagen tint left a jump in brightness across a whole leaflet.
  const c=o.axis.cum,w=sstep(-0.08,0.62,mn(cvS-c[1],c[c.length-2]-cvS));
  gLab=w<0.5||px>128?'Valve leaflet':v>0.5?'Ventricularis':a<0.5?'Fibrosa':b<0.5?'Spongiosa':o.av?'Atrialis':'Ventricularis';
  fibroL(s,g,px,mix(0.8,1.01-0.57*loose-0.30*(b+v),w));
  oH+=0.046*loose*w;
}
