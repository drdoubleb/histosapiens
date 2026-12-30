// Sebaceous glands. The small dark cells at the edge of a lobule give rise
// to large polyhedral sebocytes. Their extracted lipid leaves many clear
// spaces. Towards the duct the nuclei become pyknotic and disappear, then
// the outlines break up. The secretion contains remnants of the whole cell.
function sebOil(x,y,px){
  oE+=0.115+det(px,1,6)*0.19*(vnoise(x/4,y/4,239)-0.5);
}
function sebWall(u,v,px,r,t){
  const rows=t>9?2:1,h=t/rows,d=abs(v)-r,i=floor(d/h),a=u/7.4+i*0.46,k=floor(a);
  const p=d-h*(i+0.5),q=(a-k-0.5)*7.4+1.1*(h2(i,k,242)-0.5);let m=nucl(p,q,2.1,2.87,1,0,px,1.85,0.24);
  if(m>0&&lbQ&&px<5&&!sebWallRuns(u-q,v-(v<0?-p:p)))m=0;   // (no nucleus is cut where the wall ends at the neck of its gland)
  oE+=0.48;oH+=0.1+mix(0.31,m,det(px,1,5));
}
// u,v are relative to the centre of this lobule. din is the depth below
// its basal row and outlet the distance to the path of secretion, in um.
// Between two lobes of a cluster the rim follows their seam: along is then the place along it (um), and NaN where the rim follows the ellipse. Where
// several borders meet, key names the one whose row this is (sebSpot; -1 elsewhere), and each nucleus asks sebWhole whether it stands.
let sbAsk=false;   // (the nuclei of sebocytes beside the rim ask too, and do not fade into it)
function sebAcinus(x,y,px,u,v,ru,rv,din,outlet,label,ridge=false,along=NaN,key=-1,side=0){
  // The dark peripheral layer occupies more of a small vellus lobule.
  const fine=det(px,7,24),scale=c01((rv-48)/56),small=sstep(46,19,rv);
  const farE=SGE-0.016*scale+0.064*small,farH=SGH-0.034*scale+0.15*small;
  if(!fine){oE+=farE;oH+=farH;return}
  let E,H;
  if(din<8){
    // Count nuclei along the ellipse. A correction to the angle keeps
    // the spacing close at the ends of a long acinus.
    const tx=u/(ru*ru),ty=v/(rv*rv),shift=(din-4)/(hyp(tx,ty)||1),
      a=atan2((v+ty*shift)/rv,(u+tx*shift)/ru),n=Math.round(PI*(ru+rv-8)/6.9),
      s=along===along?along/6.9:ridge?u/6.9:(0.5+(a+0.5*(rv-ru)/(ru+rv)*sin(2*a))/TAU)*n,k=floor(s),
      du=(s-k-0.5)*6.9+1.2*(h2(k,n,236)-0.5),dr=din-4+1.6*(h2(k,n,237)-0.5);
    let m=nucl(du,dr,2.84,2.28,1,0,px,2.14,0.18);
    if(key>=0&&m>0&&px<5&&!sebWhole(key,k+0.5-0.174*(h2(k,n,236)-0.5),4-1.6*(h2(k,n,237)-0.5),n,ru,rv,side))m=0;
    E=0.45;H=0.17+mix(0.37,m,det(px,1,5));
    if(label&&px<=2)gLab='Germinative cell';
  }else{
    // One lattice per field. The nearest two sites give a cell border.
    // Leave room for the whole nucleus even at the germinative rim.
    if(px<5)voro3(x,y,21,0.66,237);
    const dz=px<5?h2(vI,vJ,240):0.5,full=sstep(8,34,din+8*(dz-0.5)),
      end=sstep(20,4,outlet+14*(dz-0.5))*sstep(8,17,din),
      rim=px<5?line((vF2-vF)*0.5,0.5,px):0,w=det(px,0.65,3.5);
    let R=2.6+0.65*dz;if(sbAsk&&vF<4)R=mn(R,cellInr(vI,vJ,21,0.66,237)-0.2);   // (within its own cell)
    const r=mn(R,(2.6+0.65*dz)*(1-0.65*end));   // (it shrinks towards the outlet, and asks at its full size)
    const h=px<5?nucl(vDx,vDy,r,r*0.9,1,0,px,1.7+end,0.33*(1-end)):0;
    let near=sstep(8,12,din);
    if(sbAsk)near=(h>0||cellTry)&&(din<18||cellTry)&&!cellAsk(vI,vJ,237,vDx,vDy,1.07*R,0.97*R,1,0)?0:1;
    H=0.02+0.047*(1-full)+(1-end)*mix(0.047,h*near,det(px,1,5));
    E=mix(0.31,0.155,full)+mix(0.017,0.33*rim,det(px,0.5,5));
    if(w){
      // Many small lipid droplets, with a narrow eosinophilic mesh
      // between them. The mesh fades as sebocytes disintegrate.
      voro(x,y,3.65,0.79,238);
      const vac=aa(1.18+0.88*h2(vI,vJ,239)-vF,px);
      E+=w*(0.25+0.11*full)*(0.59-vac);
    }
    E=mix(E,0.105,end*0.88);
    if(label&&px<=2){if(end>0.69)gLab='Sebum';else if(din>11)gLab='Sebocyte'}
  }
  oE+=mix(farE,E,fine);oH+=mix(farH,H,fine);
}
// a is distance down the follicle from the end of the canal. The major
// axes of large facial lobules fit the length of the tiny hair and their
// minor axes fit the available width, so neither edge is cut off.
function sebFollicle(x,y,px,a,r,ro,ri,len,G,fd,scalp){
  // The outermost radius starts 25 um from the sheath. The caller
  // admits points to 215 um, leaving 190 um for this pair of lobules.
  const A=mn(G,(len-20)/348),B=mn(G,190/(170-25*(fuA-0.5))),u=a-20,v=r-ro-25;
  if(u>346*A||u<-85||v>185*B)return false;
  const u1=u-(175+50*(fuA-0.5))*A,v1=v-56*B,l1=(165-40*(fuA-0.5))*A,w1=(54+10*(fuB-0.5))*B,
    u2=u-(95+70*(fuB-0.5))*A,v2=v-(120-25*(fuA-0.5))*B,l2=(105+30*(fuA-0.5))*A,w2=50*B,
    u3=u-10*A,v3=v-65*B,l3=48*A,w3=52*B,
    d1=ellIn(u1,v1,l1,w1),d2=fuB>=0.2?ellIn(u2,v2,l2,w2):-1,d3=ellIn(u3,v3,l3,w3),
    deep=mx(d1,mx(d2,d3)),e0=oE,h0=oH;
  let mouth=1e3,duct=false;
  if(u<40*A){
    // Straight to the edge of the follicular canal. The lumen extends
    // into the common neck. Its lining ends where the lobule takes over.
    const ax=54+10*A,ay=ro+25+65*B-ri,h=hyp(ax,ay),
      z=((u+54)*ax+(r-ri)*ay)/h,q=((u+54)*ay-(r-ri)*ax)/h,
      width=mn(12,5+7*G),wall=mn(13,6+7*G);
    mouth=hyp(q,mx(0,z-h+width));
    if(abs(q)<width+wall&&z<h&&z>-20&&(mouth<width||deep<6)){
      duct=true;gLab='Sebaceous duct';
      if(mouth<width)sebOil(x,y,px);else sebWall(z,q,px,width,wall)
    }
  }
  if(!duct){
    if(deep<=0)return false;
    gLab='Sebaceous gland';
    // The two longer lobules share an outlet but keep separate cell
    // rows along their apposed sides below the neck.
    const seam=abs(d1-d2)*0.5,blend=mx(0,10-abs(d3-seam)),
      cleft=fuB>=0.2?mx(d3,seam)+0.025*blend*blend:deep,
      d=mx(mn(deep,cleft),24-mouth),dist=mn(hyp(u3,v3),mx(0,mouth-7));
    if(deep===d3)sebAcinus(x,y,px,u3,v3,l3,w3,d,dist,fuK>=0);
    else if(deep===d1)sebAcinus(x,y,px,u1,v1,l1,w1,d,mn(dist,hyp(v1,mx(0,u-95*A))),fuK>=0,d<deep);
    else sebAcinus(x,y,px,u2,v2,l2,w2,d,mn(dist,hyp(v2,mx(0,u-70*A))),fuK>=0,d<deep);
  }
  // Both walls and lumina fade into the same dermal tone as the follicle.
  if(fd&&fuK>=0){oE=mix(oE,e0+hrE,fd);oH=mix(oH,h0+hrH,fd);oY+=fd*hrY}
  else if(fd){
    const hf=scalp?HFS:HFB,hg=scalp?HGS:HGB,fy=scalp?HFY:HFY*0.4;
    oE=e0+mix(oE-e0,hairDermisE+fd*(hf*(HFE-hairDermisE)+hg*(SGE-hairDermisE)),fd);
    oH=h0+mix(oH-h0,FIBH+fd*(hf*(HFH-FIBH)+hg*(SGH-FIBH)),fd);
    oY+=fd*fd*hf*fy
  }
  return true
}
