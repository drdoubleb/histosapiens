// Aplastic anemia. Fat replaces the blood-forming cells at every site of red
// marrow. The fat cells lie flat against one another, and the strands left
// between them keep what aplasia spares: sinuses, lymphocytes, plasma cells,
// mast cells, stromal cells and macrophages holding iron. Now and then a
// small island of erythroid cells or of lymphocytes remains. The trabeculae
// and the yellow marrow are the normal ones. Site seeds 33729 to 33733, and
// 33835 to 33837 for the blood.
const APL='Aplastic marrow · ',APLS=690,APLG=0.29;   // pitch of the islands, um, and the eosin of the strands
// The tones of the strands, and of the whole marrow from far off, let
// through the light of the cells they stand for (measured at 0.5 and 1 um).
function aplSet(red){
  mwExpanded(0.945-0.025*red,0.25,0.094,0.035);
  mwPF=0.986-0.032*red;mwFE=0.0478+0.0042*red;mwFH=0.0072+0.0037*red;mwFR=0.0076+0.0022*red
}
// How far inside an island a point lies, um (far below zero away from one).
// aplRed tells an island of erythroid cells from one of lymphocytes. Each
// stands clear of the edges of its own square of the lattice.
let aplRed=false;
function aplIsle(x,y){
  const i=floor(x/APLS),j=floor(y/APLS),h=hi(i,j,33729);
  if((h>>>24)>83)return -1e3;
  const q=hyp(x-APLS*(i+0.33+0.34*(h&4095)/4096),y-APLS*(j+0.33+0.34*((h>>>12)&4095)/4096));
  if(q>200)return -1e3;
  const s=h2(i,j,33730);
  aplRed=h2(i,j,33731)<0.62;
  return (58+70*s*s)*(0.7+0.6*vnoise(x/43,y/43,33732))-q
}
// The fat cells are smaller where an island fills the ground between them.
function aplFat(x,y){return 1-0.47*sstep(-46,14,aplIsle(x,y))}
// How much of an island's own tone a point has, once its cells are too small
// to draw, and how likely a pixel there is to hold fat.
function aplCore(x,y){return sstep(-15,11,aplIsle(x,y))}
function aplShare(x,y,px){return mwPF-0.52*aplCore(x,y)*det(px,60,230)}
// What the markers of its lymphocytes and plasma cells average to (measured).
function aplDAB(x,y){
  const t=stainMode==='cd3'?0.018:stainMode==='cd138'?0.0037:stainMode==='cd20'?0.0025:0;
  if(!t)return 0;
  const w=aplCore(x,y);
  return t*(w?mix(1,aplRed?0:4.7,w):1)
}
// One cell of a strand, or of an island of lymphocytes. The stain it adds to
// the ground is left in aplE and aplH, and its cover is returned. A site
// left empty by aplasia returns 0. room: um to fat, bone and sinus.
let aplE=0,aplH=0;
function aplCell(x,y,px,dx,dy,span,t,t2,room,isle,i,j,fade){
  aplE=aplH=0;
  if(isle>0?t>0.93:t>0.4&&t<0.94)return 0;
  const z=isle>0?(t2<0.9?0:0.55):h2(i,j,33733);
  if(z<0.46||z<0.8&&room<5.6){
    const r=mn(span*0.89,room-0.75);
    if(r<2.05)return 0;
    const d=r+0.62-hyp(dx,dy*1.04),c=aa(d,px)*fade;
    if(!c)return 0;
    aplE=-0.13*c;aplH=nucl(dx,dy,r,r*0.95,1,0,px,2.47,0.09)*fade+0.11*c;
    if(c>0.5&&px<2.5)gLab=APL+'lymphocyte';
    if(nodeStain)lnMark(dx,dy,i,j,px,0,0,r);
    return c
  }
  if(z<0.62){
    const e=oE,m=oMarker;gLab='';
    aplH=fade*plasmaCell(dx,dy,px,1,4.82,t2*TAU,fade,i,j);
    aplE=(oE-e)*fade;oE=e;
    if(gLab!=='Plasma cell')return 0;
    gLab=APL+'plasma cell';return 1
  }
  const a=t2*TAU,ca=cos(a),sa=sin(a),u=dx*ca+dy*sa,v=dy*ca-dx*sa;
  if(z<0.8){
    // Iron that is no longer used, or that came with transfused blood.
    const R=mn(7.1,room-0.5),d=R-hyp(u,v*1.14)+0.3*speck(x*0.6,y*0.6)*secFibre,c=aa(d,px)*fade;
    if(!c)return 0;
    const n=nucl(u-0.44*R,v,2.55,2.2,1,0,px,1.8,0.38)*fade,
      iron=c*(1-nM)*mix(0.5,sstep(-0.36,0.42,speck(x/1.62,y/1.5)+0.62*speck(y*1.3,x*1.36)),det(px,0.6,2.6));
    aplE=-0.02*c;aplH=n-0.09*c;
    oY+=1.18*iron;oK+=0.17*iron;
    if(c>0.5&&px<2.5)gLab=APL+(iron>0.5?'hemosiderin':'macrophage holding iron');
    return c
  }
  if(z<0.87&&room>5.7){
    const c=aa(5.1-hyp(dx,dy),px)*fade;
    if(!c)return 0;
    aplH=smSolitary(x,y,px,dx,dy,mn(3.3,span),c)-MGH*c;aplE=0.04*c;
    if(c>0.5&&px<2.5)gLab=APL+'mast cell';
    return c
  }
  if(room<2.7)return 0;
  const b=mn(1.55,room-1),l=mn(4.7,room+1.2),h=nucl(u,v,l,b,1,0,px,1.55,0.42)*fade;
  aplH=h;
  if(nM>0.5&&px<2.5)gLab=APL+'stromal cell';
  return nM
}
// Pancytopenia in section: red cells spaced apart, hardly a platelet, and a
// rare white cell, which is more often a lymphocyte than a neutrophil.
const aplBlood={step:6.93,red:186,pl:188,large:0,wbc:0.031,r:0.752,h:0.011,e:0.079,dab:0.001};
function aplCirculating(x,y,px,m){
  const i=floor(x/39),j=floor(y/39),k=hi(i,j,33835);
  if((k>>>24)>=256*m.wbc)return 0;
  const dx=x-(i+0.25+0.5*(k&4095)/4096)*39,dy=y-(j+0.25+0.5*((k>>>12)&4095)/4096)*39,q=dx*dx+dy*dy;
  if(q>94)return 0;
  if(!px)return q<67?1:0;
  const z=h2(i,j,33836),a=h2(i,j,33837),c=cos(a*TAU),s=sin(a*TAU),
    cover=leuko(dx*c+dy*s,dy*c-dx*s,sqrt(q),px,z<0.76?0.6+0.27*a:z<0.94?0.58*a:0.88+0.06*a);
  if(cover>=0.5)gLab='Aplastic anemia · '+gLab.toLowerCase();
  return cover
}
