// ===== hollow organs: layered walls in boundary coordinates (t along the lumen, gm depth below the mucosal surface) =====
function lamina(x,y,px,few=1){oE+=secDetail?0.3+0.166*speck(x*0.05-y*0.06,y*0.27+x*0.21)*secDetail:0.3;oH+=0.02;cellsN(x,y,px,9.6,0.42*few,2.4,1.95,0.2,132)}
// Lamina propria that turns into denser fibrous tissue. w: the share of the latter. The fibres blend, but the lymphocytes thin out, and the
// fibroblasts come in, one by one.
function laminaTo(x,y,px,w,amt,seed){
  if(w>=1){fibro(x,y,px,amt,seed);return}
  if(w<=0){lamina(x,y,px);return}
  if(px<CELL_PX)cellEdge=true;
  const e=oE,h=oH;lamina(x,y,px,1-w);const E=oE,H=oH;oE=e;oH=h;
  fibFew=w;fibro(x,y,px,amt,seed);fibFew=1;
  oE=mix(E,oE,w);oH+=H-h-0.02*w-(1-w)*FIBH*(1-det(px,2,5))
}
// Normal mucosal leukocytes share the space between the glands with stromal
// cells. Decide which profile fits at the cell's centre. A plasma cell needs
// enough room for its eccentric nucleus and perinuclear cytoplasm.
// The cytoplasmic eosin is added here. Blend the returned haematoxylin
// with the background in the caller, using the same weight w.
function plasmaCell(dx,dy,px,w,fit,a,marrowFade,i,j){
  const k=5/mn(fit,5),u=(dx*cos(a)+dy*sin(a))*k,v=(dy*cos(a)-dx*sin(a))*k,q=hyp(u/5,v/4.2);
  const c=aa((1-q)*4.2,px);
  // Outside marrow the fixed orientation is a stable seed for the profile.
  if(c&&i===undefined){i=floor(a*100000);j=0}
  const hof=c?mmHof(u,v,2.42,0.77,px,i,j):0;
  if(w>0.5&&c>0.5)gLab='Plasma cell';
  oE+=w*c*(0.07-0.18*hof);
  const n=nucl(u-1.75,v,2.65,2.55,1,0,px,1.68,0.35);
  // Marrow, lymph nodes and mucosa share these profiles. Each background
  // cell has one stable light chain and keeps it across views and stains.
  if(immuneStain&&c){
    mmMark((1-q)*4.2,c,nM,hof,px,h2(i,j,4937)<0.61,(marrowFade??w)*det(px,2.5,7.5),i,j)
  }
  // Peripheral clumps of chromatin around an otherwise paler nucleus.
  const rim=nM*sstep(1.05,2.1,hyp(u-1.75,v))*det(px,0.35,1.1);
  return 0.25*c*(1-hof)+n+(rim>0?rim*(0.18+0.62*cos(6*atan2(v,u-1.75)+a)):0)}
function mucosalCell(px,w,room,inr,gastric){
  const dx=vDx,dy=vDy,r=vF,j=vJ,i=vI,h=h2(i,j,1101),z=h2(i,j,1102),fit=mn(room,inr);
  if(fit>4.36&&h<(gastric?0.18:0.42))return plasmaCell(dx,dy,px,w,fit,z*TAU);
  if(fit>=2.55&&h<(gastric?0.47:0.72)){
    const rn=2.18+0.33*z,c=aa(mn(3.06,fit)-r,px);
    if(w>0.5&&c>0.5)gLab='Lymphocyte';
    oE-=0.065*c*w;
    const n=nucl(dx,dy,rn,rn,1,0,px,2.55,0.08);
    if(stainMode==='cd3'&&gOrg==='Duodenum'&&z<0.78)gutCD3(r,mn(fit,3.62),px,w);
    return n}
  // An occasional section through a resident intestinal eosinophil.
  // Keep both lobes and the coarse eosinophilic granules clear of glands.
  if(!gastric&&fit>4.36&&h>0.956){
    const a=z*TAU,u=dx*cos(a)+dy*sin(a),v=dy*cos(a)-dx*sin(a);
    const m=aa(mn(fit,5)-r,px),n=mx(nucl(u-1.78,v+0.42,1.54,1.91,1,0,px,2.36,0.2),
      nucl(u+1.63,v-0.53,1.41,1.76,1,0,px,2.36,0.2));
    const grain=speck(gX*1.63,gY*1.63)*det(px,0.45,1.43);
    if(w>0.5&&m>0.5)gLab='Eosinophil';
    oE+=w*m*(0.45+grain*0.38);oR+=w*m*(0.69+grain*0.83)*(1-c01(n));
    return n}
  if(fit<1.4)return 0;
  return nucl(dx,dy,1.3,mn(2.55,fit),1,0,px,1.8,0.25)
}
// Match the rounded ends of the crypts used below. Between two adjacent
// crypts either one can limit the size of a stromal cell.
function cryptRoom(t,g,tm){
  const k=floor(t/78),h=h2(k,0,133),dx=t-(k+0.5)*78-(h-0.5)*10;
  return mn(mn(g-21,tm-42-g),hyp(dx,mx(0,g-(tm-115.5-40*h)))-26.5)
}
// Off-centre sections of the capillary network lie under the villus
// epithelium, either side of a pale central lacteal. Check the same
// clearance at each stromal cell's centre so the vessels never cut it.
function villusSpace(t,g,h,k,px){
  if(h<=90)return 1e9;   // no room above a shortening ileocecal lip
  const u=abs(t),a=g/37+k;
  const shift=-1.28*sin(a),radius=4.15+0.78*sin(2.1*a);
  const gap=hyp(t-shift,mx(0,mx(g+19,56-h-g)))-radius;
  if(px<5.5&&u>6){
    const i=Math.round(g/58),j=2*k+(t<0?1:0),q=hi(i,j,1953);
    const z=i*58+((q&255)-128)*0.065,l=1+(q>>>8&255)/18;
    if(z+l<0&&z-l>51-h){
      const v=g-z,w=u-16.7-(q>>>16&255)/100-((q>>>24)/765-0.166)*v;
      const d=hyp(w,mx(0,abs(v)-l))-4.48-0.31*sin(v/4+(q&31));
      if(!px)return mn(gap,d);
      if(d<0){
        const f=det(px,1.35,5.5),r=mn(1,-d/0.95);
        if(f>0.5)gLab='Villus capillary';
        oE+=mix(0.3,0.43-0.31*r,f);
        const cell=Math.round(v/9),b=hi(cell,q,1954);
        if(abs(cell)*9<=l+0.5&&b>>>24<182)
          oR+=f*1.32*redFree(w,v-9*cell+((b&255)-128)*0.006,px,2.76,b);
        oH+=mix(0.096,0.03+(l>8?nucl((q&1?w:-w)-3.43,v,0.95,4.6,1,0,px,1.9,0.2):0),f);
        return -1}}}
  if(gap<0&&px){
    gLab='Lacteal';oE+=0.04;
    const j=Math.round(g/97),c=hi(j,k,1957),z=j*97+((c&255)-128)/6;
    if(z< -29&&z>66-h)oH+=nucl((c&256?t-shift:shift-t)-radius+1.1,g-z,0.94,4.9,1,0,px,1.8,0.28)*det(px,1.5,5)}
  return gap
}
function intestinalLamina(x,y,px,t,g,tm,colon,height,kv,edge){
  // Where the mucosa leaves the plane the glands have a second coordinate.
  // Retain the original background in those tangential profiles.
  if(obOn){lamina(x,y,px);return}
  oE+=secDetail?0.3+0.166*speck(x*0.05-y*0.06,y*0.27+x*0.21)*secDetail:0.3;
  const w=det(px,1.35,5.5);let n=0;
  if(w){
    voro(height?t+kv*1060:t,g,10.6,0.59,132);
    if(vF<5+0.5*px&&h2(vI,vJ,133)<0.73){
      const u=t-vDx,v=g-vDy;
      let fit=height?mn(mn(8-v,villusSpace(u,v,height,kv,0)),27-hyp(u,mx(0,50-height-v))):colon?cryptRoom(u,v,tm):laminaRoom(u,v,tm,kv,edge);
      if(edge)fit=mn(fit,t<edge?edge-u:u-edge);   // the cell must fit on its side of the ileocecal junction
      if(fit>1.4)n=mucosalCell(px,w,fit,cellInr(vI,vJ,10.6,0.59,132),false)}}
  oH+=0.02+mix(0.076,n,w)
}
// simple columnar epithelium: q along the surface, dl depth below it, te height, cw cell width, gob goblet fraction
// (v: where the surface is seen en face or obliquely, a second coordinate across q: the cells then stand in staggered rows of it, as bricks)
let bkC=0,bkU=0,bkV=0;
let colK=0,rgI=0,rgW=0,rgA=0,rgR=0,rgS=0;   // how the row of the next cell is laid out (see bcGap); a ring of cells: its number, how far it is to the next, the place round it, its radius and seed
function brick(q,v,cw){if(v){const r=Math.round(v/cw);q+=(r&1)*cw*0.5;const c=floor(q/cw);bkU=q-(c+0.5)*cw;bkV=v-r*cw;bkC=c+r*7919}else{const c=floor(q/cw);bkU=q-(c+0.5)*cw;bkV=0;bkC=c}}
function colEpi(q,dl,te,px,cw,gob,sA,Ecyt,v,iel){
  if(secDetail)brick(q,v,cw);
  colK=0;colCell(bkC,bkV?hyp(bkU,bkV):bkU,dl,te,px,cw,gob,sA,Ecyt,iel,dl)
}
// One cell of such a row: its number c, f um beside its axis and dl um along it from the free border. (rim: depth below the border itself, which
// runs in a curve where the cells fan out. iel below 0: a corner too tight for a nucleus or a cup of mucin.)
function colCell(c,f,dl,te,px,cw,gob,sA,Ecyt,iel,rim){
  const cat=stainMode==='beta-catenin'&&bcGut.has(gOrg),top=cat&&(gLab==='Crypt of Lieberkühn'||gLab==='Paneth cell')?0:1;
  if(!secDetail){oE+=Ecyt;oH+=0.07+0.18;if(cat){oH+=0.065-0.115*gob;oMarker=0.44-0.2*gob}return}   // the nuclear row blends into the epithelium at low power
  let E=Ecyt,H=0.07,free=0;   // (free: the share of the point that is mucin or a lymphocyte)
  const bare=iel<0,h=h2(c,sA,132),z=h2(c,sA,134),isGob=gob>0&&!bare&&h2(c,sA,131)<gob;
  // Mucin cups taper toward their bases. Adjacent cells have different fill levels and nuclear heights.
  if(isGob){
    const dep=dl/te,rel=(dep-0.32-0.09*z)/(0.25+0.104*h);
    const side=f/(cw*(0.44+0.057*z)*(1-0.22*rel*rel-0.09*rel));
    const m=aa((1-hyp(side,rel))*cw*0.46,px)*det(px,1,6);
    if(m>0){
      if(m>0.5)gLab='Goblet cell';
      const a=speck(gX*0.73,gY*0.73);
      E=mix(E,0.077+0.064*a,m);H=mix(H,0.118+0.09*a,m);free=m
    }
  }
  // A sparse population of round basal lymphocytes displaces the
  // enterocyte nucleus towards the apex. Spare the goblet and Paneth cells.
  const lymph=iel>0&&!isGob&&h2(c,sA,1103)<iel;
  const shift=lymph?10.8+1.3*h:isGob?3.2+1.2*z:4+2.3*h;
  const dn=dl-te+shift,u=f+(z-0.5)*cw*0.17+dn*(h-0.5)*0.27;
  H+=mix(0.18,bare?0:nucl(dn,u,isGob?2.8:3.65,cw*(0.266+0.076*h),1,0,px,1.87+0.27*z,0.31),det(px,1.5,5));
  if(cat){bcN=bare?0:nM;bcQ=bcP=0}
  if(stainMode==='gastrin'&&px<6&&!isGob&&!lymph&&!bare&&gLab==='Crypt of Lieberkühn'&&gOrg==='Duodenum')
    duodenalGCell(c,sA,f,dl,te,px);
  if(lymph&&px<5){
    const m=det(px,1.5,5),base=dl-te+3.36,c=aa(3.04-hyp(base,f),px);
    if(c>0.5&&m>0.5)gLab='Intraepithelial lymphocyte';
    E-=0.18*m*c;H+=m*nucl(base,f,2.48,2.43,1,0,px,2.6,0.08);free=c;
    if(stainMode==='cd3'&&gOrg==='Duodenum')gutCD3(hyp(base,f),3.14,px,m)}
  oE+=E*(0.89+0.21*z)+0.21*line(rim,1.3,px);oH+=cat?bcPale*H:H;
  if(cat){
    // A brush border and the free membrane stay pale. The cells stain more strongly toward the surface.
    const w=det(px,4,16);
    oH+=(0.125-0.115*gob)*(1-w);
    const b=bcGap(f,cw,px),flat=colK<4&&(colK||!bkV);
    bcCell(flat&&f>0?-b:b,mix(0.23+0.07*top,0.87+0.08*top,bcEdge),0.23+0.07*top,mx(free,0.7*aa(1.4-rim,px)),px,0.44-0.2*gob,w,flat?0.5:0)
  }
}
// Where a gland opens, its lining turns into the surface round a shoulder: a quarter ring about a point R um inside both. R is a little more than the
// lining is thick, so the cells stand there like the ribs of a fan, n to a turn, and no nucleus is cut or bent where the two linings meet.
const SHR=24;
let shD=0,shA=0,shF=0,shC=0;   // depth below the free border, the same along the cell's own axis, distance beside that axis; the cell, counted from the gland to the surface
function shoulder(dc,g,R,n){   // dc, g: depth below the wall of the gland and below the surface, neither more than R
  const a=R-dc,b=R-g,r=hyp(a,b),s=n/(PI/2),t=atan2(b,a)*s,i=t<n-1?floor(t):n-1,w=(t-i-0.5)/s;
  shD=R-r;shA=R-r*cos(w);shF=r*sin(w);shC=i
}
// Between two shoulders the surface holds a whole number of cells. a, b: um to the shoulder of the gland before and of the one after; L: from one to the other.
let shW=0;   // (the width of a cell there)
function levelCell(a,b,L,cw){
  const n=mx(1,Math.round(L/cw)),p=a/(a+b)*n,i=mx(0,mn(n-1,floor(p)));
  shW=L/n;shF=(p-i-0.5)*shW;shC=i
}
// Cells round a finger of the lining cut at any angle: rings about its axis, each of a whole number of cells, with a single cell at the pole. i: the ring,
// dz um from its middle, rho from the axis to its nuclei, a: the angle round the axis. A plane along the axis meets the cells near their middle.
function ringCell(i,dz,rho,a,k){
  const n=i?2*mx(2,Math.round(PI*rho/6.5)):1,p=a/TAU*n+0.44*(h2(i,k,1187)-0.5)+n+0.5,j=floor(p);
  rgI=i;rgA=a;rgR=rho;rgS=k;
  bkU=dz;bkV=i?(p-j-0.5)*TAU*rho/n:0;bkC=i*97+j%n
}
// The rings of a crypt, from the pole of its blind end up to the shoulder of its mouth, or to the middle when the other end (top) is closed too. Tells at
// what depth the ring lies.
function cryptRing(r,a,g,end,top,k){
  const low=top<0||g>(top+end)/2,L=10*PI+(top<0?end-SHR:(end-top)/2),w=L/(mx(1,Math.round(L/6.6-0.5))+0.5),
    e=low?g-end:top-g,z=e>0?20*atan2(r,e):10*PI-e,i=Math.round(z/w),c=i*w;
  ringCell(i,z-c,c<10*PI?19*sin(c/20):19,a,low?k:k+4999);rgW=w;
  return low?end+10*PI-c:top-10*PI+c
}
function shoulderRing(rl,a,k,px,gob,sA,Ecyt){   // the shoulder of a round mouth
  ringCell(1+shC,shF,rl+SHR-(shC===1?13:10.5)*cos((shC+0.5)*PI/6),a,k);
  colK=5;colCell(bkC+331*k,hyp(bkU,bkV),shA,shC===1?SHR-8.5:SHR-5.5,px,5.8,gob,sA,Ecyt,0,shD)
}
// Its cell in the bowel: three to a turn, the middle nucleus a little higher than its neighbours.
function shoulderCell(c,px,gob,sA,Ecyt){colK=1;colCell(3*c+shC,shF,shA,shC===1?SHR-8.5:SHR-5.5,px,5.8,gob,sA,Ecyt,0,shD)}
// Where a tube leaves the plane of section (obOn: see obSet) its glands stand in staggered rows round the wall as well as along it, v (um) being
// how far round the wall a point lies from where the plane meets it on this side (obV2, obDU: the same for the other side, near where the two meet
// beyond the end of the lumen). A plane cutting the wall obliquely passes through one row after another: each gland is cut lengthwise, or
// obliquely, or across, or misses its lumen. In the row that lies in the plane (v = 0) the glands are those of a wall cut square.
let obOn=0,obV=0,obV2=0,obDU=0,obVm=0,obT0=0;   // (obT0: place along the outline itself, um, for what lies under the glands: it runs on round the end without a break)
function obRow(P){return obVm/(Math.round(obVm/P-0.5)+0.5)}   // (rows of about P um, spaced so that the last on each side lie half a row from where the two sides meet)
const OBR=18.9;   // (radius at which the cells round a gland cut across are counted: rows of them then meet where its two halves do)
// Count the epithelial cells around the blind end of each crypt at the
// radius of its nuclear row. Both flanks then meet without stretched nuclei.
// Close the other end too on a section that misses the opening.
function cryptQ(g,dx,k,end,top,open){   // (open: the row ends at top, where the shoulder of its mouth begins)
  const s=dx>0?1:-1,r=20;
  if(open){const l=end-top+PI*r/2,q=g>=end?atan2(dx,g-end)*r:s*(end-g+PI*r/2);return 6.6*((q/l+1)*0.5*Math.round(2*l/6.6)+k*148)}
  if(g>=end)return atan2(dx,g-end)*r+k*977.3;
  if(top<0)return s*(end-g+PI*r/2)+k*977.3;
  const len=2*(end-top+PI*r);
  const q=g>=top?s*(end-g+PI*r/2):s*len/2-atan2(dx,top-g)*r;
  return 6.6*((q/len+0.5)*Math.round(len/6.6)+k*148)
}
function mucColon(t,gm,px,x,y,tm,edge){
  if(secDetail)t+=(edge?sstep(0,45,abs(t-edge)):1)*secDetail*(2.9*speck(t/54,gm/42)+0.83*speck(t/11,gm/8));
  const P=78,rl=5.5;let k=floor(t/P),hk=h2(k,0,133),dx=t-(k+0.5)*P-(hk-0.5)*10,dv=0;
  if(obOn){dv=1e4;let best=1e9;const Pr=obRow(P*0.866);
    for(let sd=0;sd<2;sd++){if(sd&&obVm-obV>40)break;const vv=sd?obV2:obV,tt=sd?t+obDU:t,j0=Math.round(vv/Pr);
      for(let j=j0-1;j<=j0+1;j++){const dj=vv-j*Pr;if(j<0||j*Pr>obVm||abs(dj)>40)continue;
        const tj=tt-(j&1)*P*0.5,kj=floor(tj/P),hj=h2(kj,j+sd*977,133),dxj=tj-(kj+0.5)*P-(hj-0.5)*10,Dj=tm-110-40*hj,cj=gm<-6?-6:gm>Dj-rl?Dj-rl:gm,dd=hyp(hyp(dxj,dj),gm-cj);
        if(dd<best){best=dd;k=kj+j*7919+sd*3571;hk=hj;dx=dxj;dv=dj}}}}
  const Dc=tm-110-40*hk;
  if(gm<0){gLab='Lumen';return}
  if(obOn){
    const r=hyp(dx,dv),dc=hyp(r,mx(0,gm-Dc+rl))-rl,a=atan2(dv,dx),turn=dc<SHR&&gm<SHR;
    if(turn)shoulder(dc,gm,SHR,3);
    const d=turn?shD:mn(dc,gm);
    if(d<0){gLab='Crypt lumen';oH+=0.04*sstep(0,44,gm);return}
    if(d<21){
      if(turn){gLab='Surface epithelium';shoulderRing(rl,a,k,px,0.3,8,0.55)}
      else if(dc<gm){gLab='Crypt of Lieberkühn';cryptRing(r,a,gm,Dc-rl,-1,k);colK=4;colCell(bkC,hyp(bkU,bkV),dc,21,px,6.6,0.55,k,0.55,0.018,dc)}
      else{gLab='Surface epithelium';brick(t,obV,6.6);
        colK=0;colCell(bkC,hyp(bkU,bkV),gm,21,px,6.6,0.22,7,0.55,hyp(dx-bkU,dv-bkV)<rl+SHR+2.6?-1:0.033,gm)}
      return}
    if(px<CELL_PX&&d<30)cellEdge=true
  }else{
    const dc=hyp(dx,mx(0,gm-Dc+rl))-rl;
    if(dc<SHR&&gm<SHR){
      shoulder(dc,gm,SHR,3);
      if(shD<0){gLab='Crypt lumen';oH+=0.04*sstep(0,44,gm);return}
      if(shD<21){gLab='Surface epithelium';shoulderCell(k*2+(dx>0?1:0),px,0.3,8,0.55);return}
    }else if(dc<21){
      if(dc<0){gLab='Crypt lumen';oH+=0.04*sstep(0,44,gm);return}
      gLab='Crypt of Lieberkühn';colEpi(cryptQ(gm,dx,k,Dc-rl,SHR,true),dc,21,px,6.6,0.55,k,0.55,0,0.018);return
    }else if(gm<21){
      // The floor between two shoulders holds a whole number of cells, and so does what is left of it beside a join with another lining.
      gLab='Surface epithelium';
      const s=dx>0?1:-1,at=(k+0.5)*P+(hk-0.5)*10,to=at+s*P+(h2(k+s,0,133)-hk)*10,cut=edge&&(edge-at)*(edge-to)<0,
        L=(cut?abs(edge-at):abs(to-at)-rl-SHR)-rl-SHR,e=abs(dx)-rl-SHR,back=s<0&&!cut;
      levelCell(back?L-e:e,back?e:L-e,L,6.4);
      colK=2;colCell(((s>0?k:k-1)*2+(cut&&s<0?1:0))*8+shC,shF,gm,21,px,mn(shW,6.8),0.22,7,0.55,L<4.4?-1:0.033,gm);return}
  }
  if(gm>tm-42){gLab='Muscularis mucosae';smusCoat(obOn?obT0:t,gm,px,gm-tm+42,tm-gm);return}
  if(gm>tm-48&&px<CELL_PX)cellEdge=true;   // (no cell of the lamina propria is cut by the muscle)
  gLab='Lamina propria';intestinalLamina(x,y,px,t,gm,tm,true,0,0,edge);
}
// The surgical anal canal starts at the sling of puborectalis. Rectal
// mucosa continues inside it. The last crypt on each wall ends before
// a short zone of stratified columnar epithelium. The distal boundary
// of this zone is the squamocolumnar junction, near the dentate line.
// These positions along each outline (µm) fall between 78 µm crypt slots.
function analDistance(t){
  return t<150000?t-(gSex?119340:117000):(gSex?196560:181350)-t
}
function analSpan(t){return t<150000?6830:5990}
// Columnar surface, cuboidal intermediate cells and a crowded basal row.
// The epithelial thickness rises gently beyond the last rectal crypt.
function analRows(t,g,px,j,duct){
  gLab=duct?'Anal duct':'Anal transitional epithelium';
  const w=det(px,1.5,5),b=j-g;
  t+=1.62*speck(t/42,g/19);
  const cat=stainMode==='beta-catenin'&&bcGut.has(gOrg);
  if(g<13){
    colEpi(t,g,13,px,7.4,0,1111,0.42);
    return}
  if(b<9){
    const k=floor(t/6.2),u=t-6.2*(k+0.5),z=h2(k,3,1111);
    oE+=0.48;oH+=0.18+mix(0.6,nucl(u,b-4.1-0.8*z,2.04+0.44*z,3.12,1,0,px,1.85+0.47*z,0.25),w);
    if(cat)bcRows(t,g,j,px,w);
    return}
  const n=j>39?3:j>33?2:1,step=(j-22)/n,r=floor((g-13)/step);
  brick(t+4.5*(r&1),0,9);
  const h=h2(bkC,r,1111),z=h2(bkC,r,1112),v=(g-13)/step-r-0.5+0.18*(h-0.5);
  oE+=0.46-0.084*w*line(4.5-abs(bkU),0.52,px);
  oH+=0.09+mix(0.37,nucl(bkU+(z-0.5)*1.36,v*step,2.56+0.61*h,mn(3.2,step*0.37),1,0,px,1.61+0.57*z,0.37),w);
  if(cat)bcRows(t,g,j,px,w)
}
// One duct is cut along its length, with neighbouring mucous tubules
// in cross section. The lining turns in at the mouth of the anal crypt.
function analGland(g,px,u){
  if(g>265){
    for(let i=0;i<3;i++){
      const dx=u-(i===0?191:i===1?65:154),dy=g-(i===0?354:i===1?454:503);
      const d=hyp(dx,dy)-(i===0?28:i===1?18:23);
      if(d>=19)continue;
      if(d<0){gLab='Anal gland lumen';oH+=0.04;return true}
      gLab='Anal gland';
      const q=(atan2(dx,dy)+PI)/TAU*7*(i===0?37:i===1?28:33);
      colEpi(q,d,19,px,7,0,i,0.22);return true}}
  const h=sstep(95,370,g),u0=u-89*h,d=hyp(u0,mx(0,g-371))-mix(30,13,h);
  const k=mx(0,1-abs(d-g)/94),b=mn(g,d)-k*k*23.5;
  if(b<0){gLab=g<=0?'Lumen':g<94?'Anal crypt':'Anal duct lumen';return true}
  const j=mix(47,28,sstep(95,317,g));
  if(b>=j)return false;
  // Count cells along the bend at the mouth, then along the duct axis.
  const dir=u<0?-1:1;
  const q=g>=94?cryptQ(g,u0,0,371,-1):d>=94?analSurface(u):
    dir*(371-94+10*PI+70*(PI/4+atan2(d-g,188-d-g)));
  analRows(q,b,px,j,d<g);return true
}
function analSurface(u){return u+(u<0?-1:1)*(371-94+45*PI-124)}
function mucAnal(t,gm,px,x,y,tm){
  const s=analDistance(t),d=s-analSpan(t);
  if(s<0){mucColon(t,gm,px,x,y,tm);return}
  if(gm<0){gLab='Lumen';return}
  if(d>=0){
    esoK*=mix(0.18,1,sstep(0,1420,d));
    mucSquam(t,gm,px,x,y,tm);return}
  if(t<150000&&abs(d+410)<255&&analGland(gm,px,d+410))return;
  const j=31+sstep(0,760,s)*(16+4*sin(t/74)*sstep(340,640,abs(d+410)));
  if(gm<j){analRows(t<150000?analSurface(d+410):t,gm,px,j,false);return}
  const mm=42*sstep(1180,0,s);
  if(gm>tm-mm){gLab='Muscularis mucosae';smusCoat(t,gm,px,gm-tm+mm,tm-gm);return}
  if(gm>tm-mm-6&&px<CELL_PX)cellEdge=true;
  gLab='Lamina propria';lamina(x,y,px)
}
let tSc=1;   // above a folded surface: how far apart two points really are, for each micrometre between them along the surface they stand on
let vilJ=1;   // how tall villi stand here, as a share of their full height: less than 1 towards a junction with another tube (jt in the tube)
// In the plane of section the lining between the middle of a villus and that of the crypt opening beside it is one row of cells. It runs from the tip
// down the side of the villus, round the hollow at its foot, over the floor and round a shoulder into the crypt. Each cell has a straight axis of its
// own, and a whole number of them fills the row. (All in um. u is the distance from the middle of the villus, g the depth below the floor.)
let vrK=0,vrAt=0,vrSide=1,vrCx=0,vrOpen=true;   // the villus and its middle; the side the point lies on; the middle of the crypt there, if there is one
let vrLo=0,vrR=0,vrU=0,vrF=0,vrZone=0;   // the middle of the round tip; radius of the hollow, where it reaches the floor, the length of the floor; what is nearest: 0 villus, 1 hollow, 2 floor
let vfC=0,vfD=0,vfX=0,vfW=0,vfHalf=0,vfTight=false;   // the cell, counted from the shoulder up; depth along its axis, distance beside it, its width, half of it at that depth; does it stand in the hollow, narrow at its free end
function villusRow(t,height,edge){
  const m=Math.round(t/186);let c=m*186+(h2(3*m,1,135)-0.5)*7;
  const k=t<c?m-1:m,h=h2(k,0,134),at=(k+0.5)*186+(h-0.5)*14,s=t<at?-1:1,n=s>0?k+1:k;
  if(n!==m)c=n*186+(h2(3*n,1,135)-0.5)*7;
  vrOpen=!edge||(n*186-edge)*(t-edge)>=0;   // (no crypt beyond the free margin of a lip: the floor runs on to the margin)
  const room=vrOpen?abs(c-at)-4.2-SHR:abs(edge-at);
  vrK=k;vrAt=at;vrSide=s;vrCx=c;vrLo=50-(0.74+0.26*h)*height*vilJ;
  vrR=mn(18,mx(4,room-50));
  const a=50+vrR,b=vrLo+vrR;vrU=b>0?sqrt(mx(0,a*a-b*b)):a;vrF=mx(0,room-vrU)
}
function villusRim(u,g){
  const X=vrU-u,Y=g+vrR;
  if(Y>=0){
    if(X<0){vrZone=2;return g}
    if(Y*vrU>=X*(vrLo+vrR)){vrZone=1;return hyp(X,Y)-vrR}}
  vrZone=0;return 50-hyp(u,mx(0,vrLo-g))
}
function villusCell(u,g){
  const b=vrLo+vrR,tip=b>0?atan2(vrU,b):PI/2,a0=PI/2-tip,r=vrR+17,
    q1=36*tip+mx(0,-b),q2=q1+tip*r,L=q2+vrF,w=vilJ<1?6.4:L/mx(1,Math.round(L/6.4)),
    q=vrZone===2?q2+u-vrU:vrZone?q1+(atan2(g+vrR,vrU-u)-a0)*r:g<vrLo?36*atan2(u,vrLo-g):18*PI+g-vrLo;
  vfC=mx(0,floor((L-q)/w));vfW=w;vfHalf=w/2;
  const c=L-(vfC+0.5)*w;   // the middle of the cell on the row, and how its axis stands there
  vfTight=c>=q1&&c<q2;
  if(c<36*tip){const i=sin(c/36),j=cos(c/36);vfD=50-u*i-(vrLo-g)*j;vfX=u*j-(vrLo-g)*i;vfHalf*=(50-vfD)/36}
  else if(c<q1){vfD=50-u;vfX=g-vrLo-c+18*PI}
  else if(c<q2){const a=a0+(c-q1)/r,i=sin(a),j=cos(a);vfD=(vrU-u)*j+(g+vrR)*i-vrR;vfX=(g+vrR)*j-(vrU-u)*i;vfHalf*=(vrR+vfD)/r}
  else{vfD=g;vfX=u-vrU-c+q2}
  return c>0.36*w   // (where the villi shorten the row ends with part of a cell at the tip)
}
// Room for a cell of the lamina propria below the villi, between the lining and the crypts.
function laminaRoom(t,g,tm,height,edge){
  let f=mn(g-8,tm-38-g);
  if(g<60){
    villusRow(t,height,edge);const c=abs(t-vrCx)-4.2;
    f=mn(f,(vrOpen&&c<SHR?g:villusRim(abs(t-vrAt),g))-23)}
  const c=Math.round(t/62);
  for(let k=c-1;k<=c+1;k++){
    const a=k%3===0?-4:76+26*h2(k,2,135);
    f=mn(f,hyp(t-k*62-(h2(k,1,135)-0.5)*7,mx(0,mx(a-g,g-tm+74.2)))-27.2)}
  return f
}
function crypt23(gm,q,dl,px,gob,k,Dc,left,v,x,y){   // a crypt of the small bowel, 23 um deep. Paneth cells are decided cell by cell. (left: q runs down this side)
  brick(q,v,6.6);
  if(gm-(left?bkU:-bkU)>Dc-48+18*(h2(bkC,k,137)-0.5)){
    gLab='Paneth cell';colEpi(q,dl,23,px,6.6,0,k,0.9,v);
    if(dl<13&&px<3)oR+=0.55*sstep(0.45,0.7,vnoise(x/1.2,y/1.2,136))*det(px,1,3);return}
  gLab='Crypt of Lieberkühn';colEpi(q,dl,23,px,6.6,0.86*gob,k,0.55+0.05*sstep(100,SHR,gm),v,0.026)
}
function mucSmall(t,gm,px,x,y,tm,height,gob,edge){
  if(obOn){mucSmallRows(t,gm,px,x,y,tm,height,gob);return}
  // Each villus keeps its own width out over a bend of the wall (tSc). Its foot follows the crypts.
  villusRow(t,height,edge);
  const k=vrK,dx=(t-vrAt)*(gm>-18?1:1+(tSc-1)*sstep(-18,-60,gm)),u=abs(dx),Dc=tm-70,rl=4.2;
  if(gm<SHR){
    const c=abs(t-vrCx)-rl,turn=vrOpen&&gm>-18&&c<SHR;
    let d;if(turn){if(gm<0)d=gm;else{shoulder(c,gm,SHR,3);d=shD}}else d=villusRim(u,gm);
    if(d<0){
      gLab=gm>0?'Crypt lumen':'Lumen';
      if(px<9&&gm< -25&&gOrg==='Duodenum'&&!gPl&&pathOn('giardia'))giardiaVillus(k,dx,gm-vrLo,-d,vrLo,px);
      return}
    if(d<23){
      gLab=gm<0?'Villus epithelium':'Surface epithelium';
      if(turn)shoulderCell(2*k+(vrSide>0?1:0),px,0.86*gob,49,0.6);
      else{const whole=!secDetail||villusCell(u,gm);colK=3;colCell(vfC+(vrSide>0?1024:0),vfX,vfD,23,px,mn(vfW,6.8),secDetail&&vfTight&&vfC&1?0:gob,k+50,0.6,whole?0.082:-1,d)}
      if(d<1.7)oE+=0.3*det(px,0.5,2.5);return}
    if(gm<8){
      const h=50-vrLo;gLab='Villus core';
      if(h>90&&(px<5.5||u<7)&&villusSpace(dx,gm,h,k,px)<0)return;
      intestinalLamina(x,y,px,dx,gm,tm,false,h,k);return}
  }else{
    // Three crypts to each villus. The one under the gap between two villi opens into it. The two that lie under the villus itself are cut as closed
    // profiles in the lamina propria, as most crypts are in a real section, so no crypt runs up into the base of a villus.
    let dl=1e9,kc=0,dc=0,tc=0;const m=Math.round(t/62);
    for(let a=m-1;a<=m+1;a++){ // nearest crypt, looking one slot either side so a crypt is never clipped at the edge of its slot
      const open=a%3===0;if(gm<48&&!open||edge&&(a*62-edge)*(t-edge)<0)continue;
      const top=open?-4:76+26*h2(a,2,135),cy=gm<top?top:gm>Dc-rl?Dc-rl:gm,e=t-a*62-(h2(a,1,135)-0.5)*7,dd=hyp(e,gm-cy)-rl;
      if(dd<dl){dl=dd;kc=a;dc=e;tc=top}}
    if(dl<0){gLab='Crypt lumen';return}
    if(dl<23){crypt23(gm,tc<0?cryptQ(gm,dc,kc,Dc-rl,SHR,true):cryptQ(gm,dc,kc,Dc-rl,tc),dl,px,gob,kc,Dc,dc<0,0,x,y);return}
  }
  if(gm>tm-38){gLab='Muscularis mucosae';smusCoat(t,gm,px,gm-tm+38,tm-gm);return}
  if(gm>tm-44&&px<CELL_PX)cellEdge=true;
  gLab='Lamina propria';intestinalLamina(x,y,px,t,gm,tm,false,0,height,edge)
}
// The same lining where the tube leaves the plane of section (see mucColon): villi and crypts stand in staggered rows round the wall too. Each villus
// is a leaf, broader round the wall than along it.
function mucSmallRows(t,gm,px,x,y,tm,height,gob){
  const Pv=186,wv=50;let kv=0,hv=0,dxv=0,dvv=0;
  {let best=-1e9;const Pr=obRow(220),kL=0.46;
    for(let sd=0;sd<2;sd++){if(sd&&obVm-obV>140)break;const vv=sd?obV2:obV,tt=sd?t+obDU:t,j0=Math.round(vv/Pr);
      for(let j=j0-1;j<=j0+1;j++){const dj=(vv-j*Pr)*kL;if(j<0||j*Pr>obVm||abs(dj)>60)continue;
        const tj=tt-(j&1)*Pv*0.5,kj=floor(tj/Pv),hj=h2(kj,j+sd*977,134),dxj=(tj-(kj+0.5)*Pv-(hj-0.5)*14)*tSc,H=(0.74+0.26*hj)*height*vilJ,lo=wv-H,hi=lo>12?lo:12,cj=gm>hi?hi:gm<lo?lo:gm,dd=wv-hyp(hyp(dxj,dj),gm-cj);
        if(dd>best){best=dd;kv=kj+j*7919+sd*3571;hv=hj;dxv=dxj;dvv=dj}}}}
  // A villus is a rod with a rounded end and a hollow round its foot. Towards a junction it is shorter (vilJ), and it is the rod that shortens: the end
  // stays round. Shorter than its own half-width, it is the top of that round end, a low mound.
  const Hv=(0.74+0.26*hv)*height*vilJ,lo=wv-Hv,rv=hyp(dxv,dvv),Pc=Pv/3,Dc=tm-70,rl=4.2;
  vrLo=lo;vrR=8;vrU=lo>-8?sqrt(mx(0,3364-(lo+8)*(lo+8))):58;
  const di=villusRim(rv,gm),zone=vrZone;
  let dcap=1e9,kc=0,dxc=0,dvc=0,tc=0;
  if(gm>-18){const Pr=obRow(Pc*0.866);
   for(let sd=0;sd<2;sd++){if(sd&&obVm-obV>40)break;const vv=sd?obV2:obV,tt=sd?t+obDU:t,j0=Math.round(vv/Pr);
    for(let j=j0-1;j<=j0+1;j++){const dj=vv-j*Pr;if(j<0||j*Pr>obVm||abs(dj)>40)continue;
      const tj=tt-(j&1)*Pc*0.5,kc0=Math.round(tj/Pc),jj=j*7919+sd*3571;
      for(let a=-1;a<=1;a++){const k=kc0+a,open=jj?h2(k,jj,139)<0.33:((k%3)+3)%3===0,
          top=open?-1e3:76+26*h2(k+jj,2,135),cy=gm<top?top:gm>Dc-rl?Dc-rl:gm,dx=tj-k*Pc-(h2(k+jj,1,135)-0.5)*7,dd=hyp(hyp(dx,dj),gm-cy)-rl;if(dd<dcap){dcap=dd;kc=k+jj;dxc=dx;dvc=dj;tc=top}}}}}
  const turn=tc<0&&dcap<SHR&&di<SHR&&di>0;
  if(turn)shoulder(dcap,di,SHR,3);
  const d=turn?shD:di<0?di:mn(di,dcap);
  if(d<0){
    gLab=gm>0&&dcap<(turn?SHR:0)?'Crypt lumen':'Lumen';
    if(px<9&&gm< -25&&gOrg==='Duodenum'&&!gPl&&pathOn('giardia'))giardiaVillus(kv,dxv,gm-lo,-di,lo,px);
    return
  }
  if(d<23){
    const a=atan2(dvc,dxc);
    if(!turn&&dcap<di){
      const c=cryptRing(hyp(dxc,dvc),a,gm,Dc-rl,tc,kc),f=hyp(bkU,bkV);
      colK=4;
      if(c>Dc-48+18*(h2(bkC,kc,137)-0.5)){
        gLab='Paneth cell';colCell(bkC,f,d,23,px,6.6,0,kc,0.9,0,d);
        if(d<13&&px<3)oR+=0.55*sstep(0.45,0.7,vnoise(x/1.2,y/1.2,136))*det(px,1,3);return}
      gLab='Crypt of Lieberkühn';colCell(bkC,f,d,23,px,6.6,0.86*gob,kc,0.55+0.05*sstep(100,SHR,gm),0.026,d);return}
    gLab=gm<0?'Villus epithelium':'Surface epithelium';
    if(turn)shoulderRing(rl,a,kc,px,0.86*gob,49,0.6);
    else if(zone===2){brick(t,obV,6.4);
      colK=0;colCell(bkC,hyp(bkU,bkV),d,23,px,6.4,gob,49,0.6,hyp(dxv-bkU,dvv-0.46*bkV)<vrU+2.6||tc<0&&hyp(dxc-bkU,dvc-bkV)<rl+SHR+2.6?-1:0.082,d)}
    else{
      // Rings from the tip of the villus to the edge of the hollow at its foot.
      const tip=lo>-8?atan2(vrU,lo+8):PI/2,q1=36*tip+mx(0,-8-lo),L=q1+tip*25,w=L/(mx(1,Math.round(L/6.4-0.5))+0.5),
        z=zone?q1+(atan2(gm+8,vrU-rv)-PI/2+tip)*25:gm<lo?36*atan2(rv,lo-gm):18*PI+gm-lo,i=Math.round(z/w),c=i*w;
      ringCell(i,z-c,c<36*tip?33*sin(c/36):c<q1?33:vrU-25*cos((c-q1)/25+PI/2-tip),atan2(dvv,dxv),kv);
      rgW=w;colK=6;colCell(bkC,hyp(bkU,bkV),d,23,px,6.4,gob,kv+50,0.6,0.082,d)}
    if(d<1.7)oE+=0.3*det(px,0.5,2.5);return}
  if(px<CELL_PX&&(d<32||gm>tm-44))cellEdge=true;
  if(gm<8){
    gLab='Villus core';
    if(rv<9&&Hv>wv+37){const c=hyp(rv,mx(0,mx(gm+33.2,lo+3.2-gm)));if(c<3.2){gLab='Lacteal';oE+=0.04;return}if(c<9&&px<CELL_PX)cellEdge=true}
    intestinalLamina(x,y,px,dxv,gm,tm,false,Hv,kv);return}
  if(gm>tm-38){gLab='Muscularis mucosae';smusCoat(obT0,gm,px,gm-tm+38,tm-gm);return}
  gLab='Lamina propria';intestinalLamina(x,y,px,t,gm,tm,false)
}
// Distance along the folded lining (µm). The cardia (-1) is a short cuff at
// either lip of the oesophagus. In the coronal section the antrum (+1) comes
// into view on both curvatures. The sagittal cut misses the pylorus.
function gastricZone(t){
  if(gPl===1)return t<600000?-sstep(593000,586000,t):-sstep(761000,767000,t);
  if(t>325000)return -sstep(330000,336000,t)*sstep(410000,405000,t);
  return sstep(141000,165000,t)*sstep(262000,242000,t);
}
// Signed depth in µm from the squamocolumnar junction on this section.
function cardiaDepth(x,y){
  return gPl?y-576000:3000+0.592*(x-47500)+0.806*(y-576000)
}
function mucStomach(t,gm,px,x,y,tm,zone,md){
  if(gm<0){
    // Organisms lie in the mucus above the surface.
    if(!(activeDisease&&gm> -34&&!gPl&&pathOn('hpylori')&&hpMucosa(x,y,px,t+hpBend(t,gm),gm,tm)))gLab='Lumen';
    return}
  if(gm>tm-45){gLab='Muscularis mucosae';smusCoat(t,gm,px,gm-tm+45,tm-gm);return}
  if(gm>tm-51&&px<CELL_PX)cellEdge=true;
  // Deflect neighbouring glands together, so that even the coiled portions
  // leave room for one another. In the transition, change one pit at a time.
  if(abs(zone)<1&&gm>142)t+=(1-abs(zone))*sstep(142,280,gm)*(7*sin(gm/53+t/97)+13*(vnoise(t/87,gm/65,144)-0.5));
  // Start between two complete glands on either face of each junction.
  // The pitch is 92 µm. Count from the nearest whole multiple along
  // each lip, then ease back to the actual folded surface coordinate.
  let wind=abs(zone);
  if(zone<0){
    const a=cardiaDepth(x,y);
    if(a<1300){
      const u=gPl?(x< -24500?770500-a:583004+a):t<370000?340032-a:401856+a;
      t=mix(u,t,sstep(0,1300,a));wind*=sstep(0,135,a)}}
  else if(md<400){t=mix(y<668000?213992+0.81*md:203780-1.45*md,t,sstep(0,400,md));wind*=sstep(0,172,md)}
  if(wind)t+=wind*(5*sin(gm/52+t/112)+sstep(200,580,gm)*(9*sin(gm/23+3*vnoise(t/160,gm/145,142))+15*(vnoise(t/95,gm/52,143)-0.5)));
  if(activeDisease&&zone>0&&!gPl&&pathOn('hpylori')&&hpMucosa(x,y,px,t,gm,tm))return;
  const P=92,k=floor(t/P),hk=h2(k,0,137),u=t-(k+0.5)*P,z=zone?gastricZone((k+0.5)*P):0;
  if(z&&abs(z)>h2(k,0,148)){mucousGlands(u,gm,px,tm,k,hk,z,false);return}
  fundicGlands(u,gm,px,tm,k,hk,false);
}
// A pit narrows into two long oxyntic glands. Lay cells down one side, round
// the blind base and up the other. The lumen and the septum bound the cells
// from the outset. In a grazing cut the lumen can disappear for a stretch.
function fundicGlands(u,g,px,tm,k,h,probe){
  const D=205+45*h,a=sstep(D-35,D+37,g),off=(h-0.5)*12,dx=u-off*(1-a),
    i=2*k+(dx>0?1:0),b=h2(i,0,152),end=tm-75-39*b,
    lip=36-(dx>0?off:-off),v=mx(0,g-end),du=(a>0&&a<1?hyp(dx,2.4):abs(dx))-22.6*a;
  const r=g<lip?lip+10-hyp(46-abs(u),lip-g):v?hyp(du,v):abs(du);
  const t=92*k+u,j=vnoise(t/28,g/23,154),outer=mix(34,17.9+4.3*j,a);
  if(probe)return r-outer;
  if(r>=outer){
    gLab='Lamina propria';oE+=0.32;oH+=0.025;
    const w=det(px,1.5,5);
    let n=0;
    if(w){voro(t,g,9,0.68,132);
      const U=u-vDx,G=g-vDy;
      if(vF<5+0.5*px&&h2(vI,vJ,133)<0.54&&G<tm-46.5&&abs(U)<44.4){
        const room=mn(mn(46-abs(U),tm-45-G),fundicGlands(U,G,px,tm,k,h,true));
        if(room>1.6)n=mucosalCell(px,w,room,cellInr(vI,vJ,9,0.68,132),true)}}
    oH+=mix(0.035,n,w);return}
  const lumen=mix(10,2.25*sstep(0.31,0.86,vnoise(t/46,g/67,146)),a);
  if(r<lumen){gLab=g<D?'Gastric pit':'Gland lumen';return}
  if(g<D){
    gLab='Surface mucous cells';
    const basal=outer-r,far=0.34*sstep(12,16,24-basal);
    oE+=mix(0.12,0.5,sstep(13,9,basal));
    if(px>=5){oH+=0.04+far;return}
    const R=lip-19.5,L=R*PI/2+D-lip,s=g<lip?R*atan2(46-abs(u),lip-g):R*PI/2+g-lip,
      q=s*Math.round(L/7)/L,f=(q-floor(q)-0.5)*7;
    oH+=0.04+mix(far,nucl(basal-4.5,f,3,2.3,1,0,px,2,0.3),det(px,1.5,5));return}
  // Measure the arc along the nuclear row. Choose the type and whether a
  // nucleus fits at the cell centre. The inner rows start below the fork.
  const arc=v?13*atan2(v,du):du>=0?g-end:13*PI+end-g,
    pitch=12+3.2*h2(i,0,155),q=arc/pitch+0.18*sin(arc/19+i)+b+0.24*(j-0.5),
    cell=floor(q),f=(q-cell-0.5)*pitch,z=h2(i,cell,156),s=(cell+0.5-b)*pitch,
    depth=end+mn(0,mn(s,13*PI-s))-D,fr=depth/(end-D),
    whole=depth>(s<0?8:34),w=det(px,1.5,5),
    par=whole&&h2(i,cell,139)<0.57*sstep(0,0.15,fr)*sstep(1,0.52,fr)+0.07;
  if(par){
    gLab='Parietal cell';
    const dr=r-10.5-3*(z-0.5),m=sstep(9.2,6.2,hyp(dr*0.85,f*1.12));
    oE+=0.55+(0.48+0.17*z)*m;oH+=0.03+mix(0.086,w?nucl(dr,f,3.1,2.9,1,0,px,1.7,0.6):0,w)}
  else{
    const neck=fr<0.16+0.15*z,cap=sstep(11,5,r+1.8*(z-0.5));
    gLab=neck?'Mucous neck cell':'Chief cell';
    oE+=neck?0.42-cap*0.23:0.48+cap*(0.2+(px<2.5?0.15*speck(t*0.87,g*0.73)*det(px,0.5,2.5):0));
    oH+=(neck?0.115:0.31+0.08*z)-cap*(neck?0.07:0.22)+mix(neck?0.067:0.078,whole&&w?nucl(r-13.4-2.6*(z-0.5),f,2.55,2.75,1,0,px,1.95,0.38):0,w)}
}
// One foveola and a pair of winding mucous tubules. Both open into the
// narrowing floor of the pit. Some turn out of the section and reappear as
// round profiles near the muscularis mucosae.
function mucousGlands(u,g,px,tm,k,h,z,probe){
  const pyl=z>0,D=tm*(pyl?0.43+0.1*z+0.12*(h-0.5):0.25+0.09*h),a=sstep(D-28,D+34,g),
    off=(h-0.5)*10,dx=u-off*(1-a),i=2*k+(dx>0?1:0),b=h2(i,0,149),cut=b<0.44,
    end=tm-(cut?156:78)-35*h2(i,0,150),sep=a*(21.5+2*(h-0.5)),du=abs(dx)-sep,
    r=mix(10,3.4+2.2*h,a),th=mix(24,13.8+1.5*(b-0.5)*a*sstep(0,10,abs(dx)),a),v=mx(0,g-end);
  // A rounded lip at the surface. Its centre lies halfway to the next pit.
  const lip=36-(dx>0?off:-off);
  let d=g<lip?lip-hyp(46-abs(u),lip-g):hyp(du,v)-r,ring=false,dy=0;
  if(cut&&g>end){dy=g-(tm-75-15*b);const dr=hyp(du,dy)-5;
    if(dr<d){ring=true;d=dr}}
  if(probe)return d-th;
  if(d<0){gLab=g<D?'Gastric pit':'Gland lumen';return}
  const w=det(px,1.5,5);
  if(d>=th){
    gLab='Lamina propria';oE+=0.3;oH+=0.02;
    // Test the centre of a stromal nucleus against the same curved wall.
    let n=0;
    if(w){voro(u+92*k,g,9.6,0.65,132);
      if(vF<5+0.5*px&&h2(vI,vJ,133)<0.47&&abs(u-vDx)<44.4&&g-vDy<tm-46.6){
        const room=mn(mn(46-abs(u-vDx),tm-45-g+vDy),mucousGlands(u-vDx,g-vDy,px,tm,k,h,z,true));
        if(room>1.6)n=mucosalCell(px,w,room,cellInr(vI,vJ,9.6,0.65,132),true)}}
    oH+=mix(0.072,n,w);return}
  gLab=a<0.5?'Surface mucous cells':pyl?'Pyloric mucous cell':'Cardiac mucous cell';
  // Nuclei follow the basement membrane, including the round ends. Start
  // the inner row only where there is space between the daughters.
  const R=13.4+2.2*h+1.5*(b-0.5),lipR=lip-20.2,q=g<lip?lipR*atan2(46-abs(u),lip-g):ring?atan2(dy,du)*91/TAU:
    lipR*PI/2+end-lip+(v?R*atan2(v,du):du>=0?g-end:PI*R+end-g),
    c=floor(q/7),f=q-(c+0.5)*7,basal=th-d;
  const n=du>=0||g+f>D+26?nucl(basal-3.8,f,mix(2.8,1.9,a),2.4,1,0,px,1.95,0.3):0;
  const fill=1.8*(h2(c,i,151)-0.5)*w;
  oE+=mix(0.12,0.48,sstep(9,4,basal+fill));oH+=0.04+mix(mix(0.42,0.29,a)*sstep(8,5,basal),n,w);
  if(stainMode==='gastrin'&&pyl&&g>D+34&&px<12){
    // Select whole cells in the glands below the pits. On a round
    // profile the two ends of the angular count share one nucleus.
    const cell=ring&&c===-7?6:c,s=(cell+0.5)*7-(lipR*PI/2+end-lip),
      depth=ring?tm-75-15*b:end+mn(0,mn(s,PI*R-s));
    if(depth>D+38&&h2(cell,i,14801)<0.057-0.036*sstep(0.73,0.92,depth/tm)){
      // The granular base flanks the blue nucleus. A slender process
      // tapers toward the lumen and often leaves the section.
      const j=h2(cell,i,14802),tip=sstep(4,10+3*j,basal),skew=h2(cell,i,14804)-0.5,
        side=abs(f+skew*tip*2.4+0.32*speck(gX/3,gY/4)),
        width=3.18-(1.96+0.84*j)*tip-0.8*sstep(2,0,basal),
        body=aa(width-side,px+0.52)*aa(basal-0.14-0.09*f*f,px+0.48)*sstep(17-7*j,14-7*j,basal),
        granules=det(px,0.44,2.2)*0.43*speck(gX*1.42,gY*1.49);
      if(body>0||nM>0)gLab='Gastrin-positive G cell';
      oMarker=det(px,4,12)*body*(1-nM)*c01(0.60+0.44*h2(cell,i,14803)-0.29*tip+granules)
    }
  }
}
// Find both lips on the shared surface. Halfway round a turn the outlines are
// a quarter of the blend distance away (0.375 mm at the bladder, see mrgG).
// Near it the difference between the two distances measures how far along the
// surface we are. Keep the scale and the direction of each outline's count.
function uroLips(bl,u,points,blend=1.5,rise){
  const e=0.001,offset=blend/4;
  const wall=(x,y)=>sdf(bl.sh,x,y)+(rise?rise(x,y):0);
  for(let [x,y] of points){
    let a,b,c,d;
    for(let i=0;i<6;i++){
      const f=wall(x,y),g=sdf(u.sh,x,y);
      a=(wall(x+e,y)-f)/e;b=(wall(x,y+e)-f)/e;
      c=(sdf(u.sh,x+e,y)-g)/e;d=(sdf(u.sh,x,y+e)-g)/e;
      const m=a*d-b*c;x-=((f-offset)*d-(g-offset)*b)/m;y-=((g-offset)*a-(f-offset)*c)/m}
    const k=1/hyp(a-c,b-d),m=mn(1,((a+c)*(a+c)+(b+d)*(b+d))/4);
    for(const o of [bl,u]){
      const t=sarc(o.sh,x,y),l=o===bl?e:-e,up=sarc(o.sh,x+l*(c-a),y+l*(d-b))>t;
      (o.lips||(o.lips=[])).push({x:x*1000,y:y*1000,t:t*1000,k:up?k:-k,m})}}
}
// The unfolded part of a shared lining, with its depth already known (see tube).
function flatUro(x,y,px,g,o,md){
  gOrg=o.name;
  if(g<0){gLab='Lumen';return}
  if(o.strands&&g>=64){const s=sarc(o.sh,x/1000,y/1000);if(s>o.strands[0]&&s<o.strands[3]){tubeHere(o,0,0,false,1,o.tm,o.tm);uroLamina(o,x,y,px,s*1000,g,g,0);return}}
  if(px>=o.cut){gLab=o.mucName||'Mucosa';oE+=o.mE;oH+=o.mH;if(immuneStain)uroBand(g,64,px);return}
  mucUro(g<64?sarc(o.sh,x/1000,y/1000)*1000:0,g,px,x,y,o.tm,o.lips,md);
  const w=det(px,o.cut*0.35,o.cut);if(w<1){oH=mix(o.mH,oH,w);oE=mix(o.mE,oE,w);oR*=w;if(immuneStain)uroBand(g,64,px)}
}
// Where the lining thins, uroThin µm are missing, uroGrade more for every µm
// along it. The rows above the basal one end there in turn, cell by cell.
let uroThin=0,uroGrade=0;
function mucUro(t,gm,px,x,y,tm,lips,md,jit=0.85){
  if(gm<0){gLab='Lumen';return}
  if(lips&&gm<64){
    // The rounded minimum is shallow at a sharp turn. Approximate its squared slope
    // by a quadratic from m at the lip to 1. Correct for this so the epithelium
    // keeps its thickness, without tracing a normal back to the surface per cell.
    for(let i=0;i<lips.length;i++){
      const l=lips[i],r=hyp(x-l.x,y-l.y);if(r>1500)continue;
      const f=md/1500;
      gm/=sqrt(mix(1,mix(l.m,1,f*f),sstep(1500,800,r)));
      if(r<480){   // put a cell border on the join in each row
        const p=gm<13?25:9.8,z=md*l.k;
        t=mix(t,Math.round(l.t/p)*p+z,sstep(480,85,r));
        jit*=sstep(5,27,abs(z))}
      break}}
  if(gm<64){
    if(gm<13){
      // Each superficial cell spans several smaller cells. Its free
      // surface domes gently. A few of the broadest have two nuclei.
      let c=floor(t/25),lo=c*25+4*jit*(h2(c,0,149)-0.5),hi0=(c+1)*25+4*jit*(h2(c+1,0,149)-0.5);
      if(t<lo){hi0=lo;c--;lo=c*25+4*jit*(h2(c,0,149)-0.5)}
      else if(t>=hi0){lo=hi0;c++;hi0=(c+1)*25+4*jit*(h2(c+1,0,149)-0.5)}
      const width=hi0-lo,u=t-(lo+hi0)*0.5,f=u/width;
      if(gm<1.3*(1-cos(TAU*f))){gLab='Lumen';return}
      const h=h2(c,2,149),pair=width>24&&h2(c,1,149)<0.17,
        a=pair?3.4:4.1+h,dy=gm-6.5-h;
      gLab='Umbrella cell';oE+=0.6-(abs(f)>0.47?0.2:0);
      oH+=0.05+mix(0.15,nucl(pair?abs(u)-5:u,dy,a,3.1,1,0,px,1.5,0.7),det(px,1.5,6));
      if(immuneStain)uroMark(2,h2(c,3,149),nM,det(px,1.5,6));
      return}
    // Five staggered rows fit between the umbrella cells and the
    // basement membrane. Keep their centres clear of both boundaries.
    gLab='Urothelium';
    const z=(gm+uroThin-13)*49/51,j=0.78*jit,w=det(px,1.5,6);
    voroB(t+1.6*jit*sin(z*0.12+t*0.028),z,9.8,j,141);
    const basal=vJ===4;
    let n=0;
    if(w&&vJ>=0&&vJ<5&&(!uroThin||(z-vDy)*51/49-uroThin+uroGrade*vDx>3.1)){
      // Use the full jitter for the cached inradius, even at a lip
      // where neighbouring centres are being pulled back into line.
      const r=mn(2.75,mn(cellInr(vI,vJ,9.8,0.78*0.85,141)-0.2,mn(z-vDy,49-z+vDy)-0.12));
      n=nucl(vDx,vDy,mn(r,basal?2:2.4),r,1,0,px,1.75,0.5)}
    oE+=0.42-0.22*line(vB,0.4,px)*det(px,1,4);
    oH+=0.06+(basal?0.1:0)+mix(0.19,n,w);
    if(immuneStain)uroMark(basal?0:1,h2(vI,vJ,144),n?nM:0,w);
    return}
  gLab='Lamina propria';
  if(px<8){voro(x,y,110,0.9,142);if(h2(vI,vJ,143)<0.4&&vF<9){gLab='Capillary';if(vF>6.5){oE+=0.5;oH+=0.4}else oR+=rbcM(x,y,px,146,0.7)*1.3;return}}
  fibro(x,y,px,0.5,147);cellsN(x,y,px,22,0.2,2.3,1.9,0.2,148);
}
// ----- muscularis mucosae of the bladder -----
// Strands of smooth muscle scattered along one level, about half way down the lamina propria, with its larger veins. The level follows the folds
// part of the way, and the strands part round each vein. o.strands: four distances (mm) along the outline. There are none before the first or
// after the last, and as many as anywhere between the middle two.
const UMP=640,UMH=50,UMV=1350;   // (um: how far apart the places for strands lie along the wall and in depth, and those for veins)
let umE=-1e3,umU=0,umV=0,umA=1,umB=1,umK=0,umR=0,umW=-1e3,umX=0,umY=0;
let umN=1e9,umO=null,umF=-1,umVA=0,umVB=0,umVS=0,umVG=0,umVC=1,umVZ=0,umSl=0;
function uroShare(o,s){const m=o.strands,X=s/1000;return X>m[1]&&X<m[2]?1:sstep(m[0],m[1],X)*sstep(m[3],m[2],X)}
// Depth of the level (um) below the outline, its slope left in umSl. fA: the height of the folds.
function uroLevel(o,s,fA){
  let f=0;umSl=0;
  if(fA){const u=s/o.fP,ph=TAU*u+2.4*vn1pd(u*0.5,o.fN/2,o.seed);f=fA*(0.5+0.5*sin(ph));umSl=-0.31*fA*cos(ph)*(TAU+1.2*vnD)/o.fP}
  return 345+95*(vnoise(s/1900,3,1768)-0.5)+10*sin(s/71+3*vnoise(s/520,7,1769))-0.62*f
}
// The vein in one stretch of the wall: its centre, half its length and width, and its tilt.
function uroVein(o,k,fA){
  if(k===umN&&o===umO&&fA===umF)return umVA>0;
  umN=k;umO=o;umF=fA;umVA=0;
  const h=h2(k,0,1770),s=(k+0.36+0.28*h2(k,1,1770))*UMV,w=uroShare(o,s);
  if(h>=0.86*w)return false;
  const q=h2(k,2,1770),t=h2(k,3,1770),g=uroLevel(o,s,fA);
  umVC=1/hyp(1,umSl);umVZ=umSl*umVC;
  umVS=s;umVG=g+(h2(k,4,1770)<0.55?1:-1)*(36+38*q)/umVC;
  umVA=62+88*t*t;umVB=23+24*q;return true
}
// A strand is a sheaf of slender cells, each with its own length and place, so that its ends fray. Half the thickness of cell j at u um along.
let umJ=0,umN2=1,umSt=0,umGp=1e3,umGa=1,umSc=1,umAt=0,umDu=0,umDy=0;   // (umGp: how far the point lies from the line along which the strands part round a vein, umGa: how long that is, either way)
function uroCell(j,u){
  const f=(2*j+1)/umN2-1,h=h2(j+31*umK,umR,1771),a=umA*(1-0.42*f*f)*(0.6+0.4*h),q=(u-(umA-a)*(1.7*h2(j+31*umK,umR,1772)-0.85))/a;
  return q>-1&&q<1?(umB/umN2+0.9)*Math.pow(1-q*q,0.66)*(0.7+0.42*vnoise(u/54+7*j,umK+17*umR,1779)):-mx(0,abs(q)-1)*a
}
// How far inside the strand found last a place along (u) and across (y) it lies. The cell is left in umJ, the distance from its axis in umSt.
function uroStrandIn(u,y){
  umN2=mx(1,Math.round(umB/4.2));
  const w=2*umB/umN2,z=(y+3*(vnoise(u/38+17*umR,y/13+31*umK,1780)-0.5))/w+0.5*umN2,c=mx(0,mn(umN2-1,floor(z))),m=1.12*(umB/umN2+0.9);
  let d=-1e3;umJ=c;
  for(let i=0;i<3;i++){
    const j=i?c+2*i-3:c,v=(z-j-0.5)*w;
    if(j<0||j>=umN2||m-abs(v)<=d)continue;   // (m: half the thickness of the thickest cell)
    const r=uroCell(j,u),e=r>0?r-abs(v):-hyp(r,v);
    if(e>d){d=e;umJ=j;umSt=v}
  }
  return d
}
// Look for the strand and the vein at a point s along the wall and g below it (um). umE, umW: how far inside each it lies, or -1000 if there is
// none within 80 um.
function uroFind(o,s,g,fA){
  umE=umW=-1e3;
  const m=o.strands,X=s/1000;
  if(X<m[0]||X>m[3])return;
  let v=g-uroLevel(o,s,fA);
  if(v>250||v<-250)return;
  const c=1/hyp(1,umSl),n=floor(s/UMV);
  let sc=1,gap=0;
  umGp=1e3;
  if(uroVein(o,n,fA)){
    const ds=s-umVS,dg=g-umVG,a=ds*umVC+dg*umVZ,b=dg*umVC-ds*umVZ,q=abs(b);
    if(abs(a)<umVA+10&&q<umVB+10)umW=gutVenDepth(a,b,umVA,umVB,TAU*h2(n+4000,0,2111));
    umX=a;umY=b;umGa=1.9*(umVA+10);
    if(abs(a)<umGa+12){
      // The strands part in a long lens round it and close up over the next 190 um on either side.
      const h=abs(a)<umGa?(umVB+10)*(0.5+0.5*cos(PI*a/umGa)):0,z=(q-h)/190;
      if(z<0){gap=h-q;umGp=0;v-=b/c}
      else{
        const k=z<1?h*(1-z)*(1-z)*(1+2*z):0,l=b<0?-1:1;
        umGp=l*(q-k);v-=l*k/c;if(z<1)sc=1+h*6*z*(1-z)/190}
    }
  }
  let best=-1e3,bu=0,bv=0,bA=1,bB=1,bK=0,bR=0,bs=0;
  for(let r=mx(-2,Math.ceil((v-94)/UMH)),l=mn(2,floor((v+94)/UMH));r<=l;r++){
    const p=0.72-0.13*abs(r),k0=floor(s/UMP+0.39*r);
    for(let k=k0-1;k<=k0+1;k++){
      const h=h2(k,r,1773);
      if(h>p)continue;
      const j=h2(k,r,1774),at=(k+0.5-0.39*r+0.36*(j-0.5))*UMP,w=uroShare(o,at);
      if(h>=w*p)continue;
      const n1=h2(k,r,1775),t=h2(k,r,1776);
      umA=(85+330*n1*n1)*(0.6+0.4*w);
      umB=t>0.93&&r>-2&&r<2?22+15*j:5+13*t;umK=k;umR=r;
      if(umB>20)umA=mx(umA,190+150*n1);
      const u=(s-at)/c,e=mx(0,abs(u)-umA);
      if(e>80)continue;
      const y=((v-r*UMH)*c-14*(n1-0.5)-0.13*(j-0.5)*u-5*sin(u/37+9*h))/sc,f=-hyp(e,mx(0,abs(y)-umB-3.4));
      if(f<=best||f<-80)continue;   // (no point of this strand can lie nearer than f)
      const d=uroStrandIn(u,y);
      if(d>best){best=d;bu=u;bv=y;bA=umA;bB=umB;bK=k;bR=r;bs=at}
    }
  }
  umE=gap>0?mn(best,-gap):best;umSc=sc;umU=bu;umV=bv;umA=bA;umB=bB;umK=bK;umR=bR;umAt=bs
}
// The share of a point that the strand found last covers. less: how much thinner (um) it is drawn. From 3 um per pixel its outline as a whole counts.
function uroCover(px,less){
  if(umE<=-1e3)return 0;
  const q=umU/umA,w=det(px,2,4.5);
  return mix(w<1&&q>-1&&q<1?line(abs(umV),mx(0,0.94*umB*Math.pow(1-q*q,0.62)-less),px)*det(px,26,64):0,w>0?aa(umE-less,px):0,w)
}
// The muscle of a strand. Each cell has its nucleus where it is thick enough to hold it.
function uroMuscle(px){
  const u=umU,v=umV,lens=abs(umGp)<20?umX:1e4;
  let E=0.78,H=0.055;
  if(px>4)E+=0.083*sstep(4,8,px)*lowGrain(u*0.18,v);
  if(px<12){E+=0.26*(vnoise(u/60,v/4.5,51)-0.5)*det(px,3,12);
    if(px<5){
      uroStrandIn(u,v);
      const j=umJ,y=umSt,q=u/43+h2(j+31*umK,umR,1777),k=floor(q),h=h2(k,j+13*umK,1778),du=(q-k-0.5-0.44*(h-0.5))*43;
      let n=0;
      if(h<0.66&&du>-9&&du<9&&(abs(lens-du)>umGa||abs(umGp-y*umSc)>2.6)&&uroCell(j,u-du)>3&&uroCell(j,u-du-7.5)>1.7&&uroCell(j,u-du+7.5)>1.7){n=nucl(du,y,8,1.4,1,0,px,1.75,0.3);umDu=du;umDy=y}
      H=mix(H,n,det(px,2,5))}}
  oE=E;oH=H;oR=0
}
// Whether a cell or vessel of radius r fits here between the urothelium and the muscle, clear of the strands and their veins.
function uroFits(o,x,y,r,shallow){
  tubeDepth(o,x,y,tbFA);
  if(tdGm<64+r||tdG>o.tm-r||shallow&&tdGm>o.tm-r)return false;
  uroFind(o,1000*sarc(o.sh,x/1000,y/1000),tdG,tdFA);
  return umE<-r&&umW<-r
}
// Whether a vessel of radius R in the middle of a fold keeps its distance from them.
function uroApart(o,x,y,R){
  const g=tdG;umX=1e3;uroFind(o,1000*sarc(o.sh,x/1000,y/1000),g,tdFA);
  return umE<-R-10&&(umVA<=0||umX===1e3||hyp(umX,umY)>umVA+R+14)
}
// Everything between the bladder's urothelium and its muscle. g is the depth below the outline, gm below the folded surface. The tissue loosens
// gradually towards the middle of a fold.
function uroLamina(o,x,y,px,s,g,gm,fA){
  const tm=o.tm,w=det(px,o.cut*0.35,o.cut);
  if(px<64)uroFind(o,s,g,fA);else umE=umW=-1e3;
  const near=umE>-18||umW>-18||gm<82||g>tm-18||gm>tm-18;   // (a cell seen from farther away always fits)
  const m=uroCover(px,0);let E=0,H=0;
  if(umW>0&&px<40){
    const k=det(px,16,40),n=floor(s/UMV);
    gutVenule(umX,umY,umVA,umVB,px,n+4000,false);gLab='Venule';
    if(k>=1)return;
    E=oE;H=oH;oE=mix(o.mE,E,k);oH=mix(o.mH,H,k);oR*=k;if(k<0.5)gLab='Lamina propria';
    if(immuneStain)uroBand(gm,64,px);return}
  if(m>0){uroMuscle(px);E=oE;H=oH;oE=oH=0;
    if(m>=1){oE=E;oH=H;gLab='Muscularis mucosae';if(immuneStain&&w<1)uroBand(gm,64,px);return}}
  if(gm>=tm){
    const k=1-sstep(tm,tm+420,gm);
    submucosa(x,y,px,false);
    if(gLab==='Submucosa'){gLab='Lamina propria';oE+=k*(mix(o.mE,1.25*oE,w)-oE);oH+=k*(mix(o.mH,oH+0.007,w)-oH)}
    else gLab=gLab==='Submucosal arteriole'?'Arteriole':'Venule'
  }else if(w>0){
    gLab='Lamina propria';
    if(px<8){voro(x,y,110,0.9,142);
      if(h2(vI,vJ,143)<0.4&&vF<9){const d=vF;
        if(uroFits(o,x-vDx,y-vDy,9,true)){gLab='Capillary';if(d>6.5){oE=0.5;oH=0.4}else oR=rbcM(x,y,px,146,0.7)*1.3}}}
    if(gLab!=='Capillary'){
      fibro(x,y,px,0.5,147);
      if(near&&px<5&&oH>FIBH&&!uroFits(o,x-vDx,y-vDy,6))oH=FIBH*(1-det(px,2,5));
      const h=oH;
      if(cellsN(x,y,px,22,0.2,2.3,1.9,0.2,148)>0&&near&&!(vF<vF2&&vF<3+px?uroFits(o,x-vDx,y-vDy,2.6,true):uroFits(o,x-wDx,y-wDy,2.6,true)))oH=h}
    if(w<1){oH=mix(o.mH,oH,w);oE=mix(o.mE,oE,w);oR*=w}
  }else{gLab=o.mucName||'Mucosa';oE=o.mE;oH=o.mH}
  if(immuneStain&&w<1)uroBand(gm,64,px);
  if(m>0){oE=mix(oE,E,m);oH=mix(oH,H,m);oR*=1-m;if(m>0.5)gLab='Muscularis mucosae'}
}
function mucResp(t,gm,px,x,y,tm){
  if(gm<-6.5){gLab='Lumen';return}
  if(gm<0){gLab='Cilia';oE+=(px<0.6?0.3*(0.55+0.45*sin(t*TAU/0.9+2*sin(gm*0.8))):px<3?0.18:0.1)*sstep(-6.5,-4.5,gm);return}
  if(gm<46){gLab='Respiratory epithelium';
    if(gm<1.6){oE+=0.95;return}
    const c=floor(t/8.5),f=t-(c+0.5)*8.5;
    if(h2(c,5,149)<0.17){const m=aa((1-hyp(f/3.6,(gm-13)/9.5))*3.6,px);if(m>0.5){gLab='Goblet cell';oE+=0.06;oH+=0.09;return}}
    voro(t/0.62,gm-6,10.5,0.9,150);
    oE+=0.55;oH+=0.06+mix(0.55,gm-vDy>10.5&&gm-vDy<42?nucl(vDx*0.62,vDy,2.1,3.6,1,0,px,1.85,0.35):0,det(px,1.5,6));return}
  if(gm<51){gLab='Basement membrane';oE+=0.78;return}
  gLab='Lamina propria';fibro(x,y,px,0.45,151);cellsBand(t,gm,px,16,0.3,2.3,1.9,0.2,152,54,tm,110);
}
const GLE=0.385,GLH=0.181;   // a lobule of seromucous glands from far off: the mean of its acini and of the stroma between them (measured)
function glands(x,y,px,thr){
  if(px>=12){if(glandF(x,y)<thr)return false;gLab='Seromucous glands';oE+=GLE;oH+=GLH;return true}
  if(!glandCell(x,y,thr,px))return false;glandDraw(x,y,px);return true;
}
// airway wall: distance outside the nearest C-shaped cartilage (s along the airway, zs below the mucosa)
let rgQ=null;
let arcD=1e9;   // in a tube with regions along it: mm along the wall to the nearest boundary between two regions
let woven=0;   // near the end of a coat woven from bundles: how far the tissue of the next region takes the place of its connective tissue
let mcH=0,mcE=0;   // the far tone of the mucosa being drawn (a mucosa that keeps part of its surface plain from far off draws that part itself: see mucTongue)
// A small submucosal ganglion lies in an otherwise unused vessel site.
// The long axis runs along the wall. Its pale neuropil contains one to
// three neurons with prominent nucleoli and small, dark supporting nuclei.
function meissner(x,y,px,dx,dy,i,j){
  const X=(x-dx)/1000,Y=(y-dy)/1000,sh=tbO.sh;
  const nx=sdf(sh,X+0.03,Y)-sdf(sh,X-0.03,Y),ny=sdf(sh,X,Y+0.03)-sdf(sh,X,Y-0.03),l=hyp(nx,ny);
  if(l<0.01)return false;
  const u=(dx*ny-dy*nx)/l,v=(dx*nx+dy*ny)/l;
  const n=1+floor(3*h2(i,j,1105)),a=14+10*n,b=14+2*h2(i,j,1106);
  const d=(1-hyp(u/a,v/b))*b,w=aa(d,px)*det(px,3,10);
  if(!w)return false;
  const k=mx(0,mn(n-1,floor(u/20+n/2))),s=i*23+k;
  const U=u-(k-(n-1)/2)*20,V=v-(h2(s,j,1107)-0.5)*3;
  const r=hyp(U/8.9,V/7.9),m=aa((1-r)*7.9,px);
  let E=0.27,H=0.037,label='Submucosal (Meissner) plexus';
  if(m>0){
    const f=hyp(U-1.5*(h2(s,j,1108)-0.5),V),c=aa(4.47-f,px);
    const gran=px<2?0.11*speck(x*0.8,y*0.8)*secFibre:0;
    E=mix(E,mix(0.52,0.2,c),m);
    H=mix(H,mix(0.25+gran,0.1,c)+line(abs(f-4.2),0.29,px)*0.5+aa(1.06-f,px)*1.65,m);
    if(m>0.5)label='Submucosal ganglion cell'}
  if(r>1){
    const z=floor(u/8),t=z*2+(v<0?1:0);
    const cx=(z+0.5)*8,cy=10.6+h2(t,i,1109);
    if(hyp(cx/a,cy/b)<0.86&&h2(t,j,1110)<0.66)
      H+=nucl(u-cx,abs(v)-cy,2.4,1.35,1,0,px,1.95,0.2)}
  if(w<1)fibro(x,y,px,0.4,161);
  oE=mix(oE,E,w);oH=mix(oH,H,w);if(w>0.5)gLab=label;
  return true
}
// A thin wall follows the folds of the lumen. Return depth inside the
// profile, also used at each red cell's centre so the lining spares it.
function gutVenDepth(u,v,a,b,phase){
  const t=u/a;
  return (b-hyp(t*b,v+0.115*b*(1-t*t)*sin(4*t+phase)))*(1+t*t*(a/b-1))
}
function gutVenule(u,v,a,b,px,sd,lymph){
  const phase=TAU*h2(sd,0,2111),d=gutVenDepth(u,v,a,b,phase);
  if(!px)return d> -7;
  if(d<=0)return false;
  gLab=lymph?'Submucosal lymphatic':'Submucosal venule';
  const wall=lymph?2.9:mn(6.5,3.7+0.07*b),w=det(px,1.5,5);
  if(d<wall){
    // Adjust angular spacing for the short arcs at the ends of an ellipse.
    const t=u/a,r=(a+b)/2,q=atan2(v/b+0.115*(1-t*t)*sin(4*t+phase),t);
    const th=q+0.5*(b-a)/(a+b)*sin(2*q);
    // A single endothelial layer on the lymphatic. A few peripheral
    // spindle cells outside the venous lining.
    const outer=d<wall-2.9;
    const h=!w?0:outer?wallRow(th,r,Math.round(TAU*r/29),(wall-2.9)/2-d,mx(0,(wall-2.9)*0.18-0.1),5.1,mn(0.91,(wall-2.9)*0.31),px,1.75,0.26,sd+2,0.9):
      wallRow(th,r,Math.round(TAU*r/(lymph?28:20)),wall-1.45-d,0.12,4.7,0.86,px,1.87,0.21,sd,0.9);
    oE+=lymph?0.26:outer?0.64:0.45;
    oH+=0.026+mix(outer?0.08:lymph?0.13:0.19,h,w);
    return true}
  oE+=0.048;
  if(lymph){
    if(b>8&&h2(sd,0,2112)<0.46)oH+=nucl(u+a*(h2(sd,0,2117)-0.5)*0.76,v,2.48,2.25,1,0,px,2.45,0.1)*w;
  }else{
    const occ=0.41+0.52*h2(sd,0,2113);
    let red=0;
    if(w){
      voro2(u,v,7.36,0.57,sd);
      if(vF<5&&h2(vI,vJ,sd+1)<occ&&gutVenDepth(u-vDx,v-vDy,a,b,phase)>wall+4)
        red=redFree(vDx,vDy,px,3.37,hi(vI,vJ,sd+2));
      if(vF2<5&&h2(wI,wJ,sd+1)<occ&&gutVenDepth(u-wDx,v-wDy,a,b,phase)>wall+4)
        red=mx(red,redFree(wDx,wDy,px,3.37,hi(wI,wJ,sd+2)))}
    // Partial red cell profiles transmit more light than their mean stain.
    oR+=mix(0.39*occ*sstep(0,6,d-wall),1.36*red,w*w)}
  return true
}
// In some of the wider stretches of gut submucosa the section catches
// neighbouring profiles together. Keep each group inside one clear patch
// and use the same geometry (px=0) to exclude stromal nuclei.
function gutProfiles(x,y,px,dx,dy,R,i,j,h){
  const sd=hi(i,j,2110),c=redAngles[(sd&63)+32],s=redAngles[sd&63];
  const both=h<0.11&&R>52,u=dx*c+dy*s,v=(dy*c-dx*s)*(sd&64?1:-1);
  if(h<0.22){
    const a=both?u+0.45*R:u,b=both?v+0.17*R:v,r=hyp(a,b);
    const A=both?R*(0.27+0.07*h2(sd,0,2114)):mn(49,0.84*R);
    if(r<A+(px?0:7)){
      if(!px)return true;
      // One or two layers of smooth muscle. Let the thin peripheral
      // plasma rim survive until the whole profile fades.
      const wall=mn(14,2+0.27*A),lumen=A-wall-1.2;
      gLab='Submucosal arteriole';
      if(r<lumen){
        const red=oR;
        lobularBlood(a,b,px,lumen,sd+13,0.91);
        if(px>1.5)oR=mix(red+0.31*sstep(0,6,lumen-r),oR,det(px,1.5,4))}
      else vesselRing(x,y,px,a,b,r,A,wall,sd);
      return true}
    if(!both)return false;
    if(gutVenule(u+0.08*R,v-0.55*R,0.49*R,(0.12+0.066*h2(sd,0,2115))*R,px,sd+3,true))return true}
  const a=both?0.42*R:0.84*R;
  return gutVenule(both?u-0.405*R:u,both?v+0.13*R:v,a,(0.59+0.29*h2(sd,0,2116))*a,px,sd,false)
}
// The vessels of the submucosa stand on a lattice of 520 um, each whole or absent. Does one of radius R stand at (X,Y)? It must fit inside the submucosa and keep
// clear of a tube that runs through the wall, of strands of muscle and of lymphoid tissue. tonsil: beneath the uneven lower border of a tonsil (tonsilSub), of
// the lowest that border can reach.
function subStands(X,Y,R,tonsil){
  tubeDepth(tbO,X,Y,tbFA);
  if(!(tdGm>tbTm+R+6&&tdG<tbEnd-R-6&&tdO>R+6)||tbO.galt&&gutField(sAlong(tbO,X,Y),tbO.galt)>=-R-10||tbO.strands&&!uroApart(tbO,X,Y,R))return false;
  // In the core of a fold that fades out towards the middle of the lumen, the middle of a vessel can fit where its edge does not.
  if(tdG<0)for(let k=0;k<6;k++){tubeDepth(tbO,X+(R+6)*cos(k*TAU/6),Y+(R+6)*sin(k*TAU/6),tbFA);if(tdGm<tbTm+4)return false}
  if(tonsil){const k=tonsilK(X,Y);if(tonsilZ(X,Y)<=2600*(0.6+0.22*vnoise(X/420,Y/420,623))*k+R+6+20*c01(30*k))return false}
  if(!tbO.galt)return true;
  voro2(X,Y,820,0.7,611);
  const i=wI,j=wJ,u=wDx,v=wDy;   // (of the two follicles nearest to it)
  return follField(X,Y,vI,vJ,vDx,vDy)< -R-75&&follField(X,Y,i,j,u,v)< -R-75
}
// Is a place clear of these vessels by `room` um? The middle of a gland asks.
function subClear(x,y,room,tonsil){
  voro2(x,y,520,0.9,158);
  let i=vI,j=vJ,u=vDx,v=vDy;const k=wI,l=wJ,a=wDx,b=wDy;
  for(let n=0;n<2;n++){
    if(h2(i,j,159)<0.45){const R=mn(22+50*h2(i,j,160),cellInr(i,j,520,0.9,158)-6);if(R>12&&hyp(u,v)<R+room&&subStands(x-u,y-v,R,tonsil))return false}
    i=k;j=l;u=a;v=b}
  return true
}
function submucosa(x,y,px,enteric,tonsil){
  gLab='Submucosa';
  if(px<40){voro(x,y,520,0.9,158);const h=h2(vI,vJ,159),dx=vDx,dy=vDy,r=vF,vi=vI,vj=vJ;
    if(h<0.45){const R=mn(22+50*h2(vi,vj,160),cellInr(vi,vj,520,0.9,158)-6); // a vessel is whole or absent: it must fit inside its own patch and inside the submucosa
      const profiles=enteric&&R>20;
      if(R>12&&(r<R||profiles&&px<5&&r<R+7)){
        if(subStands(x-dx,y-dy,R,tonsil)){
          const w=det(px,16,40);
          if(profiles){
            const H=oH,E=oE,F=oR;
            if(!gutProfiles(x,y,px,dx,dy,R,vi,vj,h)){
              fibro(x,y,px,0.4,161);
              if(px<5&&oH>H+FIBH&&gutProfiles(x,y,0,dx-vDx,dy-vDy,R,vi,vj,h))oH=H+FIBH;
              return}
            if(w<1){
              const e=oE,z=oH;oE=E;oH=H;
              fibro(x,y,px,0.4,161);oE=mix(oE,e,w);oH=mix(oH,z,w);oR=mix(F,oR,w);
              if(w<0.5)gLab='Submucosa'}
            return}
          gLab=h<0.22?'Submucosal arteriole':'Submucosal venule';
          if(w>=1){vesselRing(x,y,px,dx,dy,r,R,h<0.22?R*0.4:R*0.14+2,vi*5+vj);return}
          const e0=oE,h0=oH,r0=oR;fibro(x,y,px,0.4,161);const e1=oE,h1=oH;oE=e0;oH=h0;vesselRing(x,y,px,dx,dy,r,R,h<0.22?R*0.4:R*0.14+2,vi*5+vj);
          oE=mix(e1,oE,w);oH=mix(h1,oH,w);oR=r0+(oR-r0)*w;return}}}
    else if(enteric&&h<0.72&&px<10&&r<50&&cellInr(vi,vj,520,0.9,158)>52){
      tubeDepth(tbO,x-dx,y-dy,tbFA);
      if(tdG>tbTm+67&&tdGm>tbTm+81&&tdG<tbEnd-67&&tdJ>2500&&meissner(x,y,px,dx,dy,vi,vj))return}}
  fibro(x,y,px,0.4,161);
}
function foldKnot(clearance,h,height){return mn(height,900*mx(0,clearance-1.15*h))}   // (it stays a grid cell short of the midline, where distance along the wall is blurred)
// How high the folds of a tube stand at a place, sRaw um along its wall: fA, or less where the lumen has no room. How fast that changes along the wall is left in
// foldD (slope: as it does without the limit). smooth: a step in the slope of a ruga cuts every gland crossing it, so the height is limited at each clearance
// sample first, and a cubic B-spline then gives both the height and its slope, including where the limit releases.
let foldD=0;
// Out in the lumen, distance along the wall can change very fast from place to place (along the lumen's midline, in the middle of an end cap). Folds computed from it
// there are meaningless strips, so they fade out wherever it changes much faster than position does.
function foldRel(o,X,Y,s){
  const L=o.sh.L*1000;let a=sarc(o.sh,X+0.25,Y)*1000-s,b=sarc(o.sh,X,Y+0.25)*1000-s;a-=L*Math.round(a/L);b-=L*Math.round(b/L);
  return sstep(2.6,1.5,hyp(a,b)/250)
}
function foldRoom(o,sRaw,fA,slope,smooth){
  const cl=o.clr||(o.clr=tubeClr(o)),n=cl.length,h=o.sh.h,q=sRaw/(o.sh.L*1000)*n-0.5,i=floor(q),t=q-i,c0=cl[(i+n)%n],c1=cl[(i+1+n)%n];
  if(smooth){
    const a=foldKnot(c0,h,fA),b=foldKnot(c1,h,fA),u=1-t,l=(foldKnot(cl[(i+n-1)%n],h,fA)-2*a+b)*u*u,r=(a-2*b+foldKnot(cl[(i+2)%n],h,fA))*t*t;
    foldD=(b-a+(r-l)*0.5)*n/(1000*o.sh.L);
    return mix(a,b,t)+(u*l+t*r)/6}
  const lim=foldKnot(mix(c0,c1,t),h,fA);
  foldD=lim<fA?lim>0?0.9*(c1-c0)*n/o.sh.L:0:slope;
  return lim
}
function tubeClr(o){ // for each position along a tube's wall: how far (mm) the lumen runs before another part of the wall is nearer. Folds are kept shorter than this,
  const sh=o.sh,L=sh.L,poly=sh.poly,cum=sh.cum,m=poly.length/2,n=Math.max(8,Math.ceil(L/0.4)),c=new Float32Array(n),tmax=mn(sh.band-0.3,4.5); // so they never cross the lumen's midline or pile up in a tight corner
  let k=0;
  for(let i=0;i<n;i++){const sa=(i+0.5)*L/n;while(k<m-1&&cum[k+1]<sa)k++;
    const j=(k+1)%m,ax=poly[k*2],ay=poly[k*2+1],ex=poly[j*2]-ax,ey=poly[j*2+1]-ay,el=hyp(ex,ey)||1e-9,t=(sa-cum[k])/el,px=ax+ex*t,py=ay+ey*t;
    let nx=ey/el,ny=-ex/el;if(sdf(sh,px+nx*0.3,py+ny*0.3)>0){nx=-nx;ny=-ny}
    let cl=tmax;for(let q=0.3;q<tmax;q+=0.15)if(sdf(sh,px+nx*q,py+ny*q)>-q+0.12){cl=q;break}
    c[i]=cl}
  const r=new Float32Array(n);for(let i=0;i<n;i++){let v=1e9;for(let a=-2;a<=2;a++)v=mn(v,c[(i+a+n)%n]);r[i]=v} // a little conservative, then smoothed
  for(let i=0;i<n;i++){let v=0;for(let a=-3;a<=3;a++)v+=r[(i+a+n)%n];c[i]=v/7}
  return c;
}
// Where two tubes share a wall (`mrg`): the depth (um) of a point (mm) below their common surface, whose corner is rounded by R.
// Only the last part of the turn at the major papilla. The 120 µm
// rounding over 1.5 mm takes up 0.16 of the slope of the nearer wall.
// Add the remaining 0.34 so that the two tangents coincide at the rim.
function papillaLip(d,g){return d<220?0.17*(220-d)*(220-d)/220*sstep(550,250,g):0}
// A cuff of simple columnar cells around the outlet. Start the crypts only
// where the mucosa has room for their bases. The ends of the cuff are
// halfway between neighbouring crypts (62 µm pitch on the duodenal arc).
function papillaMuc(t,d,px,x,y,bowel,gob,delta){
  if(d<0){gLab='Lumen';return}
  const upper=y<710000;
  // The blended depth rises more slowly than true depth at the crest.
  // Correct for the different crossing angles measured on the two lips.
  d*=1+(upper?0.88:0.56)*sstep(220,0,delta);
  if(d>=24){gLab='Lamina propria';lamina(x,y,px);return}
  // Across the turn, count in the shared tangent at the crest (positive
  // towards bowel) and pick up each wall's own count over the flanks.
  const q=upper?-0.85*(x+43235.21)-0.53*(y-709790.7):-0.36*(x+42977.35)+0.933*(y-710842.82);
  // Offsets are whole cell pitches. A cell boundary lies on the bisector.
  const u=bowel?(upper?313120+q:311955.2-q):(upper?96152.4+q:98744.4-q);
  const along=mix(u,t,sstep(15,195,delta));
  gLab=bowel?'Surface epithelium':'Columnar epithelium';
  colEpi(along,d,24,px,bowel?6.4:5.4,bowel?gob*sstep(45,160,delta):0,bowel?floor(t/186)+50:11,bowel?0.6:0.5);
  if(d<1.3)oE+=0.22*det(px,0.6,2.5)}
function mrgG(o,J,R,X,Y){
  const a=sdf(o.sh,X,Y)*1000,b=sdf(J.sh,X,Y)*1000,d=abs(a-b),h=1-d/1500;
  return mn(a,b)-(h>0?h*h*R:0)-(J.lip?papillaLip(d,mn(a,b)):0)}
// From a point of that wall, the steepest way up to the surface: the line a gland lying there follows. Glands are drawn by where along the surface
// they open, so taking that from the end of this line, and not from the nearest point of the tube's own outline, turns them with the rounded corner:
// the glands of the two tubes come to lie side by side along the line between them, instead of meeting it at an angle. Leaves the end in (mfX,mfY).
let mfX=0,mfY=0;
function mrgFoot(o,J,R,X,Y){const e=0.02;
  for(let k=0;k<4;k++){const G=mrgG(o,J,R,X,Y),gx=(mrgG(o,J,R,X+e,Y)-G)/e,gy=(mrgG(o,J,R,X,Y+e)-G)/e,m=gx*gx+gy*gy;if(m<1)break;
    const st=(k<3?0.5:1)*G/m;X-=gx*st;Y-=gy*st}
  mfX=X;mfY=Y;
}
const ECH=0.249,ECE=0.388;   // the ectocervix's lining from far off (measured)
// A tube that leaves the plane of section obliquely (o.ob). In the body its lumen is round, of radius r0 (mm), about a course that sinks under the
// plane as it goes, z (mm) beneath each point of the course as drawn: square to the course the lumen is a circle about a centre that deep, and a
// point of the plane n (mm) from the course lies √(n² + z²) − r0 deep in the wall. So the plane cuts the lumen in a narrower band, as wide as the
// outline it is drawn with (R² = r0² − z², R taken on each side of the course), and each coat of the wall in a broader one; and beyond the end of
// the outline, where the course goes on sinking more steeply (at least sMin mm down for each mm along), it grazes the mucosa, which is seen
// en face, then the submucosa and the muscle, each the broader the more nearly it lies in the plane. Along the outline the depth is reckoned from
// the outline itself, n = R + its distance from it, so that the lumen is exactly the outline's; from 2 mm short of its end, from the course.
// Up to l0 mm along the course the wall is drawn as it is, square to the plane, where it shares a wall with the tube it comes from (see `mrg`),
// and from there to l1 it comes to the slant its outline gives it.
// Along the wall a point lies at u along the course, counted as the outline is, and at v round it from where the plane meets the wall on its
// own side (see mucColon): v = r0·atan2(z, n), up to a quarter turn, where the two sides meet beyond the end of the lumen.
function obSet(o,pts,r0,sMin,l0,l1,cm){
  const T=(o.tm+o.tsm+o.tmp+o.tad)/1000,c=crSpline(pts,false,0.5),n=c.length/2,E=16,h=0.1,D=2,sh=o.sh,Lo=sh.L,P=sh.poly,m=P.length/2;
  let Lc=0;for(let i=1;i<n;i++)Lc+=hyp(c[i*2]-c[i*2-2],c[i*2+1]-c[i*2-1]);
  let tx=c[n*2-2]-c[n*2-4],ty=c[n*2-1]-c[n*2-3];const tl=hyp(tx,ty);tx/=tl;ty/=tl;
  const ce=c.slice();for(let k=1;k<=E/0.5;k++)ce.push(c[n*2-2]+tx*k*0.5,c[n*2-1]+ty*k*0.5);   // (beyond its end the course runs on straight)
  const cv=mkCurve(ce,r0+T+4,0.25),N=Math.ceil((Lc+E)/h)+1,iE=Math.floor(Lc/h),Lt=Lc-D,iT=Math.floor(Lt/h),RF=new Float32Array(N),Z=new Float32Array(N),U=[new Float32Array(N),new Float32Array(N)];
  for(let i=0;i<N;i++){const l=mn(i*h,Lc),C=curvePt(cv,l,0);let R=0;
    const A=curvePt(cv,mx(l-0.25,0),0),B=curvePt(cv,l+0.25,0),tl=hyp(B[0]-A[0],B[1]-A[1])||1,tx=(B[0]-A[0])/tl,ty=(B[1]-A[1])/tl;   // (the course's direction over half a millimetre: square to a single piece of its polyline, the measure would jump at each corner)
    for(let sd=0;sd<2;sd++){const nx=sd?-ty:ty,ny=sd?tx:-tx;
      let lo=0,hi=r0+2;for(let k=0;k<24;k++){const q=(lo+hi)/2;if(sdf(sh,C[0]+nx*q,C[1]+ny*q)<0)lo=q;else hi=q}R+=lo/2;   // the outline's distance from the course on each side
      let a=sarc(sh,C[0]+nx*(lo-0.03),C[1]+ny*(lo-0.03));if(i>0){const q=U[sd][i-1];a+=Lo*Math.round((q-a)/Lo)}U[sd][i]=a}   // and where along the outline that is
    RF[i]=r0+(mn(R,r0)-r0)*sstep(l0,l1,i*h)}   // (the slant is the same on both sides: where a bend leaves one side of the outline nearer the course than the other, it is the mean that counts)
  for(let sd=0;sd<2;sd++){const uS=(U[sd][iE]-U[sd][iE-10])/(10*h);for(let i=iE+1;i<N;i++)U[sd][i]=U[sd][iE]+uS*(i-iE)*h;   // (beyond the end, on along the course)
    const k=Math.floor(U[sd][iT]/Lo)*Lo;for(let i=0;i<N;i++)U[sd][i]-=k}   // (counted as the outline is where depth begins to be reckoned from the course)
  for(let i=0;i<=iT;i++)Z[i]=sqrt(mx(0,r0*r0-RF[i]*RF[i]));
  const zT=Z[iT],sE=(zT-Z[iT-10])/(10*h),sl=mx(sE,sMin);
  for(let i=iT+1;i<N;i++){const q=(i-iT)*h;Z[i]=zT+sE*mn(q,D)+(sl-sE)*(q<D?q*q/(2*D):D/2+q-D)}   // (the slope eases from the outline's to the steeper one)
  // how far along the course each place of the outline lies (so that a point is placed by the nearest point of the outline, not of the course,
  // which on the inner side of a bend can lie on another stretch of it)
  const nL=Math.ceil(Lo/0.05),LI=new Float32Array(nL+1),cum=sh.cum;
  for(let j=0,k=0;j<=nL;j++){const sa=mn(j*Lo/nL,Lo-1e-6);while(k<m-1&&cum[k+1]<sa)k++;const q=(k+1)%m,ax=P[k*2],ay=P[k*2+1],ex=P[q*2]-ax,ey=P[q*2+1]-ay,el=hyp(ex,ey)||1e-9,t=(sa-cum[k])/el;
    LI[j]=curveAt(cv,ax+ex*t,ay+ey*t)?cvAlong(cv,ax+ex*t,ay+ey*t,cvS):0}
  // (cm: on the inner side of a tight bend the normals to the course converge, and the wall runs on along the course several times faster than
  // along itself: the tube would begin to leave the plane within a millimetre or two of wall, which reads as a seam. There the place along the
  // course is held to rise no faster than cm mm for each mm of wall, and comes back to the true place once the wall is well past l1.)
  if(cm){const st=cm*Lo/nL,A=new Float32Array(nL+1),B=new Float32Array(nL+1);A[0]=LI[0];B[nL]=LI[nL];
    for(let j=1;j<=nL;j++)A[j]=mn(LI[j],A[j-1]+st);for(let j=nL-1;j>=0;j--)B[j]=mn(LI[j],B[j+1]+st);
    for(let j=0;j<=nL;j++)LI[j]=mix(mn(A[j],B[j]),LI[j],sstep(l1,l1+6,LI[j]))}
  const ob={cv,RF,Z,U,LI,nL,h,N,r0,l0,Lt,vm:r0*1000*PI/2,Lo:Lo*1000,LoM:Lo};o.ob=ob;o.cv=cv;
  // the wall now reaches farther from the outline than its own thickness: so far the tube must be asked about each point
  let e=0;const X0=sh.bx0-T*3,X1=sh.bx1+T*3,Y0=sh.by0-T*3,Y1=sh.by1+T*3;
  for(let Y=Y0;Y<=Y1;Y+=0.2)for(let X=X0;X<=X1;X+=0.2){const ds=sdf(sh,X,Y);if(ds<=e||!obAt(ob,X,Y,ds,sarc(sh,X,Y))||obG>=T+0.05)continue;
    if(obWC>0){const p=curvePt(cv,cvS,cvN);if(hyp(p[0]-X,p[1]-Y)>0.1)continue}   // (only where the grid of the course is sure of the point: at the edge of its band it is not)
    e=ds}
  o.ext=mx(o.ext,e+0.1);if(e>sh.band-0.3)throw new Error('obSet: '+o.name+' reaches '+e.toFixed(2)+' mm beyond its outline, past its band');
}
// Where along a course (mm) a point lies, smoothly. The nearest point of the course, which is what its grid gives (s0), is the same for every point
// in the wedge beyond one of the corners of its polyline, on the outer side of a bend: placed by it, a wall would change in steps along its length.
// Here the point is placed where the normal to the course, turned smoothly from corner to corner, passes through it.
function cvAlong(c,X,Y,s0){const P=c.pts,C=c.cum,m=P.length/2;let i=1;while(i<m-1&&C[i]<s0)i++;i--;
  const f=k=>{const a=k>0?k-1:k,b=k<m-1?k+1:k,tx=P[b*2]-P[a*2],ty=P[b*2+1]-P[a*2+1];return ((X-P[k*2])*tx+(Y-P[k*2+1])*ty)/(hyp(tx,ty)||1)};   // (how far the point lies ahead of corner k, along the course there)
  let a=f(i);if(a<0){while(i>0&&a<0){i--;a=f(i)}if(a<0)return s0}
  let b=f(i+1);while(b>0&&i<m-2){i++;a=b;b=f(i+1)}if(b>0)return s0;
  return C[i]+(C[i+1]-C[i])*a/(a-b)}
let obG=0,obZ=0,obNn=0,obL=0,obS=0,obWC=0;
function obAt(b,X,Y,ds,s0){ // depth (mm, obG) at a point of such a tube, ds its distance from the outline and s0 (mm) the place on the outline nearest it; obZ, obNn: how
  // deep the course lies there and how far the point is from it, square to it; obWC: how far depth is reckoned from the course, near the end; obL, obS: where along it, and on which side
  let f=s0/b.LoM*b.nL;f=f<0?0:f>b.nL-0.001?b.nL-0.001:f;const j=f|0,ls=b.LI[j]+(b.LI[j+1]-b.LI[j])*(f-j);if(ls<=b.l0)return false;
  const r0=b.r0,wC=sstep(b.Lt-1,b.Lt+1,ls);let g=0,z=0,m=0;
  if(wC<1){const q=mn(ls/b.h,b.N-1.001),i=q|0,R=b.RF[i]+(b.RF[i+1]-b.RF[i])*(q-i);g=sqrt(mx(0,r0*r0+2*R*ds+ds*ds))-r0;z=sqrt(mx(0,r0*r0-R*R));m=mx(0,R+ds)}
  if(wC>0){if(!curveAt(b.cv,X,Y))return false;const n=cvN,q=mn(mx(cvS,0)/b.h,b.N-1.001),i=q|0,z2=b.Z[i]+(b.Z[i+1]-b.Z[i])*(q-i);
    g=mix(g,hyp(n,z2)-r0,wC);z=mix(z,z2,wC);m=mix(m,abs(n),wC);obL=q;obS=n<0?1:0}
  obG=g;obZ=z;obNn=m;obWC=wC;return true;
}
let obUu=0,obFk=1,obFm=0;
function obPlace(o,X,Y,d){ // where such a tube has begun to leave the plane: its depth (obG), place along its wall (obUu, obV and the rest: see mucColon) and how far its folds are kept down (obFk, obFm)
  const b=o.ob,s0=sarc(o.sh,X,Y);if(!obAt(b,X,Y,d,s0)||obZ<=0)return false;
  const z=obZ;let u=s0*1000,du=0;obT0=u;
  if(obWC>0){const i=obL|0,a=obL-i,U0=b.U[obS],U1=b.U[1-obS],uT=(U0[i]+(U0[i+1]-U0[i])*a)*1000,uO=(U1[i]+(U1[i+1]-U1[i])*a)*1000;   // near the end, as the outline counts it on this side, run on along the course
    u=obWC<1?mix(u,uT+b.Lo*Math.round((u-uT)/b.Lo),obWC):uT;du=uO-u}
  obUu=u;obV=b.r0*1000*atan2(z,obNn);obV2=2*b.vm-obV;obDU=du;obVm=b.vm;obOn=1;
  obFk=sstep(0.45,0.8,sqrt(mx(0,1-z*z/(b.r0*b.r0))));obFm=mx(0,500*(b.r0-z));return true;   // (its folds die away as the wall comes to lie in the plane, and stay clear of the middle of the lumen, which lies nearer here)
}
function tube(x,y,px,d,o){
  esoK=1;tSc=1;glTh=0.5;obOn=0;woven=0;
  let g=d*1000,jt=1;   // jt: 1 away from any junction with another tube, falling to 0 on the line where the two walls meet
  let tm=o.tm,tsm=o.tsm,tmp=o.tmp,tad=o.tad,fA=o.fA,muc=o.muc,cut=o.cut,mH=o.mH,mE=o.mE,vil=o.vil,lace=o.lace,nm=o.name,sub=o.sub,wf=o.wf||null,rg=o.kind==='resp',gl=rg,cr=null,ck=1,fm=1,cov=o.cov||null,ln=null,ml=null;   // (ln: a region's name for the lumen it faces, if not its own; ml: its name for its mucosa seen from far off)   // (rg: cartilage rings in the wall; gl: glands; cr: crypts, and how far they are developed here; fm: how many times closer its folds lie)
  // A fornix (o.fx): where a wall of this tube meets something that stands in its lumen (the vagina round the cervix), the angle between the two
  // is rounded by an arc that touches both. Within the sector of that arc, depth is reckoned from the arc and distance along the surface runs
  // round it, so the lining turns from one wall onto the other without a break, and ends nowhere. fxW: 0 on the tube's side of the turn, 1 on the far side.
  let fx=null,fxD=0,fxT=0,fxW=0,fxN=false;
  if(o.fx){const X=x/1000,Y=y/1000;
    for(let k=0;k<o.fx.length;k++){const f=o.fx[k],vx=X-f.cx,vy=Y-f.cy,ro=hyp(vx,vy);
      if(ro<f.r+3.2){let ps=f.sg*(atan2(vy,vx)-f.aV);ps-=TAU*floor(ps/TAU);if(ps<=f.sw){fx=f;fxW=ps/f.sw;fxT=f.t0+f.dV*f.r*ps*1000;fxD=(ro-f.r)*1000;break}if(ps>TAU-0.3)fxN=true}}
    if(o.fxV){
      if(fx){g=fxD;tm=mix(tm,430,fxW);mH=mix(mH,ECH,fxW);mE=mix(mE,ECE,fxW)}   // (the lining thins from the vagina's to the cervix's across the turn)
      else if(g>0&&!fxN){const sa=sarc(o.sh,X,Y)*1000;if(sa>o.fxH[0]&&sa<o.fxH[1])return false}}}   // (beyond the turn the tube's own outline is not a surface: no wall is laid against it)
      // (fxN: just short of where the turn begins, on the vagina's side, the wall is the vagina's own; there the nearest point of the outline can
      // lie a few um past the arc's point of contact, and by it alone a hairline of the wall would be left to no one)
  if(o.reg){const r=o.reg(x/1000,y/1000);tm=r.tm;tsm=r.tsm;tmp=r.tmp;tad=r.tad;fA=r.fA||0;muc=r.muc;cut=r.cut||30;mH=r.mH;mE=r.mE;vil=r.vil||0;lace=r.lace;nm=r.name;sub=r.sub;wf=r.wf;if(r.gl)gl=true;cr=r.crypt;fm=r.fM||1;cov=r.cov;ln=r.lumName;ml=r.mucName;
    if(o.lumN&&g<-1200){const n=o.lumN(x/1000,y/1000);if(n)nm=n}
    if(o.regMix){const w=o.regMix(x/1000,y/1000,r);if(w>0){const q=rgQ;tm=mix(tm,q.tm,w);tsm=mix(tsm,q.tsm,w);tmp=mix(tmp,q.tmp,w);tad=mix(tad,q.tad,w);fA=mix(fA,q.fA||0,w);if(!r.fM&&q.fM)fm=q.fM}}} // wall and folds ease from one region into the next
  else if(o.arcs){ // Regions along a stroked shape, by distance (mm) from its start. With a course given (o.cv) the distance is measured along the
    // lumen's axis, so both walls change at the same level. Wall thickness and folds ease across each boundary; the muscle coat changes along
    // an uneven line, so that the bundles of one region interleave with the next instead of ending at a straight cut.
    let l;if(o.cv){curveAt(o.cv,x/1000,y/1000);l=cvS}else{const sa=sarc(o.sh,x/1000,y/1000);l=o.arcFull?sa:mn(sa,o.sh.L-sa)}   // (o.arcFull: the outline is not symmetrical, so its regions are told off all the way round it)
    const A=o.arcs,bw=o.blend||4;let i=0;while(i<A.length-1&&l>=A[i+1].l0)i++;
    const r=A[i].r;tm=r.tm;tsm=r.tsm;tmp=r.tmp;tad=r.tad;fA=r.fA||0;muc=r.muc;cut=r.cut||30;mH=r.mH;mE=r.mE;vil=r.vil||0;nm=r.name;sub=r.sub;
    const lc=l+(o.wob||2.6)*(0.85*vnoise(x/640,y/640,169)+0.15*vnoise(x/230,y/230,170)-0.5);let ic=0;while(ic<A.length-1&&lc>=A[ic+1].l0)ic++;lace=A[ic].r.lace;wf=A[ic].r.wf;
    // A coat woven from bundles gives way to the next region bundle by bundle, over weave.zone mm either way (its one boundary is the first).
    const wv=o.weave;woven=0;
    if(wv&&wv.keep&&px<300&&abs(l-A[1].l0)<wv.zone){const m=A[0].r.lace?0:1;lace=A[m].r.lace;wf=A[1-m].r.wf;woven=sstep(0.8*wv.zone,0.3*wv.zone,m?l-A[1].l0:A[1].l0-l)}
    const rc=o.subW?A[ic].r:r;if(o.subW){muc=rc.muc;sub=rc.sub;nm=rc.name;gl=!!rc.gl;rg=!!rc.ring}cr=rc.crypt;   // (o.subW: the lining, and what lies under it, change along the same uneven line as the muscle)
    const dn=i<A.length-1?A[i+1].l0-l:1e9,dp=i>0?l-A[i].l0:1e9,j=dn<bw?i+1:dp<bw?i-1:-1;
    if(j>=0){const q=A[j].r,w=0.5*sstep(bw,0,j>i?dn:dp);tm=mix(tm,q.tm,w);tsm=mix(tsm,q.tsm,w);tmp=mix(tmp,q.tmp,w);tad=mix(tad,q.tad,w);fA=mix(fA,q.fA||0,w);mH=mix(mH,q.mH,w);mE=mix(mE,q.mE,w);
      if(!rc.tmp&&!wf&&!lace){lace=q.lace;wf=q.wf}}   // (a region with no muscle of its own: what tapers into it is its neighbour's)
    if(o.lumN&&g<-1200)nm=o.lumN(x/1000,y/1000);   // (out in the lumen, clear of any wall, the tube's own name for that level)
    arcD=mn(dn,dp);if(rc.eK)esoK=rc.eK*mix(dn<dp&&rc.eN?rc.eN:rc.eEnd||1,1,sstep(0,rc.eTap||1,arcD));   // (eN: its share at the far end, if not the same as at the near one)
      // a squamous lining of its own thickness, thinning to meet the epithelium of the regions either side
    if(o.taper){const k=o.taper(l);tm*=k;tsm*=k;tmp*=k;tad*=k}}   // a wall that thins to nothing at an open end (the dome of the cervix)
  if(o.ob&&obPlace(o,x/1000,y/1000,d)){g=obG*1000;const a=fA*obFk;fA=a>0&&obFm>0?a/Math.pow(1+Math.pow(a/obFm,8),0.125):0}   // a tube that leaves the plane of section obliquely: depth in its wall, and place along it, as obSet says (the lesser of the two heights, the corner between them rounded: a fold's crest would bend sharply where one gives way to the other)
  if(o.pap&&x>o.papB[0]&&y>o.papB[1]&&x<o.papB[2]&&y<o.papB[3]){const h=sdf(o.sh,x/1000,y/1000)-sdf(o.pap,x/1000,y/1000);if(h>0){tsm+=h*1000;fA*=sstep(0.6,0.05,h)}}   // (o.pap: the outline before a papilla raised it, o.papB the box (um) it is raised within; the papilla's core is the submucosa, which thickens by as much, and the coats beneath stay where they were; the folds of the wall die away round it)
  const crohn=activeDisease&&pathOn('crohn')&&!gPl&&
    (nm==='Descending colon'||nm==='Ascending colon'||nm==='Ileum'),
    lift=crohn?ibdSwelling(nm,x,y):0;
  let mj=null,mR=0,md=1500,jd=0,fAd=0,fl=0,ring=0;   // (fAd: how fast the height of the folds is changing along the wall, um per um)
  if(o.mrg&&(!o.mrgB||x>o.mrgB[0]&&x<o.mrgB[2]&&y>o.mrgB[1]&&y<o.mrgB[3])){ // (o.mrgB: only within this box, for two tubes that also run side by side elsewhere)
    if(o.valve&&x> -117300&&x< -108000&&y>796000&&y<812000&&valveTissue(x,y,px,o.valve))return;
    // A tube that opens into another shares one wall with it. Each point of that wall belongs to the nearer lumen; across the line between the two
    // the layers ease from one tube's measures to the other's, the folds of both die away, and the corner where the walls meet is rounded instead of mitred.
    const X=x/1000,Y=y/1000,g0=o.ob?d*1000:g,R=o.mrgR===undefined?375:o.mrgR;   // (o.mrgR: how far the corner is rounded; 0 where two tubes meet end to end)
    for(let i=0;i<o.mrg.length;i++){const J=o.mrg[i];if(J.bx&&(X<J.bx[0]||Y<J.bx[1]||X>J.bx[2]||Y>J.bx[3]))continue;   // (J.bx: that tube's wall is shared only inside this box, mm)
      const gj=sdf(J.sh,X,Y)*1000,lim=(J.sh.band-0.1)*1000;
      if(g0<0&&gj<0){if(J.yl&&gj<-J.jm*1000)return false;gOrg=nm;gLab='Lumen';if(o.lum){const h=1-abs(g0-gj)/1500;o.lum(x,y,px,mn(g0,gj)-(h>0?h*h*(J.r===undefined?R:J.r):0))}return}            // inside both lumens: neither wall, nor any fold of either, stands here (J.yl: that tube names its lumen, beyond the reach of its own mucosa)
      // (what the lumen holds is told its depth in the two lumens together, the corner between them rounded as their walls are, so that it runs on
      // unbroken into either; a depth from one lumen alone would end it along the other's outline, and leave a notch where the two outlines cross)
      const fo=J.own?sstep(J.ext*1000+800,J.ext*1000,g0):1;   // (round a thin tube's mouth only: deeper in the thick wall that closes round it, no corner)
      if(gj<g0){if(!J.own||gj<J.ext*1000)return false;const dn=g0-gj;if(dn<1500&&fo>0){const h=1-dn/1500;g-=h*h*(J.r===undefined?R:J.r)*fo}
        if(J.mt&&dn<J.mt){const t=mix(tm,J.tm,sstep(J.mt,0,dn)*sstep(lim,lim-600,gj));tsm+=tm-t;tm=t}continue}   // (the mucosa thins alike on both sides of the line between them: see J.mt)   // (the same rounding on either side of the line between them)   // (J.own: a thin tube that runs through this one's thick wall (the ampulla through the papilla) has only its own wall: beyond it the point is this tube's)
      if(J.pyl){
        // Distance back from the outlet along each lip, positive on the
        // gastric side. The change of direction is in the open lumen.
        const a=(X-26-0.91*(Y-664.1))*0.74,b=X-30.3+0.08*(Y-673),
          u=mix(a,b,sstep(666,671,Y)),w=sstep(-1.5,2.5,u);
        // The circular coat swells as the gastric mucosa thins. Its
        // outer boundary continues smoothly into the duodenal bulb.
        // Total wall thickness is 2.05 mm in the bulb, 4.32 mm on the
        // rounded join itself and 4.8 mm back in the stomach.
        tm=300+700*w;tad=150+150*w;
        tmp=2050+2270*sstep(-5.4,-0.55,u)+480*sstep(1.5,4.5,u)-tm-tsm-tad;
        ring=sstep(-4,0,u)*sstep(8,2,u);
        // Even the maximum rounding of the lip (R) cannot bring the
        // mucosa this deep. Skip projecting the fold and its slope.
        if(g0>=tm+tsm+R){
          fA=vil=0;
          // In the thickened ring the inner 65% of the muscle is
          // circular throughout, clear of the myenteric plexus.
          if(ring>0.5&&g0<tm+tsm+0.65*tmp){
            gOrg=nm;gLab='Pyloric sphincter';smusX(x,y,px);foregutTone(px,true);return}}}
      if(gj>=lim)continue;                                   // too far from the other tube for its distance to be known
      if(J.fill&&g0<J.fill*1000&&sdf(J.pap||J.sh,X,Y)*1000<J.tm+J.tsm+J.tmp+J.tad)fl=J.fill*1000;   // (J.fill: how far that thick tube gives way to this thin one inside its wall (its J.own, J.ext): so far, this one's outer coat runs on to meet it)
      const dl=gj-g0,far=sstep(lim,lim-600,gj);ck=mn(ck,sstep(400,1800,dl));
      const ml=o.mrgL||2500;   // (o.mrgL: over what distance the wall eases back to its own measures)
      if(dl<ml&&!J.pyl){const w=(o.mrgW===undefined?0.5:o.mrgW)*sstep(ml,0,dl)*far;   // (o.mrgW: 0.5 where two like walls meet halfway; 0 and 1 where a thin tube takes on the wall of a thick one)
        tm=mix(tm,J.tm,w);tsm=mix(tsm,J.tsm,w);tmp=mix(tmp,J.tmp,w);tad=mix(tad,J.tad,w)}
      if(J.mt&&dl<J.mt){const t=mix(tm,J.tm,sstep(J.mt,0,dl)*far);tsm+=tm-t;tm=t}   // (J.mt: over what distance this tube's mucosa alone thins to the other's, so that the two meet at the same depth on the line between them: a thin tube through a thick one's wall; the submucosa takes up the difference, and the coats beneath stay where they were)
      // Include the inward shift of a swollen wall in the fold's reach.
      // Project back to the native surface with g0 so the whole fold tapers together.
      if((fA||vil)&&g0+lift>-fA-vil-60){ // folds and villi are flat for a millimetre round the mouth and grow back over the next few
        // (J.ee: two tubes that meet end to end, the lumen of each running on into the other's: [x, y, and the direction of the bowel there], mm.
        // Their folds die away towards the plane square to the bowel at the join, so that each fold is as tall at its crest as at its foot: by
        // distance from the other's lumen, the crest of a fold standing out into the lumen would be cut along a line round the other tube's end.)
        // (Out in the lumen, how far from the other lumen is told at the foot of the point on this tube's surface, so that a fold or villus is as
        // tall at its tip as at its base, and none is cut along a line round the other lumen.)
        const ee=J.ee;let FX=X,FY=Y;if(!ee&&g0<0){const e=o.sh.h,nx=sdf(o.sh,X+e,Y)-sdf(o.sh,X-e,Y),ny=sdf(o.sh,X,Y+e)-sdf(o.sh,X,Y-e),k=-g0*2*e/1000/(nx*nx+ny*ny||1);FX=X+nx*k;FY=Y+ny*k}
        const J0=J.j0||(ee?1500:900),J1=J.j1||(ee?9000:mn(6800,lim-700)),la=ee?((X-ee[0])*ee[2]+(Y-ee[1])*ee[3])*1000:0,v=sstep(J0,J1,ee?abs(la):g0<0?sdf(J.sh,FX,FY)*1000:gj);   // (J.j0, J.j1: from how far, and to how far, they grow back, if not the usual)
        if(v<jt){jt=v;jd=0;
          if(fA&&v>0){const e=0.03,s0=sarc(o.sh,X,Y),ax=sarc(o.sh,X+e,Y)-s0,ay=sarc(o.sh,X,Y+e)-s0,m=ax*ax+ay*ay;   // which way along the wall they are growing, and how fast
            if(m>0&&m<4*e*e)jd=ee?(sstep(J0,J1,abs(la+e*1000*ee[2]))-v)*ax/(m*1000)+(sstep(J0,J1,abs(la+e*1000*ee[3]))-v)*ay/(m*1000)
              :((sstep(J0,J1,sdf(J.sh,FX+e,FY)*1000)-v)*ax+(sstep(J0,J1,sdf(J.sh,FX,FY+e)*1000)-v)*ay)/(m*1000)}}}
      if(dl<1500){const RJ=J.r===undefined?R:J.r,h=1-dl/1500;g-=(h*h*RJ+(J.lip?papillaLip(dl,g0):0))*far*fo;if(RJ&&dl<md){md=dl;mj=J;mR=RJ}}}   // (J.r: the rounding of this one corner, if not the tube's own)
    fAd=fA*jd;fA*=jt;if(o.valve)jt=1;vil*=jt;if(fl)tad=mx(tad,fl-tm-tsm-tmp)}
  if(muc===mucColon&&o.bands&&g>tm+tsm)tmp=o.bands(x/1000,y/1000);
  const uc=activeDisease&&pathOn('uc')&&(gPl?o.name==='Rectum':nm==='Descending colon'||nm==='Sigmoid colon');
  if(lift){g+=lift;tsm+=lift}
  const tot=tm+tsm+tmp+tad;
  if(g>tot||o.taper&&tot<80)return false;   // (where a tapering wall has thinned to nothing, the lumen belongs to whatever it opens into)
  if(o.open&&g>0&&gDb>-4.5){ // An opening on the skin. Depth is reckoned from whichever is nearer, the lumen or the outside, through a rounded corner:
    // so the lining turns out round a lip, the skin turns in to meet it, and the wall's own layers follow the lip under both.
    // Outside the lip the skin is the body's own; for a millimetre or two inside it the canal is lined by skin as well, which then gives way to the
    // canal's own mucosa, thin at first.
    const dS=-gDb*1000,k=700,h=c01(0.5+0.5*(dS-g)/k),dep=mix(dS,g,h)-k*h*(1-h);
    if(dep<0){gOrg=o.reg&&o.reg(x/1000,y/1000).lumName||nm;gLab='Lumen';return}
    if(o.openBare)g=dep;   // (openBare: the wall's own regions draw the turn from skin to lining themselves, as the lips do: see lipCover)
    else{
      if(dep<1300){
        if(dS<g){PL[gPl].wall(x,y,px,-dep/1000);return}
        if(dS<1500+700*(vnoise(x/900,y/900,171)-0.5)){skin(x,y,px,dep,x/1000,y/1000,0,o.sh,600);gOrg=nm;return}}   // (no hairs just inside an opening)
      esoK=mix(0.3,1,sstep(1300,4300,dS));g=dep}}
  gOrg=nm;
  if(o.ectoL&&g>-45){   // the part of the cervix that stands in the vagina: its lips are rounded, and it is covered, like the vagina, by squamous epithelium (see ectoL in the sagittal world)
    const X=x/1000,Y=y/1000,s0=sdf(o.ectoL[0].sh,X,Y),s1=sdf(o.ectoL[1].sh,X,Y),i=s0<s1?0:1,e=o.ectoL[i],sd=i?s1:s0;
    if(fx){   // round a fornix: the epithelium by its depth under the arc; and for as far as the vagina's wall lies against the cervix, no serosa between them
      const tmF=mix(700,430,fxW),rch=tmF+fx.wt;   // (rch: how far the vagina's wall reaches from the arc here)
      if(sd>0&&fxD<rch)return false;   // (outside the outline: the vagina's, as far as its wall reaches)
      if(fxD>1000&&fxD<rch&&-sd*1000<420*vnoise(x/330,y/330,178)*sstep(1000,1300,fxD))return false;   // (the vagina's muscle is let into the cervix along an uneven line)
      if(fxD<tmF){if(px>=30){gLab='Ectocervix · mucosa';oH+=mix(0.19,ECH,fxW);oE+=mix(0.35,ECE,fxW);return}
        mucEso(fxT,fxD,px,x,y,1e9);gLab='Ectocervix · '+gLab.charAt(0).toLowerCase()+gLab.slice(1);return}
      if(fxD<rch){tmp+=tad;tad=0}}
    else{
      if(sd>0&&cvS<13.6&&(cvS<1.4||g>0&&sd<0.7))return false;   // (outside both outlines: the vagina's)
      if(g<=0&&sd<0.06){
        const arc=sarc(e.sh,X,Y)-e.aJ;
        if(arc<0)return false;
        if(arc<0.16){ // the surface mucus film thins towards the squamous lining
          const f=sstep(-40,0,g)*sstep(0,0.16,arc);
          gLab='Endocervical canal';oE+=0.05*f;oH+=0.04*f;return}}
      if(g>0&&sd<=0&&i===0&&activeDisease&&(pathOn('cin1')||pathOn('cin3')||pathOn('cervixscc'))&&
        cervicalNeoplasia(e,-sd*1000,x,y,px))return;
      if(g>0&&sd<=0&&sd>-0.43){const a=sarc(e.sh,X,Y);
        if(a<e.aJ&&sdf(o.ecto,X,Y)<0.2&&cervicalLip(e,a,-sd*1000,x,y,px))return}}}
  if(o.alt){const a=o.alt(x/1000,y/1000);if(a>0){fA*=1-0.78*a;if(a>=1){muc=o.altMuc;gOrg=o.altName}}}
  // The transverse rugae of the vagina fade into the smooth vault and
  // stop short of the introitus. Leave the fornix arcs undisturbed.
  if(o.fxV)fA*=sstep(890000,896000,y)*sstep(930000,924000,y);
  if(muc===mucTongue&&x> -65000&&x< -55000&&pathOn('papilloma')&&oralPapillomas(x,y,px,sAlong(o,x,y),g))return;
  const polyps=!gPl&&muc===mucColon&&x< -112000&&x> -123000&&y>752000&&y<766000&&pathOn('polyp');
  const adenomas=!gPl&&muc===mucColon&&x>=119000&&pathOn('adenoma')&&
    (x<=127000&&y>=741500&&y<=749000||x>129500&&x<136000&&y>754000&&y<761000);
  const polyposis=!gPl&&muc===mucColon&&pathOn('fap')&&!obOn&&
    (nm==='Ascending colon'||nm==='Descending colon'||nm==='Sigmoid colon');
  // Beyond the stalk, the head uses its own surface. Deep in the
  // lumen it needs neither the height nor the slope of a colonic fold.
  if(adenomas&&x>123300&&x<=127000&&g< -fA-1500){
    if(!colonicAdenomas(x,y,px,g,0))gLab='Lumen';
    return}
  if(g<-vil-fA-40&&!polyps&&!adenomas&&(!polyposis||g< -3800)){gLab='Lumen';if(ln)gOrg=ln;if(o.lum)o.lum(x,y,px,g+vil+fA);return}   // (o.lum: what a lumen holds, told how far it is from the tips of the folds)
  const sRaw=obOn?obUu:fx&&o.fxV?fxT:sarc(o.sh,x/1000,y/1000)*1000,s=o.sK?sKs(o.sK,sRaw):sRaw;let gm=g,sm=s;   // (o.sK: beyond this point of the outline, distance along it is counted as it was before a stretch was added to it)
  if(o.galt){
    const b=gutField(s,o.galt);
    if(b>=0&&g<tm+tsm&&gutDome(s,g,px,o.galt))return;
    if(o.galt===1)vil=0;
    // The large aggregated follicles lie on a relatively flat stretch
    // of terminal ileum. Let the regular folds settle on either side.
    else if(b> -1800){const z=c01(-b/1800);fAd=fA*6*z*(1-z)*(s<10788?-1:1)/1800;fA*=z*z*(3-2*z)}
  }
  if(mj&&g<tm+80&&muc!==mucUro){mrgFoot(o,mj,mR,x/1000,y/1000);sm=sarc(o.sh,mfX,mfY)*1000;
    if(mj.pyl&&o.sK)sm=sKs(o.sK,sm);
    else if(o.pap&&mj.lip){
      // A short flat stretch between the last two ranks of villi.
      jt*=sstep(70,330,abs(sm-o.sK[0]));
      sm=sKs(o.sK,sm)
    }}   // round a shared corner the glands turn with the surface (see mrgFoot)
  // The transverse colon has its own closed, folded surface. Measure
  // depth and crypt spacing from that surface, leaving the outer coats
  // on the original ellipse. The midline test below can clip its crests.
  if(muc===mucColon&&o.lining){
    fA=0;
    if(g<tm+100){
      gm=1000*sdf(o.lining,x/1000,y/1000);
      if(gm<0){gLab='Lumen';return}
      if(gm<tm)sm=sarc(o.lining,x/1000,y/1000)*o.cryptScale
    }
  }
  const fR=fA,fQ=fAd,fS=muc===mucStomach||!!o.alt;   // (fR, fQ: height and slope before they are fitted to the room there is. o.alt: the esophagus that shares the stomach's outline)
  if(fA&&o.sh.poly){fA=foldRoom(o,sRaw,fA,fAd,fS);fAd=foldD}
  if(fA){const u=s*fm/o.fP,ph=TAU*u+2.4*vn1pd(u*0.5,o.fN/2,o.seed),dph=(TAU+1.2*vnD)*fm/o.fP,sn=sin(ph);
    let f=fA*(0.5+0.5*sn),fd=fA*0.5*cos(ph)*dph+fAd*(0.5+0.5*sn),f2=-fA*0.5*sn*dph*dph;   // the fold's height here, its slope along the wall, and how fast that is changing
    if(o.fK){const k=o.fK,q=0.5+0.5*sn,cq=0.5*cos(ph),qk=q**k,q1=q**(k-1);f=fA*qk;fd=fA*k*q1*cq*dph+fAd*qk;f2=fA*k*((k-1)*q**(k-2)*cq*cq-q1*0.5*sn)*dph*dph}   // (o.fK: folds raised to this power, narrow valves with flat wall between them)
    if(g<0){const rel=foldRel(o,x/1000,y/1000,obOn?sarc(o.sh,x/1000,y/1000)*1000:sRaw);f*=rel;fd*=rel;f2*=rel}
    // Glands and villi stand square to the surface of the fold, not to the wall beneath it: each point is drawn as what lies under the nearest point of
    // that surface, found to first order from the slope (and steadied by the curvature where the fold bends sharply).
    const q=sqrt(1+fd*fd);gm=(g+f)/q;const dv=mn(2,mx(0.5,1+gm*f2/(q*q*q)));sm-=gm*fd/q/dv;
    if(gm<0)tSc=dv}   // (over the crest of a fold villi stand apart like the ribs of a fan; each keeps its own width: see mucSmall)
  // The rectal outline closes in a fold. Its wall coordinate wraps
  // before the foot of a tilted crypt does. Continue counting through
  // the turn, then fit four whole pairs to a gap between glands. Normal
  // surface cells also need a whole 6.6 µm pitch on each side of the gap.
  let rectEdge=0;
  if(nm==='Rectum'&&gm>=0&&gm<=tm-42){
    const L=o.sh.L*1000,span=4*156;
    if(sm<span+78||sm>=L){   // include one more crypt for cell clearance on the far side
      const v=sm>=L?sm-L:sm,end=Math.round(L/156)*156+span,
        lo=uc?span:Math.round(span/6.6)*6.6,hi=uc?end:Math.round(end/6.6)*6.6;
      if(v<lo){sm=L+v+(hi-L-lo)*sstep(0,lo,v);rectEdge=hi}
      else{sm=v;rectEdge=lo}
    }
  }
  if(nm==='Duodenum'&&!gPl&&sm>99000&&sm<109000&&pathOn('duodenal-adenoma')&&duoTubules(x,y,px,gm,sm,sRaw))return;
  if(uc||crohn){
    if(nm==='Descending colon'&&
        (uc?ibdSurface(x,y,px,sm,gm):ibdFissure(x,y,px,s,g,sm,gm))||
      gm<tm&&g<tm+tsm*0.6&&(muc!==mucAnal||analDistance(sm)<0)&&
        ibdMucosa(x,y,px,o,nm,sm,gm,tm,uc,rectEdge)){
      ibdLabel(uc?IBD_UC:IBD_CD);return}
  }
  if(polyps&&hamartomatousPolyp(x,y,px,gm,sm))return;
  if(adenomas&&colonicAdenomas(x,y,px,gm,sm))return;
  if(polyposis&&fapPolyps(x,y,px,gm,sm,o))return;
  if(gl&&g>52&&g<tm+tsm&&px<40){if(!rg)tubeHere(o,fR,fQ,fS,fm,tm,tm+tsm);if(respGland(x,y,px,o,tm,tsm,g,s,rg))return}   // (gl: a wall with glands, each acinus drawn whole or not at all)
  let tmM=tm,gH=gm;tbCr=null;
  if(cr){ // Crypts: narrow pits of the surface, each a tube with a rounded end. The depth of a point is then its distance from the surface or from the
    // nearest crypt, whichever is less, through a rounded lip; down a crypt the epithelium is counted along its wall, and it and its lamina propria thin.
    // From far off a crypt closes to nothing (its lumen narrows as the view draws back), but the tissue keeps the place it leaves round each crypt,
    // so that neither the lymphoid layer nor its follicles move as the crypts come into view.
    ck*=sstep(0,2.4,arcD);
    if(ck>0.05){tbCr=cr;tbCk=ck;
      if(g>-300&&g<cr.D*1.4*ck+tm+400){cryptAt(cr,s,g,ck);
        if(cyD<g+120){const dp=det(px,60,170),q=sstep(110,430,g);let h=mx(0,1-abs(g-cyD)/90);gH=mn(g,cyD)-h*h*22;tmM=tm*mix(1,0.62,q);
          if(dp>0){const dd=cyD+cyR*(1-dp);h=mx(0,1-abs(g-dd)/90);gm=mn(g,dd)-h*h*22;if(dd<g)sm=cyT;esoK*=mix(1,0.5,q)}}}}}
  if(o.strands&&gm>=64&&g<tm){tubeHere(o,fR,fQ,fS,fm,tm,tm);uroLamina(o,x,y,px,s,g,gm,fA);return}
  if(gm<tmM&&g<tm+tsm*0.6){
    if(nm==='Duodenum'&&!gPl&&pathOn('celiac')&&celiacMucosa(sm,gm,px,o.gob))return;
    let zone=0,ulc=0;
    if(muc===mucStomach&&gm>=0){
      zone=gastricZone(sm);
      const k=abs(zone);
      gOrg=k>0.15&&k<0.85?'Stomach · transition':zone< -0.5?'Stomach · cardia':zone>0.5?'Stomach · antrum':!gPl&&sm<54000?'Stomach · fundus':'Stomach · body';
      // Mean transmitted light of the whole lining, including open pits.
      mH=mix(0.156,zone>0?0.10:0.11,k);mE=mix(0.443,zone>0?0.187:0.207,k);
      if(activeDisease&&zone>0&&!gPl&&pathOn('hpylori')){const w=hpLoad(sm);mH=mix(mH,0.205,w);mE=mix(mE,0.272,w)}
      if(px>14&&px<120){
        // Carry the positions of the pits into the pale surface band.
        // Deeper, the paired glands are too fine to resolve.
        const i=floor(sm/92),h=h2(i,0,137),u=abs(sm-(i+0.5)*92-(h-0.5)*12);
        const D=mix(205+45*h,tmM*(zone>0?0.53+0.12*(h-0.5):0.25+0.09*h),k);
        const pit=sstep(D+80,D-80,gm);
        mE+=det(px,60,120)*(0.12*(1-k)*(D/tmM-pit)+0.145*lowGrain(x,y)+
          0.18*pit*det(px,34,61)*(0.37-sstep(29,5,u)))}
      oY+=mix(0.024,0.018,k)*(1-det(px,14,40))}
    if(muc===mucEso&&(o.alt||nm==='Esophagus'&&y>570000)){
      esoK*=mix(0.11,1,sstep(0,-310,cardiaDepth(x,y)));
      // A greater share of the thicker distal mucosa is lamina propria.
      // The squamous lip should keep its own mean stain, even when it
      // shares an outline with the stomach.
      const k=330*esoK/tm;
      mH=0.11+0.18*k;mE=0.335+0.09*k;cut=30}
    if(activeDisease&&muc===mucEso&&!gPl&&pathOn('hsv')){
      ulc=hvBand(sm,gm);
      if(ulc>1){mH=hvBH;mE=hvBE}else if(ulc)mH=mE=0}
    if(muc===mucAnal){
      const a=analDistance(sm),v=sstep(-550,550,a),z=sstep(-170,1420,a-analSpan(sm));
      mH=mix(mix(0.155,0.136,v),0.21,z);mE=mix(mix(0.33,0.31,v),0.38,z)}
    const gq=jt<1&&gm<0&&o.vil?gm/mx(jt,0.04):gm,c=cov?cov(sm,gq,x,y):muc===mucSmall&&gm<0?0.5*sstep(o.height,0.68*o.height,-gq):gm<-vil?0:gm<0?0.45:1,bH=o.mB&&gm>=0?o.mB[0]:mH*c,bE=o.mB&&gm>=0?o.mB[1]:mE*c;   // (o.mB: the far tone of the band under the folds, where it differs from that of the folds themselves)   // (cov: a region's own account of how much of each level above its surface is tissue; villi shorten to nothing towards a junction, from far off as from near)
    if(o.fray&&gm>=64&&muc===mucUro&&o.fray(x,y,px,gm-tm,tmp,tad))return;   // (o.fray: a lamina propria that passes into the tissue around it without a border)
    if(px>=cut){gLab=c&&ulc!==1?ml||o.mucName||'Mucosa':'Lumen';if(!c&&ln)gOrg=ln;
      if(ulc>1)gLab=HVE+(ulc>2?'ulcer base':'exudate');
      if(muc===mucSqA&&arcD<2||esoK<1&&(muc===mucSquam||muc===mucAnal||muc===mucEso||muc===mucSqA)){   // a squamous lining that is thinner here, or lies on the fibrous lamina of an airway:
        const k=mn(1,330*esoK/tm),k1=mn(1,330/tm),w=muc===mucSqA?sstep(0,2,arcD):1,lH=mix(0.012,0.106,w),lE=mix(0.44,0.303,w);   // so much of the band is epithelium, and the rest is the lamina under it
        mH+=k*0.284+(1-k)*lH-k1*0.284-(1-k1)*0.106;mE+=k*0.416+(1-k)*lE-k1*0.416-(1-k1)*0.303}
      oH+=bH;oE+=bE;if(immuneStain){if(muc===mucUro)uroBand(gm,64,px);else if(stainMode==='beta-catenin')bcBand(muc,sm,bH,0)}return}
    mcH=mH;mcE=mE;
    if(px<CELL_PX&&tmM-gm<14)cellEdge=true;
    if(mj&&mj.lip&&(muc===mucSmall?sm>5022.5*62&&sm<5059.5*62:md<220))papillaMuc(sm,gm,px,x,y,muc===mucSmall,o.gob,md);
    else if(muc===mucSmall){
      // On the duodenal side of the pylorus start halfway between
      // adjacent crypts (62 µm apart). As for the gastric pits, md
      // counts along the upper and lower lips at different rates.
      if(mj&&mj.pyl&&md<400)sm=mix(y<668000?8215+0.72*md:405077-1.45*md,sm,sstep(0,400,md));
      vilJ=jt<1?mx(jt,0):1;muc(sm,gm,px,x,y,tmM,o.height,o.gob);vilJ=1}   // (villi shorten by their own rule, see mucSmall; other linings are squeezed towards the surface)
    else if(mj&&muc===mucUro)mucUro(sm,gq,px,x,y,tmM,o.lips,md);
    else if(muc===mucStomach)mucStomach(sm,gq,px,x,y,tmM,zone,md);
    else if(muc===mucEndo)mucEndo(sm,gq,px,x,y,tmM,o.sh);
    else if(rectEdge)mucColon(sm,gq,px,x,y,tmM,rectEdge);
    else muc(sm,gq,px,x,y,tmM);
    const w=det(px,cut*0.35,cut);if(w<1){oH=mix(bH,oH,w);oE=mix(bE,oE,w);oR*=w;if(immuneStain){if(muc===mucUro)uroBand(gm,64,px);else if(stainMode==='beta-catenin')bcBand(muc,sm,bH,w)}}
    return}
  if(crohn&&px<CELL_PX)ibdAhead(x,y,nm,s,g-lift,o);
  if(g<tm+tsm){
    if(rg){const zs=g-tm,P=o.cP,kq=(s-(o.cS||0))/P,fs=(kq-floor(kq)-0.5)*P,hy=(tsm-420)/2,rr=380;
      const qx=abs(fs)-(P*0.36-rr),qy=abs(zs-(210+hy))-(hy-rr),dc=hyp(mx(qx,0),mx(qy,0))+mn(mx(qx,qy),0)-rr;
      if(dc<0){cartilage(x,y,px,-dc);return}
      gLab='Submucosa';fibro(x,y,px,0.45+0.05*sstep(0,200,zs)*sstep(tsm,tsm-200,zs),162);return}
    tubeHere(o,fR,fQ,fS,fm,tm,tm+tsm);
    if(px<CELL_PX&&mn(g-tm,tm+tsm-g)<14)cellEdge=true;   // (nor of the submucosa where it meets either muscle)
    if(sub&&px<600&&sub(x,y,px,tbCr?gH-tmM:g-tm,tsm))return;   // (a hook may use its depth in the layer and the layer's thickness; where there are crypts, its depth below their lining)
    if(crohn)fibFew=1-ibdScar(nm,lift);
    submucosa(x,y,px,!sub&&(muc===mucSmall||muc===mucColon||muc===mucStomach),sub===tonsilSub);
    if(crohn){fibFew=1;ibdDeep(x,y,px,nm,s,g,tot,lift,o)}
    if(o.subName)gLab=gLab==='Submucosa'?o.subName:gLab==='Submucosal arteriole'?'Arteriole':'Venule';   // (o.subName: a tube with no submucosa, whose folds are filled by its lamina propria)
    return}
  if(g<tm+tsm+tmp){gLab='Muscularis propria';
    const gg=g-tm-tsm,gastric=muc===mucStomach,mid=o.bands?790:tmp*mix(gastric?0.55+0.13*sstep(0,7200,cardiaDepth(x,y)):0.55,0.8,ring);
    if(o.bands)gLab=gg<mid?'Circular smooth muscle':tmp>1180?'Taenia coli':'Longitudinal smooth muscle';
    if(px<CELL_PX&&(gg<5||abs(gg-mid)<5||tmp-gg<5))cellEdge=true;
    if(lace){mbSh=o.sh;if((o.prostate?detrusorNeck(x,y,px,lace,o,gg,tmp-gg,tad):detrusor(x,y,px,lace,o.weave,gg,tmp-gg,o.weave.fill?woven:0))!==false)return}
    if(wf&&wf!==esophagealWall){wf(x,y,px,gg,tmp,o,tm+tsm,s);return}
    // Between the two coats, here and there, a ganglion of the myenteric plexus: a lens of pale neuropil with a few large neurons and small glial nuclei.
    let ge=0,gE=0,gH=0,gl2='';
    if(px<8&&abs(gg-mid)<15){const sw=obOn?obT0:s,kq=floor(sw/1100),fs=sw-(kq+0.5)*1100-(h2(kq,0,163)-0.5)*500,v=gg-mid;
      if(h2(kq,1,164)<0.6){const a=42+30*h2(kq,2,164),b=8.5+4.5*h2(kq,3,164);ge=aa((1-hyp(fs/a,v/b))*b,px);
        if(ge>0){gl2='Myenteric (Auerbach) plexus';gE=0.3;gH=0.02;
          const ci=Math.round(fs/23),cc=kq*31+ci,dx=fs-ci*23-(h2(cc,4,164)-0.5)*7,dy=v-(h2(cc,5,164)-0.5)*(b-6.5),rs=mn(7.6,b-1.2);
          if(abs(ci*23)<a-12&&h2(cc,6,164)<0.85&&hyp(dx/8.6,dy/rs)<1){gl2='Ganglion cell';   // a neuron: pale nucleus with a nucleolus, in basophilic cytoplasm
            const ex=1.6*(h2(cc,7,164)-0.5),rn=hyp(dx-ex,dy);
            if(rn<1.3){gE=0.4;gH=0.3+1.4*det(px,2,6)}else if(rn<4.2){gE=0.16;gH=0.07+0.55*line(abs(rn-3.8),0.4,px)}else{gE=0.6;gH=0.28}}
          else{const h0=oH;cellsN(x,y,px,10,0.3,1.9,2,0.2,166);gH+=oH-h0;oH=h0}}}}
    if(ge<1){if(gastric||ring)gastricMuscle(x,y,px,gg,tmp,s,g,mid,ring,gastric);
      else if(o.alt&&muc===mucEso){esophagealWall(x,y,px,gg,tmp,o,tm+tsm,s);
        if(abs(gg-tmp*0.55)>=9)foregutTone(px,gg<tmp*0.55)}
      else if(wf)wf(x,y,px,gg,tmp,o,tm+tsm,s);else if((gg<mid)!==o.axial)smusCoat(obOn?obT0:s,g,px,gg<mid?gg:gg-mid,(gg<mid?mid:tmp)-gg);else smusX(x,y,px)}
    if(ge>0){oE=mix(oE,gE,ge);oH=mix(oH,gH,ge);if(ge>0.5)gLab=gl2}
    if(crohn)ibdDeep(x,y,px,nm,s,g,tot,lift,o);
    return}
  // The bladder's outer connective tissue thins away where the neck meets the prostate.
  if(o.prostate&&tot-g>=tad*sstep(-0.7,0.3,sdf(o.prostate,x/1000,y/1000))){mbSh=o.sh;detrusorNeck(x,y,px,lace,o,g-tm-tsm,tmp-g+tm+tsm,tad);return}
  // Ask about a partial peritoneal covering only in the outer coat. The same answer
  // governs its name and the thin layer of mesothelium along its free surface.
  const se=o.sero&&(!o.seroAt||o.seroAt(x/1000,y/1000,muc)>0);
  const along=obOn?obT0:s;
  // Where the transverse mesocolon attaches, its fat lobules run into
  // the outer connective tissue without a mesothelial layer between.
  if(o.mesocolicAt){
    const w=o.mesocolicAt(x/1000,y/1000);
    if(w){
      const room=w*(38+102*vnoise(x/172,y/172,1144)+28*vnoise(x/48,y/48,1145))-(tot-g);
      if(room>0)fatLob(x,y,px,room);
      else{
        if(room> -15&&px<5){cgOn=1;cgA=0;cgB=-1;cgR=-room-4}
        // The arc-length coordinate wraps in the middle of the attachment.
        fibroL(along>o.sh.L*500?along-o.sh.L*1000:along,g,px,0.45);cgOn=0
      }
      gLab='Mesocolic connective tissue';return
    }
  }
  if(se&&tot-g<2.5){serosalFace(along,tot-g,px);return}
  gLab=se?'Serosa':muc===mucEso?'Adventitia':o.attachedName||'Adventitia';
  if(rg||o.advF){if(px<CELL_PX&&g-tm-tsm-tmp<14)cellEdge=true;fibro(x,y,px,0.45,165)}
  else{
    cgUp=g-tm-tsm-tmp;
    // Keep the parallel fibroblasts below the mesothelial row.
    if(se&&tot-g<15&&px<5){cgOn=1;cgA=0;cgB=-1;cgR=tot-g-5.8}
    const h=oH;fibroL(along,g,px,0.45);cgOn=0;cgUp=1e9;
    if(se&&px<1.5&&oH-h>0.96)gLab='Fibroblast nucleus'}
  if(crohn)ibdDeep(x,y,px,nm,s,g,tot,lift,o)
}
// A single row of flat cells on a free peritoneal surface. g measures
// inward from the surface, in µm. Keep the same coat at scanning power.
function serosalFace(s,g,px){
  let h=0.23;
  gLab=px<4?'Mesothelium':'Serosa';
  if(px<4){
    const i=floor(s/24),u=s-(i+0.5)*24-9*(h2(i,0,1143)-0.5);
    h=mix(h,0.05+nucl(u,g-1.25,4+1.3*h2(i,1,1143),0.92,1,0,px,1.98,0.18),det(px,1,4))}
  oH+=h;oE+=0.39;
}
// Match the light through the resolved muscle as nuclei and cell
// borders fade. The circular coat is cut across. In the body at
// 0.5 µm its mean is RGB 233/137/181, against 235/130/175 lengthwise.
function foregutTone(px,cross){
  const w=1-det(px,0.85,4.6);
  oH-=w*(cross?0.045:0.007);oE-=w*(cross?0.098:0.055)
}
// Inner oblique bundles are best developed in the proximal stomach and
// thin out towards the pyloric part. The plexus remains between the
// circular and longitudinal coats throughout, including at the pylorus.
function gastricMuscle(x,y,px,z,t,s,g,mid,ring,gastric){
  if(z>=mid){gLab='Longitudinal smooth muscle';smusCoat(s,g,px,z-mid,t-z);foregutTone(px,false);return}
  if(gastric&&z<t*0.32){
    const w=(1-sstep(0,0.85,gastricZone(s)))*sstep(0,7200,cardiaDepth(x,y));
    if(z<t*w*(0.22+0.15*(vnoise(s/960,g/250,1553)-0.5))){
      gLab='Oblique smooth muscle';smusL(0.866*s+0.5*g,0.866*g-0.5*s,px);foregutTone(px,false);return}}
  gLab=ring>0.5?'Pyloric sphincter':'Circular smooth muscle';smusX(x,y,px);foregutTone(px,true)
}
// The ureter is cut lengthwise. Longitudinal bundles lie inside the circular coat, and in the
// lower third outside it too. As the ureter passes through the detrusor the circular coat
// dwindles, leaving longitudinal fibres under the mucosa. There is no enteric plexus.
function ureterMuscle(x,y,px,g,w,o,tm,s){
  let up=g,low=w-g;
  if(y<883000){
    const lower=sstep(817000,838000,y),tunnel=sstep(873000,883000,y);
    const h=g/w,z=h+0.4*h*(1-h)*(vnoise(x/245,y/245,942)-0.5),a=0.46-0.14*lower,b=mix(1-0.28*lower,a,tunnel);
    if(z>=a&&z<b){if(px<CELL_PX&&mn(z-a,b-z)*w<5)cellEdge=true;gLab='Circular smooth muscle';smusX(x,y,px);return}
    if(z<a)low=(a-z)*w;else up=(z-b)*w}
  gLab='Longitudinal smooth muscle';smusCoat(s,g+tm,px,up,low)
}
// Seromucous glands. Lobules follow an irregular field rather than circles, and every acinus is kept or dropped whole from where its own
// centre lies, so no acinus is sliced by the lobule's outline or by a neighbouring layer.
let gaX=0,gaY=0,gaR=0,gaRb=0,gaDx=0,gaDy=0,gaI=0,gaJ=0,gaSer=false;   // (gaSer: every acinus serous)
function glandF(x,y){return 0.72*vnoise(x/360,y/360,153)+0.28*vnoise(x/120,y/120,154)}
function glandCell(x,y,thr,px){ // is (x,y) inside a rounded acinus of a gland lobule (field above thr)? leaves the acinus centre in (gaX,gaY)
  if(glandF(x,y)<thr-0.1)return false;
  voroB(x,y,38,0.8,155);const inr=cellInr(vI,vJ,38,0.8,155),ov=mx(0,vF-inr);gaRb=vB-0.6*ov*ov/inr;
  if(gaRb<9&&px<CELL_PX)cellEdge=true;   // (a nucleus of the tissue between the acini is whole or absent)
  if(gaRb<1.3)return false;
  gaX=x-vDx;gaY=y-vDy;gaR=vF;gaDx=vDx;gaDy=vDy;gaI=vI;gaJ=vJ;
  return glandF(gaX,gaY)>=thr;
}
// Is the acinus just found clear of the vessels of the submucosa (see subClear)? Neighbouring pixels mostly ask about the same one, so the last answer is kept.
let aqO=null,aqI=0,aqJ=0,aqP=0,aqAge=-1,aqM=0,aqE=0,aqF=0,aqD=0,aqN=0,aqT=false,aqYes=false;
function acinusClear(px,tonsil){
  if(gaI!==aqI||gaJ!==aqJ||px!==aqP||cellAge!==aqAge||tbTm!==aqM||tbEnd!==aqE||tbFA!==aqF||tbFD!==aqD||tbFM!==aqN||tbO!==aqO||tonsil!==aqT){
    aqI=gaI;aqJ=gaJ;aqP=px;aqAge=cellAge;aqM=tbTm;aqE=tbEnd;aqF=tbFA;aqD=tbFD;aqN=tbFM;aqO=tbO;aqT=tonsil;
    aqYes=subClear(gaX,gaY,cellInr(gaI,gaJ,38,0.8,155)+5,tonsil)}
  return aqYes
}
// Scattered mucous lobules of the esophageal glands proper. Test each
// acinus at its centre so it fits whole between muscularis mucosae and muscle.
function esophagealGland(x,y,px){
  if(!glandCell(x,y,0.69,px)||gaY<285000||gaY>564000)return false;
  const depth=sdf(tbO.sh,gaX/1000,gaY/1000)*1000;
  if(depth<tbTm+40||depth>tbEnd-40||!acinusClear(px,false))return false;
  glandDraw(x,y,px,true);
  if(gLab==='Mucous gland')gLab='Esophageal gland';
  return true
}
// The nuclei of an acinus lie along its outline, bm um inside it, seven to a profile. Each is a whole ellipse with its long side to the nearest wall: in a corner
// it moves in or shrinks until it fits. The outline is that of the lattice cell (i,j), its corners rounded as in glandCell. Worked out once for each
// acinus and kept, since every pixel of it asks.
const ACN=7;
let acKey=null,acVal=null,acSide=null;
function acinusRim(x,y,m,inr){   // depth of a point inside the outline
  let b=1e9;for(let p=0;p<m;p+=3){const d=acSide[p+2]-acSide[p]*x-acSide[p+1]*y;if(d<b)b=d}
  const o=mx(0,hyp(x,y)-inr);return b-0.6*o*o/inr
}
function acinusSet(at,i,j,size,jit,seed,bm,a,b){
  const h0=hi(i,j,seed),sx=((h0&65535)/65536-0.5)*jit,sy=((h0>>>16)/65536-0.5)*jit,inr=cellInr(i,j,size,jit,seed);let m=0;
  for(let v=-1;v<=1;v++)for(let u=-1;u<=1;u++)if(u||v){
    const h=hi(i+u,j+v,seed),dx=u+((h&65535)/65536-0.5)*jit-sx,dy=v+((h>>>16)/65536-0.5)*jit-sy,l=hyp(dx,dy);
    acSide[m++]=dx/l;acSide[m++]=dy/l;acSide[m++]=l*size/2}
  // Trace the line on which the nuclei lie, then set them at even steps along it, give or take.
  const N=40,X=acSide.subarray(40),r=[];let len=0,px=0,py=0;
  for(let k=0;k<=N;k++){
    const t=TAU*k/N,c=cos(t),s=sin(t);let z=size;
    // Where a ray from the middle comes within bm of a side, or of the rounding beyond the inscribed circle.
    for(let p=0;p<m;p+=3){const q=acSide[p]*c+acSide[p+1]*s,h=acSide[p+2]-bm;
      if(q>0.05){const f=h-inr*q,v=f>0?inr+inr/1.2*(sqrt(q*q+2.4*f/inr)-q):h/q;if(v<z)z=v}}
    const x=c*z,y=s*z;if(k)len+=hyp(x-px,y-py);X[2*k]=px=x;X[2*k+1]=py=y;r.push(len)}
  const sd=i*5+j,turn=h2(sd,3,91);
  for(let k=0,e=1;k<ACN;k++){
    const to=len*(k+0.5+0.42*(turn-0.5)+0.36*(h2(k,sd,91)-0.5))/ACN;while(e<N&&r[e]<to)e++;
    const f=(to-r[e-1])/mx(1e-6,r[e]-r[e-1]);let x=mix(X[2*e-2],X[2*e],f),y=mix(X[2*e-1],X[2*e+1],f);
    const E=1.2;let gx=acinusRim(x+E,y,m,inr)-acinusRim(x-E,y,m,inr),gy=acinusRim(x,y+E,m,inr)-acinusRim(x,y-E,m,inr);
    const l=hyp(gx,gy)||1;gx/=l;gy/=l;   // inwards
    const w=(h2(k,sd,92)-0.5)*a*0.5;x+=gx*w;y+=gy*w;
    let z=0.9+0.2*h2(k,sd,93),fit=false;
    for(let q=0;q<12&&!fit;q++){
      let low=1e9;
      for(let u=0;u<8;u++){const c=a*z*cos(u*PI/4),s=b*z*sin(u*PI/4),d=acinusRim(x+gx*c-gy*s,y+gy*c+gx*s,m,inr);if(d<low)low=d}
      if(low>=1.45)fit=true;else{const v=mn(0.7,1.5-low);x+=gx*v;y+=gy*v;if(q>6)z*=0.93}}   // (an acinus is drawn from 1.2 or 1.3 um inside the outline)
    const p=at+6*k;acVal[p]=x;acVal[p+1]=y;acVal[p+2]=gx;acVal[p+3]=gy;acVal[p+4]=a*z;acVal[p+5]=b*z}
}
function acinusN(dx,dy,i,j,size,jit,seed,bm,a,b,px,dens,ves){
  if(!acKey){acKey=new Float64Array(256*4).fill(1e9);acVal=new Float32Array(256*6*ACN);acSide=new Float64Array(40+82)}
  const s=(i+37*j)&255,k=s*4,at=s*6*ACN;   // (a row of a tile can cross more than thirty)
  if(acKey[k]!==i||acKey[k+1]!==j||acKey[k+2]!==seed||acKey[k+3]!==bm){acinusSet(at,i,j,size,jit,seed,bm,a,b);acKey[k]=i;acKey[k+1]=j;acKey[k+2]=seed;acKey[k+3]=bm}
  let n=0,m=0;
  for(let p=at;p<at+6*ACN;p+=6){const u=dx-acVal[p],v=dy-acVal[p+1];if(u*u+v*v>25+4*px)continue;
    const h=nucl(u,v,acVal[p+4],acVal[p+5],acVal[p+2],acVal[p+3],px,dens,ves);if(h>n){n=h;m=nM}}
  nM=m;return n
}
function glandDraw(x,y,px,mucous){
  const r=gaR,rim=0.25*sstep(3.2,1.3,gaRb)*det(px,0.6,3);
  if(r<2.5){gLab='Gland lumen';oE+=0.05;return}
  // (Once its nuclei are too small to draw, an acinus is the one tone that passes the light they and their cytoplasm did: measured.)
  const w=det(px,1.5,5);
  if(mucous||!gaSer&&h2(gaI,gaJ,156)<0.25+0.6*vnoise(gaX/170,gaY/170,158)){gLab='Mucous gland';oE+=mix(0.156,0.14*(1+0.5*(vnoise(x/2.2,y/2.2,157)-0.5))+rim,w);oH+=0.1+mix(0.098,w?acinusN(gaDx,gaDy,gaI,gaJ,38,0.8,155,2.6,1.3,3.2,px,1.9,0.2):0,w)}
  else{gLab='Serous gland';oE+=0.7;oH+=0.25+mix(0.135,w?acinusN(gaDx,gaDy,gaI,gaJ,38,0.8,155,5,2.4,2.4,px,1.8,0.4):0,w)}
}
function respCartD(s,zs,P,tsm){const kq=s/P,fs=(kq-floor(kq)-0.5)*P,hy=(tsm-420)/2,rr=380,qx=abs(fs)-(P*0.36-rr),qy=abs(zs-(210+hy))-(hy-rr);return hyp(mx(qx,0),mx(qy,0))+mn(mx(qx,qy),0)-rr}
let glTh=0.5;   // how much of an airway's wall is gland: the level of the lobule field above which there are acini (1: none)
function respGland(x,y,px,o,tm,tsm,g,s,rg){ // glands of an airway's wall: from the deep lamina propria through the submucosa, and (where there are rings, rg) out between the cartilages
  const c=o.cS||0;   // (where along the wall the rings are counted from)
  if(px>=12){if(glandF(x,y)<glTh||g<tm-50||g>tm+tsm-60||rg&&respCartD(s-c,g-tm,o.cP,tsm)<35)return false;gLab='Seromucous glands';oE+=GLE;oH+=GLH;return true}
  if(!glandCell(x,y,glTh,px))return false;
  const gs=sdf(o.sh,gaX/1000,gaY/1000)*1000;
  if(gs<tm-75||gs>tm+tsm-45)return false;
  if(rg?gs>tm+110&&respCartD(sarc(o.sh,gaX/1000,gaY/1000)*1000-c,gs-tm,o.cP,tsm)<30:!acinusClear(px,false))return false;
  glandDraw(x,y,px);return true;
}
// Squamous lining of an airway, or of the pharynx where it shares the airway's wall: as in the pharynx, but towards the next region of the tube (arcD)
// its cellular lamina propria eases into the fibrous one of the airway.
function mucSqA(t,gm,px,x,y){if(gm<0){gLab='Lumen';return}if(squamous(t,gm,px))return;gLab='Lamina propria';
  laminaTo(x,y,px,sstep(2,0,arcD),0.45,151)}
// what lies under the mucosa of an airway that has no rings: lamina propria, with glands as blots from far off (close to, they are the wall's own: gl)
function airSub(x,y,px,zs,t){if(px>=40&&glands(x,y,px,glTh))return true;gLab='Lamina propria';fibro(x,y,px,0.45+0.05*sstep(0,200,zs)*sstep(t,t-200,zs),162);return true}   // (the same fibres as a ringed wall's submucosa, so the two run on)
let tdG=0,tdGm=0,tdFA=0,tdJ=0,tdO=0,tbO=null,tbFA=0,tbFD=0,tbFS=false,tbFM=1,tbTm=0,tbEnd=0,tbCr=null,tbCk=0;
// Crypts stand at uneven intervals along a wall (C.P apart, C.D deep, C.r wide; k: how far developed). For a point s along the wall and g below its
// surface: cyD, its distance from the lining of the nearest crypt (negative in the crypt's lumen), and cyT, how far along the wall that lining lies if
// the surface is followed over the lip and down the crypt, so that the epithelium runs on round the corner without a break.
let cyD=1e9,cyT=0,cyR=0;
function cryptAt(C,s,g,k){
  const k0=floor(s/C.P);cyD=1e9;
  for(let j=k0-1;j<=k0+1;j++){if(h2(j,3,C.seed)>0.88)continue;
    const D=C.D*(0.7+0.6*h2(j,1,C.seed))*k;if(D<220)continue;
    const sc=(j+0.5+0.5*(h2(j,0,C.seed)-0.5))*C.P,r=C.r*(0.8+0.5*h2(j,2,C.seed)),a=abs(s-sc),b=g-(D-r),d=b<0?a-r:hyp(a,b)-r;
    if(d<cyD){cyD=d;cyR=r;cyT=sc+(s<sc?-1:1)*(b<0?r+g:D+r*atan2(b,a))}}
}
function sAlong(o,x,y){const s=sarc(o.sh,x/1000,y/1000)*1000;return o.sK?sKs(o.sK,s):s}   // distance along a tube's outline (um), as its patterns count it
function sKs(k,s){let r=s;for(let i=0;i<k.length;i+=2)if(s>k[i])r=s-k[i+1];return r}   // (o.sK: pairs of a place on the outline and the length to take off beyond it, the places in order: see the tube)
// Lymphoid tissue in the wall of a tube is drawn as a lymph node's is: one lattice of cells, each taking its kind (lymphocyte of the mantle, larger paler
// cell of a germinal centre, lymphocyte of the tissue between follicles, or nothing) from where its own centre lies. So a follicle's outline, the edge of
// its germinal centre and the edge of the tissue itself are ragged, cell by cell, and no cell is cut. Towards its edge the tissue thins out among the
// fibres of the wall. From far off it is the mean of all this, with soft edges.
let lwB=0,lwT=0,lwF0=0,lwF1=0,lwTon=false,lwCx=0,lwCy=0,lwRp=110,lwEnd=1e9,lwOwn=null;   // (lwRp: over how many um the tissue thins out towards its edge; lwEnd: the last y at which a cell has room;
  // LY.sq: a follicle drawn out along x, as its caller gives Lx; lwOwn: the share of the cells that stand at a place, where the caller has a rule of its own)
// How far the layer of a tonsil has come in at a place, from 0 at the edge of its region to 1 (o.tonsilArc: mm from that edge). A gland or a vessel asks at its middle.
function tonsilK(x,y){return sstep(0,2.4,tbO.tonsilArc(x/1000,y/1000))}
function tonsilZ(x,y){ // depth (um) of any point below the lamina propria of a tonsil's lining: under the surface, under a fold of it, or beside a crypt
  tubeDepth(tbO,x,y,tbFA);const g0=tdG+mn(0,tdJ);let g=tdGm+mn(0,tdJ),tmM=tbTm;
  if(tbCr){cryptAt(tbCr,sAlong(tbO,x,y),g0,tbCk);if(cyD<g0+120){const h=mx(0,1-abs(g0-cyD)/90);g=mn(g0,cyD)-h*h*22;tmM=tbTm*mix(1,0.62,sstep(110,430,g0))}}
  return g-tmM}
function lwEdge(x,y){ // um inside the lymphoid tissue (negative outside it), at any point: a follicle with a thin corona, or the layer of a tonsil
  if(lwTon===2)return gutBorder(x-lwCx,y,LY.R*lyO(x,y)-hyp(x-lwCx,y-lwCy));
  if(!lwTon)return LY.R*lyO(x,y)-hyp((x-lwCx)*LY.sq,y-lwCy)+40;
  const zt=tonsilZ(x,y),zb=tbCr?zt:tdG+mn(0,tdJ)-tbTm;return mn(zt-6,lwT*(lwF0+lwF1*vnoise(x/420,y/420,623))-zb)}
function lwAt(x,y,dx,dy,i,j,px){ // one cell
  if(LY.mOn&&hyp(LY.mX-dx,LY.mY-dy)<10.5)return 0;
  const sx=x-dx,sy=y-dy;
  if(sy>lwEnd)return 0;
  let p=1;
  if(lwOwn!==null){p=lwOwn(sx,sy);if(h2(i,j,173)>=p)return 0}
  else if(lwB<130){const b=lwEdge(sx,sy)+16*(h2(i,j,172)-0.5);if(b<=0||h2(i,j,173)>0.3+0.7*sstep(0,lwRp,b))return 0}
  const h=lyCell(dx,dy,i,j,LY.near?LY.R*lyO(sx,sy)-hyp((lwCx-sx)*LY.sq,lwCy-sy):LY.f,LY.gc,px,0);
  return p<0.9&&cellEdge&&(h>0||cellTry)&&x===gX&&!cellAsk(i,j,169,dx,dy,2.8,2.8,1,0)?0:h}   // (a thin scatter of cells leaves out those that something else would cut)
function lymphWall(x,y,px,f,gc,R,Lx,Ly,b){ // f: um inside the outline of the follicle here (very negative if none); gc: how deep in it the germinal centre begins; b: um inside the tissue
  const wp=sstep(-25,15,f),g2=sstep(gc-15,gc+15,f),mH=mix(mix(0.44,0.56,wp),0.26,g2),E=0.28-0.03*wp+0.05*g2,eb=sstep(-20,25,b),dn=eb*(lwOwn!==null?lwOwn(x,y):0.3+0.7*sstep(0,lwRp,b));
  if(eb<1){const e0=oE,h0=oH;
    if(lwTon===2){gLab=y<lwT?'Lamina propria':'Submucosa';fibro(gX,gY,px,0.4,161)}
    else{submucosa(x,y,px,false,lwTon===true);if(gLab!=='Submucosa')return}oE=e0+mix(oE-e0,E,eb);oH=h0+(oH-h0)*(1-eb)}else oE+=E;   // (under its edge, the wall's own fibres; a vessel there stands clear)
  if(b>0)gLab=f>gc?'Germinal centre':f>0?(gc<1e8?'Mantle zone':'Lymphoid follicle'):'Diffuse lymphoid tissue';
  if(px>5){oH+=mH*dn;return}
  LY.f=f;LY.near=f>-150&&(f<70||abs(f-gc)<50);LY.Lx=Lx;LY.Ly=Ly;LY.R=R;LY.gc=gc;lwB=b;lwCx=x-Lx/LY.sq;lwCy=y-Ly;
  const hm=b>30?lyMacro(x,y,px,f):0,w=det(px,1.5,5);LY.mOn=LY.mOn&&b>30;
  voro2(x,y,6.6,0.9,169);const d2=vF2,bx=wDx,by=wDy,bi=wI,bj=wJ;
  let H=lwAt(x,y,vDx,vDy,vI,vJ,px);if(d2<3.7){const h=lwAt(x,y,bx,by,bi,bj,px);if(h>H)H=h}
  oH+=mix(mH*dn,H+hm,w);
}
// A tonsil in the wall of the pharynx: lymphoid follicles side by side under the epithelium, in diffuse lymphoid tissue, with glands in the connective
// tissue beneath. The layer of lymphoid tissue comes in gradually from the edge of the region (arcD), and each follicle is as large as its place allows.
function tonsilSub(x,y,px,zs,t){
  // (where there are crypts, zs is the depth below their lining too, so the lymphoid tissue wraps each crypt; the layer is then thinner)
  const k=sstep(0,2.4,arcD),cq=tbCr?tbCk:0,f0=0.6-0.2*cq,f1=0.22-0.06*cq,T=t*(f0+f1*vnoise(x/420,y/420,623))*k;   // (the deep edge of the lymphoid tissue is uneven)
  if(zs>T+20){ // beneath it: glands, each acinus whole and clear of the lymphoid tissue, in the wall's ordinary submucosa
    const thr=1-0.55*k;
    if(px>=12){if(glandF(x,y)<thr)return false;gLab='Seromucous glands';oE+=GLE;oH+=GLH;return true}
    const kc=glandCell(x,y,thr-0.03,px)?tonsilK(gaX,gaY):0;
    if(glandF(gaX,gaY)<1-0.55*kc||!kc)return false;
    tubeDepth(tbO,gaX,gaY,0);let zc=tdG+mn(0,tdJ)-tbTm;if(zc>t-45)return false;
    if(tbCr){cryptAt(tbCr,sAlong(tbO,gaX,gaY),tdG,tbCk);zc=mn(zc,cyD-tbTm)}
    if(zc<t*(f0+f1*vnoise(gaX/420,gaY/420,623))*kc+65||!acinusClear(px,true))return false;
    glandDraw(x,y,px);return true}
  voroB(x,y,1150,0.55,621);const r=vF,Lx=vDx,Ly=vDy,inr=cellInr(vI,vJ,1150,0.55,621),cx=x-vDx,cy=y-vDy;tubeDepth(tbO,cx,cy,0);
  let dc=tdG+mn(0,tdJ)-tbTm;if(tbCr){cryptAt(tbCr,sAlong(tbO,cx,cy),tdG,tbCk);dc=mn(dc,cyD-tbTm)}   // (a follicle keeps clear of the crypts as well)
  const R=mn(mn(inr-20,dc-25),t*(f0+f1*vnoise(cx/420,cy/420,623))*k-dc-40),Rn=R*0.82;
  lwTon=true;lwRp=110;lwT=t*k;lwF0=f0;lwF1=f1;lwCx=cx;lwCy=cy;LY.R=Rn;
  const b=px>8&&!tbFA?mn(zs-6,T-zs):lwEdge(x,y);
  lymphWall(x,y,px,R>=120?Rn*lyO(x,y)-r:-1e9,R>170?Rn*0.45:1e9,Rn,Lx,Ly,b);return true}
// The tube at the point being drawn: the height of its folds and its slope before they are fitted to the room there is, whether that is done smoothly (see foldRoom),
// how close together the folds lie, and the depths at which the submucosa begins and ends.
function tubeHere(o,fA,slope,smooth,fm,tm,end){tbO=o;tbFA=fA;tbFD=slope;tbFS=smooth;tbFM=fm;tbTm=tm;tbEnd=end}
// Depth of any point below the lumen surface of a tube (tdG) and below its folded mucosal surface (tdGm), as tube() finds it. fA: the height of its folds before
// that is fitted to the room there is (the result is left in tdFA).
function tubeDepth(o,x,y,fA){
  let g=sdf(o.sh,x/1000,y/1000)*1000,sO=-1;
  if(o.ob){const on=obOn;if(obPlace(o,x/1000,y/1000,g/1000)){g=obG*1000;fA=mn(fA,obFm);sO=obUu}obOn=on}   // (one that leaves the plane: see obSet)
  tdG=g;tdGm=g;tdFA=0;tdJ=1e9;tdO=1e9;   // tdJ: how much nearer this tube's lumen is than that of any tube it opens into (small at their junction)
  // tdO: at least how far the point lies from the wall of a thin tube that runs through this one's (J.own: the ampulla through the papilla), which
  // holds what is nearer its lumen than this one's, as far as J.ext from it
  if(o.mrg)for(let i=0;i<o.mrg.length;i++){const J=o.mrg[i],X=x/1000,Y=y/1000;if(J.bx&&(X<J.bx[0]||Y<J.bx[1]||X>J.bx[2]||Y>J.bx[3]))continue;const gj=sdf(J.sh,X,Y)*1000;if(gj<(J.sh.band-0.1)*1000&&gj-g<tdJ)tdJ=gj-g;if(J.own){const e=mx(gj-J.ext*1000,(gj-g)/2);if(e<tdO)tdO=e}}
  if(o.lining)tdGm=1000*sdf(o.lining,x/1000,y/1000);
  else if(fA){
    const s0=sO>=0?sO:sarc(o.sh,x/1000,y/1000)*1000,s=o.sK?sKs(o.sK,s0):s0;let slope=0;
    if(o.sh.poly){fA=foldRoom(o,s0,fA,tbFD,tbFS);slope=foldD}
    const u=s*tbFM/o.fP,ph=TAU*u+2.4*vn1pd(u*0.5,o.fN/2,o.seed),q=0.5+0.5*sin(ph),k=o.fK||1,p=q**k,fd=fA*k*q**(k-1)*0.5*cos(ph)*(TAU+1.2*vnD)*tbFM/o.fP+slope*p,
      rel=g<0?foldRel(o,x/1000,y/1000,sO>=0?sarc(o.sh,x/1000,y/1000)*1000:s0):1;
    tdFA=fA;tdGm=(g+fA*p*rel)/sqrt(1+fd*fd*rel*rel)}
}
