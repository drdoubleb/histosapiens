// ===== medical kidney disease: what each one does to the tuft =====
// The layout of 04b_tissues_tuft.js stays, so that a loop can be compared with Normal at the same place. A rule changes it here:
//   lay(T,S,D)    the sites S of a tuft T, once they have settled (D: a row of random numbers of its own). T.sick stays 0 in a tuft that is spared.
//   stalk, loop   the cells of a stalk and of a capillary, in place of the normal ones
//   far           the tuft from far off: eosin, hematoxylin, red cells and name, or null in one that looks normal. mark: how much of each renal
//                 stain it takes up there (PAS, silver, IgG, IgA, C3). Both are the mean of the near view, as tools/farfine.js measures it.
//   silver, glow  what silver (and PAS) and immunofluorescence show beyond the common rules
//   names         the parts, as the slide names them. vessels: hyaline in both arterioles, or in the afferent one only
// The electron microscope reads the same T (08gn_em.js).
function tuftSelect(){
  tfRule=null;
  for(const id in TUFT_RULES)if(pathOn(id)){tfRule=TUFT_RULES[id];break}
}
// Put n cells into a round of radius r about (x,y), whole and clear of each other. inside() judges the point last looked up by tuftField.
function crowd(T,D,x,y,r,n,size,add,free,kind,dens,inside){
  let done=0;
  for(let k=0;k<n*7&&done<n;k++){
    const t=D()*TAU,d=sqrt(D())*mx(0,r-size*0.75),X=x+d*cos(t),Y=y+d*sin(t),a=size*(0.86+0.28*D());
    let ok=free(X,Y,a*0.94);
    for(let m=0;m<6&&ok;m++){tuftField(T,X+a*cos(m*PI/3),Y+a*sin(m*PI/3));ok=inside()}
    if(!ok)continue;
    add(X,Y,a,a*(0.72+0.24*D()),D()*PI,kind,dens*(0.92+0.16*D()),kind===5?0.24:0.28);done++}
  return done
}
const inStalk=()=>tfC>0.15&&tfF< -0.75;
// The tuft whose center lies nearest the guided fields shows each lesion well.
const TUFT_RULES={
  // Light microscopy is normal. Only the feet of the podocytes are lost.
  mcd:{matrix:0,names:{},far:()=>null,lay(T){T.eff=1}},
  membranous:{
    matrix:0.02,em:{spikes:true},names:{wall:'Thickened capillary wall'},
    far:()=>[0.277,0.093,0.02,'Membranous nephropathy'],mark:[0.098,0.057,0.099,0,0.034],
    lay(T){T.sick=1;T.eff=1;T.gbm=0.38;T.out=0.72},
    part:p=>p==='Glomerular capillary wall'?'Thickened capillary wall':p,
    // Spikes of membrane stand between the unstained deposits.
    silver(x,y,px,u,v,m,T){
      if(px>0.6||tfF<0||tfF>1)return m;
      // The same spikes as under the electron microscope. Light makes them a little broader.
      const O=emSet(T).gbm;if(!emLook(O,u,v)||emQ<0)return m;
      const q=emQ,part=gLab,d=emSpikes(x,y,0.3,O,q,emS,emI,O.room[emK]);gLab=part;
      // Most stand free like hairs. In places they have closed over the deposits.
      return mix(m,d<0||q>emTop*(vnoise(emS*0.7,emI,2321)>0.7?0.92:0.70)?0:mx(m*sstep(0.14,0,q),aa(0.10-emSpike,px+0.12)),det(px,0.25,0.6))},
    glow:(x,y,px,T,F)=>renalStain===4?0:(renalStain===3?1:0.55)*grains(x,y,px,F-0.38,0.52,0.85,2322,renalStain===3?0.98:0.6)},
  'iga-nephropathy':{
    matrix:0.08,em:{lumps:0.95},names:{},
    far:()=>[0.212,0.116,0.02,'IgA nephropathy'],mark:[0.115,0.068,0.022,0.095,0.058],
    lay(T,S,D){
      T.sick=0.6+0.4*h2(T.i,T.j,2323);
      for(const q of S)if(q.mes)q.r+=(2.0+2.6*D())*T.sick;
      tuftSettle(S,T.R,T.flat,T.pole,8)},
    stalk(T,D,x,y,r,add,free){crowd(T,D,x,y,r+1.4,3+Math.round((r-3.6)*(0.7+0.9*D())),2.6,add,free,1,1.95,inStalk)},
    part:p=>p==='Mesangium'?'Mesangial hypercellularity':p,
    glow:(x,y,px,T,F,C,stalk)=>{
      const g=renalStain===4?1:renalStain===5?0.6:0.22;
      return g*c01(stalk*(0.55+1.1*(vnoise(x/2.1,y/2.1,2324)-0.32)+0.5*(vnoise(x/0.8,y/0.8,2325)-0.5)*det(px,0.6,2))+0.20*line(abs(F+0.2),0.5,px+0.3)*sstep(9,0,tfM))}},
  'diabetic-nephropathy':{
    matrix:0.20,vessels:true,em:{few:0.25},names:{nodule:'Kimmelstiel–Wilson nodule',hyaline:'Hyalinosis',scar:'Global sclerosis'},
    far:()=>[0.371,0.106,0.02,'Diabetic nephropathy'],mark:[0.238,0.133,0.051,0,0],
    lay(T,S,D){
      T.sick=1;T.gbm=0.9;
      // Nodules form in the stalks of some lobules and push the loops to their edge. The others only broaden.
      const nodular=h2(T.i,T.j,2326)<0.72||tuftShown(T),big=[];
      for(let l=0;l<8;l++){
        const own=S.filter(q=>q.l===l&&!q.held),mes=own.filter(q=>q.mes),k=D(),z=D(),w=D();
        if(own.length<6||!nodular||k>0.62||!mes.length)continue;
        let x=0,y=0;for(const q of own){x+=q.x/own.length;y+=q.y/own.length}
        for(const q of mes){x+=(q.x-x)*0.12;y+=(q.y-y)*0.12}
        big.push({x,y,r:mn(13+11*z,4.7*sqrt(own.length)),l,a:0.12*w,b:0.05*(z-0.5),t:TAU*w,mes:true,nod:true,with:-1,held:true,out:0})}
      const drop=new Set();
      for(const n of big)for(const q of S)if(!q.held&&q.l===n.l&&hyp(q.x-n.x,q.y-n.y)<(q.mes?n.r+1:0.62*n.r+1.5))drop.add(q);
      for(const q of drop)if(q.with>=0)for(const p of S)if(p!==q&&S[q.with]===p)p.with=-1;
      const kept=S.filter(q=>!drop.has(q)),at=new Map(kept.map((q,k)=>[q,k]));
      for(const q of kept)q.with=q.with>=0&&at.has(S[q.with])?at.get(S[q.with]):-1;
      S.length=0;S.push(...kept,...big);
      for(const q of S)if(q.mes&&!q.nod)q.r+=1.2+2.2*D();else if(!q.mes){
        if(D()<0.075&&!q.held)q.fill=FILL.hyaline;
        q.r*=0.93}
      // A dilated loop beside a nodule
      if(big.length){const n=big[0];let b=null,d=1e9;for(const q of S)if(!q.mes&&!q.held&&q.l===n.l){const e=hyp(q.x-n.x,q.y-n.y);if(e<d){d=e;b=q}}if(b&&b.with<0){b.r+=3.4;b.fill=0}}
      tuftSettle(S,T.R,T.flat,T.pole,26);
      for(const n of big)for(const q of S)if(!q.mes){const d=hyp(q.x-n.x,q.y-n.y)-n.r;if(d<0.72*q.r)q.r=mx(2.6,mn(q.r,d/0.72))}},
    stalk(T,D,x,y,r,add,free){
      if(r<7.4){crowd(T,D,x,y,r,1+floor(1.5*D()),2.55,add,free,1,1.85,inStalk);return}
      for(let k=0,n=floor(r*0.36);k<n;k++){ // the few nuclei of a nodule lie towards its edge
        const t=TAU*(k+0.7*D())/n,d=r-2.2-2.6*D()*D(),X=x+d*cos(t),Y=y+d*sin(t);
        tuftField(T,X,Y);if(inStalk()&&free(X,Y,2.8))add(X,Y,2.5+0.5*D(),1.5+0.5*D(),t+PI/2,1,1.95,0.22)}},
    part:p=>p==='Mesangium'?'Expanded mesangium':p==='Glomerular capillary wall'?'Thickened basement membrane':p,
    glow:(x,y,px,T,F)=>renalStain===3?0.30*line(abs(F+0.45),0.55,px+0.2):0},
  fsgs:{
    matrix:0.05,names:{scar:'Segmental sclerosis',hyaline:'Hyalinosis',foam:'Foam cell'},
    spared:(i,j)=>!(i===tfShowI&&j===tfShowJ)&&h2(i,j,2327)>0.42,
    far(i,j){return this.spared(i,j)?null:[0.235,0.085,0.02,'Focal segmental glomerulosclerosis']},
    mark:[0.130,0.074,0,0,0.01],
    lay(T,S,D){
      T.eff=1;
      if(this.spared(T.i,T.j))return;
      T.sick=1;
      // One lobule at the edge of the tuft collapses and sticks to the capsule.
      const seen=new Map();for(const q of S)if(q.l&&!q.held){const e=seen.get(q.l)||[0,0,0];e[0]+=q.x;e[1]+=q.y;e[2]++;seen.set(q.l,e)}
      const lob=[...seen.keys()].filter(l=>seen.get(l)[2]>7&&abs(seen.get(l)[0]/seen.get(l)[2])<0.45*T.R);
      const l=lob.length?lob[floor(D()*lob.length*0.999)]:1,m=seen.get(l)||[1,0,1],X=m[0]/m[2],Y=m[1]/m[2],a=hyp(X,Y*T.flat)||1;
      T.adhere=l;
      for(const q of S)if(q.l===l){
        q.x+=X/a*9;q.y+=Y/a*9;q.r*=q.mes?1.12:0.9;q.with=-1;
        // Most loops have collapsed into the matrix. Some hold hyaline or foam cells.
        const k=D();if(!q.mes&&!q.held)if(k<0.2)q.fill=FILL.hyaline;else if(k<0.31){q.fill=FILL.foam;q.r+=1}else if(k<0.93)q.mes=true}
      const u=X/a,v=Y/a*T.flat;
      for(let k=-1;k<=1;k++){ // the adhesion
        const t=atan2(v,u)+k*0.09,R=T.R+1.5;
        S.push({x:R*cos(t),y:R*sin(t)/T.flat,r:6.6-1.3*abs(k),a:0.1,b:0.02,t:k,l,mes:true,with:-1,held:true,out:0})}
      tuftSettle(S,T.R*1.02,T.flat,T.pole,10)},
    stalk(T,D,x,y,r,add,free){tuftField(T,x,y);if(tfL!==T.adhere||D()<0.45)crowd(T,D,x,y,r,1+floor(1.4*D()),2.5,add,free,1,1.85,inStalk)},
    part:p=>p,
    glow:(x,y,px,T,F,C,stalk,dep,solid,what)=>renalStain===5&&solid?0.6*solid*(what===FILL.hyaline?1:0.35)*(0.5+vnoise(x/1.4,y/1.4,2328)):0},
  pign:{
    matrix:0.03,em:{humps:true,lumps:0.3},names:{pmn:'Neutrophil',mono:'Endocapillary hypercellularity'},
    far:()=>[0.275,0.252,0.02,'Infection-related glomerulonephritis'],mark:[0.098,0.059,0.056,0,0.090],
    lay(T,S,D){
      T.sick=1;T.tight=0.45;
      for(const q of S){q.r+=q.mes?1.1:0.7+0.9*D();q.out=0;if(!q.mes)q.fill=D()<0.93?FILL.cells:0}
      tuftSettle(S,T.R*1.02,T.flat,T.pole,14)},
    stalk(T,D,x,y,r,add,free){crowd(T,D,x,y,r+0.4,2+floor(1.9*D()),2.6,add,free,1,1.9,inStalk)},
    loop(T,D,x,y,r,g,add,free){
      if(!T.fill[g])return false;
      const n=mx(1,Math.round(r*r/13));
      for(let k=0;k<n;k++){
        const pmn=D()<0.46;
        crowd(T,D,x,y,r-0.2,1,pmn?2.75:2.45+0.4*D(),add,free,pmn?4:5,1.85,()=>tfC< -0.55)}
      return D()<0.8},
    part:p=>p==='Glomerular capillary'?'Endocapillary hypercellularity':p,
    // Coarse grains along the walls and in the stalks, a starry sky
    glow:(x,y,px,T,F,C,stalk)=>renalStain===4?0:(renalStain===5?1:0.62)*c01(grains(x,y,px,F-0.25,0.75,1.65,2329,0.74)+0.85*stalk*sstep(0.55,0.75,vnoise(x/1.5,y/1.5,2330)))},
  // Lobules full of cells, and walls split in two by mesangial cells that grow in beneath the endothelium
  mpgn:{
    matrix:0.05,split:true,em:{split:true,lumps:0.7},names:{inn:'Double contour',pmn:'Endocapillary hypercellularity',mono:'Endocapillary hypercellularity'},
    far:()=>[0.307,0.147,0.02,'Membranoproliferative glomerulonephritis'],mark:[0.148,0.088,0.092,0,0.131],
    lay(T,S,D){
      T.sick=1;T.gbm=0.34;T.eff=0;
      for(const q of S)if(q.mes)q.r+=2.0+2.4*D();else{
        const k=D(),z=D();
        if(k<0.84)q.inn=0.8+0.9*z;
        if(k>0.56&&k<0.88)q.fill=FILL.cells;
        q.r=q.r*0.93+0.4}
      if(tuftShown(T)){ // the wall of the guided field
        let b=null,d=1e9;for(const q of S)if(!q.mes){const e=hyp(q.x+68.8,q.y+35.5);if(e<d){d=e;b=q}}
        b.inn=1.25;b.fill=0;b.held=true;
        for(const q of S)if(!q.mes&&q!==b&&hyp(q.x-b.x,q.y-b.y)<17)q.held=true}   // so that it stays the same loop
      for(let a=0;a<S.length;a++){const b=S[a].with;if(b>a){S[b].fill=S[a].fill;S[b].inn=S[a].inn}}
      tuftSettle(S,T.R*1.025,T.flat,T.pole,26,5.5)},
    stalk(T,D,x,y,r,add,free){crowd(T,D,x,y,r+0.8,4+floor(2.6*D()),2.5,add,free,1,1.95,inStalk)},
    loop(T,D,x,y,r,g,add,free){
      const room=0.6+1.3*T.inn[g];
      if(T.fill[g]!==FILL.cells)return D()<0.35;
      for(let k=0,n=mx(1,Math.round(r*r/20));k<n;k++){const pmn=D()<0.3;crowd(T,D,x,y,r-0.6,1,pmn?2.85:2.4,add,free,pmn?4:5,1.9,()=>tfC< -room)}
      return true},
    part:p=>p==='Mesangium'?'Mesangial hypercellularity':p==='Glomerular capillary wall'?'Double contour':p,
    // Granular, along the inner side of the walls and in the stalks. C3 is as strong as IgG or stronger.
    glow:(x,y,px,T,F,C,stalk)=>renalStain===4?0:(renalStain===5?1:0.68)*c01(1.05*grains(x,y,px,F+0.75,0.62,1.15,2432,0.82)+0.6*stalk*sstep(0.45,0.68,vnoise(x/1.6,y/1.6,2433)))},
  // Anti-GBM disease: linear IgG, breaks in the membrane, fibrin and crescents
  crescentic:{
    matrix:0.02,em:{breaks:true},names:{crescent:'Cellular crescent',fibrin:'Fibrinoid necrosis',scar:'Segmental sclerosis',pmn:'Neutrophil'},
    spared:(i,j)=>!(i===tfShowI&&j===tfShowJ)&&h2(i,j,2426)<0.2,
    far(i,j){return this.spared(i,j)?null:[0.232,0.137,0.03,'Crescentic glomerulonephritis']},
    mark:[0.073,0.039,0.073,0,0.022],
    lay(T,S,D){
      if(this.spared(T.i,T.j))return;
      // Many crescents close the whole circle. The others fill one side and leave the pole alone.
      const shown=tuftShown(T),k=shown?1:h2(T.i,T.j,2427),z=h2(T.i,T.j,2428);
      crescentLay(T,S,D,k<0.5?{a:PI*(0.4+1.2*z),half:PI*1.001,t:T.R*(0.40+0.12*D()),base:0.5}:
        shown?{a:PI*0.5,half:1.60,t:46,base:0}:{a:PI*(0.45+1.1*z),half:1.1+0.7*D(),t:T.R*(0.32+0.14*D()),base:0})},
    stalk(T,D,x,y,r,add,free){crowd(T,D,x,y,r,1+floor(1.3*D()),2.35,add,free,1,1.9,inStalk);if(D()<0.12)crowd(T,D,x,y,r+2,1,2.8,add,free,4,1.95,inStalk)},
    after:crescentCells,
    part:p=>p,
    // A smooth ribbon of IgG along every membrane, with less C3
    glow:(x,y,px,T,F)=>renalStain===4?0:renalStain===3?line(abs(F+0.18),0.34,px+0.16):0.42*grains(x,y,px,F+0.15,0.5,0.95,2429,0.7)},
  // Too little blood reaches some of the glomeruli that are not yet solid (08hns.js). Their loops shrink back and their walls wrinkle.
  nephrosclerosis:{
    matrix:0.03,vessels:'afferent',names:{},
    far:(i,j)=>hnKind(i,j)===1?[0.26,0.10,0.01,'Ischemic glomerulus']:null,mark:[0.16,0.09,0,0,0],
    lay(T,S,D){
      if(hnKind(T.i,T.j)!==1)return;
      T.sick=1;T.gbm=0.5;T.wave=0.36;T.tight=1.5;
      // Every lobule shrinks towards the hilum by a share of its own.
      const hub=0.42*T.R,by=[];for(let l=0;l<9;l++)by.push(0.60+0.24*D());
      for(const q of S)if(!q.held){const k=by[q.l];q.x=hub+(q.x-hub)*k;q.y*=k;q.r*=q.mes?1.0:0.60+0.22*D();q.a*=1.8;q.b*=1.6}
      tuftSettle(S,T.R*0.95,T.flat,T.pole,9,3.2)},
    part:p=>p==='Glomerular capillary wall'?'Wrinkled basement membrane':p,
    glow:()=>0},
  // Clots in the loops next to the hilum, or a tuft that has collapsed behind closed vessels (08mht.js). The endothelium has lifted off the membrane.
  'malignant-hypertension':{
    matrix:0.02,vessels:'necrosis',pale:0.17,em:{fluff:true},names:{inn:'Subendothelial widening',fibrin:'Fibrin thrombus'},
    far(i,j){const k=mhTuft(i,j);return k?k===1?[0.24,0.105,0.005,'Ischemic glomerulus']:[0.27,0.10,0.03,'Glomerulus with thrombi']:null},mark:[0.112,0.070,0,0,0],
    lay(T,S,D){
      const k=mhTuft(T.i,T.j);if(!k)return;
      T.sick=1;T.gbm=0.38;T.wave=k===1?0.34:0.20;T.tight=1.3;
      const hub=T.pole?T.R-26:0.42*T.R,by=[],lob=1+floor(D()*5);for(let l=0;l<9;l++)by.push(k===1?0.74+0.18*D():0.95+0.05*D());
      for(const q of S){
        const near=hyp(q.x-hub,q.y),z=D(),f=D();
        if(!q.held){const s=by[q.l];q.x=hub+(q.x-hub)*s;q.y*=s;q.r*=q.mes?1:k===1?0.72+0.2*D():0.90;q.a*=1.4;q.b*=1.3}
        if(q.mes)continue;
        if(z<0.80)q.inn=0.30+1.05*f;
        if(k===2&&(near<33||q.l===lob)&&D()<(near<33?0.90:0.62))q.fill=FILL.fibrin}
      if(tuftShown(T)){ // the wall of the guided field
        let b=null,d=1e9;for(const q of S)if(!q.mes){const e=hyp(q.x+68.8,q.y+35.5);if(e<d){d=e;b=q}}
        b.inn=1.15;b.fill=0}
      for(let a=0;a<S.length;a++){const b=S[a].with;if(b>a){S[b].fill=S[a].fill;S[b].inn=S[a].inn}}
      tuftSettle(S,T.R*(k===1?0.97:1),T.flat,T.pole,12,2)},
    // Little blood reaches the loops.
    loop(T,D,x,y,r,g,add,free){return D()<0.62},
    part:p=>p==='Glomerular capillary wall'?'Wrinkled basement membrane':p,
    glow:()=>0},
  lupus:{
    matrix:0.04,em:{lumps:0.75,tubules:true},names:{inn:'Wire loop',hyaline:'Hyaline pseudothrombus',pmn:'Endocapillary hypercellularity',mono:'Endocapillary hypercellularity'},
    spared:(i,j)=>h2(i,j,1931)>=0.84,
    far(i,j){return this.spared(i,j)?null:[0.358,0.143,0.02,'Proliferative lupus nephritis']},
    mark:[0.191,0.082,0.255,0.160,0.205],
    lay(T,S,D){
      if(this.spared(T.i,T.j))return;
      T.sick=1;T.gbm=0.34;
      for(const q of S)if(q.mes)q.r+=0.9+1.7*D();else{
        const k=D(),z=D();
        if(k<0.10)q.fill=FILL.hyaline;else if(k<0.56){q.inn=0.75+1.45*z;q.r+=0.5}
        else q.fill=k<0.85?FILL.cells:0}
      for(let a=0;a<S.length;a++){const b=S[a].with;if(b>a){S[b].fill=S[a].fill;S[b].inn=S[a].inn}}
      tuftSettle(S,T.R*1.01,T.flat,T.pole,9)},
    stalk(T,D,x,y,r,add,free){
      if(D()<0.16&&free(x,y,2.6))add(x,y,2.7,2.7,0,6,2,0);
      crowd(T,D,x,y,r+0.5,3+floor(2.4*D()),2.6,add,free,1,1.95,inStalk)},
    loop(T,D,x,y,r,g,add,free){
      const wire=T.inn[g]>0,n=T.fill[g]===FILL.cells?mx(1,Math.round(r*r/21)):wire&&D()<0.4?1:0,room=wire?0.5+1.35*T.inn[g]:0.55;
      for(let k=0;k<n;k++){const pmn=D()<0.24;crowd(T,D,x,y,r-0.5,1,pmn?2.95:2.4,add,free,pmn?4:5,1.95,()=>tfC< -room)}
      return n>0||D()<0.5},
    part:(p,n)=>p==='Mesangium'?'Mesangial hypercellularity':p,
    // IgG, IgA, IgM, C3 and C1q together
    glow:(x,y,px,T,F,C,stalk,dep,solid)=>(renalStain===4?0.62:renalStain===5?0.8:1)*
      c01(0.95*dep+0.9*solid+stalk*(0.5+1.3*(vnoise(x/1.9,y/1.9,2331)-0.4))+0.6*grains(x,y,px,F-0.2,0.45,1.1,2332,0.5))},
  amyloid:{
    matrix:0,amy:true,em:{felt:true},names:{inn:'Amyloid · capillary wall deposit',scar:'Amyloid · confluent deposits',nodule:'Amyloid · mesangial deposit'},
    far:(i,j)=>[0.2+0.07*amyKidneyGrade(i,j),0.09,0.01,'Amyloid · glomerular deposits'],mark:[0.12,0.07,0,0,0],cover:(i,j)=>0.135+0.58*amyKidneyGrade(i,j),
    lay(T,S,D){
      const q0=amyKidneyGrade(T.i,T.j);
      T.sick=0.25+0.75*q0;
      for(const q of S){
        const k=D(),z=D();
        if(q.mes)q.r+=0.8+4.6*q0*(0.55+0.9*z);
        else if(k<1.25*q0-0.42)q.fill=FILL.amyloid;
        else if(k<1.7*q0+0.12)q.inn=0.45+1.9*q0*z}
      for(let a=0;a<S.length;a++){const b=S[a].with;if(b>a){S[b].fill=S[a].fill;S[b].inn=S[a].inn}}
      tuftSettle(S,T.R*1.01,T.flat,T.pole,9)},
    stalk(T,D,x,y,r,add,free){if(D()<0.95-0.5*T.sick)crowd(T,D,x,y,r,1,2.4,add,free,1,1.85,inStalk)},
    part:p=>p==='Mesangium'?'Amyloid · mesangial deposit':p}
};
// The corpuscle on which the guided findings of the cortex meet.
const tfShowI=-155,tfShowJ=1157;
function tuftShown(T){return T.i===tfShowI&&T.j===tfShowJ}
// Grains of a deposit strung along a wall. F: um from the middle of their row; r: their size; gap: how far apart; share: how many of the places are taken.
function grains(x,y,px,F,r,gap,seed,share){
  if(abs(F)>r+px+0.6)return 0;
  if(px>1.2)return share*0.55*line(abs(F),r*1.05,px);
  voro(x,y,gap,0.9,seed);
  const z=h2(vI,vJ,seed+1),a=r*(0.62+0.7*z),on=z*1.0001<share?1:0,dot=on*aa(a-hyp(vF,0.55*F)-0.12,px+0.16)*(0.62+0.5*h2(vI,vJ,seed+2));
  return mix(share*0.55*line(abs(F),r*1.05,px),mx(dot,0.16*line(abs(F),r*0.5,px+0.2)),det(px,0.35,1.2))
}
// ----- the renal stains -----
// PAS and Jones silver show membranes and matrix. For immunofluorescence the slide is dark and only the deposits glow.
let renalStain=0;   // 1 PAS, 2 Jones silver, 3 IgG, 4 IgA, 5 C3
const RENAL=['pas','silver','igg','iga','c3'];
function renalColor(x,y,px){
  const m=mn(1.1,oMarker),h=oH,e=oE;
  if(renalStain===1){
    // Magenta on a pale ground, nuclei blue
    const g=0.10*e;
    cR=250*exp(-(0.24*m+0.62*h+0.35*g+0.10*oR+oK+0.1*oY));
    cG=248*exp(-(1.45*m+0.55*h+1.9*g+0.42*oR+oK+0.35*oY));
    cB=250*exp(-(0.66*m+0.16*h+0.60*g+0.40*oR+oK+0.7*oY));return}
  if(renalStain===2){
    // Black on a counterstain of hematoxylin and eosin
    cR=250*exp(-(2.6*m+0.52*h+0.05*e+0.06*oR+oK+0.1*oY));
    cG=247*exp(-(2.75*m+0.55*h+0.46*e+0.72*oR+oK+0.35*oY));
    cB=248*exp(-(2.5*m+0.22*h+0.22*e+0.55*oR+oK+0.7*oY));return}
  // Fluorescein. The tissue itself glows faintly.
  const own=0.055*mn(1.6,e+0.4*oR)/(1+1.5*h),grain=secDetail?1+0.16*secDetail*speck(x/1.1,y/1.1):1,l=m*grain;
  cR=mn(255,5+44*own*3+70*l*l);cG=mn(255,9+250*own+236*l);cB=mn(255,11+66*own*2+92*l*l)
}
