// Melanoma from the lateral right arm. The subcapsular deposit follows
// the contour of the existing axillary node. Where the nests part, let
// the node itself draw the intervening lymphocytes and sinuses.
// Decide at the cell centre while nuclei resolve, then at the sample
// itself. Keep melX and melY fixed so the cell retains its full size.
function melNode(x,y,px,d,o){
  const depth=-1000*d;
  if(depth<46||depth>2620||y>398900)return false;
  const k=det(px,6,10);
  if(k)melSite(x,y);
  const a=k?mix(x,melX,k):x,b=k?mix(y,melY,k):y,
    u=0.87758*(a+152000)+0.47943*(b-399000),
    z=k?-1000*sdf(o.sh,a/1000,b/1000):depth;
  // Preserve the capsule. Two much smaller foci remain near the
  // sinus, beyond the ends of the larger, scalloped crescent.
  const span=mx(1-hyp((u+510)/3150,(z-395)/1780),
    mx(1-hyp((u-3110)/265,(z-110)/180),1-hyp((u+4140)/490,(z-178)/295)));
  if(span< -0.17)return false;
  if(px<CELL_PX)cellEdge=true;
  if(z<62)return false;
  const field=vnoise(a/310,b/310,3341),lob=vnoise(a/103,b/103,3342);
  if(span+0.24*(field-0.5)+0.098*(lob-0.5)<0||
    lob+0.35*field<0.35+0.1*sstep(700,1800,z))return false;
  melDeposit(x,y,px,0.08+0.73*field+0.34*lob)
}
// Rounded haematogenous nodule in the right lower lobe. A narrow
// fibrous seam abuts the air spaces. The centre has broad confluent
// sheets of relatively pale cells, with darker nests near the edge.
function melLung(x,y,px,d,o){
  if(d>0.26)return false;
  if(d> -0.26&&melEdge(x,y,d)< -53)return false;
  const k=det(px,6,10);
  if(k)melSite(x,y);
  const a=k?mix(x,melX,k):x,b=k?mix(y,melY,k):y,
    depth=melEdge(a,b,k?sdf(o.sh,a/1000,b/1000):d),
    core=sstep(2620,1140,hyp(a+106300,b-493500)),
    v=vnoise(a/390,b/390,3345),w=vnoise(a/118,b/118,3346);
  if(depth<53*v||melSepta(a,b,0.173-0.117*core,v)){
    if(depth>84&&melVessel(x,y,px))return;
    fibro(x,y,px,0.53,3347);gLab='Melanoma · fibrous stroma';return}
  melDeposit(x,y,px,0.025+0.63*v+0.31*w-0.43*core)
}
// A deposit straddling cortical grey and white matter. The richest
// pigment is in islands of viable tumour around pools of fresh blood.
function melBrain(x,y,px,d,o){
  if(d>0.26)return false;
  const k=det(px,6,10);
  if(k)melSite(x,y);
  const a=k?mix(x,melX,k):x,b=k?mix(y,melY,k):y,
    depth=melEdge(a,b,k?sdf(o.sh,a/1000,b/1000):d);
  if(depth<0){if(depth> -26&&px<CELL_PX)cellEdge=true;return false}
  const v=vnoise(a/467,b/467,3348),w=vnoise(a/132,b/132,3349),
    lake=hyp((a+49120)/1170,(b-44690)/850)+0.52*(v-0.5)+0.29*(w-0.5);
  if(depth>30&&(lake<0.84||w+0.67*v<0.31)){
    blood(x,y,px);gLab='Melanoma · hemorrhage';return}
  if(depth>45&&melSepta(a,b,0.077,v)){
    if(melVessel(x,y,px))return;
    fibro(x,y,px,0.43,3347);gLab='Melanoma · vascular septum';return}
  melDeposit(x,y,px,0.23+0.84*v-0.22*w+0.24*sstep(1.36,0.84,lake))
}
// Thin, branching partitions between larger groups of cells.
function melSepta(x,y,width,v){
  const a=vnoise(x/140,y/140,3352)+0.27*vnoise(x/64,y/64,3353);
  return abs(a+0.28*v-0.74)<width*mx(0,1.22-1.56*vnoise(x/211,y/211,3354))
}
function melVessel(x,y,px){
  if(px>=6||h2(melI,melJ,3355)>0.17)return false;
  // Each small vessel occupies one stromal site. The inscribed circle
  // protects its lining even where the septum is a single cell wide.
  const r=cellInr(melI,melJ,MEL_STEP,MEL_JIT,3281)-0.25;
  if(r<5.35)return false;
  const a=x-melX,b=y-melY,d=hyp(a,b);
  if(d>=r)return false;
  vesselRing(x,y,px,a,b,d,r,1.65,hi(melI,melJ,3357));
  gLab='Melanoma · stromal vessel';return true
}
function melEdge(x,y,d){
  return -1000*d+256*(vnoise(x/520,y/520,3350)-0.5)+98*(vnoise(x/153,y/153,3351)-0.5)
}
function melDeposit(x,y,px,pigment){
  melCells(x,y,px,c01(pigment),true);
  // Round the corners of the cell profiles, leaving a narrow seam of
  // eosinophilic matrix between adjacent nests and the surrounding tissue.
  if(px<4&&melRim<1.3){
    const seam=0.65*det(px,0.7,4)*sstep(1.3,-0.38,melRim);
    oE=mix(oE,0.39,seam);oH=mix(oH,0.09,seam);
    oY*=1-seam;oK*=1-seam
  }
  if(gLab==='Melanoma · tumor nest')gLab='Metastatic melanoma'
}
