// Two basal cell carcinomas between pilosebaceous units on the forehead.
// The first has large lobules at different depths in the dermis. The second
// has only shallow buds, each continuous with the epidermis. Local coordinates
// are micrometres along the skin and in from its surface. Negative depths
// take the attached necks through the full range of the native rete ridges.
function addBCC(){
  const field=mkShape([-96,76,-91,76,-91,86,-96,86],1,0.5);
  NEW(add('Skin',field,0,bccSkin,{open:true,path:'bcc'}))
}
function bccNests(shallow){
  const outlines=shallow?[
    [[-460,-44],[-460,69],[-496,111],[-484,153],[-417,180],[-357,155],[-329,85],[-355,-44]],
    [[-225,-42],[-246,98],[-284,145],[-264,220],[-186,256],[-119,227],[-78,249],[-26,223],
      [-13,161],[-35,96],[-28,-42]],
    [[91,-30],[87,95],[146,154],[201,113],[192,-30]],
    [[304,-33],[306,70],[275,126],[308,189],[401,203],[455,127],[419,75],[431,-34]]
  ]:[
    [[-266,-66],[-245,97],[-364,163],[-432,290],[-395,422],[-295,503],[-268,645],
      [-190,748],[-45,747],[41,661],[99,553],[194,536],[301,452],[337,298],[292,197],
      [178,144],[76,100],[41,-78]],
    [[-745,260],[-688,191],[-560,221],[-499,318],[-516,420],[-411,510],[-374,608],
      [-430,763],[-567,807],[-662,715],[-630,557],[-657,449],[-761,380]],
    [[396,-40],[392,87],[365,151],[411,224],[531,258],[610,182],[566,99],[571,-51]],
    [[482,354],[419,424],[396,539],[291,615],[300,700],[415,747],[558,706],[610,577],
      [708,488],[680,382],[567,385]],
    [[-643,918],[-589,876],[-484,887],[-333,775],[-239,807],[-204,915],[-272,1059],
      [-404,1106],[-502,1079],[-528,1009],[-637,984]],
    [[-133,911],[-31,825],[96,647],[208,678],[226,774],[324,863],[308,986],[171,1051],
      [30,1012],[-58,1039],[-137,1003]],
    [[437,857],[506,790],[592,826],[594,914],[539,974],[456,959]],
    [[-250,1194],[-188,1100],[-71,1129],[56,1093],[173,1140],[170,1252],
      [41,1306],[-55,1269],[-150,1292]]
  ];
  return outlines.map(p=>mkShape(crSpline(p,true,9),117,6,true))
}
function bccSkin(x,y,px,d,o){
  const dep=-1000*gDb,shallow=y>81000;
  if(dep>(shallow?390:1450))return false;
  const s=1000*sarc(PL[1].body,x/1000,y/1000),origin=shallow?143770:136910,u=s-origin;
  if(abs(u)>(shallow?630:915))return false;
  // A connected nest replaces the basal row up to the spinous cells.
  // Measure its 8.5 µm thickness normal to the rete ridge, as in skin().
  const base=skinProfile(s,y/1000,0,false,px,dep),n=hyp(1,skSlope),
    roof=(dep-base)/n+8.5;
  if(roof<=0)return false;
  // A small common distortion keeps facing margins in register. Build
  // the distance and arc length grids only when a lesion comes into view.
  if(!o.buds&&!o.lobes)retainFields(o,'buds','lobes');
  const list=shallow?(o.buds||(o.buds=bccNests(true))):(o.lobes||(o.lobes=bccNests(false))),
    a=u+19*(vnoise(u/73,dep/64,9341)-0.5),b=dep+16*(vnoise(u/56,dep/76,9342)-0.5);
  const sh=bccNearest(list,a,b);
  if(!sh)return false;
  const r=sdf(sh,a,b);
  let tumor=r<0;
  // End the native row between cells at each shoulder. Use the same
  // position along the row as skinBasal, projected onto the local slope.
  if(dep<base&&abs(r)<8&&px<5){
    const t=8.5-roof,q=skRow-t*abs(skSlope)/6.5,
      along=(q-floor(q)-0.5)*(skSlope<0?-6.5:6.5),up=t-3.85;
    tumor=sdf(sh,a-(along+up*skSlope)/n,b+(up-along*skSlope)/n)<2.6
  }
  if(tumor)bccNest(a,b,px,sh,-r,roof,origin);
  else if(dep<base)return false; // native basal cells between attachments
  else bccStroma(x,y,px,a,b,r,dep-base,list)
}
function bccNearest(list,a,b){
  let near=110,sh;
  for(let i=0;i<list.length;i++){
    const q=list[i];
    if(a<q.bx0-112||a>q.bx1+112||b<q.by0-112||b>q.by1+112)continue;
    const f=sdf(q,a,b);
    if(f<near){near=f;sh=q;if(f<0)break}
  }
  return sh
}
// At the rim the long axes of the nuclei are perpendicular to the edge.
// Wrap a whole number of cells round each nest. Inside, nuclear orientation
// varies from cell to cell and the cytoplasm is scant.
function bccNest(a,b,px,sh,r,roof,origin){
  const rim=r<10.6,w=det(px,1,6);
  gLab=rim&&roof>8.5?'Basal cell carcinoma · peripheral palisading':'Basal cell carcinoma · basaloid nest';
  const tint=vnoise(a/91,b/89,9343)-0.5;
  // Mean transmitted light of the rim and the centre at 0.25 µm per pixel.
  let H=(rim?0.836:0.651)+0.13*tint,E=rim?0.227:0.247;
  if(w){
    let h=0;
    if(rim){
      const count=Math.round(sh.L/5.55),t=sarc(sh,a,b)*count/sh.L,k=floor(t),z=h2(k,0,9344),
        depth=5.45-1.5*(z-0.5),along=k+0.5-0.5*(h2(k,1,9344)-0.5)/5.55;
      let room=true;
      if(roof<14){
        const [u,v]=curvePt({pts:sh.poly,cum:sh.cum},along*sh.L/count,depth);
        room=bccClearance(u,v,origin)>4.6
      }
      if(room)h=nucl(r-depth,(t-along)*5.55,4.03+0.56*z,2.08+0.26*z,1,0,px,2.15,0.21)
    }else{
      // Check the nuclear centre against the sloping spinous layer and
      // the palisade, including the inside of a bend in the nest.
      const x=a+3.9*sin(b/23),y=b+3.1*sin(a/20);
      voro(x,y,7.4,0.53,9345);
      const z=h2(vI,vJ,9346),rad=mn(3.32+z,cellInr(vI,vJ,7.4,0.53,9345));
      if(vF<rad+px&&(roof>14||bccClearance(x-vDx,y-vDy,origin,true)>rad+0.4)&&
          (r>21||sdf(sh,a-vDx,b-vDy)<-10.6-rad)){
        const angle=PI*h2(vI,vJ,9347);
        h=nucl(vDx,vDy,rad,rad*(0.72+0.21*z),cos(angle),sin(angle),px,1.9+0.5*z,0.17+0.35*z)
      }
    }
    const grain=speck(a/2.8,b/3.1),bias=w*(1-w);
    H=mix(H,0.235+0.13*tint+0.083*grain+h,w)-0.16*bias-0.049*w*sstep(0.35,1.2,px);
    E=mix(E,0.325+0.064*grain-0.148*mn(1,h),w)
  }
  oH=H;oE=E;oY=(rim?0.051:0.036)*(1-w)
}
// Undo the two small coordinate displacements at the centre of a nucleus
// before testing it against the spinous layer. Only needed at the neck.
function bccClearance(x,y,origin,inner=false){
  let a=x,b=y;
  if(inner)for(let i=0;i<3;i++){
    a=x-3.9*sin(b/23);b=y-3.1*sin(a/20)
  }
  let u=a,v=b;
  for(let i=0;i<3;i++){
    u=a-19*(vnoise(u/73,v/64,9341)-0.5);
    v=b-16*(vnoise(u/56,v/76,9342)-0.5)
  }
  // Both sites lie in the facial region (Y < 170 mm), where the
  // profile is independent of Y and constant below 10 µm per pixel.
  return (v-skinProfile(u+origin,0,0,false,1))/hyp(1,skSlope)+8.5
}
function bccGap(a,b,roof){return mx(0,46*vnoise(a/167,b/123,9348)-13)*sstep(6,49,roof)}
function bccStroma(x,y,px,a,b,r,roof,list){
  // Retraction is patchy and spares the epidermal connections. The cleft
  // is outside the palisade, between the epithelium and its mucinous stroma.
  const gap=bccGap(a,b,roof);
  if(r<gap){
    gLab='Basal cell carcinoma · retraction cleft';
    oH=0.009;oE=0.016;return
  }
  const zone=sstep(110,31,r),mucin=zone*(0.63+0.37*vnoise(a/67,b/85,9349));
  gLab='Basal cell carcinoma · mucinous stroma';
  const edge=sstep(0,7,r-gap);
  if(px<CELL_PX&&r<gap+12)cellEdge=true;
  fibro(x,y,px,mix(mix(0.46,0.74,sstep(50,260,roof)),0.16,mucin),9350);
  if(px>=CELL_PX)oH*=edge;
  oH+=edge*mucin*(0.18+0.061*det(px,1,8)*vnoise(a/9,b/8,9351));
  // Admit whole lymphocytes. Both the probability of a lymphocyte
  // and its clearance from the nearest cleft belong to its centre.
  const w=det(px,1.5,6);
  if(w<1)oH+=0.175*zone*sstep(0.33,0.8,vnoise(a/127,b/119,9352))*(1-w);
  if(!w)return;
  voro(a,b,10.9,0.76,9353);
  const u=a-vDx,v=b-vDy;
  if(vF>4+px||roof-vDy<10||h2(vI,vJ,9354)>0.76*sstep(0.33,0.8,vnoise(u/127,v/119,9352)))return;
  const sh=bccNearest(list,u,v);
  if(!sh)return;
  const margin=sdf(sh,u,v);
  if(margin-bccGap(u,v,roof-vDy)<5||h2(vI,vJ,9355)>sstep(96,31,margin))return;
  const rad=mn(2.81+0.67*h2(vI,vJ,9356),cellInr(vI,vJ,10.9,0.76,9353));
  oH+=w*nucl(vDx,vDy,rad,0.9*rad,1,0,px,2.3,0.18);
  if(nM>0.5)gLab='Basal cell carcinoma · stromal lymphocyte'
}
