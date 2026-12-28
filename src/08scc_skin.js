// A continuous field of sun-damaged skin on the left forearm between
// follicular ostia. u runs down the arm and v into the dermis, in µm.
// Keep the native rete profile at either shoulder. Raise living epidermis
// and scale separately so that a thick scale need not deepen a ridge.
function cutField(u){return sstep(2320,2050,abs(u+115))}
function cutRise(u){
  return cutField(u)*(11+9*vnoise(u/133,2,9431)+sstep(-1290,-900,u)*32+
    sstep(1060,136,abs(u-925))*(122+38*vnoise(u/125,0,9432)))
}
function cutScale(u){
  // Short tufts lift unevenly from the free edge of the scale.
  const tip=sstep(0.31,0.89,vnoise(u/24,1,9450));
  return cutField(u)*(29+48*vnoise(u/115,1,9433)+19*vnoise(u/34,0,9434)+
    tip*(9+17*vnoise(u/8.9,0,9451))+6*vnoise(u/4.3,0,9452)+
    sstep(740,78,abs(u-814))*(62+55*vnoise(u/97,2,9433)))
}
const SCC_SKIN={x0:265,x1:269,y0:669,y1:676,wall:cutWall,
  relief(X,Y,dB){
    if(dB< -1.22||dB>0.47)return null;
    const u=1000*sarc(S.body,X,Y)-850800;
    if(abs(u+115)>=2320||dB< -0.59&&abs(u-955)>1030)return null;
    return dB-(cutRise(u)+cutScale(u))*sstep(-0.12,0,dB)/1000
  }}
// Branching downgrowths and separate sections through infiltrating cords.
// Distance grids are local and built only on visiting the invasive focus.
let cutGrid=null;
function cutInvasion(){
  const islands=[
    [[192,38],[182,207],[131,283],[206,346],[260,333],[349,441],[398,422],[354,334],[387,272],[302,176],[318,32]],
    [[473,28],[474,230],[435,324],[486,408],[459,534],[392,599],[421,626],[526,583],[566,474],
      [653,458],[724,533],[720,647],[767,696],[811,603],[800,485],[727,367],[760,249],[683,164],[673,27]],
    [[821,22],[889,218],[838,285],[889,382],[1040,408],[1115,500],[1064,539],[931,508],[878,540],
      [936,593],[1046,620],[1137,594],[1214,501],[1191,413],[1096,314],[1114,218],[1196,133],[1159,34]],
    [[1342,23],[1301,219],[1234,311],[1338,413],[1401,364],[1418,291],[1503,255],[1468,187],[1439,61]],
    [[1677,247],[1599,327],[1624,383],[1696,359],[1768,418],[1791,396],[1759,331],[1762,283]],
    [[276,481],[192,518],[220,589],[296,574],[387,498],[364,466]],
    [[616,592],[555,641],[490,656],[487,727],[400,796],[432,840],[496,810],[536,749],[648,683]],
    [[862,662],[785,742],[694,751],[631,824],[695,916],[789,927],[842,881],[854,794],[908,722]],
    [[1018,679],[944,744],[986,807],[1112,805],[1205,735],[1363,736],[1383,655],[1274,611],[1192,667],[1141,701]],
    [[1353,462],[1280,505],[1341,561],[1429,543],[1524,640],[1585,590],[1526,521],[1462,426]],
    [[957,880],[871,974],[889,1024],[947,992],[992,918],[1076,893],[1078,864]],
    [[551,888],[514,931],[545,961],[600,915]],
    [[1218,810],[1167,855],[1220,892],[1298,829]],
    // A few small buds break up the deep front between the larger islands.
    [[695,880],[660,892],[654,930],[635,962],[664,953],[676,921],[707,910]],
    [[994,890],[1019,864],[1023,837],[1047,857],[1029,892]],
    [[1098,860],[1119,841],[1116,823],[1087,837]],
    [[814,984],[829,969],[822,957],[804,964]],
    [[507,715],[451,747],[419,727],[392,741],[416,762],[458,769]],
    [[1305,746],[1345,756],[1373,785],[1390,760],[1370,731],[1383,700],[1350,690]]
  ];
  // A single map for all the islands, including the stroma between them.
  const field=mkShape([90,0,1820,0,1820,1060,90,1060],170,5);
  field.d.fill(field.band);
  for(const q of islands){
    const sh=mkShape(crSpline(q,true,7),field.band,field.h,false,[field.x0,field.y0]),
      i0=Math.round((sh.x0-field.x0)/field.h),j0=Math.round((sh.y0-field.y0)/field.h);
    for(let j=0;j<sh.ny;j++)for(let i=0;i<sh.nx;i++){
      const k=(j0+j)*field.nx+i0+i;
      field.d[k]=mn(field.d[k],sh.d[j*sh.nx+i])
    }
  }
  return field
}
function cutNests(u,v){
  if(u< -80||u>1990||v< -60||v>1230)return -160;
  if(!cutGrid){cutGrid=cutInvasion();retainGeometry('skinscc',()=>{cutGrid=null})}
  const a=u+25*(vnoise(u/54,v/61,9435)-0.5),b=v+24*(vnoise(u/43,v/56,9436)-0.5);
  return sccFront(u,v,-sdf(cutGrid,a,b))
}
const CUT_PEARLS=[[238,279,28],[587,324,73],[972,291,51],[1336,323,31],[747,838,44],[1451,493,28]];
function cutBase(u){
  return skinProfile(u+850800,672,0,false,1)+cutField(u)*(22+16*vnoise(u/86,0,9437)+
    sstep(-1240,-901,u)*(47+43*vnoise(u/125,0,9438)))
}
function cutEdge(u,v){
  if(v>390)return cutNests(u,v);
  const base=cutBase(u),d=(base-v)/hyp(1,skSlope);
  return mn((v-skSC+cutRise(u))*0.85,mx(d,cutNests(u,v)))
}
// A few flakes separate as the keratin lifts. A shared bend carries the
// overlapping lamellae, short clefts and retained nuclei with it.
function cutFold(u,t){
  const lift=sstep(0,-78,t);
  return (9+17*lift)*(vnoise(u/54,t/83,9453)-0.5)+
    (4+5*lift)*(vnoise(u/22,t/43,9454)-0.5)+0.89*speck(u/9,t/14)
}
function cutCleft(u,z){
  const flake=vnoise(u/32,z/4.1,9455),slit=vnoise(u/18,z/1.78,9463);
  return sstep(0.617,0.786,0.59*flake+0.41*slit+0.068*speck(u/9,z/1.5))
}
function cutRetention(u){return sstep(0.15,0.49,vnoise(u/111,2,9440))}
// Scatter the nuclei among flattened cells. Their depth, size and
// inclination vary independently. Leave groups of empty scales.
function cutRemnant(u,z,px){
  if(voro(u+0.73*z,z*2.53,12.7,0.97,9456)>=5.2+px)return 0;
  const a=u-vDx+0.73*vDy/2.53,b=z-vDy/2.53,r=h2(vI,vJ,9457);
  if(r>=0.87*cutRetention(a)*sstep(0.19,0.64,vnoise(a/56,b/23,9458))||cutCleft(a,b)>=0.31)return 0;
  // Locate the nucleus in the unbent section before testing its
  // clearance from the living epidermis and the free surface.
  let mid=b;
  for(let i=0;i<3;i++)mid=b-cutFold(a,mid);
  if(mid>=-2.1||mid<=-5-cutScale(a))return 0;
  const fit=cellInr(vI,vJ,12.7,0.97,9456),angle=0.28*(h2(vI,vJ,9459)-0.5),
    length=mn(fit*0.86,2.45+2.28*h2(vI,vJ,9460)),height=mn(fit*0.31,0.42+0.59*h2(vI,vJ,9461));
  return nucl(vDx,vDy/2.53,length,height,cos(angle),sin(angle),px,0.79+1.23*h2(vI,vJ,9462),0.19)
}
function cutCornified(u,t,px,strength){
  const w=det(px,0.7,5),nuc=det(px,0.45,2.6),retained=cutRetention(u);
  gLab=retained>0.36?'Parakeratosis':'Hyperkeratosis';
  // Mean transmitted light at 0.25 µm per pixel. The nuclear remnants
  // disappear before the thicker lamellae do.
  oH=0.044+0.034*retained;oE=0.627-0.006*retained+0.007*det(px,5,16);
  if(w){
    const z=t+cutFold(u,t),open=cutCleft(u,z+0.34*speck(u/4,t/6)),
      sheet=speck(u/38,z/5.9)+0.72*speck(u/14,z/2.6),
      fine=speck(u/20,z/1.5)+0.67*speck(u/8,z/0.83);
    oE=mix(oE,(0.763+0.23*sheet+0.246*fine)*(1-0.926*open),w);
    oH=mix(oH,0.045+0.023*sheet-0.025*open,nuc);
    if(nuc)oH+=nuc*cutRemnant(u,z,px)
  }
  if(strength<1){
    oH*=strength;
    const e=oE;oE=0;cornified(u,t+skSC,0,px);oE=mix(oE,e,strength)
  }
}
// Maturation persists at the shoulders and above the keratosis. Cells divide
// below the surface, where they mature little.
function cutMature(u,v,k,j,t){
  const r=t/(t+j-v);
  return mx((1-k)*sstep(1,0.68,r),u< -1100?sstep(0.701,0.44,r)*sstep(-1010,-1320,u):0)
}
function cutCalm(u,v,any){
  const t=v-skSC+cutRise(u);
  return (any||t>18)&&cutMature(u,v,cutField(u),cutBase(u),t)<0.4
}
function cutWall(x,y,px){
  const u=1000*sarc(S.body,x/1000,y/1000)-850800,v=-1000*sdf(S.body,x/1000,y/1000);
  gOrg='Skin';
  // Well below the rete tips only the invading islands matter.
  const deep=cutNests(u,v);
  if(v>410&&deep> -86){
    if(deep>0)sccCells(u,v,px,deep,cutEdge,CUT_PEARLS,'Squamous cell carcinoma · invasive nest');
    else sccStroma(u,v,px,-deep,cutEdge);
    return
  }
  const k=cutField(u),j=cutBase(u),t=v-skSC+cutRise(u);
  if(t<0){cutCornified(u,t,px,k);return}
  const margin=mx(deep,(j-v)/hyp(1,skSlope));
  if(margin>0){
    const ak=u< -1100,inv=deep>0&&v>j,
      label=inv?'Squamous cell carcinoma · invasive nest':ak?'Actinic keratosis':'SCC in situ';
    sccCells(u,v,px,mn(t*0.85,margin),cutEdge,CUT_PEARLS,label,sstep(280,92,v),cutMature(u,v,k,j,t),cutCalm);
    return
  }
  // Fade the stromal response into the normal collagen texture.
  const active=sstep(-146,-86,deep);
  if(active===1){sccStroma(u,v,px,-margin,cutEdge);return}
  // A narrow subepidermal zone separates the basophilic, tangled fibres
  // of solar elastosis from the atypical epithelium.
  const depth=v-j,zone=k*sstep(5,65,depth)*sstep(397,158,depth);
  fibro(x,y,px,mix(0.46,0.74,sstep(50,260,depth))*(1-0.049*sstep(3,7,px)),219);
  gLab=depth<140?'Papillary dermis':'Reticular dermis';
  if(zone){
    const w=det(px,1,10),mat=zone*(0.36+0.64*vnoise(u/97,v/66,9443)),
      coil=w?fibTex(u*1.7+6*sin(v/9),v*1.7+5*sin(u/10)):0;
    oH+=mat*mix(0.31,0.65*coil,w);oE*=1-0.51*mat;
    if(mat>0.25)gLab='Solar elastosis'
  }
  if(active){
    const h=oH,e=oE,part=gLab;
    oH=oE=0;sccStroma(u,v,px,-margin,cutEdge);
    oH=mix(h,oH,active);oE=mix(e,oE,active);
    if(active<0.5)gLab=part
  }
}
