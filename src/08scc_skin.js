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
  return cutField(u)*(36+48*vnoise(u/115,1,9433)+19*vnoise(u/34,0,9434)+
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
let cutGrids=null;
function cutNests(u,v){
  if(u< -55||u>1990||v< -60||v>1200)return -160;
  if(!cutGrids)cutGrids=[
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
    [[1218,810],[1167,855],[1220,892],[1298,829]]
  ].map(q=>mkShape(crSpline(q,true,9),162,6));
  const a=u+18*(vnoise(u/54,v/61,9435)-0.5),b=v+17*(vnoise(u/43,v/56,9436)-0.5);
  let d=160;
  for(let i=0;i<cutGrids.length;i++){
    const sh=cutGrids[i];
    if(a>sh.bx0-d&&a<sh.bx1+d&&b>sh.by0-d&&b<sh.by1+d)d=mn(d,sdf(sh,a,b))
  }
  return -d
}
const CUT_PEARLS=[[238,279,28],[587,324,73],[972,291,51],[1336,323,31],[747,838,44],[1451,493,28]];
function cutBase(u){
  return skinProfile(u+850800,672,0,false,1)+cutField(u)*(22+16*vnoise(u/86,0,9437)+
    sstep(-1240,-901,u)*(47+43*vnoise(u/125,0,9438)))
}
function cutEdge(u,v){
  const base=cutBase(u),d=(base-v)/hyp(1,skSlope);
  return mn((v-skSC+cutRise(u))*0.85,mx(d,cutNests(u,v)))
}
function cutCornified(u,t,px,strength){
  const w=det(px,0.7,4),retained=sstep(0.15,0.49,vnoise(u/111,2,9440));
  sccKeratin(u,t,px);
  gLab=retained>0.36?'Parakeratosis':'Hyperkeratosis';
  oE*=0.83;oH+=0.063*retained*(1-w);
  if(w){
    const k=floor(t/5.6),a=u/15+h2(k,0,9441),i=floor(a),r=h2(i,k,9442);
    if(r<0.68*retained){
      const dx=(a-i-0.5)*15,dy=t-(k+0.5)*5.6+0.52*sin(u/8);
      oH+=w*nucl(dx,dy,4.3,0.73,1,0,px,1.26+0.36*r,0.27)
    }
  }
  if(strength<1){
    oH*=strength;
    const e=oE;oE=0;cornified(u,t+skSC,0,px);oE=mix(oE,e,strength)
  }
}
function cutWall(x,y,px){
  const u=1000*sarc(S.body,x/1000,y/1000)-850800,v=-1000*sdf(S.body,x/1000,y/1000),
    k=cutField(u),j=cutBase(u),t=v-skSC+cutRise(u);
  gOrg='Skin';
  if(t<0){cutCornified(u,t,px,k);return}
  const deep=cutNests(u,v),margin=mx(deep,(j-v)/hyp(1,skSlope));
  if(margin>0){
    const ak=u< -1100,inv=deep>0&&v>j,
      label=inv?'Squamous cell carcinoma · invasive nest':ak?'Actinic keratosis':'SCC in situ',
      mature=ak?sstep(0.701,0.44,t/(t+j-v))*sstep(-1010,-1320,u):0;
    sccCells(u,v,px,mn(t*0.85,margin),cutEdge,CUT_PEARLS,label,sstep(280,92,v),mature);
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
