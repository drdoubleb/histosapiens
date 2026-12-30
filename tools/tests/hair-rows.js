// The rows of follicles on the outlines of the body, read from the engine's own records and checked against the drawing: none runs into another, into
// bone or into the epidermis, none is cut off, the nipple has glands without hairs, hairs point down the body on both sides, and their number and
// coarseness change with the site and the sex as they should. Coordinates in µm.
const assert=require('node:assert/strict'),{API:E,ev}=require('../debug.js');
const COARSE=new Set([2,3,4,6,7,8,9]);   // the kinds with pigmented hairs (see HKP)
const ease=(a,b,v)=>{const t=Math.max(0,Math.min(1,(v-a)/(b-a)));return t*t*(3-2*t)};

const DEPTH={auricleWall:850,scrotalWall:1150,breastWall:1900};   // of the skin that holds the follicles of a part joined to the body, as its wall gives it to skin()

// Every follicle of a plane that is drawn (the sole has none, and a hand has an outline of its own), with its opening (X, Y), its frame there and the measures that hairMake gave it (m).
function follicles(plane,sex){
  E.setPlane(plane);E.setSex(sex);
  return ev(`(()=>{const P=plane(),M=HSM,out=[],shapes=[[P.body,2300]],depth=${JSON.stringify(DEPTH)},apart=(P.sub||[]).filter(a=>a.w);
    for(const a of P.apps)if((a.sex===undefined||a.sex===gSex)&&a.sh.hz&&a.sh.poly){if(!depth[a.wall.name])throw new Error('hair on a part with the wall '+a.wall.name);shapes.push([a.sh,depth[a.wall.name]])}
    shapes.forEach(([sh,lim],part)=>{
      const tab=sh.hz[gSex],K=sh.sK,cut=K?K[0]*1000:0,shift=K?Math.round(K[1]*1000):0;
      for(const [from,to,dR] of K?[[0,cut,0],[cut-shift,sh.L*1000-shift,shift]]:[[0,sh.L*1000,0]])
        for(let kind=1;kind<HKP.length;kind++)for(let k=Math.floor(from/HKP[kind])-1;k<=to/HKP[kind]+1;k++){
          const o=hairRec(k,kind,lim,tab,dR);if(o<0||M[o+5]<from||M[o+5]>to)continue;
          const m=Array.from(M.slice(o,o+HRN)),of=A=>mix(A[m[11]],A[kind],m[10]);hairPlace(sh,(m[5]+dR)/1000);
          if(!part&&(!gPl&&hpY>1690||apart.some(a=>hpX>=a.x0&&hpX<=a.x1&&a.w(hpX,hpY)>0)))continue;
          out.push({part,kind,k,m,s:m[5]+dR,dR,X:hpX*1000,Y:hpY*1000,S:hpS,T:hpT,U:hpU,V:hpV,r:m[9]+of(HKI)+of(HKT),g:of(HKG),
            scale:HKS[kind]*m[27],raised:!part&&(P.more||[]).some(a=>(a.sex===undefined||a.sex===gSex)&&sdf(a.sh,hpX,hpY)<0.4),reach:m[21]<0?258:sebReach(m[21],m[28]),lean:tab.l[Math.min(tab.length-1,((m[5]+dR)*0.004)|0)]/100})
        }
    });
    return out})()`)
}
// The place a µm down a follicle and rho to one side of its axis, and the half-breadth that the section shows there (-1: the plane misses it).
const at=(f,a,rho=0)=>{
  const m=f.m,t=Math.max(0,a/m[6]),w=m[32]&&a>0?m[32]*ease(0,420,a)*(Math.sin(a/210+2.4*f.k)+0.5*Math.sin(a/87+f.k)):0,
    r=rho+m[17]*t*t+w,s=m[12]*(a*m[8]+r*m[7]),d=a*m[7]-r*m[8];
  return [f.X+s*f.S+d*f.U,f.Y+s*f.T+d*f.V]
};
const half=(f,a)=>{
  const m=f.m,z=Math.abs(m[15]+m[16]*a),h=(m[6]-a)/f.scale;if(a>m[31])return -1;
  const R=m[14]||h>=240||m[31]<1e8?f.r:f.r*(1+0.5*ease(240,97,Math.max(97,h)));
  return R>z?Math.sqrt(R*R-z*z):-1
};
const inPlane=f=>f.m[31]>1e8&&Math.abs(f.m[15]+f.m[16]*(f.m[6]-90*f.scale))<9;

const site={ // plane, a place (mm), and how far to either side of it follicles are counted (mm)
  scalp:[0,-40,9,25],forehead:[1,-89,62,18],nose:[1,-107,134,10],'upper arm':[0,-250,480,40],back:[1,100,560,90],abdomen:[1,-98,640,80],
  forearm:[0,-262,645,45],thigh:[0,-171,1060,60],leg:[0,-146,1450,90]};
const counts=[{},{}];
for(const plane of [0,1])for(const sex of [0,1]){
  const all=follicles(plane,sex),where=(plane?'sagittal':'coronal')+(sex?', male':', female'),name=f=>where+', kind '+f.kind+', slot '+f.k;
  assert(all.length>1000,where+': '+all.length+' follicles');

  // Neighbors keep apart, from the surface to the bulb.
  const F=all.slice().sort((a,b)=>a.part-b.part||a.s-b.s),course=F.map(f=>{const c=[];for(let a=70;a<=f.m[6];a+=70){const r=half(f,a);if(r>0)c.push([...at(f,a),r])}return c});
  F.forEach((f,i)=>{
    for(let j=i+1;j<F.length&&F[j].part===f.part&&F[j].s-f.s<3600;j++)
      for(const [x,y,r] of course[i])for(const [u,v,q] of course[j])
        assert((x-u)**2+(y-v)**2>(r+q-4)**2,name(f)+' runs into '+name(F[j])+' near '+(x/1000).toFixed(2)+', '+(y/1000).toFixed(2))
  });

  // Nor does the gland of one run into another follicle or its gland: places on the outline of each lobe, tried against the follicles around it.
  const LOBES=ev('SBL'),gland=(f,side)=>{const m=f.m,G=f.g*(side<0?m[19]:m[20]),o=m[15]+m[16]*m[18];return m[21]<0||!G?null:{q:LOBES[m[21]],G,r:Math.sqrt(Math.max(0,f.r**2-o*o)),c:Math.cos(0.8*(m[28]-0.5)),s:Math.sin(0.8*(m[28]-0.5))}};
  const holds=(f,[x,y])=>{ // (a, r): the place in the follicle's own coordinates
    const m=f.m,dx=x-f.X,dy=y-f.Y,ds=(dx*f.S+dy*f.T)*m[12],dq=dx*f.U+dy*f.V,a=ds*m[8]+dq*m[7],r=ds*m[7]-dq*m[8];
    if(a>0&&a<m[6]&&Math.abs(r)<half(f,a)-3)return true;
    const g=gland(f,r<0?-1:1);if(!g)return false;
    const e1=(a-m[18]-20)/g.G-g.q[0],e2=(Math.abs(r)-g.r-14)/g.G-g.q[1],u=g.q[0]+e1*g.c+e2*g.s,v=g.q[1]+e2*g.c-e1*g.s;
    for(let i=0;i<g.q.length;i+=6){const [p,q,A,B,C,D]=g.q.slice(i,i+6),e=u-p,w=v-q;if(((e*C+w*D)/A)**2+((w*C-e*D)/B)**2<0.94)return true}
    return false
  };
  const lobes=[];
  F.forEach((f,n)=>{for(const side of [-1,1]){
    const g=gland(f,side);if(!g)continue;
    const near=F.slice(Math.max(0,n-12),n+13).filter(o=>o!==f&&o.part===f.part&&Math.hypot(o.X-f.X,o.Y-f.Y)<2200);
    for(let i=0;i<g.q.length;i+=6)for(let k=0;k<8;k++){
      const [p,q,A,B,C,D]=g.q.slice(i,i+6),x=0.97*A*Math.cos(k*Math.PI/4),y=0.97*B*Math.sin(k*Math.PI/4),u=p+x*C-y*D-g.q[0],v=q+x*D+y*C-g.q[1],
        out=14+g.G*(g.q[1]+u*g.s+v*g.c),place=at({...f,m:Object.assign(f.m.slice(),{17:0,32:0})},f.m[18]+20+g.G*(g.q[0]+u*g.c-v*g.s),side*(g.r+out));
      assert(out>3,'the gland of '+name(f)+' runs into its own sheath');lobes.push([n,...place]);
      for(const o of near)assert(!holds(o,place),'the gland of '+name(f)+' runs into '+name(o))
    }}});

  // The epidermis cuts none of the lobes. (The folds of the nipple's skin, up to 75 um deep, are not in its outline.)
  const cut=ev(`(()=>{const P=plane(),shapes=[P.body,...P.apps.filter(a=>(a.sex===undefined||a.sex===gSex)&&a.sh.hz&&a.sh.poly).map(a=>a.sh)],
    F=${JSON.stringify(F.map(f=>[f.part,f.m[14]>1?1:0]))},cut=[];
    for(const [i,x,y] of ${JSON.stringify(lobes.map(([i,x,y])=>[i,Math.round(x),Math.round(y)]))}){
      const [part,bare]=F[i],sh=shapes[part],X=x/1000,Y=y/1000,dep=-1000*sdf(sh,X,Y)-(bare?37:0);
      if(dep<150&&dep<skinProfile(sarc(sh,X,Y)*1000,Y,0,false,1))cut.push(i)}
    return cut})()`);
  assert.equal(cut.length,0,cut.length?'the epidermis cuts the gland of '+name(F[cut[0]])+' and '+new Set(cut).size+' in all':'');
  // On the nipple and the areola the sebaceous glands open on the surface by themselves, without a hair.
  if(plane&&!sex){
    const bare=F.filter(f=>f.part&&f.kind===5);assert(bare.length>14,bare.length+' sebaceous glands on the nipple and areola');
    for(const f of bare)for(let a=60;a<900;a+=30){const p=E.identify(...at(f,a),0.5).part;assert(!/shaft|Inner root|matrix|papilla$/i.test(p),name(f)+' on the areola has a hair: '+p)}}

  // The search along the skin (hairUnit) finds every part of a follicle, of its gland and of its muscle.
  const points=[];
  F.forEach((f,i)=>{
    const m=f.m,G=f.g*Math.max(m[19],m[20]),add=(a,rho)=>points.push([i,...at(f,a,rho)]);
    for(let a=0;a<=m[6];a+=80){
      const r=half(f,a);if(r>0){add(a,-r);add(a,r)}
      if(a>m[18]-120*G&&a<m[18]+310*G){if(m[19])add(a,-(f.r+14+f.reach*f.g*m[19]));if(m[20])add(a,f.r+14+f.reach*f.g*m[20])}
    }
    if(m[22])for(let t=0;t<=1;t+=0.2)add(0.68*m[13]*(1-t)+200*t/m[7],-(f.r+t*Math.min(420,m[24])))
  });
  const lost=ev(`(()=>{const P=plane(),shapes=[P.body,...P.apps.filter(a=>(a.sex===undefined||a.sex===gSex)&&a.sh.hz&&a.sh.poly).map(a=>a.sh)],
    F=${JSON.stringify(F.map(f=>[f.kind,f.k,f.part,f.dR]))},lost=[];
    for(const [i,x,y] of ${JSON.stringify(points.map(([i,x,y])=>[i,Math.round(x),Math.round(y)]))}){
      const [kind,k,part,dR]=F[i],sh=shapes[part],dep=-sdf(sh,x/1000,y/1000)*1000;if(dep<0)continue;
      const s=sarc(sh,x/1000,y/1000)*1000,tab=sh.hz[gSex],c=s-dep*HKTN[kind]*tab.l[mn(tab.length-1,mx(0,((s+dR)*0.004)|0))]/100,W=(dep<1700?HKW[kind]:270)+0.12*dep;
      if(k<Math.ceil((c-W)/HKP[kind]-0.68)||k>floor((c+W)/HKP[kind]-0.32))lost.push(i)}
    return lost})()`);
  assert.equal(lost.length,0,lost.length?name(F[lost[0]])+' is cut off':'');

  // A growing follicle that lies in the plane is drawn down to its bulb: neither bone nor anything else has taken the place of it.
  E.setPathology('');let bulbs=0,fat=0;
  for(const f of F){
    // (The brow and the perineum are raised above the outline, and the follicles there curve. Around the nipple the skin is shallower than elsewhere on the breast.)
    if(f.m[14]||!f.m[35]||!inPlane(f)||f.raised||plane&&f.part&&f.kind===5)continue;
    const [x,y]=at(f,f.m[6]-90*f.scale),q=E.identify(x,y,0.5);
    assert(/Hair matrix|Dermal papilla/.test(q.part),name(f)+': '+q.organ+', '+q.part+' in place of the bulb');bulbs++;
    if([3,4,8].includes(f.kind)&&f.m[6]*f.m[7]>2500){
      const [u,v]=at(f,f.m[6]+70*f.scale);if(E.identify(u,v,0.5).part==='Adipose tissue')fat++}
  }
  assert(bulbs>200&&fat>12,where+': '+bulbs+' bulbs, '+fat+' of them in the fat');

  // Hairs point down the body on both sides, but for those of the forehead and brow, and away from the partings, where the lean turns over.
  const steep=F.filter(f=>!f.part&&Math.abs(f.T)>0.6&&Math.abs(f.lean)>0.7&&!(plane&&f.X<-80000&&f.Y<113000)),down=steep.filter(f=>at(f,f.m[6])[1]<f.Y+f.m[6]*f.m[7]*f.V-20);
  for(const side of [-1,1]){const n=steep.filter(f=>side*f.X>0),d=down.filter(f=>side*f.X>0);assert(n.length>150&&d.length/n.length>0.98,where+': '+d.length+' of '+n.length+' point down')}

  for(const s in site){const [pl,x,y,h]=site[s];if(pl!==plane)continue;
    const near=F.reduce((b,f)=>!f.part&&Math.hypot(f.X/1000-x,f.Y/1000-y)<Math.hypot(b.X/1000-x,b.Y/1000-y)?f:b),here=F.filter(f=>!f.part&&Math.abs(f.s-near.s)<h*1000),
      coarse=here.filter(f=>COARSE.has(f.kind)&&f.m[10]>0);
    counts[sex][s]={all:here.length/h*5,coarse:coarse.length/here.length,rest:coarse.filter(f=>f.m[14]).length/coarse.length}}
}
// Per centimeter of skin: as many follicles in either sex, coarser on the trunk and limbs of the male. Fewest on the leg, most on the scalp and face.
const [f,m]=counts,order=(c,...names)=>names.reduce((a,b)=>{assert(c[a].all>c[b].all,a+' '+c[a].all.toFixed(1)+', '+b+' '+c[b].all.toFixed(1));return b});
for(const s in site)assert(Math.abs(f[s].all-m[s].all)<=0.45+0.06*f[s].all,s+': '+f[s].all.toFixed(1)+' and '+m[s].all.toFixed(1)+' to the centimeter');
for(const c of [f,m]){order(c,'scalp','nose','forehead','back','forearm','thigh','leg');order(c,'forehead','upper arm','forearm');assert(c.scalp.coarse>0.75&&c.scalp.rest<0.25&&!c.forehead.coarse)}
for(const s of ['upper arm','abdomen','thigh'])assert(!f[s].coarse&&m[s].coarse>0.55,s+' grows coarse hairs only in the male');
for(const s of ['forearm','leg'])assert(f[s].coarse>0.2&&m[s].coarse>f[s].coarse+0.15,s+' grows coarser hairs in the male');
console.log('hair rows: courses, glands, bulbs and direction in both planes; follicles to the centimeter, female and male: '+Object.keys(site).map(s=>s+' '+f[s].all.toFixed(1)+', '+m[s].all.toFixed(1)).join('; '));
