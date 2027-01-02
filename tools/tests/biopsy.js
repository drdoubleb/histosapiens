// Biopsies: how pieces are cut and laid on their slide, where instruments touch down, and what the
// biopsies of the tour and the quiz hold. Every claim of a caption about tissue is checked here.
const assert=require('node:assert/strict'),fs=require('node:fs'),path=require('node:path'),{ROOT,engine,stops,rng}=require('../lib'),{readSamples}=require('../biopsy.js');
const {tour,quiz}=JSON.parse(fs.readFileSync(path.join(ROOT,'src/viewer/biopsies.json'),'utf8'));
const E=engine(),B=E.biopsy,cases=new Map(E.pathologies.map(c=>[c.id,c])),glass=[247,246,249];
const near=(a,b,d,why)=>assert.ok(Math.abs(a-b)<=d,why+': '+a+' is not '+b);
const show=(id,pl,sx,stain='')=>{E.setBiopsy(null);E.setPlane(pl);E.setSex(sx);E.setPathology(id);E.setStain(stain)};

// Samples of every kind, at odd angles, far apart in the section
const mixed={core:'core16_-120_640_-104_627',long:'core18_-180_560_-95_610',trio:'core14_-118_596_-106_607*core16_-120_640_-104_627*core18_-90_650_-100_640',brain:'stereotactic_-31_43_-23_49',
  bites:'forceps_-47.73_694.83_-48.73_694.86*forceps_-48.11_690.9_-48.95_690.36*cup_9_876_9.4_875',skin:'punch_147.47_1260_141.3_1259.2*shave_-252.44_496.94_-252.4_489.6',block:'excision_54.2_279.4_75.3_294.2*core16_73_282.3_57_289',
  six:Array.from({length:6},(_,i)=>'trephine_'+(130+i)+'_845_'+(118+i)+'_861').join('*')};
function geometry(){
  for(const [what,text] of Object.entries(mixed)){
    const samples=readSamples(text),pieces=B.lay(samples);
    assert.deepEqual(B.lay(samples).map(p=>[p.X,p.Y,p.seen]),pieces.map(p=>[p.X,p.Y,p.seen]),what+' is not laid out the same way twice');
    for(const p of pieces){
      const [a,b,c,d]=p.seen;
      assert.ok(a>=21&&c<=B.glass[0]-.5&&b>=.5&&d<=B.glass[1]-.5,what+' runs off the glass: '+p.seen.map(v=>v.toFixed(1)));
      for(const q of pieces)if(q!==p)assert.ok(a>=q.seen[2]||q.seen[0]>=c||b>=q.seen[3]||q.seen[1]>=d,what+' has pieces on top of each other');
      // From the glass to the section and back, without a mirror image
      const at=(u,v)=>[a+(c-a)*u,b+(d-b)*v],seen=[];
      for(const [u,v] of [[.5,.5],[.4,.55],[.6,.5],[.3,.5],[.5,.62]]){const g=at(u,v),s=B.into(p,...g);if(!s)continue;const back=B.out(p,...s);near(back[0],g[0],1e-9,what);near(back[1],g[1],1e-9,what);seen.push([g,s])}
      assert.ok(seen.length>=3,what+' is hollow');
      const [[g0,s0],[g1,s1],[g2,s2]]=seen,cross=(o,p,q)=>(p[0]-o[0])*(q[1]-o[1])-(p[1]-o[1])*(q[0]-o[0]);
      near(Math.hypot(s1[0]-s0[0],s1[1]-s0[1])/Math.hypot(g1[0]-g0[0],g1[1]-g0[1]),1,.08,what+' keeps its scale');
      if(Math.abs(cross(g0,g1,g2))>1e-3)assert.ok(cross(g0,g1,g2)*cross(s0,s1,s2)>0,what+' is a mirror image');
      // The cut that is drawn on the section is the edge of this piece.
      const cut=B.cut(p).filter(q=>!q[2]);assert.ok(cut.length>12,what+' has no outline');
    }
  }
  // Two large blocks do not go on one slide.
  for(const [text,fits] of [[mixed.six,true],[mixed.block,true],['excision_0_0_34_19*excision_0_0_34_19',false]])assert.equal(B.fits(B.lay(readSamples(text))),fits,text);
  // A needle keeps the last part of its stroke, no longer than its notch.
  const long=B.lay(readSamples(mixed.long)),kept=long.reduce((n,p)=>n+p.u1-p.u0,0);near(kept,B.tools.core18.len,1e-9,'the notch');
  const last=long.at(-1),stroke=Math.hypot(85,50);near(last.u1,stroke,1e-9,'the tip');
  // A punch ends where its stroke ends.
  near(B.lay(readSamples('punch_-5.34_0_-5.34_3.5'))[0].len,3.5,1e-9,'the depth of a punch');
  for(const bad of ['','core16','core16_1_2_3','core16_1_2_3_x','core16_1_2_1_2','laser_1_2_3_4','core16_1_2_3_4_5','core16_1e9_2_3_4',Array(7).fill('core16_1_200_9_200').join('*')])assert.equal(readSamples(bad),null,bad+' passes for a biopsy')
}

// The tissue on the slide is that of the section, whichever tile it lies in, and nothing surrounds it but glass.
function tissue(){
  const R=rng(5);let same=0;
  for(const [text,id,pl,sx,stain] of [[mixed.trio,'hepatitis-c',0,0,''],[mixed.brain,'gbm',0,0,''],[mixed.bites,'celiac',0,1,''],['core16_-101_594_-87_583','cirrhosis',0,0,'masson'],['core14_-106_418_-92_407','ilc',1,0,'e-cadherin']]){
    show(id,pl,sx,stain);const samples=readSamples(text),pieces=B.lay(samples);
    for(let i=0;i<60;i++){
      const p=pieces[i%pieces.length],[a,b,c,d]=p.seen,X=a+(c-a)*(.1+.8*R()),Y=b+(d-b)*(.3+.4*R()),s=B.into(p,X,Y),px=[.5,2,9][i%3];if(!s)continue;
      E.setBiopsy(samples);const on=E.identify(X*1000,Y*1000,px);E.setBiopsy(null);const of=E.identify(s[0]*1000,s[1]*1000,px);
      if(of.part==='Lumen')continue;
      assert.deepEqual([on.organ,on.part],[of.organ,of.part],text+' at '+[X,Y]);same++
    }
    E.setBiopsy(samples);
    assert.equal(E.identify(30000,500,4).organ,'Glass');
    // One pixel, from tiles that start at different places
    const whole=new Uint8ClampedArray(64*64*4),part=new Uint8ClampedArray(64*64*4),[a,b,c,d]=pieces[0].seen,x=(a+c)*500;let y=d*1000;
    while(!B.into(pieces[0],x/1000,y/1000))y-=5;   // the lower edge, in the middle of the piece
    for(const px of [1.2,6,40]){
      const x0=x-32*px,y0=y-20*px;E.renderTile(x0,y0,px,64,whole);E.renderTile(x0+17*px,y0-9*px,px,64,part);let off=0,seen=0;
      for(let j=0;j<40;j++)for(let i=20;i<64;i++){const k=(j*64+i)*4,l=((j+9)*64+i-17)*4;for(let n=0;n<3;n++)off+=Math.abs(whole[k+n]-part[l+n])>2;seen+=Math.abs(whole[k]-glass[0])>3}
      assert.equal(off,0,text+' depends on its tiles at '+px);assert.ok(seen>40,text+' is empty at '+px)
    }
    E.setBiopsy(null)
  }
  assert.ok(same>200);
  // Putting the biopsy away brings back the section.
  show('',0,0);const a=new Uint8ClampedArray(48*48*4),b=new Uint8ClampedArray(48*48*4);
  E.renderTile(-90000,620000,4,48,a);E.setBiopsy(readSamples(mixed.core));E.renderTile(40000,10000,20,48,b);E.setBiopsy(null);E.renderTile(-90000,620000,4,48,b);assert.deepEqual(a,b)
}

// Where the instruments that work from a surface touch down. The second point lies 1 mm deeper, in tissue.
function surfaces(){
  const touch=(id,pl,sx,skin,x,y,organ,reach=3)=>{
    show(id,pl,sx);const s=B.surface(skin,x,y,reach),why=(id||'normal')+' at '+[x,y];assert.ok(s,why+' has no surface');near(Math.hypot(s[2]-s[0],s[3]-s[1]),1,1e-6,why);
    assert.ok(Math.hypot(s[0]-x,s[1]-y)<=reach+.01,why);
    const at=d=>E.identify((s[0]+(s[2]-s[0])*d)*1000,(s[1]+(s[3]-s[1])*d)*1000,4);
    assert.match(at(.35).organ,organ,why);assert.notEqual(at(.35).organ,'Glass',why);
    const out=at(-.35);assert.ok(out.organ==='Glass'||out.rgb[1]>240||/Villus|villus|frond|papilla/i.test(out.part)||skin,why+' points the wrong way, to '+out.part)
  };
  touch('psoriasis',0,0,true,146,1260,/Skin/);touch('bcc',1,0,true,-93.35,78,/Skin/);touch('ka',0,0,true,125.4,293.7,/Skin/);touch('',0,1,true,-154.2,597.5,/Skin/);
  for(const [x,y,organ] of [[-114.8,760,/colon/i],[-48.2,690.9,/Duodenum/],[113.3,612,/Stomach/],[14.77,880,/bladder/],[8.9,300,/Trachea/],[2.3,238.3,/Vocal/],[3.8,840,/Uterus/]])touch('',0,0,false,x,y,organ);
  touch('uc-bladder',0,1,false,9.2,877,/bladder/,5);touch('colon',1,0,false,-58.5,676.5,/colon/i);touch('cin3',1,0,false,-11.13,883.6,/Cervix/);
  show('',0,0);
  for(const [x,y] of [[-100,752],[-22,270],[141,1078],[143,410],[130,628],[95,1742]])assert.equal(B.surface(false,x,y,3),null,'a lining inside solid tissue at '+[x,y]);
  assert.equal(B.surface(true,20,700,5),null,'skin in the pancreas');E.setPlane(2);assert.equal(B.surface(true,20,21,5),null,'skin on the brainstem')
}

// The labels on a grid over one sample, or over all of them
function labels(text,only,step=.06,px=4){
  const samples=readSamples(text),out=[];E.setBiopsy(samples);
  for(const p of B.lay(samples))if(only===undefined||p.n===only){const [a,b,c,d]=p.seen;for(let y=b;y<d;y+=step)for(let x=a;x<c;x+=step){const r=E.identify(x*1000,y*1000,px);if(r.organ!=='Glass')out.push([x,y,r.part,r.organ])}}
  E.setBiopsy(null);return out
}
const share=(list,re)=>list.filter(q=>re.test(q[2])).length/list.length;
// Groups of points no further apart than `link`, for structures that are counted
function groups(list,link,least){
  const seen=new Set(),out=[];
  for(let i=0;i<list.length;i++)if(!seen.has(i)){
    const todo=[i];seen.add(i);let n=0;
    while(todo.length){const k=todo.pop();n++;for(let j=0;j<list.length;j++)if(!seen.has(j)&&Math.hypot(list[j][0]-list[k][0],list[j][1]-list[k][1])<=link){seen.add(j);todo.push(j)}}
    if(n>=least)out.push(n)
  }
  return out.length
}
function captions(){
  const known=new Set(stops().map(s=>s.id)),byId=new Map();
  for(const st of tour){
    assert.ok(/^[a-z-]+$/.test(st.id)&&!known.has(st.id)&&!byId.has(st.id),st.id+' is not a new ID');byId.set(st.id,st);
    const c=cases.get(st.path);assert.ok(c&&readSamples(st.biopsy),st.id);assert.ok(!st.stain||c.stains.includes(st.stain),st.id+' has no such stain');
    assert.match(st.t,/^[A-Z].*[^.]$/);assert.match(st.s,/^[A-Z].*\.$/);assert.ok(st.s.length<250,st.id+' has a long caption: '+st.s.length);
    if(c.sex!==undefined)assert.equal(st.sex,c.sex,st.id+' needs the anatomy of its case')
  }
  const of=(id,only,...rest)=>{const st=byId.get(id);show(st.path,st.pl|0,st.sex|0);return labels(st.biopsy,only,...rest)};
  let L=of('liver-core',undefined,.04);const tracts=groups(L.filter(q=>/^(?:Portal|Bile duct|Hepatic arteriole|Lymphocyte)/.test(q[2])),.13,18);assert.ok(tracts>20&&tracts<30,'the liver core has '+tracts+' portal tracts');
  assert.ok(share(of('core-in-pieces'),/septum|Septal/)>.15);assert.ok(B.lay(readSamples(byId.get('core-in-pieces').biopsy)).length>=3);
  for(const id of ['missed-scar','map-on-a-core']){L=of(id);assert.ok(share(L,/Focal nodular hyperplasia/)>.3);assert.equal(share(L,/central scar/),0,id+' holds the scar')}
  L=of('nine-glomeruli',undefined,.03);assert.equal(share(L,/Focal segmental/),0,'the core holds a scar');const tufts=groups(L.filter(q=>/Glomerular tuft|Bowman|Urinary space/.test(q[2])),.07,14);assert.equal(tufts,9,'whole glomeruli');
  assert.ok(share(of('two-prostate-cores',0),/adenocarcinoma/)>.2);assert.equal(share(of('two-prostate-cores',1),/adenocarcinoma/),0);
  L=of('in-situ-on-a-core');assert.ok(share(L,/in situ/)>.015);assert.equal(share(L,/Invasive/),0,'the in situ core holds invasive carcinoma');
  L=of('lobular-on-a-core');assert.ok(share(L,/single file|between adipocytes/)>.05);
  L=of('edge-and-center',0);assert.ok(share(L,/^Layer/)>.1&&share(L,/Glioblastoma/)>.05);assert.equal(share(L,/necrosis|pseudopalis|microvascular/),0);assert.ok(share(of('edge-and-center',1),/necrosis/)>.02);
  // Tumor cells reach the outer third of the core, where there are far fewer than in the inner third.
  L=of('beyond-the-edge',undefined,.02,1);{const X=L.map(q=>q[0]),lo=Math.min(...X),third=(Math.max(...X)-lo)/3,part=k=>share(L.filter(q=>Math.floor((q[0]-lo)/third)===k),/· tumor cell/);assert.ok(part(0)>.002&&part(0)<.25*part(2),'tumor cells along the core '+[0,1,2].map(part))}
  L=of('edge-of-a-polyp');assert.ok(share(L,/residual adenoma/)>.1&&share(L,/Crypt of/)>.05);assert.equal(share(L,/Invasive/),0);
  for(const n of [0,2])assert.equal(share(of('skipped-segment',n),/Crohn/),0,'bite '+(n+1)+' is inflamed');
  L=of('skipped-segment',1);for(const re of [/Submucosal fibrosis/,/Branched crypt/,/Shortened crypt/,/Inflamed/])assert.ok(share(L,re)>.002,'bite 2 lacks '+re);assert.equal(share(L,/Muscularis propria|Circular/),0);
  L=of('no-muscle');assert.ok(share(L,/papillary frond/)>.8);assert.equal(share(L,/Detrusor|Lamina propria|desmoplasia|nest/),0);
  L=of('beside-the-bone');assert.ok(share(L,/paratrabecular/)>.03);
  for(const n of [0,1])assert.ok(share(of('strip-or-node',n),/neoplastic follicle/)>.2);assert.ok(share(of('strip-or-node',1),/Capsule/)>.003);
  L=of('too-small-for-a-pattern',0);assert.ok(share(L,/dense fibrosis|Fibroblastic|fibrotic/i)>.1&&share(L,/Alveoli/)>.02);assert.equal(share(L,/honeycomb/),0);
  L=of('too-small-for-a-pattern',1,.12);assert.ok(share(L,/honeycomb/)>.08&&share(L,/Alveoli/)>.15&&share(L,/dense fibrosis/)>.08);
  assert.ok(share(of('far-from-the-heart'),/Amyloid/)>.02);
  // Along the deep edge of a shave, 50 um inside the cut
  const deep=(id,re)=>{
    const st=byId.get(id);show(st.path,0,0);const [p]=B.lay(readSamples(st.biopsy)),cut=B.cut(p).filter(q=>!q[2]),mid=[cut.reduce((s,q)=>s+q[0],0)/cut.length,cut.reduce((s,q)=>s+q[1],0)/cut.length];let n=0;
    for(const [x,y] of cut){const l=Math.hypot(mid[0]-x,mid[1]-y);n+=re.test(E.identify((x+(mid[0]-x)/l*.05)*1000,(y+(mid[1]-y)/l*.05)*1000,2).part)}
    return n/cut.length
  };
  assert.ok(deep('cut-through-the-base',/Melanoma/)>.35,'the shave leaves little of the melanoma behind');
  L=of('top-of-the-crater');assert.ok(share(L,/keratin plug/)>.3&&share(L,/glassy/)>.2);assert.equal(share(L,/lobular edge|Reticular dermis/),0,'the shave reaches the base')
}

// A biopsy of the quiz holds some of the disease, and one that missed it holds none. Compare every point with normal tissue.
function questions(){
  const least=[1,''];
  for(const q of quiz){
    const id='biopsy-'+(q.id||q.case),c=cases.get(q.case);assert.ok(c&&readSamples(q.biopsy),id);assert.ok(!q.stain||c.stains.includes(q.stain),id);
    const sex=q.sex??c.sex??(/\b(?:woman|girl)\b/.test(q.history)?0:1);
    show(q.case,q.pl|0,sex);const ill=labels(q.biopsy,undefined,.1);show('',q.pl|0,sex);const well=labels(q.biopsy,undefined,.1);
    assert.equal(ill.length>20,true,id+' holds almost nothing');
    const key=([x,y])=>x.toFixed(3)+'/'+y.toFixed(3),normal=new Map(well.map(r=>[key(r),r[2]])),changed=ill.filter(r=>normal.get(key(r))!==r[2]).length/ill.length;
    if(q.missed)assert.equal(changed,0,id+' has '+(changed*100).toFixed(1)+'% of its tissue changed');
    else{assert.ok(changed>.005,id+' has only '+(changed*100).toFixed(1)+'% of its tissue changed');if(changed<least[0])least.splice(0,2,changed,id)}
  }
  return least
}
geometry();tissue();surfaces();captions();const [low,which]=questions();
console.log('Biopsies passed: '+Object.keys(mixed).length+' layouts, '+tour.length+' tour stops and '+quiz.length+' questions ('+quiz.filter(q=>q.missed).length+' missed the lesion). '+which+' holds the least disease, '+(low*100).toFixed(1)+'% of its tissue.');
