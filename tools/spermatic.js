// The rectal wall at the seminal vesicle, and the ducts in both male sections.
// Run node build.js, then node tools/spermatic.js.
const assert=require('node:assert/strict'),{engine,BUILD,stops}=require('./lib.js'),{API,ev}=require('./debug.js');
const {crSpline,curvePt,sdf,sarc}=ev('({crSpline,curvePt,sdf,sarc})');
const epi='Epididymis',vas='Ductus deferens',amp='Ampulla of ductus deferens',sv='Seminal vesicle',
  duct='Ejaculatory duct',ur='Prostatic urethra',rete='Rete testis',eff='Efferent ductules';

// Keep the paths through the narrow channels independent of the outlines.
const feeds=[[[-1.03,0.78],[-1.18,0.29],[-1.06,-0.3],[-1.32,-0.88],[-1.52,-1.48],[-1.22,-1.8],[-1.34,-2.21],[-0.88,-2.47],[-0.53,-2.18]],
 [[-0.52,0.78],[-0.59,0.32],[-0.34,-0.21],[-0.66,-0.81],[-0.48,-1.28],[-0.72,-1.72],[-0.53,-2.18],[-0.19,-2.05]],
 [[0.2,0.6],[0.43,0.16],[0.18,-0.61],[0.43,-1.12],[0.11,-1.56],[-0.19,-2.05],[0.19,-2.47],[0.63,-2.18]],
 [[1.09,0.78],[1.21,0.27],[0.91,-0.51],[1.31,-1.06],[1.11,-1.55],[1.41,-2.03],[1.15,-2.35],[0.63,-2.18]]];
const outlet=crSpline([[8.48,896.37],[6.61,897.4],[5.4,898.72],[3.32,901.22],[1.87,903.64],[0.92,905.76],[0.74,906.64]],false,0.012);
const svPath=crSpline([[13.97,897.8],[12.37,898.39],[10.09,898.7],[7.63,898.45],[5.44,898.65]],false,0.012);

// Compare whole fields of coiled profiles at one magnification. A dark
// head occupies only a fraction of a lumen labelled as containing sperm.
function maturation(E,pl,side){
  const stages=['Spermatogonium','Primary spermatocyte','Round spermatid','Elongating spermatid'];
  // Walk one radius of the profile shared by the two close-ups.
  if(!pl&&side===1)for(const px of [0.2,0.75]){
    const seen=new Set();
    for(let x=11440;x<=11532;x+=0.25){
      const {part}=E.identify(x,957973,px);
      if(stages.includes(part)||part==='Tubule lumen')seen.add(part)}
    assert.deepEqual([...seen],[...stages,'Tubule lumen'],'germ cells from base to lumen')}
  function field(cx,cy,organ){
    const counts=new Map();let dark=0,myoid=0;
    for(let y=cy-360;y<cy+360;y+=7)for(let x=cx-360;x<cx+360;x+=7){
      const q=E.identify(x,y,0.3);
      if(q.organ!==organ)continue;
      counts.set(q.part,(counts.get(q.part)||0)+1);
      if(q.part==='Peritubular myoid layer'&&q.rgb[0]<160)myoid++;
      if(q.part==='Spermatozoa in the lumen'&&q.rgb[0]<152)dark++}
    const n=part=>{assert(counts.has(part),[pl,cx,cy,part].join(' '));return counts.get(part)};
    if(organ==='Testis'){
      for(const part of ['Sertoli cell',...stages])n(part);
      assert(myoid>0&&myoid<n('Peritubular myoid layer')/3,'scattered myoid nuclei along the tubule');
      return}
    return {lining:n('Pseudostratified epithelium')+n('Principal cell')+n('Basal cell'),fringe:n('Stereocilia'),
      muscle:n('Smooth muscle coat'),heads:dark/n('Spermatozoa in the lumen')}}
  if(pl)field(-53000,950000,'Testis');else field(side*11500,958000,'Testis');
  const head=pl?field(-49000,935000,epi):field(side*12000,938600,epi);
  const tail=pl?field(-43700,961000,epi):field(side*16000,974650,epi);
  assert(head.lining>tail.lining&&head.fringe>tail.fringe,'taller lining and longer stereocilia in the head');
  assert(tail.muscle>head.muscle&&tail.heads>head.heads,'more muscle and denser luminal sperm in the tail')}

function coverings(E,pl,side){
  // From loose stroma towards the gonad, the two mesothelia must face
  // one another across a single thin film, outside the fibrous capsule.
  const [start,end,y]=pl?[-62650,-62550,950000]:[5500,5650,945000];
  const [cx,cy]=pl?[-55000,931000]:[10550,932200];
  for(const px of [0.25,1,4,16,64]){
    const layers=[];
    for(let x=start;x<=end;x++){
      const {part}=E.identify(x*side,y,px);
      if(layers.at(-1)!==part)layers.push(part)}
    assert.deepEqual(layers,['Loose connective tissue','Parietal layer','Parietal mesothelium',
      'Serous cavity','Visceral mesothelium','Visceral layer','Tunica albuginea']);
    for(const [u,v,part] of [[0,0,'Testicular artery'],[-1210,10,'Pampiniform plexus'],
        [1205,480,'Pampiniform plexus'],[-2210,220,'Pampiniform plexus'],[2150,810,'Cremaster muscle']]){
      const q=E.identify(side*(cx+(pl?-v:u)),cy+(pl?u:v),px);
      assert.deepEqual([q.organ,q.part],['Spermatic cord',part])}
    if(!pl){
      for(const Y of [937000,958000,978000])assert.equal(E.identify(0,Y,px).part,'Scrotal septum');
      assert.equal(E.identify(2175*side,958000,px).part,'Tunica albuginea','closed reflection by vas')}}}

function trace(E,side,path,expected){
  for(const px of [1,4,16,64]){
    const seen=[];
    for(let i=0;i<path.length;i+=2){
      const X=side*path[i],Y=path[i+1],q=E.identify(1000*X,1000*Y,px);
      const open=q.organ===sv?q.part===(px>60?'Mucosal folds':'Secretion in the lumen'):
        q.part==='Lumen'||q.part==='Spermatozoa in the lumen'&&(q.organ===epi||q.organ===vas);
      if(!open)assert.fail([px,X,Y,q.organ,q.part].join(' '));
      if(seen.at(-1)!==q.organ)seen.push(q.organ)}
    assert.deepEqual(seen,expected)}}

// A coiled duct appears as many profiles in section. Walk the epididymis
// itself from the last coil at the tail to all four arrivals at the head.
function checkBody(E,side,course,arrivals){
  const [x,y]=course,h=0.15,w=201,seen=new Uint8Array(w*340),start=300*w+100;
  const todo=[start];
  while(todo.length){
    const i=todo.pop();
    if(seen[i])continue;
    seen[i]=1;
    const dx=i%w-100,dy=Math.floor(i/w)-300;
    if(E.identify(side*(x+h*dx)*1000,(y+h*dy)*1000,16).organ!==epi)continue;
    assert(Math.abs(dx)<100&&dy> -300&&dy<39);
    seen[i]=2;
    todo.push(i-w,i+w,i-1,i+1)}
  for(const p of arrivals){
    const i=start+Math.round((p.at(-2)-x)/h)+w*Math.round((p.at(-1)-y)/h);
    assert.equal(seen[i],2,'epididymal head disconnected from the tail')}}

function checkWall(E){
  // Location along the outline drives crypt spacing and longitudinal muscle.
  // At each depth it must advance, without a jump or a stretch of frozen wall.
  const rect=ev('plane().ORG.find(o=>o.name==="Rectum"&&o.sex===1).sh');
  for(const depth of [-2,-1.5,-0.8,0,1.85,2.45]){
    let last;
    for(let i=87500;i<=88100;i++){
      const y=i/100;
      let l=-21,r=-6;
      for(let j=0;j<24;j++){const x=(l+r)/2;if(sdf(rect,x,y)>depth)l=x;else r=x}
      const s=sarc(rect,l,y);
      if(last!==undefined)assert(s-last>0.004&&s-last<0.022,[l,y,depth,s-last].join(' '));
      last=s}}
  // Beside the seminal vesicle the rectum lies below the rectovesical reflection.
  const layers=['Adventitia','Muscularis propria','Submucosa','Muscularis mucosae','Lamina propria','Crypt of Lieberkühn','Lumen'];
  for(const y of [876.39,877.68,879,880.02,881]){
    let n=0;
    for(let x=-17600;x<=-7500;x+=4){
      const q=E.identify(x,1000*y,4);
      if(q.organ==='Rectum'&&q.part===layers[n])n++}
    assert.equal(n,layers.length,'missing '+layers[n]+' at '+y)}}

for(const pl of [0,1]){
  const E=engine(BUILD,pl,1);
  API.setPlane(pl);API.setSex(1);
  const cv=ev('plane().ORG.find(o=>o.fn===vasDeferens).cv'),course=[];
  for(let d=0;d<cv.L;d+=0.012)course.push(...curvePt(cv,d,0));
  course.push(...curvePt(cv,cv.L,0));
  const [x0,y0,a]=pl?[-46.28,938.62,0.62]:[11.2,942.62,1],b=Math.sqrt(1-a*a);
  const paths=feeds.map(p=>crSpline(p.map(([u,v])=>[x0+a*u-b*v,y0+b*u+a*v]),false,0.012));
  for(const side of pl?[1]:[1,-1]){
    coverings(E,pl,side);
    maturation(E,pl,side);
    for(const path of paths)trace(E,side,path,[rete,eff,epi]);
    checkBody(E,side,course,paths);
    trace(E,side,course,pl?[epi,vas]:[epi,vas,amp]);
    if(pl){checkWall(E);continue}
    trace(E,side,outlet,[amp,duct,ur]);
    trace(E,side,svPath,[sv,'Duct of seminal vesicle',duct]);

    // The two outlets are still separate just above the urethra.
    for(const [x,y,organ,part] of [
      [10.05,943.88,rete,'Simple cuboidal epithelium'],[10.026,942.28,eff,'Absorptive cells'],
      [10.215,942.28,eff,'Cilia'],[10.231,942.28,eff,'Ciliated columnar cells'],
      [1.279,958.3,vas,'Stereocilia'],[1.3,958.3,vas,'Pseudostratified epithelium'],
      [1.47,958.3,vas,'Inner longitudinal smooth muscle'],[1.7,958.3,vas,'Circular smooth muscle'],
      [1.98,958.3,vas,'Outer longitudinal smooth muscle'],[0,905.91,'Prostate','Fibromuscular stroma'],
      [0.68,905.91,duct,'Pseudostratified columnar epithelium'],[0.83,905.91,duct,'Lumen'],
      [0.63,906.18,ur,'Lumen'],[1.29,906.5,ur,'Urothelium']]){
      for(const px of [0.25,1,4,16]){
        const q=E.identify(side*x*1000,y*1000,px);
        assert.deepEqual([q.organ,q.part],[organ,part],[x,y,side,px,q.organ,q.part].join(' '))}}}
  if(!pl)for(const [name,organ,part] of [['Spermatogenesis','Testis','Primary spermatocyte'],
      ['Spermiogenesis','Testis','Elongating spermatid'],[epi,epi,'Spermatozoa in the lumen'],['Sperm storage',epi,'Spermatozoa in the lumen'],
      [rete,rete],[eff,eff],['Tail of the epididymis',vas],
      ['Vas deferens',vas],['Paired sperm ducts',vas],['Ejaculatory ducts',duct]]){
    const stop=stops().find(s=>s.t===name);
    assert(stop&&!stop.pl&&stop.sex===1,name);
    for(const width of [375,1280]){
      const q=E.identify(stop.x*1000,stop.y*1000,stop.w/width);
      assert.equal(q.organ,organ,name);
      if(part)assert.equal(q.part,part,name)}}}
console.log('spermatic: passed rectal wall, cord, coverings, germ cells, rete, efferent ductules, epididymal regions and continuity, vasa, paired outlets, linings, muscle and tour stops');
