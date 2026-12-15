// The female coronal section. Run node build.js, then node tools/tubal.js.
const assert=require('node:assert/strict'),{engine,BUILD,stops}=require('./lib.js'),E=engine(BUILD,0,0);
const at=(x,y,px)=>E.identify(x*1000,y*1000,px);
const path=[[6,830],[7.8,829.38],[10.5,827.7],[16.5,823.55],[19.44,821.49],[20.44,820.9],[22.5,820],
  [24.94,819],[26.216,818.552],[27.501,818.186],[28.752,817.944],[29.931,817.868],[31,818],
  [31.92,818.307],[32.853,818.758],[33.788,819.334],[34.715,820.015],[35.621,820.78],[36.495,821.609],
  [37.327,822.481],[38.104,823.376],[38.817,824.275],[39.452,825.156],[40,826],[40.54,827.078],
  [40.953,828.28],[41.259,829.556],[41.479,830.856],[41.632,832.132],[41.74,833.33],[41.9,836.8]];
for(const side of [-1,1]){
  // Follow a path down the middle of the tube, even where the ampullary folds nearly meet.
  for(const px of [1,16,25,64]){
    const organs=[];
    for(let i=1;i<path.length;i++){
      const [a,b]=path[i-1],[c,d]=path[i],n=Math.ceil(100*Math.hypot(c-a,d-b));
      for(let k=0;k<n;k++){
        const x=side*(a+(c-a)*k/n),y=b+(d-b)*k/n,q=at(x,y,px);
        assert(['Uterine cavity','Lumen','Peritoneal cavity'].includes(q.part),[x,y,px,q.organ,q.part].join(' '));
        if(q.organ!==organs.at(-1))organs.push(q.organ)}}
    assert.deepEqual(organs,['Uterus','Fallopian tube','Peritoneum'])}
  const part=(x,y,px=1)=>at(x*side,y,px).part;
  assert.equal(part(16.5,824.18),'Lamina propria');
  assert.equal(at(16.5*side,824.8,1).organ,'Uterus');
  assert.equal(part(22,821.42),'Circular smooth muscle');
  assert.equal(part(22,821.95),'Longitudinal smooth muscle');
  assert.equal(part(22,822.4),'Serosa');
  // A free finger carries epithelium and cilia round both sides.
  for(const x of [40.16,44.59]){
    const stack=new Set();
    for(let y=835.4;y<837;y+=0.001)stack.add(part(x,y));
    for(const p of ['Fimbria','Ciliated columnar epithelium','Cilia','Peritoneal cavity'])assert(stack.has(p),side+' '+x+' '+p)}
  assert.equal(at(42*side,840,1).organ,'Ovary')}
for(const title of ['Uterotubal junction','Fimbriae']){
  const stop=stops().find(s=>s.t===title);
  assert(stop,title);
  assert.equal(stop.sex,0);
  assert.equal(stop.pl|0,0);
  assert.equal(at(stop.x,stop.y,stop.w/1280).organ,'Fallopian tube')}
console.log('tubal: both uterine openings, intramural passages, muscle layers, ampullae and free fimbriae passed');
