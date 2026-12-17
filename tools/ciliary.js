// The exposed faces of both ciliary bodies, and the zonule to the lens.
const assert=require('node:assert/strict'),{engine,BUILD}=require('./lib');
const E=engine(BUILD,1,0);
const clear='Ciliary epithelium (non-pigmented)',dark='Ciliary epithelium (pigmented)';
for(const sign of [-1,1])for(const px of [0.25,1,2.19,4,7.85,16]){
  const at=(a,r)=>E.identify(-73000-a,118000+sign*r,px);
  const series=[];
  for(let a=6500;a<=8530;a+=2){
    const part=at(a,a<7050?6740:6040).part;
    if(part===clear||part===dark){if(part!==series.at(-1))series.push(part)}
    else if(series.at(-1))series.push('')}
  assert.deepEqual(series,Array.from({length:4},()=>[clear,dark,'',dark,clear,'']).flat());
  // There must be neither aqueous nor trapped pigment between iris and muscle.
  for(let r=6250;r<6850;r+=2){
    const q=at(8680-(r<6600?(r-6250)*0.32:0.32*350),r);
    assert(q.organ==='Eye · iris'||q.organ==='Eye · ciliary body',JSON.stringify({r,q}));
    assert(!q.part.includes('epithelium'))}
  // Trace each fibre in both directions from halfway across the gap,
  // requiring its first contact to be the lining or the capsule.
  if(px>=12)continue;
  let count=0;
  for(let a=6750;a<8500;a+=0.25){
    if(at(a,5060).part!=='Zonular fibres')continue;
    count++;
    for(const dir of [-1,1]){
      let x=a,y=5060;
      while(at(x,y).part==='Zonular fibres'){
        let l=x,h=x;
        while(at(l-0.25,y).part==='Zonular fibres')l-=0.25;
        while(at(h+0.25,y).part==='Zonular fibres')h+=0.25;
        x=(l+h)*0.5;y+=dir*2;
        if(y===5062)a=h;
        assert(y>4300&&y<6900)}
      assert.equal(at(x,y).part,dir<0?'Lens capsule':clear,JSON.stringify({x,y,sign,px}))}}
  assert.equal(count,12)}
console.log('ciliary: passed. Four lined folds, intact iris root and twelve fibre contacts on each side.');
