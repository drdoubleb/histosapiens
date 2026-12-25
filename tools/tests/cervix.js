// Matched anterior cervical lip in the sagittal section. Coordinates in µm.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine(undefined,1);
const at=(x,y,px=0.25)=>E.identify(x,y,px);
const brown=({rgb:[r,,b]})=>r-b>32;
const ids=['cin1','cin3','cervixscc'];
// Either end of the squamous lesion, the columnar side of the junction,
// an endocervical gland and its lining, the opposite lip and the canal.
const controls=px=>[at(-13000,883180,px),at(-9040,881730,px),at(-9040,881630,px),
  at(-10000,881540,px),at(-10000,881500,px),at(-6450,882995,px),at(-8200,882900,px)];
for(const stain of ['','p16','hpv-hr'])for(const px of [0.25,1,4,16]){
  E.setStain(stain);E.setPathology('');
  const normal=controls(px);
  if(stain)assert(!normal.some(brown));
  for(const id of ids){
    E.setPathology(id);
    assert.deepEqual(controls(px),normal,id+' spared tissue at '+px)
  }
}
// Use the basal contour in Normal to distinguish an intact rete ridge
// from tumor in stroma. Cross both attached tongues and separate nests.
E.setStain();E.setPathology('');
const bed=[];
for(let x=-11700;x<=-10000;x+=25)for(let y=882100;y<=883450;y+=10){
  const q=at(x,y);
  if(/stroma|lamina propria/i.test(q.part))bed.push([x,y,q])
}
for(const id of ['cin1','cin3']){
  E.setPathology(id);
  for(const [x,y,q] of bed)assert.deepEqual(at(x,y),q,id+' confined to epithelium')
}
E.setPathology('cervixscc');
const nests=[],stroma=[];
for(const [x,y] of bed){
  const {part}=at(x,y);
  if(part.startsWith('Cervical SCC · '))nests.push([x,y]);
  else if(part.endsWith('desmoplasia')||part.endsWith('stromal lymphocyte'))stroma.push([x,y])
}
assert(nests.some(([,y])=>y<882900),'deep invasive nests');
assert(stroma.length>0,'reactive stroma');
for(const stain of ['p16','hpv-hr']){
  E.setStain(stain);
  const coverage=nests.filter(([x,y])=>brown(at(x,y))).length/nests.length;
  assert(stain==='p16'?coverage>0.5:coverage>0&&coverage<0.5,stain+' in invasive cells');
  assert(!stroma.some(([x,y])=>brown(at(x,y))),stain+' should spare reactive stroma')
}
// Compare the lower and upper thirds of the same rete ridge. Sample
// many cells so that individual mitoses and punctate signals can vary.
function fraction(stain,y0){
  E.setStain(stain);
  let count=0,total=0;
  for(let x=-11170;x<=-11090;x++)for(let y=y0;y<y0+48;y++){
    const q=at(x,y);
    if(stain?brown(q):q.rgb[0]<145)count++;
    total++
  }
  return count/total
}
for(const id of ['',...ids]){
  E.setPathology(id);
  const low=883267,high=883480,p16=fraction('p16',low),top=fraction('p16',high),
    lowerRNA=fraction('hpv-hr',low),rna=fraction('hpv-hr',high);
  if(!id){assert.equal(p16+top+lowerRNA+rna,0);continue}
  const basal=fraction('',low),upper=fraction('',high);
  assert(rna>0&&rna<0.5,id+' localized HPV RNA');
  if(id==='cin1'){
    assert(basal>upper,'superficial maturation');
    assert(p16+top>0&&p16+top<0.85,'patchy p16');
    assert(rna>2*lowerRNA,'HPV signal concentrated in maturing cells')
  }else{
    assert(upper>0.6*basal,id+' full-thickness nuclear crowding');
    assert(p16>0.5&&top>0.5,id+' block p16');
    assert(lowerRNA>0,id+' basal HPV signal')
  }
}
// Follow both shoulders from normal into lesional epithelium, and the
// CIN1 maturation front from the surface toward the base. Align each
// transect to its first lesional cell so a wavy edge cannot hide a gap.
function transition(name,point,inside){
  const width=12,nuclei=[0,0,0,0],step=[0,0,0];
  let n=0;
  for(let i=0;i<140;i++){
    let p=-160;
    while(p<160&&!inside.test(at(...point(i,p)).part))p+=4;
    if(p>=160||p===-160)continue;
    while(inside.test(at(...point(i,p-1)).part))p--;
    // Compare four adjacent bands about one normal cell wide. The inner
    // two should retain nuclei even where the cell population changes.
    for(let k=-2*width;k<2*width;k++)if(at(...point(i,p+k)).rgb[0]<145)nuclei[Math.floor(k/width)+2]++;
    const a=at(...point(i,p-width/2),8),b=at(...point(i,p+width/2),8);
    for(let ch=0;ch<3;ch++)step[ch]+=b.rgb[ch]-a.rgb[ch];
    n++
  }
  assert(n>=100,name+' boundary in field');
  const [a,b,c,d]=nuclei;
  assert(Math.min(b,c)>0.4*(a+d)/2,name+' nuclear gap');
  assert(step.every(v=>Math.abs(v)/n<12),name+' abrupt H&E change at scanning power')
}
E.setStain();
for(const id of ids){
  E.setPathology(id);
  transition(id+' outer margin',(i,p)=>[-12440+p,883270+i],/^CIN|^HSIL/);
  transition(id+' canal margin',(i,p)=>[-8960-i,882090+p],/^CIN|^HSIL/)
}
E.setPathology('cin1');
transition('CIN1 maturation',(i,p)=>[-11700+10*i,883380-p],/lower third|mitotic/);
console.log('Cervical squamous lesions, epithelial transitions, stromal invasion, p16, HPV RNA and spared controls passed.');
