// No liver tissue may change its look when the viewer passes from one tile level to the next.
const {engine,BUILD}=require('../lib.js'),assert=require('node:assert/strict'),E=engine(BUILD,0,0);
const tile=(x,y,px,W)=>{const N=W/px,t=new Uint8ClampedArray(4*N*N);E.renderTile(x-W/2,y-W/2,px,N,t);return t};
const site=id=>id==='ecca'?[-35000,640000]:id==='cirrhosis'?[-91600,587800]:[-90600,581000];
// Every level has to look like the close-up with its pixels put together: the same mean color and about the same contrast. The close-up is a tile at 2 um per
// pixel, 1 mm wide. Regions, fat, sinusoids and stained cells must neither vanish nor appear from one level to the next.
const range=[9,0,0,'',''];
for(const [id,stain,x,y,name] of [['hcc','',-91500,582000,'plates'],['hcc','',-89750,578500,'pseudoglands'],['hcc','',-97000,582300,'solid nodule'],['hcc','',-95750,584600,'fatty nodule'],['hcc','',-107000,580000,'liver around it'],
  ['hca','',-91500,582000],['iha','',-91500,582000],['bhca','',-91500,582000],['fnh','',-91500,582000],['icca','',-91500,582000],['ecca','',-35000,640000],['cirrhosis','',-91600,587800],['','',-91600,587800],['mash','',-91600,587800],['pbc','',-91600,587800],
  ['hcc','arginase-1',-91500,582000],['hcc','glypican-3',-95750,584600],['hca','arginase-1',-91500,582000],['cirrhosis','glutamine-synthetase',-91600,587800],['','arginase-1',-91600,587800]]){
  E.setPathology(id);E.setStain(stain);const W=1024,N=W/2,near=tile(x,y,2,W),what=[id||'normal liver',name,stain].filter(Boolean).join(' '),bile=id==='icca'||id==='ecca';
  for(const px of [4,8,16,32]){
    const M=W/px,b=px/2,far=tile(x,y,px,W),m=[0,0,0],n=[0,0,0],p=[],q=[];
    for(let j=0;j<M;j++)for(let i=0;i<M;i++){
      let P=0,Q=0;for(let k=0;k<3;k++){let v=0;for(let g=0;g<b;g++)for(let h=0;h<b;h++)v+=near[4*((j*b+g)*N+i*b+h)+k];v/=b*b;const w=far[4*(j*M+i)+k];m[k]+=v/M/M;n[k]+=w/M/M;P+=v/3;Q+=w/3}
      p.push(P);q.push(Q)}
    const sd=l=>{const c=l.reduce((r,v)=>r+v)/l.length;return Math.sqrt(l.reduce((r,v)=>r+(v-c)**2,0)/l.length)},ratio=sd(q)/sd(p),color=Math.max(...m.map((v,k)=>Math.abs(n[k]-v)));
    if(ratio<range[0]){range[0]=ratio;range[3]=what+' at '+px}if(ratio>range[1]){range[1]=ratio;range[4]=what+' at '+px}range[2]=Math.max(range[2],color);
    assert.ok(color<(stain?16:10),what+' at '+px+' um per pixel is off in color by '+color.toFixed(1));
    assert.ok(ratio>(bile||px>16?0.52:0.68)&&ratio<1.40,what+' at '+px+' um per pixel has '+(100*ratio).toFixed(0)+'% of the contrast that it should have')}
}
// Bands and lobules of different density stay visible from farther off.
{E.setPathology('icca');const t=tile(-90600,581000,32,5120),v=[];for(let i=0;i<t.length;i+=4)v.push(t[i+1]);const m=v.reduce((a,b)=>a+b)/v.length,s=Math.sqrt(v.reduce((a,b)=>a+(b-m)**2,0)/v.length);assert.ok(s>6,'lobules at 32 um per pixel: spread '+s.toFixed(1))}
const mean=t=>[0,1,2].map(k=>{let s=0;for(let i=k;i<t.length;i+=4)s+=t[i];return s/(t.length/4)});let worst=[0];
for(const [id,stain] of [['hcc','cd34'],['hcc','glutamine-synthetase'],['iha','lfabp'],['iha','crp'],['bhca','glutamine-synthetase'],['bhca','beta-catenin'],['fnh','lfabp'],['icca','ck7'],['icca','albumin-ish'],['','albumin-ish'],['','arginase-1'],['','lfabp'],['','beta-catenin'],['a1at','pasd']]){
  E.setPathology(id);E.setStain(stain);const [x,y]=id&&id!=='a1at'?site(id):site('cirrhosis'),c=[4,8,16].map(px=>mean(tile(x,y,px,1536)));
  const d=Math.max(...[1,2].flatMap(n=>c[n].map((v,k)=>Math.abs(v-c[n-1][k]))));if(d>worst[0])worst=[d,id||'normal',stain];
  assert.ok(d<6.5,(id||'normal liver')+' in '+stain+' changes its color between levels by '+d.toFixed(1))}
console.log('Liver zoom passed: contrast at 4 to 32 um per pixel '+(100*range[0]).toFixed(0)+'% ('+range[3]+') to '+(100*range[1]).toFixed(0)+'% ('+range[4]+') of the averaged close-up, color within '+range[2].toFixed(1)+'; largest change of color in a stain '+worst[0].toFixed(1)+' ('+worst.slice(1).join(', ')+').');
