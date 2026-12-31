// No liver tissue may change its look when the viewer passes from one tile level to the next.
const {engine,BUILD}=require('../lib.js'),assert=require('node:assert/strict'),E=engine(BUILD,0,0);
const tile=(x,y,px,W)=>{const N=W/px,t=new Uint8ClampedArray(4*N*N);E.renderTile(x-W/2,y-W/2,px,N,t);return t};
const site=id=>id==='ecca'?[-35000,640000]:id==='cirrhosis'?[-91600,587800]:[-90600,581000];
// Every level has to look like the close-up with its pixels put together: the same mean color, in the field and in each block of 128 um, about the same
// contrast, and light and dark in the same places. The close-up is a tile at 2 um per pixel, 1 mm wide. Nuclei, plates, sinusoids, fat and stained cells
// must neither vanish nor appear from one level to the next.
const seen={least:[9],most:[0],color:[0],block:[0],same:[9]},note=(k,v,low,where)=>{if(low?v<seen[k][0]:v>seen[k][0])seen[k]=[v,where]};
for(const [id,stain,x,y,name] of [['hcc','',-91500,582000,'plates'],['hcc','',-89750,578500,'pseudoglands'],['hcc','',-97000,582300,'solid nodule'],['hcc','',-95750,584600,'fatty nodule'],['hcc','',-107000,580000,'liver around it'],
  ['hca','',-91500,582000],['iha','',-91500,582000],['bhca','',-91500,582000],['fnh','',-91500,582000],['icca','',-91500,582000],['ecca','',-35000,640000],['cirrhosis','',-91600,587800],['','',-91600,587800],['mash','',-91600,587800],['acetaminophen','',-91600,587800],['hepatitis-c','',-91600,587800],
  ['hcc','arginase-1',-91500,582000],['hcc','glypican-3',-95750,584600],['bhca','beta-catenin',-91500,582000],['cirrhosis','glutamine-synthetase',-91600,587800],['','arginase-1',-91600,587800],['','reticulin',-91600,587800]]){
  E.setPathology(id);E.setStain(stain);const W=1024,N=W/2,near=tile(x,y,2,W),what=[id||'normal liver',name,stain].filter(Boolean).join(' ');
  for(const px of [4,8,16,32]){
    const M=W/px,b=px/2,B=M/8,far=tile(x,y,px,W),m=[0,0,0],p=[],q=[],blocks=Array.from({length:64},()=>[0,0,0]),at=what+' at '+px+' um per pixel ';
    for(let j=0;j<M;j++)for(let i=0;i<M;i++){
      let P=0,Q=0;const c=blocks[Math.floor(j/B)*8+Math.floor(i/B)];
      for(let k=0;k<3;k++){let v=0;for(let g=0;g<b;g++)for(let h=0;h<b;h++)v+=near[4*((j*b+g)*N+i*b+h)+k];v/=b*b;const w=far[4*(j*M+i)+k];m[k]+=(w-v)/M/M;c[k]+=(w-v)/B/B;P+=v/3;Q+=w/3}
      p.push(P);q.push(Q)}
    const avg=l=>l.reduce((r,v)=>r+v)/l.length,A=avg(p),C=avg(q),sp=Math.sqrt(avg(p.map(v=>(v-A)**2))),sq=Math.sqrt(avg(q.map(v=>(v-C)**2))),ratio=sq/sp,
      same=avg(p.map((v,i)=>(v-A)*(q[i]-C)))/sp/sq,color=Math.max(...m.map(Math.abs)),block=blocks.map(c=>Math.hypot(...c)).sort((u,v)=>u-v)[57];
    note('least',ratio,true,at);note('most',ratio,false,at);note('color',color,false,at);note('block',block,false,at);if(px<16)note('same',same,true,at);
    assert.ok(color<(stain?12:8),at+'is off in color by '+color.toFixed(1));
    assert.ok(block<(stain?34:18),at+'has patches that are off in color by '+block.toFixed(1));
    assert.ok(ratio>(px>16?0.55:0.60)&&ratio<1.30,at+'has '+(100*ratio).toFixed(0)+'% of the contrast that it should have');
    assert.ok(px>8||same>0.45,at+'shows other places light and dark than the close-up: r '+same.toFixed(2))}
}
// A sinusoid that a bend of the net has opened wide stays open.
E.setPathology('bhca');E.setStain('');for(const px of [2,4,8,16]){const g=E.identify(-91204,581114,px).rgb[1];assert.ok(g>170,'a wide sinusoid at '+px+' um per pixel is filled: green '+g.toFixed(0))}
// Bands and lobules of different density stay visible from farther off.
{E.setPathology('icca');E.setStain('');const t=tile(-90600,581000,32,5120),v=[];for(let i=0;i<t.length;i+=4)v.push(t[i+1]);const m=v.reduce((a,b)=>a+b)/v.length,s=Math.sqrt(v.reduce((a,b)=>a+(b-m)**2,0)/v.length);assert.ok(s>6,'lobules at 32 um per pixel: spread '+s.toFixed(1))}
const mean=t=>[0,1,2].map(k=>{let s=0;for(let i=k;i<t.length;i+=4)s+=t[i];return s/(t.length/4)});let worst=[0];
for(const [id,stain] of [['hcc','cd34'],['hcc','glutamine-synthetase'],['iha','lfabp'],['iha','crp'],['bhca','glutamine-synthetase'],['bhca','beta-catenin'],['fnh','lfabp'],['icca','ck7'],['icca','albumin-ish'],['','albumin-ish'],['','arginase-1'],['','lfabp'],['','beta-catenin'],['a1at','pasd']]){
  E.setPathology(id);E.setStain(stain);const [x,y]=id&&id!=='a1at'?site(id):site('cirrhosis'),c=[4,8,16].map(px=>mean(tile(x,y,px,1536)));
  const d=Math.max(...[1,2].flatMap(n=>c[n].map((v,k)=>Math.abs(v-c[n-1][k]))));if(d>worst[0])worst=[d,id||'normal',stain];
  assert.ok(d<6.5,(id||'normal liver')+' in '+stain+' changes its color between levels by '+d.toFixed(1))}
const say=(k,f)=>f(seen[k][0])+' ('+seen[k][1].trim()+')',share=v=>(100*v).toFixed(0)+'%',one=v=>v.toFixed(1);
console.log('Liver zoom passed. Contrast '+say('least',share)+' to '+say('most',share)+' of the averaged close-up. Off in color by '+say('color',one)+', in a patch by '+say('block',one)+'. Least agreement: r '+say('same',v=>v.toFixed(2))+'. Largest change of color in a stain '+one(worst[0])+' ('+worst.slice(1).join(', ')+').');
