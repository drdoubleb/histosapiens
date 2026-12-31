// No liver tumor may change its look when the viewer passes from one tile level to the next. Each level is halved and compared with the next coarser one,
// after a blur over 4 x 4 pixels, which leaves shifts of color and texture and drops the noise of single samples. The mean color must hold in the stains too.
const {engine,BUILD}=require('../lib.js'),assert=require('node:assert/strict'),E=engine(BUILD,0,0),B=4;
const tile=(x,y,px,W)=>{const N=W/px,t=new Uint8ClampedArray(4*N*N);E.renderTile(x-W/2,y-W/2,px,N,t);return t};
const site=id=>id==='ecca'?[-35000,640000]:id==='cirrhosis'?[-91600,587800]:[-90600,581000];
const shift=(fine,coarse)=>{ // 0 to 255
  const N=Math.sqrt(coarse.length/4),M=2*N;let sum=0,n=0;
  for(let j=0;j+B<=N;j+=B)for(let i=0;i+B<=N;i+=B)for(let k=0;k<3;k++){
    let d=0;for(let v=j;v<j+B;v++)for(let u=i;u<i+B;u++){const a=4*(2*v*M+2*u)+k;d+=(fine[a]+fine[a+4]+fine[a+4*M]+fine[a+4*M+4])/4-coarse[4*(v*N+u)+k]}
    sum+=(d/B/B)**2;n++}
  return Math.sqrt(sum/n)
};
const most={},W=5120;
for(const id of ['hcc','hca','iha','bhca','fnh','icca','ecca','cirrhosis']){
  E.setPathology(id);E.setStain('');const [x,y]=site(id),L=[8,16,32].map(px=>tile(x,y,px,W)),s=[shift(L[0],L[1]),shift(L[1],L[2])];
  most[id]=s;assert.ok(s[0]<5.6&&s[1]<3.4,id+' changes from 8 to 16 and from 16 to 32 um per pixel by '+s.map(v=>v.toFixed(1)))
}
// Bands and lobules of different density stay visible from farther off.
{E.setPathology('icca');const t=tile(-90600,581000,32,W),v=[];for(let i=0;i<t.length;i+=4)v.push(t[i+1]);const m=v.reduce((a,b)=>a+b)/v.length,s=Math.sqrt(v.reduce((a,b)=>a+(b-m)**2,0)/v.length);assert.ok(s>6,'lobules at 32 um per pixel: spread '+s.toFixed(1))}
const mean=t=>[0,1,2].map(k=>{let s=0;for(let i=k;i<t.length;i+=4)s+=t[i];return s/(t.length/4)});let worst=[0];
for(const [id,stain] of [['hcc','cd34'],['hcc','glutamine-synthetase'],['iha','lfabp'],['iha','crp'],['bhca','glutamine-synthetase'],['bhca','beta-catenin'],['fnh','lfabp'],['icca','ck7'],['icca','albumin-ish'],['','albumin-ish'],['','arginase-1'],['','lfabp'],['','beta-catenin'],['a1at','pasd']]){
  E.setPathology(id);E.setStain(stain);const [x,y]=id&&id!=='a1at'?site(id):site('cirrhosis'),c=[4,8,16].map(px=>mean(tile(x,y,px,1536)));
  const d=Math.max(...[1,2].flatMap(n=>c[n].map((v,k)=>Math.abs(v-c[n-1][k]))));if(d>worst[0])worst=[d,id||'normal',stain];
  assert.ok(d<6.5,(id||'normal liver')+' in '+stain+' changes its color between levels by '+d.toFixed(1))}
console.log('Liver zoom steps passed: 8 to 16 um per pixel '+Object.entries(most).map(([id,s])=>id+' '+s[0].toFixed(1)).join(', ')+'; largest change of color in a stain '+worst[0].toFixed(1)+' ('+worst.slice(1).join(', ')+').');
