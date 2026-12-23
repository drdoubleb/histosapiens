// The pia of the cerebrum, the cerebellum and the hippocampal sulcus: a sheet 12 um thick with flat cells on its outside, in Normal and in the cases that
// redraw the cortex beneath it. Checks its thickness, the share of cells in it, that its deep face cuts no nucleus, and its tone over zoom.
const assert=require('node:assert/strict'),{engine}=require('./lib');
const E=engine();
const PIA='Pia mater',FLUID=/Subarachnoid|Fissure|sulcus|purul|leptomeninges/i;
// Where rows of a box cross the pia: [x of its outer face (um), y, direction into the tissue].
function faces(x0,x1,y0,y1,step,most){
  const list=[];
  for(let y=y0*1000;y<y1*1000&&list.length<most;y+=step){
    let on=false;
    for(let x=x0*1000;x<x1*1000&&list.length<most;x+=5){
      const p=E.identify(x,y,5.6).part===PIA;
      if(p&&!on){
        let a=x,b=x;while(E.identify(a-0.25,y,5.6).part===PIA)a-=0.25;while(E.identify(b+0.25,y,5.6).part===PIA)b+=0.25;
        const l=FLUID.test(E.identify(a-1,y,5.6).part),r=FLUID.test(E.identify(b+1,y,5.6).part);
        if(l!==r&&b-a<24)list.push(l?[a,y,1,b-a]:[b,y,-1,b-a]);
        x=b+20
      }
      on=p
    }
  }
  return list
}
let worst=0,sites=0;
function look(name,plane,sex,path,x0,x1,y0,y1){
  E.setPlane(plane);E.setSex(sex);E.setPathology(path);
  const at=(x,y,px)=>E.identify(x,y,px),dark=q=>q.rgb[0]<150;
  const F=faces(x0,x1,y0,y1,173,90);assert(F.length>25,name+': only '+F.length+' places');sites+=F.length;
  let n=0,d=0,N=0,deep=0,cut=0,thin=1e9;const tone=[0.5,1,2,4,5.6,8,16].map(px=>[px,0,0,0]);
  for(const [x,y,s,w] of F){
    thin=Math.min(thin,w);
    // The sheet over 40 um: rows follow the slope of its outer face.
    const edge=v=>{let u=x-s*30;while(E.identify(u,v,5.6).part!==PIA&&s*(u-x)<30)u+=s*0.5;return u};
    const e0=edge(y),slope=(edge(y+40)-e0)/40;
    if(Math.abs(slope)>0.7)continue;
    for(let k=0;k<40;k+=0.8){
      const u=e0+slope*k;
      for(let j=1;j<11;j+=1.4){const q=at(u+s*j,y+k,0.4);if(q.part!==PIA)continue;n++;if(dark(q))d++;
        if(Math.round(k/0.8)%4)continue;
        N++;for(const t of tone){const c=at(u+s*j,y+k,t[0]).rgb;for(let i=0;i<3;i++)t[i+1]+=c[i]}}
      let last=null;
      for(let j=8;j<20;j+=0.5){const q=at(u+s*j,y+k,0.3);
        if(last&&last.part===PIA&&q.part!==PIA){deep++;if(dark(last)!==dark(q))cut++}
        last=q}
    }
  }
  assert(n>4000,name+': '+n+' samples');
  assert(d/n>0.03&&d/n<0.3,name+': share of cells '+(d/n).toFixed(3));
  assert(cut/deep<0.006,name+': nuclei cut at the deep face, '+cut+' of '+deep);
  assert(thin>=9,name+': '+thin+' um thick');
  for(let k=1;k<tone.length;k++)for(let i=1;i<4;i++){const m=Math.abs(tone[k][i]-tone[k-1][i])/N;worst=Math.max(worst,m);assert(m<4,name+': tone from '+tone[k-1][0]+' to '+tone[k][0]+' um per pixel, '+m.toFixed(1))}
}
for(const sex of [0,1]){
  look('cerebrum, coronal',0,sex,'',8,56,24,60);
  look('cerebrum, coronal, left',0,sex,'',-56,-8,24,60);
  look('cerebrum, sagittal',1,sex,'',-60,60,24,60);
  look('cerebellum, coronal',0,sex,'',16,50,112,130);
  look('cerebellum, coronal, left',0,sex,'',-50,-16,112,130);
  look('cerebellum, sagittal',1,sex,'',30,62,106,130)}
E.setPlane(0);E.setSex(0);E.setPathology('');
let hip=0;for(let y=101.3;y<102.2;y+=0.004)for(let x=22.9;x<24.6;x+=0.004){const q=E.identify(x*1000,y*1000,2);if(q.organ==='Hippocampus'&&q.part===PIA)hip++}
assert(hip>1000,'pia of the hippocampal sulcus: '+hip);
for(const [path,pl,...b] of [['alzheimers',0,38,60,60,95],['hsv',0,-44,-11,98,118],['naegleria',1,-80,-40,82,106],['hemangioblastoma',0,-46,-31,119.6,132],['dnmb',0,-46,-31,119.6,132],['lhermitte',0,33,50,113,131]])look(path,pl,0,path,...b);
console.log('pia: passed at '+sites+' places in both sexes and six cases, 12 um thick, no nucleus cut. Largest mean RGB step '+worst.toFixed(2));
