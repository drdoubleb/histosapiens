// Audit where each tour stop lands: the label at the centre of the view and the share of the view that is lumen or background.
//   node tools/stops.js      (run `node build.js` first)
const {E}=require('./render.js');
const s=require('fs').readFileSync(require('path').join(__dirname,'..','viewer.html'),'utf8');const m=s.match(/STOPS=\[([\s\S]*?)\n\];/)[1];
const STOPS=(new Function('return ['+m+']'))();
// Exercise the same search that runs inside the worker, including its last
// centring step. A hit somewhere in the search box doesn't test that step.
const locateIn=new Function('return '+s.match(/function locateIn\([\s\S]*?\n}/)[0])();
STOPS.forEach((st,i)=>{E.setPathology(st.normal?'':st.path);E.setStain(E.stains.has(st.stain)?st.stain:'');   // (a reference may lack a new stain)
  E.setPlane(st.pl|0);E.setSex(st.sex!==undefined?st.sex:0);
  let x=st.x,y=st.y;
  if(st.find){
    [x,y]=locateIn(E,st);
    for(const sx of st.sex===undefined?[0,1]:[st.sex]){
      E.setSex(sx);
      for(const p of [st.px,0.5]){
        const q=E.identify(x*1000,y*1000,p);
        if(q.part!==st.find){console.log(i+1,st.t,'FIND FAILED',st.find,q.part,x,y,sx,p);process.exitCode=1;return}}}
    E.setSex(st.sex|0)}
  if(st.home){return}
  const w=st.w,px=w/1280,c=E.identify(x*1000,y*1000,px);let lum=0,n=0;
  for(let v=-4;v<=4;v++)for(let u=-7;u<=7;u++){const r=E.identify(x*1000+u*w/15,y*1000+v*w/15,px);n++;if(!r.organ||r.organ==='Glass'||/lumen/i.test(r.part)||r.part==='Fissure')lum++}
  const flag=(/lumen/i.test(c.part)||!c.organ||c.organ==='Glass'||lum/n>0.6)?'  <<<':'';
  console.log(String(i+1).padStart(2),st.t.padEnd(28),(c.organ+' | '+c.part).padEnd(52),'empty '+Math.round(100*lum/n)+'%'+flag)});
