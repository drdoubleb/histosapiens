// Audit where each tour stop lands: the label at the centre of the view and the share of the view that is lumen or background.
//   node tools/stops.js      (run `node build.js` first)
const {E}=require('./render.js');
const s=require('fs').readFileSync(require('path').join(__dirname,'..','viewer.html'),'utf8');const m=s.match(/STOPS=\[([\s\S]*?)\n\];/)[1];
const STOPS=(new Function('return ['+m+']'))();
STOPS.forEach((st,i)=>{E.setPlane(st.pl|0);E.setSex(st.sex!==undefined?st.sex:0);
  let x=st.x,y=st.y;
  if(st.find){const n=Math.ceil(st.r*1000/st.step),hit=(a,b)=>E.identify(a,b,st.px).part===st.find;let ok=false;
    outer:for(let ring=0;ring<=n;ring++)for(let j=-ring;j<=ring;j++)for(let k=-ring;k<=ring;k++){if(Math.max(Math.abs(k),Math.abs(j))!==ring)continue;
      const a=st.x*1000+k*st.step,b=st.y*1000+j*st.step;if(hit(a,b)){let sx=0,sy=0,c=0;const q=st.step/2;
        for(let v=-12;v<=12;v++)for(let u=-12;u<=12;u++)if(hit(a+u*q,b+v*q)){sx+=a+u*q;sy+=b+v*q;c++}x=sx/c/1000;y=sy/c/1000;ok=true;break outer}}
    if(!ok){console.log(String(i+1).padStart(2),st.t,'FIND FAILED',st.find);return}}
  if(st.home){return}
  const w=st.w,px=w/1280,c=E.identify(x*1000,y*1000,px);let lum=0,n=0;
  for(let v=-4;v<=4;v++)for(let u=-7;u<=7;u++){const r=E.identify(x*1000+u*w/15,y*1000+v*w/15,px);n++;if(!r.organ||/Lumen|lumen/.test(r.part)||r.part==='Fissure')lum++}
  const flag=(/Lumen|lumen/.test(c.part)||!c.organ||lum/n>0.6)?'  <<<':'';
  console.log(String(i+1).padStart(2),st.t.padEnd(28),(c.organ+' | '+c.part).padEnd(52),'empty '+Math.round(100*lum/n)+'%'+flag)});
