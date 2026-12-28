// The small cells of follicular lymphoma in the node and the marrow. No two cleaved nuclei
// are alike, each is whole up to the edge of the infiltrate, and no open sinusoid ends on it.
const assert=require('node:assert/strict'),{API,ev}=require('../debug.js');
API.setSex(0);API.setPlane(0);API.setPathology('fl');
const FIELDS=[['follicle',152098,397467],['edge of a follicle',152190,397467],['marrow',123700,857960],['edge in the marrow',123620,857960]];
// All cleaved cells kept so far: the middle, half length and width, direction, how the membrane folds, and some points well inside the outline.
const kept=ev(`()=>{
  const out=[],F=flTable;
  if(F)for(let k=0;k<F.length;k+=flSlot)if(F[k]===F[k]&&F[k+3]===4){
    const i=F[k],j=F[k+1],size=F[k+2],h=hi(i,j,3346),x=(i+0.5+((h&65535)/65536-0.5)*0.79)*size,y=(j+0.5+((h>>>16)/65536-0.5)*0.79)*size,at=[];
    for(let n=0;n<16;n++)for(const f of [0.5,0.8]){
      const u=f*F[k+4]*cos(n*PI/8),v=f*F[k+5]*sin(n*PI/8),X=u*F[k+7]-v*F[k+8],Y=u*F[k+8]+v*F[k+7];
      flCleaved(k,X,Y,0.25);
      if(flOut<-0.45)at.push([x+X,y+Y])
    }
    out.push([size+' '+i+' '+j,x,y,F[k+4],F[k+5],atan2(F[k+8],F[k+7]),F[k+13],at])
  }
  return out}`);
const all=[];
for(const [site,X,Y] of FIELDS){
  const W=70,seen=new Map();
  for(let y=Y-W;y<Y+W;y+=20)for(let x=X-W;x<X+W;x+=20){
    for(let v=0;v<20;v+=2)for(let u=0;u<20;u+=2)API.identify(x+u,y+v,0.5);
    for(const [key,...n] of kept())seen.set(key,n)
  }
  let whole=0,cut=0;
  for(const [x,y,a,b,t,fold,at] of seen.values()){
    if(Math.abs(x-X)>W-8||Math.abs(y-Y)>W-8)continue;
    const pale=at.filter(([u,v])=>API.identify(u,v,0.25).rgb[0]>172).length;
    if(pale>1)cut++;else whole++;
    all.push([a/b,t,fold])
  }
  assert(whole>60,site+': '+whole+' centrocytes');
  assert(cut<=0.01*whole,site+': '+cut+' of '+whole+' centrocytes are not whole')
}
const share=f=>all.filter(c=>c[2]===f).length/all.length,mean=v=>v.reduce((a,b)=>a+b)/v.length,long=all.map(c=>c[0]);
const between=(v,a,b,text)=>assert(v>=a&&v<=b,text+' '+v.toFixed(3));
between(share(1),0.13,0.26,'share with a narrow cleft');between(share(2),0.11,0.24,'share with a crease');between(share(3),0.04,0.13,'share with a broad notch');
between(mean(long),1.25,1.7,'length to width');between(Math.sqrt(mean(long.map(v=>(v-mean(long))**2))),0.15,0.5,'spread of length to width');
assert(Math.hypot(mean(all.map(c=>Math.cos(2*c[1]))),mean(all.map(c=>Math.sin(2*c[1]))))<0.2,'the nuclei point one way');
// An infiltrate closes the sinusoids it reaches. Look where many stood open against it.
for(const [id,sites] of [['fl',[[122290,857368],[123622,858388],[123988,858292],[125410,858754],[123316,856942]]],
  ['sll',[[123712,856420],[123964,858526],[123556,856480],[124984,856822],[123040,858268]]],
  ['lpl',[[123586,859444],[123952,858502],[122986,857296],[122764,857746],[125464,857902]]]]){
  API.setPathology(id);
  let open=0;
  for(const [X,Y] of sites)for(let y=Y-48;y<=Y+48;y+=6)for(let x=X-48;x<=X+48;x+=6)
    if(/Marrow sinusoid/.test(API.identify(x,y,0.8).part)&&[[6,0],[-6,0],[0,6],[0,-6]].some(([u,v])=>/infiltrate|nodule/.test(API.identify(x+u,y+v,0.8).part)))open++;
  assert(open<4,id+': '+open+' points where an open sinusoid meets the infiltrate')
}
console.log(all.length+' centrocytes are whole and vary in length, direction and folds. Marrow infiltrates close the sinusoids they reach.');
