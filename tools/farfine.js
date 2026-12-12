// The calibration tool. For each label the far view gives inside a box: the colour the far view draws there, and the true mean of the fine
// view over the very same points, with the flat stain amounts that would give that mean.
//   node tools/farfine.js plane sex far_px x0_mm y0_mm x1_mm y1_mm [step_um=100] [fine_px=1]
//   ORG=pattern   only organs whose name matches (a regular expression)        TOP=n   rows to print (default 40)
// Columns: far = the far view's colour; fine = mean of the fine view; d = far minus fine (the jump the eye sees; aim for within 1 or 2);
// H, E = haematoxylin and eosin that reproduce the fine mean exactly in red and green (B off = how far blue then misses);
// HEY = haematoxylin, eosin and brown pigment that reproduce it in all three. Use these as the flat tone of the far view.
// The means are true area means: every point of the grid counts, whatever it falls on. Sampling only "typical" places of a tissue
// (the middle of an acinus, say) reads too light, because nuclei sit at the edges.
const {engine,BUILD,rng,fitHE,fitHEY}=require('./lib.js');
const a=process.argv.slice(2).map(Number),[pl,sx,px,x0,y0,x1,y1]=a,st=(a[7]||100)/1000,fpx=a[8]||1,re=new RegExp(process.env.ORG||'.'),TOP=+(process.env.TOP||40);
if(!(y1>y0)){console.log('usage: node tools/farfine.js plane sex far_px x0 y0 x1 y1 [step_um] [fine_px]');process.exit(1)}
const E=engine(BUILD,pl,sx),rnd=rng(3),T={};
for(let y=y0;y<y1;y+=st)for(let x=x0;x<x1;x+=st){const X=(x+rnd()*st)*1000,Y=(y+rnd()*st)*1000,r=E.identify(X,Y,px);if(r.organ==='Glass'||!re.test(r.organ))continue;
  const q=E.identify(X,Y,fpx),k=r.organ+' | '+r.part,t=T[k]||(T[k]={n:0,f:[0,0,0],m:[0,0,0]});t.n++;for(let i=0;i<3;i++){t.f[i]+=r.rgb[i];t.m[i]+=q.rgb[i]}}
const f1=v=>v.toFixed(1),f3=v=>v.toFixed(3);
for(const [k,t] of Object.entries(T).sort((u,v)=>v[1].n-u[1].n).slice(0,TOP)){const m=t.m.map(v=>v/t.n),f=t.f.map(v=>v/t.n),h=fitHE(m),g=fitHEY(m);
  console.log(k.padEnd(52).slice(0,52),String(t.n).padStart(7),'far',f.map(f1).join(' '),'| fine',m.map(f1).join(' '),'| d',f.map((v,i)=>f1(v-m[i]).padStart(5)).join(' '),
    '| H',f3(h.H),'E',f3(h.E),'(B off',f1(h.blueOff)+')','| HEY',[g.H,g.E,g.Y].map(f3).join(' '))}
