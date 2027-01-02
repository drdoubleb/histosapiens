// Draw a biopsy and the place it was taken from, without a browser, and list what it holds.
//   node tools/biopsy.js out.png case samples [W=1400]
//   samples as in a link, for example core16_-120_640_-104_627, with * between two of them. Use - for normal tissue.
//   PLANE=1 sagittal, 2 transverse (default 0, coronal). SEX=1 male. STAIN=masson and so on.
//   node tools/biopsy.js out/hcv.png hepatitis-c core16_-120_640_-104_627
//   ZOOM=u,v[,um] adds a close view around a point of the slide of the biopsy (mm) that is um micrometers wide (default 1200).
// Above, the slide of the biopsy around its tissue. Below, the section with the cut. Run `node build.js` first.
//   node tools/biopsy.js docs/pathology/biopsies.webp --tour missed-scar two-prostate-cores edge-and-center edge-of-a-polyp
// draws stops of the Biopsies tour two in a row, with their titles. This needs Python 3 with Pillow.
//   node tools/biopsy.js docs/biopsy-instruments.webp --scale "16-gauge core, liver=liver-core" "Punch, skin=biopsy-psoriasis"
// draws the samples of stops and quiz questions at one scale, each under its title.
const fs=require('fs'),path=require('path'),{execFileSync}=require('child_process'),{engine,writePng,ROOT}=require('./lib.js');
const {readSamples}=new Function(fs.readFileSync(path.join(ROOT,'src/viewer/lists.js'),'utf8').replace(/^function listTools[\s\S]*?^\}$/m,'')+';return {readSamples}')();

// The parts that a biopsy consists of, each with its share of the tissue. Structures that repeat, such as glomeruli, are also counted.
function contents(E,pieces,step=.05){
  const parts=new Map();let n=0;
  for(const p of pieces){const [a,b,c,d]=p.seen;
    for(let y=b;y<d;y+=step)for(let x=a;x<c;x+=step){
      const r=E.identify(x*1000,y*1000,4);if(r.organ==='Glass')continue;
      const k=r.organ+' / '+r.part;parts.set(k,(parts.get(k)||0)+1);n++}}
  return [...parts].sort((a,b)=>b[1]-a[1]).map(([k,v])=>[k,v/n])
}
function view(E,x0,y0,px,w,h){
  const T=64,out=new Uint8ClampedArray(w*h*4),t=new Uint8ClampedArray(T*T*4);
  for(let ty=0;ty<h;ty+=T)for(let tx=0;tx<w;tx+=T){E.renderTile(x0+tx*px,y0+ty*px,px,T,t);
    for(let j=0;j<T&&ty+j<h;j++)for(let i=0;i<T&&tx+i<w;i++){const s=(j*T+i)*4,d=((ty+j)*w+tx+i)*4;for(let k=0;k<4;k++)out[d+k]=t[s+k]}}
  return out
}
// A line with a pale rim, straight into the picture
function draw(img,w,h,points,x0,y0,px){
  for(const [r,c] of [[3.2,[255,255,255]],[1.4,[65,32,107]]])for(let i=0;i<points.length;i++){
    const a=points[i],b=points[(i+1)%points.length];if(a[2]||b[2])continue;
    const ax=(a[0]*1000-x0)/px,ay=(a[1]*1000-y0)/px,bx=(b[0]*1000-x0)/px,by=(b[1]*1000-y0)/px,n=Math.ceil(Math.hypot(bx-ax,by-ay)*2)+1;
    for(let k=0;k<=n;k++){const x=ax+(bx-ax)*k/n,y=ay+(by-ay)*k/n;
      for(let j=Math.floor(y-r);j<=y+r;j++)for(let i=Math.floor(x-r);i<=x+r;i++)if(i>=0&&j>=0&&i<w&&j<h&&Math.hypot(i-x,j-y)<=r){const d=(j*w+i)*4;img[d]=c[0];img[d+1]=c[1];img[d+2]=c[2]}}
  }
}
function picture(E,samples,w,zoom){
  const pieces=E.biopsy.lay(samples),b=[0,1,2,3].map(i=>Math[i<2?'min':'max'](...pieces.map(p=>p.seen[i]))),rows=[];
  // The tissue on its slide
  const px=Math.max((b[2]-b[0])*1000/(w*.94),(b[3]-b[1])*1000/(w*.42)),h=Math.ceil((b[3]-b[1])*1000/px/.86)+8;
  E.setBiopsy(samples);rows.push([view(E,(b[0]+b[2])*500-w*px/2,(b[1]+b[3])*500-h*px/2,px,w,h),h]);
  const list=contents(E,pieces);
  if(zoom){const [x,y,um=1200]=zoom,q=um/w,z=Math.round(w*.5);rows.push([view(E,x*1000-um/2,y*1000-z*q/2,q,w,z),z])}
  // Where it was taken
  E.setBiopsy(null);
  const cuts=pieces.map(p=>E.biopsy.cut(p)),P=cuts.flat().filter(p=>!p[2]),X=P.map(p=>p[0]),Y=P.map(p=>p[1]),[l,t,r,d]=[Math.min(...X),Math.min(...Y),Math.max(...X),Math.max(...Y)];
  const H=Math.round(w*.5),s=Math.max((r-l)*1000/(w*.5),(d-t)*1000/(H*.55)),x0=(l+r)*500-w*s/2,y0=(t+d)*500-H*s/2,site=view(E,x0,y0,s,w,H);
  for(const c of cuts)draw(site,w,H,c,x0,y0,s);
  rows.push([site,H]);
  const gap=6,all=rows.reduce((n,[,h])=>n+h+gap,-gap),img=new Uint8ClampedArray(w*all*4).fill(0);
  for(let i=3;i<img.length;i+=4)img[i]=255;
  let y=0;for(const [v,h] of rows){img.set(v,y*w*4);y+=h+gap}
  return {img,w,h:all,list,pieces,px}
}
// One stop of the tour: the biopsy above its site, which takes in the nearest finding if the sample holds none.
// With each picture come its numbers, as [number, x, y], if there is more than one sample.
function stop(st,w,top,low){
  const E=engine(null,st.pl|0,st.sex|0),c=E.pathologies.find(c=>c.id===st.path),samples=readSamples(st.biopsy);
  E.setPathology(st.path);E.setStain(st.stain||'');E.identify(0,0,100);
  const pieces=E.biopsy.lay(samples),b=[0,1,2,3].map(i=>Math[i<2?'min':'max'](...pieces.map(p=>p.seen[i]))),several=samples.length>1;
  const px=Math.max((b[2]-b[0])*1000/(w*(several?.86:.94)),(b[3]-b[1])*1000/(top*.86)),x0=(b[0]+b[2])*500-w*px*(several?.53:.5),y0=(b[1]+b[3])*500-top*px/2;
  E.setBiopsy(samples);const slide=view(E,x0,y0,px,w,top);E.setBiopsy(null);
  const marks=pieces.filter(p=>!p.part).map(p=>[p.n+1,(p.seen[0]*1000-x0)/px-18,((p.seen[1]+p.seen[3])*500-y0)/px]);
  const cuts=pieces.map(p=>E.biopsy.cut(p)),P=cuts.flat().filter(p=>!p[2]),X=P.map(p=>p[0]),Y=P.map(p=>p[1]),[l,t,r,d]=[Math.min(...X),Math.min(...Y),Math.max(...X),Math.max(...Y)];
  const away=([x,y])=>Math.hypot(Math.max(l-x,0,x-r),Math.max(t-y,0,y-d));
  const [near]=c.stops.filter(o=>(o.pl|0)===(st.pl|0)&&(o.sex===undefined||o.sex===(st.sex|0))).map(o=>[o.x,o.y]).sort((p,q)=>away(p)-away(q));
  if(near&&away(near)>1){X.push(near[0]-3,near[0]+3);Y.push(near[1]-3,near[1]+3)}
  const [L,T,R,D]=[Math.min(...X),Math.min(...Y),Math.max(...X),Math.max(...Y)],wide=Math.max(r-l,d-t)<6?.34:.72,q=Math.max((R-L)*1000/(w*wide),(D-T)*1000/(low*wide)),u0=(L+R)*500-w*q/2,v0=(T+D)*500-low*q/2,site=view(E,u0,v0,q,w,low);
  for(const cut of cuts)draw(site,w,low,cut,u0,v0,q);
  return [{img:slide,h:top,marks:several?marks:[]},{img:site,h:low,marks:several?pieces.filter(p=>!p.part).map(p=>{const [x,y]=cuts[pieces.indexOf(p)][0];return [p.n+1,(x*1000-u0)/q,(y*1000-v0)/q]}):[]}]
}
// Titles and pictures, composed in Python
function compose(program,...args){execFileSync('python3',['-c',`
import sys,json
from PIL import Image,ImageDraw,ImageFont
def font(size,bold=False):
    try: return ImageFont.truetype('DejaVuSans-Bold.ttf' if bold else 'DejaVuSans.ttf',size)
    except OSError: return ImageFont.load_default()
`+program,...args])}
// Samples at one scale, in rows as wide as the sheet allows
function scale(out,list,px=24,W=1660){
  const {tour,quiz}=JSON.parse(fs.readFileSync(path.join(ROOT,'src/viewer/biopsies.json'),'utf8')),tmp=fs.mkdtempSync(path.join(require('os').tmpdir(),'biopsy-')),cells=[];
  let x=0,row=0;
  list.forEach((entry,i)=>{
    const [title,id]=entry.split('='),st=tour.find(s=>s.id===id)||quiz.find(q=>'biopsy-'+(q.id||q.case)===id);if(!st)throw Error('No biopsy '+id);
    const E=engine(null,st.pl|0,st.sex|0),samples=readSamples(st.biopsy);E.setPathology(st.path||st.case);E.setStain(st.stain||'');E.identify(0,0,100);
    const b=[0,1,2,3].map(k=>Math[k<2?'min':'max'](...E.biopsy.lay(samples).map(p=>p.seen[k]))),w=Math.ceil((b[2]-b[0]+1)*1000/px),h=Math.ceil((b[3]-b[1]+.6)*1000/px),file=path.join(tmp,i+'.png');
    E.setBiopsy(samples);writePng(file,w,h,view(E,(b[0]-.5)*1000,(b[1]-.3)*1000,px,w,h));
    if(x&&x+w>W){x=0;row++}
    cells.push({title,file,x,row,w,h});x+=w+20
  });
  fs.mkdirSync(path.dirname(path.resolve(out)),{recursive:true});
  compose(`
out,W,px,cells=sys.argv[1],int(sys.argv[2]),float(sys.argv[3]),json.loads(sys.argv[4])
rows=[[c for c in cells if c['row']==r] for r in range(cells[-1]['row']+1)]
glass=(247,246,249);head=34;tall=[head+max(c['h'] for c in r)+10 for r in rows]
im=Image.new('RGB',(W,sum(tall)+44),glass);d=ImageDraw.Draw(im);y=6
for r,h in zip(rows,tall):
    for c in r:
        d.text((c['x']+14,y+6),c['title'],fill=(48,34,56),font=font(18,True));im.paste(Image.open(c['file']).convert('RGB'),(c['x'],y+head))
    y+=h
bar=int(5000/px);d.line((14,y+10,14+bar,y+10),fill=(48,34,56),width=3);d.text((24+bar,y+10),'5 mm',anchor='lm',fill=(48,34,56),font=font(17))
im.save(out,quality=90)
`,out,String(W),String(px),JSON.stringify(cells));
  fs.rmSync(tmp,{recursive:true});console.log('wrote',out)
}
function sheet(out,ids){
  const {tour}=JSON.parse(fs.readFileSync(path.join(ROOT,'src/viewer/biopsies.json'),'utf8')),w=810,top=250,low=440,tmp=fs.mkdtempSync(path.join(require('os').tmpdir(),'biopsy-'));
  const cells=ids.map((id,i)=>{
    const st=tour.find(s=>s.id===id);if(!st)throw Error('No stop '+id);
    return {title:st.t,pictures:stop(st,w,top,low).map(({img,h,marks},k)=>{const file=path.join(tmp,i+'_'+k+'.png');writePng(file,w,h,img);return {file,h,marks}})}
  });
  fs.mkdirSync(path.dirname(path.resolve(out)),{recursive:true});
  compose(`
out,w,cells=sys.argv[1],int(sys.argv[2]),json.loads(sys.argv[3])
head,gap=38,10
tall=head+sum(p['h']+4 for p in cells[0]['pictures'])+gap
im=Image.new('RGB',(2*w+gap if len(cells)>1 else w,(len(cells)+1)//2*tall-gap-4),'white');d=ImageDraw.Draw(im)
for i,c in enumerate(cells):
    x,y=i%2*(w+gap),i//2*tall
    d.text((x+4,y+8),c['title'],fill=(48,34,56),font=font(20,True));y+=head
    for p in c['pictures']:
        im.paste(Image.open(p['file']).convert('RGB'),(x,y))
        for n,a,b in p['marks']:
            d.ellipse((x+a-13,y+b-13,x+a+13,y+b+13),fill='#41206b',outline='white',width=2)
            d.text((x+a,y+b),str(n),anchor='mm',fill='white',font=font(15,True))
        y+=p['h']+4
im.save(out,quality=91)
`,out,String(w),JSON.stringify(cells));
  fs.rmSync(tmp,{recursive:true});console.log('wrote',out)
}
module.exports={readSamples,contents,picture};
if(require.main===module){
  const [out,id,text,w]=process.argv.slice(2);
  if(id==='--tour'||id==='--scale'){(id==='--tour'?sheet:scale)(out,process.argv.slice(4));process.exit()}
  const samples=readSamples(text);
  if(!samples){console.log('usage: node tools/biopsy.js out.png case samples [W]');process.exit(1)}
  const E=engine(null,+process.env.PLANE||0,+process.env.SEX||0);
  if(id!=='-')E.setPathology(id);
  E.identify(0,0,100);
  const {img,w:W,h,list,pieces,px}=picture(E,samples,+w||1400,process.env.ZOOM?.split(',').map(Number));
  writePng(out,W,h,img);
  console.log(out,id,text,'| slide',pieces.map(p=>p.seen.map(v=>v.toFixed(1)).join(' ')).join(' ; '),'|',px.toFixed(1)+' um/px');
  for(const [k,v] of list.slice(0,14))if(v>.004)console.log('  '+(v*100).toFixed(1).padStart(5)+'%  '+k)
}
