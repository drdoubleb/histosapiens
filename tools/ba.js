// Before-and-after sheet, or matched normal tissue and case from the same build.
//   node tools/ba.js out.png plane sex "name cx_mm cy_mm width_um [plane] [sex]" ...
//   node tools/ba.js out.webp --case gbm 1 2 3 4    (one-based findings, default all)
//   node tools/ba.js out.webp --compare uip 1 3 4 8   (shared fields in two related cases)
// A sheet can mix planes. Needs Python 3 with Pillow. The first form needs a reference build.
const {engine,BUILD,REF,raster,writePng,ROOT,PLANES}=require('./lib.js'),{execFileSync}=require('child_process'),path=require('path'),fs=require('fs');
const [out,pl0,sx0,...views]=process.argv.slice(2);
const S=400,compare=pl0==='--compare',paired=compare||pl0==='--case',A=engine(BUILD),B=paired?A:engine(REF);
let labels=['Normal','Case'],other;
const fields=[];
if(paired){
  const c=A.pathologies.find(c=>c.id===sx0);
  if(!c)throw Error('Unknown case '+sx0);
  if(compare){
    other=A.pathologies.find(o=>o.id===c.compareWith||o.compareWith===c.id);
    if(!other)throw Error('No paired case for '+sx0);
    labels=[c.short,other.short]
  }
  for(const n of views.length?views:c.stops.map((_,i)=>i+1)){
    const st=c.stops[n-1];
    if(!st)throw Error('Unknown finding '+n);
    if(compare){
      const match=other.stops.find(s=>s.id===st.id);
      if(match)fields.push({...st,t:st.t===match.t?st.t:st.t+' / '+match.t});
      else if(views.length)throw Error('No matching field for '+st.id)
    }else fields.push(st)
  }
}else for(const v of views){
  const [name,x,y,w,pl=pl0,sex=sx0]=v.trim().split(/\s+/);
  fields.push({t:name.replace(/_/g,' '),x:+x,y:+y,w:+w,pl:+pl,sex:+sex})
}
if(!fields.length)throw Error('Supply views or --case followed by a case ID');
const tmp=path.join(ROOT,'out','_ba'+(paired?'_'+sx0:'')+(compare?'_pair':''));
fs.mkdirSync(tmp,{recursive:true});
const names=fields.map(({t,x,y,w,pl,sex=0},i)=>{
  for(const [E,suffix] of [[B,'b'],[A,'a']]){
    E.setPlane(pl);E.setSex(sex);
    if(compare)E.setPathology(suffix==='a'?other.id:sx0);
    else if(paired)E.setPathology(suffix==='a'?sx0:'');
    writePng(path.join(tmp,i+'_'+suffix+'.png'),S,S,raster(E,x,y,w,S))
  }
  const scale=(w>=1000?(w/1000)+' mm':w+' µm')+' wide';
  return paired?[t,PLANES[pl]+'  ·  '+scale]:[t+'  ·  '+scale,'before above, after below']
});
execFileSync('python3',['-c',`
import sys
from PIL import Image,ImageDraw,ImageFont
tmp,out,S,paired=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4])
above,below=sys.argv[5:7]
names=sys.argv[7:]
def font(sz,bold=False):
    try: return ImageFont.truetype('DejaVuSans-Bold.ttf' if bold else 'DejaVuSans.ttf',sz)
    except OSError: return ImageFont.load_default()
F=font(14)
top=60 if paired else 44
im=Image.new('RGB',(len(names)//2*(S+10)-10,2*S+10+top),'white')
d=ImageDraw.Draw(im)
for i,(title,sub) in enumerate(zip(names[::2],names[1::2])):
    x=i*(S+10)
    T=font(17,True) if paired else F
    if paired:
        for sz in range(16,10,-1):
            if d.textlength(title,font=T)<S-8: break
            T=font(sz,True)
    d.text((x+4,6 if paired else 3),title,fill=(48,34,56),font=T)
    d.text((x+4,32 if paired else 22),sub.capitalize() if paired else sub,fill=(99,88,112),font=F)
    for suffix,y,label,col in [('b',top,above,'#443957'),('a',top+S+10,below,'#7c3154')]:
        im.paste(Image.open('%s/%d_%s.png'%(tmp,i,suffix)),(x,y))
        if paired:
            d.rectangle((x+8,y+8,x+86,y+34),fill=col)
            d.text((x+47,y+21),label,anchor='mm',fill='white',font=font(14,True))
im.save(out,quality=91)
`,tmp,out,String(S),String(+paired),...labels,...names.flat()]);
console.log('wrote',out,'('+fields.length+' views)');
