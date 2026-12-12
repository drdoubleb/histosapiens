// Before-and-after sheet: each view from the reference build (above) and the working build (below), with its name.
//   node tools/ba.js out.png plane sex "name cx_mm cy_mm width_um [plane] [sex]" ...
// A view may give its own plane and sex, so one sheet can mix sections. Needs `node tools/ref.js` first, and Python 3 with Pillow.
const {engine,BUILD,REF,raster,writePng,ROOT}=require('./lib.js'),{execFileSync}=require('child_process'),path=require('path'),fs=require('fs');
const [out,pl0,sx0,...views]=process.argv.slice(2);
if(!views.length){console.log('usage: node tools/ba.js out.png plane sex "name cx cy width_um [plane] [sex]" ...');process.exit(1)}
const S=400,tmp=path.join(ROOT,'out','_ba');fs.mkdirSync(tmp,{recursive:true});const names=[];
views.forEach((v,i)=>{const p=v.trim().split(/\s+/),name=p[0],cx=+p[1],cy=+p[2],w=+p[3],pl=p[4]!==undefined?+p[4]:+pl0,sx=p[5]!==undefined?+p[5]:+sx0;
  writePng(path.join(tmp,i+'_b.png'),S,S,raster(engine(REF,pl,sx),cx,cy,w,S));writePng(path.join(tmp,i+'_a.png'),S,S,raster(engine(BUILD,pl,sx),cx,cy,w,S));
  names.push(name.replace(/_/g,' ')+'  ·  '+(w>=1000?(w/1000)+' mm':w+' µm')+' wide')});
execFileSync('python3',['-c',`
import sys
from PIL import Image,ImageDraw,ImageFont
tmp,out,S=sys.argv[1],sys.argv[2],int(sys.argv[3]);names=sys.argv[4:]
try: F=ImageFont.truetype('DejaVuSans.ttf',14)
except Exception: F=ImageFont.load_default()
im=Image.new('RGB',(len(names)*(S+10)-10,2*S+10+44),'white');d=ImageDraw.Draw(im)
for i,n in enumerate(names):
    x=i*(S+10);d.text((x+4,3),n,fill=(0,0,0),font=F);d.text((x+4,22),'before above, after below',fill=(110,110,110),font=F)
    im.paste(Image.open('%s/%d_b.png'%(tmp,i)),(x,44));im.paste(Image.open('%s/%d_a.png'%(tmp,i)),(x,44+S+10))
im.save(out)
`,tmp,out,String(S),...names]);
console.log('wrote',out,'('+views.length+' views)');
