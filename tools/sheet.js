// Render several views into one contact sheet (needs Python 3 with Pillow for the montage).
//   node tools/sheet.js name "cx,cy,width_um;cx,cy,width_um;..." [cols=4] [size=320]   -> out/name.png
const {view}=require('./render.js');const {execFileSync}=require('child_process');
const [name,list,cols=4,size=320]=process.argv.slice(2);
if(!list){console.log('usage: node tools/sheet.js name "cx,cy,width_um;..." [cols] [size]');process.exit(1)}
const files=[];
list.split(';').map(s=>s.split(',').map(Number)).forEach((v,i)=>{const f=`out/_${name}_${i}.png`;view(f,v[0],v[1],v[2],+size,+size);files.push(f)});
execFileSync('python3',['-c',`
import sys
from PIL import Image
fs=sys.argv[1].split(',');c=int(sys.argv[2]);s=int(sys.argv[3]);r=(len(fs)+c-1)//c
im=Image.new('RGB',(c*s+(c-1)*4,r*s+(r-1)*4),(20,20,24))
for i,f in enumerate(fs): im.paste(Image.open(f).convert('RGB'),((i%c)*(s+4),(i//c)*(s+4)))
im.save(sys.argv[4])
`,files.join(','),String(cols),String(size),`out/${name}.png`]);
console.log('wrote out/'+name+'.png');
