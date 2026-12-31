// Before-and-after sheet, or matched normal tissue and case from the same build.
//   node tools/ba.js out.png plane sex "name cx_mm cy_mm width_um [plane] [sex]" ...
//   node tools/ba.js out.webp --case gbm 1 2 3 4    (one-based findings, default all)
//   node tools/ba.js out.webp --normal accreta 1 3 4 6    (matched normal findings alone)
//   node tools/ba.js out.webp --compare uip 1 3 4 8   (shared fields in two related cases)
//   node tools/ba.js out.webp --stains amyloid 2 3 4   (same section in three stains)
//   node tools/ba.js out.webp --stains myeloma 1 2     (H&E and the three immunostains)
//   node tools/ba.js out.webp --stains myeloma-al 1 --modes=he,congo,polarized,lambda
//   node tools/ba.js out.webp --group myeloma-al 1     (normal and all three plasma cell cases)
//   node tools/ba.js out.webp --group aplastic 1 4     (normal and both cases of a pair)
//   node tools/ba.js out.webp --group lch 10 --modes=he,s100,cd1a   (one field across the group, a column for each stain)
//   node tools/ba.js out.webp --group uc-bladder 5 7 8   (one disease at several sites, each row at its own field)
//   node tools/ba.js out.webp --group idc 8 9 --modes=own --no-normal   (each field in its own stain, without the normal row)
//   node tools/ba.js out.webp --group idc 8 idc-tnbc/9 --modes=own --no-normal   (a field borrowed from another case)
//   node tools/ba.js out.webp --case ecca 2 6 --modes=own   (each finding in its own stain, in normal tissue and in the case)
//   node tools/ba.js out.webp --case ilc 3 -95.6,404.6,1000 "--titles=Growth;Another field"   (any field: x_mm,y_mm,width_um)
//   node tools/ba.js out.webp --group idc 1 3 "--titles=Outline;Growth"   (headings that fit every row)
//   node tools/ba.js out.webp --sexes "Chin -92.4 196 4400 1" ...   (the same places in female and male anatomy; the plane last, coronal if left out)
// A sheet can mix planes. Needs Python 3 with Pillow. The first form needs a reference build.
const {engine,BUILD,REF,raster,writePng,ROOT,PLANES}=require('./lib.js'),{execFileSync}=require('child_process'),path=require('path'),fs=require('fs');
const [out,pl0,sx0,...args]=process.argv.slice(2);
const modes=args.find(v=>v.startsWith('--modes=')),bare=args.includes('--no-normal'),titles=args.find(v=>v.startsWith('--titles=')),views=args.filter(v=>v!==modes&&v!==titles&&v!=='--no-normal');
const S=400,compare=pl0==='--compare',stains=pl0==='--stains',group=pl0==='--group',reference=pl0==='--normal',sexes=pl0==='--sexes',paired=reference||group||stains||compare||pl0==='--case',matched=paired||sexes,A=engine(BUILD),B=matched?A:engine(REF);
let labels=['Normal','Case'],other,stainIds,groupIds,sites,normal='';
const fields=[];
if(paired){
  const c=A.pathologies.find(c=>c.id===sx0);
  if(!c)throw Error('Unknown case '+sx0);
  const pair=A.pathologies.find(o=>o.id===c.compareWith||o.compareWith===c.id),key=s=>s.compareId||s.id;
  if(c.normalCase){normal=c.normalCase;labels=[c.normalLabel,c.short]}
  if(reference)labels=[labels[0]];
  else if(stains){
    if(!c.stains)throw Error('No special stains for '+sx0);
    const keys=modes?modes.slice(8).split(','):c.stains.includes('congo')?['he','congo','polarized']:['he',...c.stains];
    if(keys.some(k=>k!=='he'&&!c.stains.includes(k)))throw Error('Unsupported stain for '+sx0);
    stainIds=keys.map(k=>k==='he'?'':k);
    labels=stainIds.map(k=>{const s=A.stains.get(k);return s.label||s.name})
  }else if(group){
    if(!c.compareGroup&&!pair)throw Error('No comparison group for '+sx0);
    // The partner joins a stained sheet only if the slide offers it those stains.
    const need=modes?modes.slice(8).split(',').filter(k=>k!=='he'&&k!=='own'):[],
      members=c.compareGroup?A.pathologies.filter(v=>v.compareGroup===c.compareGroup):[c,pair].filter(v=>v===c||need.every(k=>v.stains?.includes(k)));
    labels=[labels[0],...members.map(v=>v.compareLabel||v.short)];groupIds=[normal,...members.map(v=>v.id)];
    // Sites have no normal field in common. Use --case for one site and its normal tissue.
    if(c.compareSite)sites=members;
    if(c.compareSite||bare){labels.shift();groupIds.shift()}
  }else if(compare){
    other=pair;
    if(!other)throw Error('No paired case for '+sx0);
    labels=[c.short,other.short]
  }
  for(const n of views.length?views:c.stops.map((_,i)=>i+1)){
    const [k,from]=String(n).split('/').reverse(),[x,y,w,pl=c.stops[0].pl]=String(n).split(',').map(Number),
      st=w?{id:n,t:'Field',x,y,w,pl}:(from?A.pathologies.find(v=>v.id===from):c)?.stops[k-1];
    if(!st)throw Error('Unknown finding '+n);
    if(compare){
      const match=other.stops.find(s=>key(s)===key(st));
      if(match)fields.push({...st,t:st.t===match.t?st.t:st.t+' / '+match.t});
      else if(views.length)throw Error('No matching field for '+st.id)
    }else if((group||pl0==='--case')&&modes)for(const m of modes.slice(8).split(',')){
      const k=m==='own'?st.stain||'he':m;
      if(k!=='he'&&!c.stains?.includes(k))throw Error('Unsupported stain for '+sx0);
      const s=k==='he'?null:A.stains.get(k);
      fields.push({...st,t:s?s.label||s.name:group?'H&E':st.t,stain:s?k:''})
    }else fields.push(st)
  }
}else for(const v of sexes?[sx0,...views]:views){
  const [name,x,y,w,pl=sexes?0:pl0,sex=sx0]=v.trim().split(/\s+/);
  fields.push({t:name.replace(/_/g,' '),x:+x,y:+y,w:+w,pl:+pl,sex:+sex})
}
if(!fields.length)throw Error('Supply views or --case followed by a case ID');
if(sexes)labels=['Female','Male'];
if(titles)titles.slice(9).split(';').forEach((t,i)=>{if(fields[i])fields[i]={...fields[i],t}});
// (one folder for each run, so that two sheets of a case can be made at once)
const tmp=path.join(ROOT,'out','_ba'+(paired?'_'+sx0:'')+(reference?'_normal':compare?'_pair':stains?'_stains':group?'_group':'')+'_'+process.pid);
fs.mkdirSync(tmp,{recursive:true});
// Findings of a site group have a title of their own at each site, and some a
// width of their own.
const cells=[],size=w=>w>=1000?w/1000+' mm':w+' µm';
const names=fields.map(({id,t,x,y,w,pl,sex=0,stain},i)=>{
  const at=sites?.map(c=>c.stops.find(s=>s.id===id)),mixed=at?.some(s=>s?.w!==w);
  for(let row=0;row<labels.length;row++){
    const E=row?A:B;
    if(sites){
      const st=at[row];
      if(!st)throw Error('No '+id+' in '+sites[row].id);
      ({x,y,w,pl}=st);cells.push(labels[row]+(stain===undefined?' · '+st.t:'')+(mixed?' · '+size(w):''))
    }
    E.setPlane(pl);E.setSex(sexes?row:sex);
    if(stains){E.setPathology(sx0);E.setStain(stainIds[row])}
    else if(group){E.setPathology(groupIds[row]);if(modes)E.setStain(stain)}
    else if(compare)E.setPathology(row?other.id:sx0);
    else if(paired){E.setPathology(row?sx0:normal);if(modes)E.setStain(stain)}
    writePng(path.join(tmp,i+'_'+row+'.png'),S,S,raster(E,x,y,w,S))
  }
  const scale=size(w)+' wide';
  return matched?[sites&&stain===undefined?'':t,mixed?'Widths as labeled':(sites?'Each site':PLANES[pl])+'  ·  '+scale]:[t+'  ·  '+scale,'before above, after below']
});
execFileSync('python3',['-c',`
import sys
from PIL import Image,ImageDraw,ImageFont
tmp,out,S,paired=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4])
rows=int(sys.argv[5])
labels=sys.argv[6:6+rows]
cells=sys.argv[6+rows].split('\\n') if sys.argv[6+rows] else []
names=sys.argv[7+rows:]
def font(sz,bold=False):
    try: return ImageFont.truetype('DejaVuSans-Bold.ttf' if bold else 'DejaVuSans.ttf',sz)
    except OSError: return ImageFont.load_default()
F=font(14)
top=60 if paired else 44
im=Image.new('RGB',(len(names)//2*(S+10)-10,rows*(S+10)-10+top),'white')
d=ImageDraw.Draw(im)
for i,(title,sub) in enumerate(zip(names[::2],names[1::2])):
    x=i*(S+10)
    T=font(17,True) if paired else F
    if paired:
        for sz in range(16,10,-1):
            if d.textlength(title,font=T)<S-8: break
            T=font(sz,True)
    if title: d.text((x+4,6 if paired else 3),title,fill=(48,34,56),font=T)
    d.text((x+4,32 if paired else 22),sub.capitalize() if paired else sub,fill=(99,88,112),font=F)
    for suffix,label in enumerate(labels):
        y=top+suffix*(S+10)
        col=['#443957','#7c3154','#25544a','#755023'][suffix%4]
        im.paste(Image.open('%s/%d_%s.png'%(tmp,i,suffix)),(x,y))
        if paired:
            if cells: label=cells[i*rows+suffix]
            for sz in range(14,8,-1):
                T=font(sz,True)
                width=max(78,int(d.textlength(label,font=T))+20)
                if width<=S-16: break
            d.rectangle((x+8,y+8,x+8+width,y+34),fill=col)
            d.text((x+8+width//2,y+21),label,anchor='mm',fill='white',font=T)
im.save(out,quality=91)
`,tmp,out,String(S),String(+matched),String(labels.length),...labels,cells.join('\n'),...names.flat()]);
fs.rmSync(tmp,{recursive:true});
console.log('wrote',out,'('+fields.length+' views)');
