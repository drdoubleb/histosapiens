// Six different diagnoses at one left upper pole site. The original
// clear cell RCC keeps its own finding IDs and extends into the vein.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine();
const cases=E.pathologies.filter(c=>c.compareGroup==='renal-tumors'),
  panel=['ck7','cd117','caix','amacr','tfe3'];
assert.deepEqual(cases.map(c=>c.id),['rcc','chromophobe','oncocytoma','prcc','tfe3rcc','ccprct']);
for(const c of cases)assert.deepEqual(c.stains,panel,c.id);
for(const key of ['left-upper-pole','renal-pseudocapsule','renal-architecture','renal-cells']){
  const frames=cases.map(c=>{
    const stop=c.stops.find(s=>(s.compareId||s.id)===key);
    assert(stop,c.id+' / '+key);
    return [stop.pl,stop.x,stop.y,stop.w,stop.h,stop.stain]
  });
  for(const frame of frames)assert.deepEqual(frame,frames[0],key)
}

const at=(x,y)=>E.identify(x,y,0.25);
const brown=({rgb:[r,,b]})=>r-b>22;
function grid(x=70000,y=713000,step=30){
  const points=[];
  for(let i=-10;i<=10;i++)for(let j=-10;j<=10;j++)points.push(at(x+i*step,y+j*step));
  return points
}
// Minimum fractions of a matched 600 µm field with brown signal.
// These include the intervening stroma and lumina in the field area.
const minimum={
  rcc:{caix:0.16},chromophobe:{ck7:0.45,cd117:0.2},oncocytoma:{cd117:0.2},
  prcc:{ck7:0.16,amacr:0.14},tfe3rcc:{amacr:0.03,tfe3:0.05},ccprct:{ck7:0.14,caix:0.06}
};
const controls={
  'Proximal tubule':['amacr','cd117'],'Distal tubule':['ck7','cd117'],'Collecting duct':['ck7']
};
function membrane(id){
  // CAIX encloses a clear cell in ccRCC but marks three sides in CCPRCT.
  // CK7 confirms that the unstained fourth side is epithelium.
  const clear=id==='rcc',wall=clear?[[5,-17],[-4,-7],[14,-7],[5,8]]:[[-19,-52],[-24,-39],[-13,-39]];
  for(const [x,y] of wall)assert(brown(at(70000+x,713000+y)),id+' CAIX membrane');
  if(clear){
    assert(!brown(at(70005,712993))&&!brown(at(70005,713002)),'clear cell interior');
    const thrombus=grid(40000,746300);
    assert(thrombus.filter(brown).length>0.15*thrombus.length,'CAIX in the venous extension')
  }else{
    assert.match(at(69981,712968).part,/tubular lumen/);
    assert(!brown(at(69981,712967)),'CAIX spares luminal edge');
    E.setStain('ck7');
    assert(brown(at(69981,712967))&&!brown(at(69981,712968)),'CK7 reaches luminal edge')
  }
}
for(const sex of [0,1]){
  E.setSex(sex);E.setPathology('');E.setStain('');
  const vein=at(40000,746300);
  assert.equal(vein.organ,'Renal vein');assert.equal(vein.part,'Blood');
  for(const mode of panel){
    E.setStain(mode);
    const cortex=grid(71350,700154,15);
    for(const [part,markers] of Object.entries(controls)){
      const samples=cortex.filter(p=>p.part===part),n=samples.filter(brown).length;
      assert(samples.length>10&&(markers.includes(mode)?n>samples.length*0.1:n===0),mode+' / '+part)
    }
  }
  for(const {id} of cases){
    E.setPathology(id);E.setStain('');
    if(id==='rcc')assert.match(at(40000,746300).part,/tumor thrombus/);
    else assert.deepEqual(at(40000,746300),vein,id+' spares the vein');
    // Walk from cortex through one continuous fibrous band to tumor.
    const he=grid(),prefix=p=>p.split(' · ')[0],interior=new Set(he.map(p=>prefix(p.part)));
    const margin=Array.from({length:41},(_,i)=>at(71350,700150+30*i).part),
      rim=margin.findIndex(p=>/fibrous (rim|pseudocapsule)/.test(p)),
      inner=margin.findIndex((p,i)=>i>rim&&p!==margin[rim]);
    assert(rim>0&&inner>rim+1&&margin.slice(0,rim).some(p=>/tubule/.test(p)),id+' cortical margin');
    assert(margin.slice(inner).every(p=>p!==margin[rim]&&interior.has(prefix(p))),id+' inner margin');
    for(const mode of panel){
      E.setStain(mode);
      const field=grid(),n=field.filter(brown).length,area=n/field.length,msg=id+' / '+mode+' area '+area;
      if(mode==='ck7'&&(id==='rcc'||id==='oncocytoma'))assert(area>0&&area<0.06,msg);
      else if(minimum[id][mode])assert(area>minimum[id][mode]&&area<0.95,msg);
      else assert.equal(area,0,msg);
      const background=field.filter(p=>/capillary|fibrovascular core|foamy macrophages/.test(p.part));
      assert(!background.some(brown),id+' / '+mode+' spares vessels and papillary cores');
      if(mode==='tfe3'&&id==='tfe3rcc'){
        const nuclear=he.filter(({rgb:[r,,b]},i)=>b-r>20&&brown(field[i]));
        assert(nuclear.length>0.8*n,'TFE3 overlaps basophilic nuclei')
      }
      if(mode==='caix'&&(id==='rcc'||id==='ccprct'))membrane(id)
    }
    E.setStain('');
    assert.deepEqual(grid(),he,id+' back to H&E')
  }
}
console.log('Matched renal tumors, venous extension, immunostains and tubular controls passed in both anatomies.');
