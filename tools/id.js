// The label and colour at points.
//   node tools/id.js plane sex px_um x,y x,y ...        (x, y in mm)
const {engine,BUILD}=require('./lib.js');const a=process.argv.slice(2);
if(a.length<4){console.log('usage: node tools/id.js plane sex px_um x,y [x,y ...]');process.exit(1)}
const E=engine(BUILD,+a[0],+a[1]),px=+a[2];
for(const p of a.slice(3)){const [x,y]=p.split(',').map(Number),r=E.identify(x*1000,y*1000,px);console.log(p.padEnd(18),r.rgb.map(v=>v.toFixed(0).padStart(3)).join(' '),' ',r.organ,'|',r.part)}
