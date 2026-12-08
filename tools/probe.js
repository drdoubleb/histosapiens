// Print the tissue labels along a line, to find where a layer or structure is.
//   node tools/probe.js x0_mm y0_mm x1_mm y1_mm steps [px_um=2]      (SEX=1 for male anatomy)
const {E}=require('./render.js');const [x0,y0,x1,y1,n,px]=process.argv.slice(2).map(Number);let last='';
for(let i=0;i<=n;i++){const x=x0+(x1-x0)*i/n,y=y0+(y1-y0)*i/n,r=E.identify(x*1000,y*1000,px||2),s=r.organ+' | '+r.part;if(s!==last){console.log(x.toFixed(3),y.toFixed(3),s);last=s}}
