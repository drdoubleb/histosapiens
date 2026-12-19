// Trace the four lashes through the rounded margins, using landmarks on
// the slide (um). The middle point of each triple lies halfway along the arc.
const assert=require('node:assert/strict'),{engine,BUILD}=require('./lib.js');
const paths=[
  [[-87958,114671],[-87328,113739],[-86786,112811],[-86461,112228],[-86109,111651]],
  [[-87695,114701],[-86990,113834],[-86374,112966],[-86004,112422],[-85610,111889]],
  [[-86442,123542],[-85899,124155],[-85424,124787],[-85126,125218],[-84819,125647]],
  [[-86152,123438],[-85561,123997],[-85038,124576],[-84708,124971],[-84372,125361]]
];
const E=engine(BUILD,1);
for(const sex of [0,1]){
  E.setSex(sex);
  for(const [i,path] of paths.entries()){
    const outer=i<2?2000:1500,inner=i<2?1250:1000;
    for(const d of [-outer,0]){
      const [A,B,C]=d?path:path.slice(2),length=d?outer:inner;
      const arc=t=>A.map((v,k)=>v*(1-t)*(1-2*t)+B[k]*4*t*(1-t)+C[k]*t*(2*t-1));
      // Across the ostium, each side of the shaft sees a short open canal
      // followed by the epidermis turning in from the lid.
      if(!d){
        const [x,y]=arc((i%2?85:135)/inner),r=Math.hypot(x-A[0],y-A[1]);
        for(const side of [-1,1]){
          const names=[];
          for(let k=0;k<85;k++){
            const {part}=E.identify(x+side*k*(y-A[1])/r,y-side*k*(x-A[0])/r,0.5);
            const layer=part==='Melanocyte'?'Stratum basale':part;
            if(names.at(-1)!==layer)names.push(layer)
          }
          assert.deepEqual(names.slice(0,6),['Eyelash','Follicular canal','Stratum corneum',
            'Stratum granulosum','Stratum spinosum','Stratum basale']);
        }
      }
      for(const px of [0.25,1,2.19,4,11.99,12,16,32,48]){
        // A 1 µm step at the margin, then every 10 µm along both arcs.
        for(let j=d?25:0;j<=length;j+=(d+j>=-75&&d+j<=250?1:10)){
          const [x,y]=arc(j/length),{organ,part}=E.identify(x,y,px);
          if(organ!=='Eyelid'||(part!=='Eyelash'&&!(px>=12&&part==='Eyelash follicle')))
            assert.fail('Lash '+(i+1)+' interrupted at '+x+','+y+' px='+px+' by '+organ+' / '+part);
        }
      }
    }
  }
}
// The free shafts fade before the embedded follicles. Check the mean
// colour at the lid margin on either side of the old 56 um cut-off.
const field=[];
for(let j=-795;j<800;j+=20)for(let i=-795;i<800;i+=20){
  const x=-86355.5+i,y=112393.9+j;
  if(E.identify(x,y,1).organ==='Eyelid')field.push([x,y])
}
let last;
for(const px of [16,32,48,55.99,56,64,128,256,384]){
  const mean=[0,0,0];
  for(const [x,y] of field){
    const {rgb}=E.identify(x,y,px);
    for(let i=0;i<3;i++)mean[i]+=rgb[i]/field.length
  }
  if(last)assert(mean.every((c,i)=>Math.abs(c-last[i])<4),'lid margin tone at '+px);
  last=mean
}
console.log('lashes: four shafts continuous through the upper and lower lid margins, both sexes');
