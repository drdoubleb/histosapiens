// Follow the actual lumens from the neck of the gallbladder and both
// hepatic ducts to the ampulla, and from the tail of the pancreas.
const assert=require('node:assert/strict'),{engine,rng}=require('./lib'),E=engine();
const at=(x,y,p=0.5)=>E.identify(x*1000,y*1000,p);
const outlet=[[-39.3,705.4],[-40.3,706.8],[-40.9,708.2],[-41.7,709.4],[-42.8,710.2],[-43.8,710.6]];
const branches=[
  [[-60,640],[-54.5,635],[-50,635],[-46,638],[-43,644],[-41,651.5],[-38.5,658],[-35,662],[-33,662]],
  [[-21,619],[-26,623.5],[-30.5,627.5],[-34,630.5]],
  [[-44,621],[-39,625.5],[-34,630.5],[-33,642],[-33.5,656],[-33,670],[-32,686],[-31,697],[-33.5,702],[-37,704],...outlet],
  [[74,694],[50,696.6],[22,699.5],[-4,701.5],[-18,703.5],[-27,707.5],[-32,708.2],[-35.5,707.2],[-38.4,705.6],...outlet]
];
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);
  for(const [x,y,part] of [[-55.804,632.618,'Gallbladder neck gland'],[3.904,709.997,'Islet of Langerhans'],
    [20.401,701.829,'Islet cell'],[20.412,701.81,'Islet capillary endothelium'],
    [-27.5549,709.6357,'Islet capillary'],[19.233,701.27,'Centroacinar cell']])assert.equal(at(x,y).part,part);
  for(const p of [1,4,16]){
    for(const route of branches)for(let i=1;i<route.length;i++){
      const [a,b]=route[i-1],[c,d]=route[i];
      for(let j=0;j<=100;j++){
        const x=a+(c-a)*j/100,y=b+(d-b)*j/100,{organ,part}=at(x,y,p);
        // A short segment of the common bile duct passes behind D1.
        if(organ==='Duodenum'&&y>671&&y<686)continue;
        assert(part==='Lumen'||part==='Bile'&&!(organ==='Pancreatic duct'&&x> -35),[p,x,y,organ,part].join(' '))
      }
    }
    // Outer coat and muscle used to stop abruptly at these joins.
    assert.equal(at(-50.86,637.3,p).part,'Adventitia');
    assert.equal(at(-38.28,707.95,p).part,'Adventitia');
    assert.equal(at(-38.42,707.34,p).part,'Sphincter of Oddi');
    // Across the rounded lip between the two ducts the old fixed
    // clearance let a wedge of acini split the wall and its outer coat.
    for(const y of [705.78,705.8]){
      const layers=[];
      for(let x=-36.18;x< -33.25;x+=0.01){
        const {organ,part}=at(x,y,p);
        const layer=organ==='Pancreas'?organ:part==='Smooth muscle'||part==='Dense connective tissue'?'Wall':part;
        if(layer!==layers.at(-1))layers.push(layer)
      }
      assert.deepEqual(layers,['Lumen','Columnar epithelium','Lamina propria',
        'Wall','Adventitia','Pancreas'])
    }
    assert.equal(at(-33.83,705.78,p).part,'Adventitia');
    // On the straight wall the same clearance exposed a sliver of fat.
    assert.equal(at(-32.416,704.7,p).part,'Periductal connective tissue')
  }
  E.setPlane(1);
  for(const p of [1,4,16]){
    const parts=[];
    for(let i=0;i<=1360;i+=2){
      const {organ,part}=at(-34+i/1000,635,p);
      if(organ==='Pancreas')break;
      assert.equal(organ,'Pancreatic duct');
      if(part!==parts.at(-1))parts.push(part)
    }
    assert.deepEqual(parts,['Lumen','Columnar epithelium','Lamina propria','Dense connective tissue','Adventitia']);
    assert.equal(at(-32.64,635,p).organ,'Pancreas')
  }
}
// Across duodenal villi above the papilla every exposed surface has a
// lining, including where the count resumes after the added arc length.
E.setPlane(0);
const surface=new Set(['Villus epithelium','Surface epithelium','Goblet cell','Crypt lumen','Crypt of Lieberkühn']);
for(const p of [1,4,16])for(const [a,b,c,d] of [[-42.05,-41.2,703.1,703.89],[-42.2,-41.25,704.67,705.82]]){
  for(let x=a;x<b;x+=0.024){
    let prev;
    for(let y=c;y<d;y+=0.003){
      const {part}=at(x,y,p);
      if(prev&&prev!==part&&(part==='Lumen'||prev==='Lumen'))
        assert(surface.has(part==='Lumen'?prev:part),[p,x,y,prev,part].join(' '));
      prev=part
    }
  }
}
// Same points through the capillary and cell fades, including the old 25 µm step.
let worst=0;
for(const [x,y] of [[20.401,701.827],[3.904,709.997]]){
  let last;
  for(const p of [0.5,1,2,3,4,5,8,12,16,24,26,32]){
    const random=rng(42),mean=[0,0,0],N=2400;
    for(let j=0;j<N;j++){
      const {rgb}=at(x+(random()-0.5)*0.15,y+(random()-0.5)*0.15,p);
      for(let k=0;k<3;k++)mean[k]+=rgb[k]/N
    }
    if(last)for(let k=0;k<3;k++)worst=Math.max(worst,Math.abs(mean[k]-last[k]));
    last=mean
  }
}
assert(worst<4.5,'Islet zoom step '+worst);
console.log('pancreatobiliary: open lumens, intact joins, duct layers and cell targets. Largest islet mean RGB step '+worst.toFixed(2));
