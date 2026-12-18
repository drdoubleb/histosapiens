// Sample the visible vessels and their neighbours on both sides of the neck.
// A centre line alone misses a vein whose outer wall runs into the skin.
const assert=require('node:assert/strict'),E=require('./lib').engine();
const vein='Internal jugular vein',cca='Common carotid artery',ica='Internal carotid artery',eca='External carotid artery';
const luminal=p=>['Blood','Leukocyte','Monocyte','Basophil','Platelet'].includes(p);
for(const sex of [0,1])for(const side of [-1,1]){
  E.setSex(sex);
  const at=(x,y,px)=>E.identify(side*x*1000,y*1000,px);
  for(const px of [0.5,4,16]){
    for(let y=197;y<=288;y+=0.5){
      const row=[];
      for(let x=43;x<=55;x+=0.08){
        const {organ,part}=at(x,y,px);
        if(organ===vein)row.push(part);
        else if(row.length){
          assert(!['Glass','Skin','Subcutis','Deep fascia'].includes(organ),'exposed vein at '+y);
          break
        }
      }
      // Trace out from the lumen. Vasa vasorum also contain blood.
      let near=row.length>>1,far=near;
      while(luminal(row[near-1]))near--;
      while(luminal(row[far+1]))far++;
      assert(near>=3&&far-near>36&&far<=row.length-4,'jugular walls at '+y);
      assert(row.slice(0,near).includes('Adventitia')&&row.slice(far+1).includes('Adventitia'),'jugular adventitia at '+y);
    }
    // Follow each route from the same lumen to the last visible branch.
    for(const path of [[[38.7,287],[37.2,245],[37.6,229],[40.3,225.7],[41,211],[37.4,194],[37.45,183]],
                       [[37.6,229],[33.7,225.3],[31.9,221]]]){
      for(let i=1;i<path.length;i++){
        const [x0,y0]=path[i-1],[x1,y1]=path[i];
        for(let y=y0;y>=y1;y-=0.2){
          const x=x0+(y-y0)*(x1-x0)/(y1-y0),h=at(x,y,px);
          assert([cca,ica,eca].includes(h.organ)&&luminal(h.part),'carotid lumen at '+x+', '+y);
        }
      }
    }
    for(const [x,y,organ] of [[33.78,225.3,eca],[36.23,224,eca],[36.98,224,ica],[36.83,225.6,cca],
      [41,213,ica],[37.55,254,cca],[42.75,254,'Vagus nerve'],
      [41.18,240,'Carotid sheath'],[36,220.88,'Carotid body']])assert.equal(at(x,y,px).organ,organ);
    for(let j=0;j<60;j++){
      const a=j*Math.PI/30,u=Math.cos(a),v=Math.sin(a);
      let lo=0,hi=2;
      while(hi-lo>0.001){
        const m=(lo+hi)/2;
        if(at(36+m*u,220.88+m*v,px).organ==='Carotid body')lo=m;else hi=m
      }
      assert(lo>0.85&&lo<1.9);
      assert.equal(at(36+(lo-0.015)*u,220.88+(lo-0.015)*v,px).part,'Capsule');
    }
  }
  const parts=new Set();
  let last;
  for(const px of [0.5,1,2,3.5,5,6,7,8,16]){
    const mean=[0,0,0];
    for(let i=0;i<64;i++)for(let j=0;j<64;j++){
      const h=at(35.76+i*0.0075,220.64+j*0.0075,px);
      if(px===0.5)parts.add(h.part);
      for(let k=0;k<3;k++)mean[k]+=h.rgb[k]/4096
    }
    if(last)assert(mean.every((v,k)=>Math.abs(last[k]-v)<6),'carotid body tone at '+px);
    last=mean
  }
  for(const p of ['Glomus cell','Sustentacular cell','Capillary','Connective tissue septum'])assert(parts.has(p),p);
}
console.log('Bilateral jugular walls, carotid branches, sheath, vagus, carotid body and zoom levels passed in both anatomies.');
