// Coronal ear. Trace the interfaces on both sides rather than checking one landmark in each organ.
const assert=require('node:assert/strict'),E=require('./lib').engine();
for(const side of [-1,1]){
  const at=(x,y,px=1)=>E.identify(side*x*1000,y*1000,px);
  function across(x,a,y,key){
    const names=[];
    for(let u=x;u<=a;u+=0.003){
      const n=at(u,y)[key];if(n!==names[names.length-1])names.push(n)}
    return names}
  assert.deepEqual(across(53.48,53.68,149.5,'part'),['Air space','Mucosa','Lamina propria (radial and circular fibres)','Epidermis','Keratin','Lumen']);
  for(const [x,y] of [[51.68,139.9],[50.14,143.55]]){
    const parts=across(x-0.05,x+0.05,y,'part');
    assert.deepEqual(parts,['Articular cartilage','Joint cavity','Articular cartilage'])}
  assert.deepEqual(across(48.4,49,143.2,'organ'),['Vestibule','Stapes','Tympanic cavity']);
  for(const y of [142.74,144.3])assert.equal(at(48.74,y).part,'Annular ligament of the stapes');
  // Inverse of the projection along the modiolus. A radial cut must contain a bony septum between the two
  // basal profiles on this side, and a continuous path from each spiral lamina to the ganglion.
  const coch=(p,q,px=1)=>at(41.8+(0.94*q-0.342*p)/1.000564,149.6+(0.342*q+0.94*p)/1.000564,px);
  assert.equal(coch(2.767,1.732).organ,'Temporal bone');
  // The five profiles from the base of the cochlea to its apex: side of the modiolus, mm from its axis, mm up it, radius of the canal,
  // width of the basilar membrane (um) and height of the reticular lamina.
  let last=null;
  for(const [sign,R,q,r,bm,rl] of [[1,3.2775,0.95,0.90,245,58],[-1,2.95,1.55,0.95,310,62],[1,2.3,2.45,0.82,355,68],[-1,1.9,3,0.72,400,74],[1,1.25,3.65,0.6,420,80]]){
    const root=R-r,hab=0.72*r*1000-bm,part=(u,h,px=0.5)=>{const g=coch(sign*(R+(hab+u)/1000),q+h/1000,px);return g.organ==='Cochlea'?g.part:g.organ};   // u: um outwards from the habenula; h: um above the membrane
    for(let j=-50;j<=85;j+=3)assert.equal(coch(sign*(root-j/1000),q).part,'Radial nerve fibres');
    assert.match(coch(sign*(root-0.3),q-0.04).part,/Spiral ganglion/);
    // Trace each bundle through the modiolus. At the apex the ganglion already abuts the nerve.
    if(R>1.25)for(let i=0;i<=30;i++){
      const f=i/30,v=q-0.04-0.3*f,core=(0.7*(1-v/4.6)+0.12)*0.62;
      assert.match(coch(sign*((root-0.48)*(1-f)+f*core),v).part,/Spiral ganglion|Cochlear nerve|Myelinated axons/)}
    // The partition, measured on the slide: bony lamina, then the soft bridge, then the membrane. In man the bridge is about as wide as the
    // membrane; both widen towards the apex while the lamina narrows (Raufer 2020).
    let bone=-1e9,first=1e9,end=-1e9;
    for(let u=-hab-r*1000+14;u<bm+40;u+=2){let b=0,m=0;for(let h=-52;h<=52;h+=4)if(/^Osseous spiral lamina$/.test(part(u,h)))b=1;
      for(const h of [-0.6,-1.2])if(part(u,h)==='Basilar membrane')m=1;
      if(b)bone=u;if(m){if(first>u)first=u;end=u}}
    const w={lamina:bone+hab+r*1000,bridge:first-bone,membrane:end-first};
    assert(Math.abs(w.membrane-bm)<30&&w.bridge/w.membrane>0.75&&w.bridge/w.membrane<1.25,JSON.stringify(w));
    if(last)assert(w.membrane>last.membrane&&w.lamina<last.lamina&&w.bridge>last.bridge-15,JSON.stringify([last,w]));
    last=w;
    // The membrane itself is a thin sheet. Flat cells cover the side towards the scala tympani.
    let th=0;for(let h=3;h>-30;h-=0.2)if(part(160,h)==='Basilar membrane')th+=0.2;
    assert(th>1&&th<4.5,'membrane '+th);assert.equal(part(160,-7),'Tympanic covering layer');assert.match(part(160,-30),/Scala tympani/);
    // The limbus overhangs the inner sulcus, which is open towards the inner hair cell.
    const lim=84+0.8*(rl-58);
    assert.match(part(-32,lim-4),/Interdental cell|Auditory teeth/);assert.equal(part(-60,lim*0.55),'Inner spiral sulcus');
    assert.match(part(-110,lim*0.5),/Spiral limbus|Inner sulcus cell/);assert.match(part(-150,30),/Spiral limbus/);
    // The tectorial membrane is thin on the limbus, thickest over the tunnel and tapers to its outer edge.
    const tm=u=>{let t=0;for(let h=rl;h<lim+30;h+=0.5)if(part(u,h)==='Tectorial membrane')t+=0.5;return t};
    const t=[-110,40,124].map(tm);assert(t[0]>1&&t[0]<12&&t[1]>18&&t[2]<6&&t[2]>0,'tectorial '+t);
    // The vestibular membrane runs from the limbus to the outer wall above the stria, and is a few um thick.
    const ax=-290+84,ay=lim*(f=>f*f*(3-2*f))(84/96)-1,bx=0.76*r*1000-hab,by=0.62*r*1000,L=Math.hypot(bx-ax,by-ay);
    for(let k=2;k<L-6;k+=3){const g=0.05*k*(1-k/L);
      assert.match(part(ax+(k*(bx-ax)+g*(by-ay))/L,ay+(k*(by-ay)-g*(bx-ax))/L),/limbus|Interdental|teeth|Reissner|Stria|ligament/)}
    assert.equal(part(5,rl-20),'Inner hair cell');assert.match(part(8,rl+10),/endolymph/);assert.equal(part(42,rl*0.45),'Tunnel of Corti');
    const tuft=u=>{for(let f=-3;f<=3;f+=0.2)if(part(u+f,rl+2)==='Stereocilia')return true};
    assert(tuft(6));
    for(const u of [82,95,108]){
      assert.equal(part(u+1.5,rl-15),'Outer hair cell');assert(tuft(u));
      assert.equal(part(u,rl+9),'Tectorial membrane')}}
}
console.log('ear: bilateral drum, ossicular joints, oval window and five cochlear profiles passed');
