// Cerebral amyloid angiopathy: amyloid replaces the muscle of the same arteries that Normal shows, takes up each amyloid stain, and leaves the endothelium.
// A lobar hemorrhage pushes the sulci aside and spares the deep nuclei and the other hemisphere.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine();
const at=(x,y,px=0.5)=>E.identify(x*1000,y*1000,px),use=(id,stain='')=>{E.setPathology(id);E.setStain(stain)};
// Across the wall of one severely affected artery in a sulcus, from the lumen up to the fluid.
const X=42.0383,wall=id=>{use(id);const out=[];for(let y=35.0893;y>34.86;y-=0.0004){const {part}=at(X,y,0.25);if(out.at(-1)!==part)out.push(part)}return out};
const normal=wall(''),amyloid=wall('caa');
for(const part of ['lumen','endothelium','internal elastic lamina','media','adventitia'])assert(normal.some(p=>p.endsWith(part)),'Normal: '+part);
for(const part of ['lumen','endothelium','thickened, split wall','split in the wall','adventitia'])assert(amyloid.some(p=>p.endsWith(part)),'CAA: '+part);
assert(!amyloid.some(p=>/media|elastic/.test(p)),'muscle is left in a severely affected artery');
// Each stain at one point in the amyloid, against Normal and against the lumen.
{const y=34.94,rgb=(id,stain)=>{use(id,stain);return at(X,y).rgb},congo=rgb('caa','congo'),plain=rgb('','congo'),green=rgb('caa','polarized'),dark=rgb('','polarized'),ab=rgb('caa','abeta'),no=rgb('','abeta');
  assert(congo[0]-congo[2]>plain[0]-plain[2]+20,'Congo red '+congo+' / '+plain);
  assert(green[1]>60&&green[1]>1.5*green[0]&&green[1]>1.5*green[2]&&Math.max(...dark)<30,'polarized '+green+' / '+dark);
  assert(ab[0]>ab[2]+40&&no[0]<no[2]+15,'amyloid-β '+ab+' / '+no)}
// The ring of birefringence is darkest where it lies along a polarizer.
{use('caa','polarized');const ring=[];for(let k=0;k<72;k++){const t=k*Math.PI/36;let best=0;for(let r=0.09;r<0.20;r+=0.002){const g=at(X+r*Math.cos(t),35.0893+r*Math.sin(t)).rgb[1];if(g>best)best=g}ring.push(best)}
  assert(Math.max(...ring)>120&&Math.min(...ring)<0.6*Math.max(...ring),'the ring does not darken along the polarizers')}
// ---- hemorrhage ----
use('caa');
for(const [x,y] of [[-34.5,40.5],[-38,42],[-30,38]])assert.match(at(x,y).part,/Lobar hemorrhage/);
let moved=0;
for(let k=0;k<1400;k++){
  const a=k*2.399963,r=Math.sqrt(k/1400),x=-34.5+24*r*Math.cos(a),y=40.5+20*r*Math.sin(a),px=[0.5,4,20][k%3];
  use('caa');const p=at(x,y,px).part;use('');if(p!==at(x,y,px).part)moved++}
assert(moved>300,'only '+moved+' points around the clot differ from Normal');
const deep=[[-8,78],[-27,76],[-20,74],[-24,60],[27,76],[9,78],[-1,60],[44,122],[-30,102]];
for(const [x,y] of deep)for(const px of [0.5,4,32]){use('caa');const a=at(x,y,px);use('');assert.deepEqual(a,at(x,y,px),'spared at '+x+', '+y)}
// Of the other hemisphere only vessels, old bleeds and a few plaques change.
{let n=0,changed=0;for(let k=0;k<2500;k++){const x=20+45*((k*383%2500)/2500),y=24+70*(k/2500);use('caa');const a=at(x,y).part;use('');const b=at(x,y).part;n++;if(a!==b){changed++;assert.match(a,/Amyloid angiopathy|Diffuse plaque|Perivascular|lumen|Layer|White|Capillary|neuron/i,a+' in place of '+b)}}
  assert(changed>0&&changed/n<0.05,changed+' of '+n+' points changed')}
console.log('Cerebral amyloid angiopathy passed for the wall, three amyloid stains, the lobar hemorrhage and the spared deep nuclei.');
