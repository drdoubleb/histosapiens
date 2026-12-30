// The glomerulus on every renal stain and under the electron microscope, normal and in disease, and two diseases of the tubules. Every stain reads one
// layout, so the same points can be compared. Run after node build.js.
const assert=require('node:assert/strict'),{engine,rng}=require('../lib.js'),E=engine();
const use=(id,stain='')=>{E.setPathology(id);E.setStain(stain)};
const SHOW=[-100377,752146],LOOP=[-100437.3,752095.9];   // the corpuscle of the guided fields and the middle of the loop whose wall they show (um)
const cases=E.pathologies.filter(c=>c.compareGroup==='glomerular');
const SCAR=/^(?:Segmental sclerosis|Hyalinosis|Foam cell)$/;
E.setPlane(0);E.setSex(0);

// ---- the comparison: the same stains, and the shared findings at the same fields ----
assert.deepEqual(cases.map(c=>c.id),['mcd','fsgs','membranous','iga-nephropathy','diabetic-nephropathy','pign','mpgn','crescentic']);
for(const c of cases){
  assert.deepEqual(c.stains,cases[0].stains,c.id);
  for(const st of c.stops)for(const d of cases){
    const o=d.stops.find(s=>s.id===st.id);
    if(o)assert.deepEqual([o.x,o.y,o.w,o.pl],[st.x,st.y,st.w,st.pl],st.id+' in '+c.id+' and '+d.id)
  }
}

// ---- points over one tuft, by label ----
// Points of a square grid over the guided tuft, 84 um from its middle at most.
const grid=[];for(let j=-42;j<=42;j++)for(let i=-42;i<=42;i++)if(i*i+j*j<=1764)grid.push([SHOW[0]+i*2+0.37*((j*7)%3),SHOW[1]+j*2+0.37*((i*5)%3)]);
const read=(id,stain,px,points=grid)=>{use(id,stain);return points.map(([x,y])=>E.identify(x,y,px))};
const share=(list,label)=>list.filter(q=>typeof label==='string'?q.part===label:label.test(q.part)).length/list.length;

// ---- one layout: what is a capillary on H&E is one under the electron microscope ----
const INSIDE=/^(?:Capillary lumen|Endothelium|Endothelial (?:nucleus|fenestra)|Red blood cell|Neutrophil|Mononuclear cell|Nucleus of a (?:neutrophil|mononuclear cell))$/,
  OUTSIDE=/^(?:Urinary space|Podocyte.*|Filtration slit|Slit diaphragm|Effaced foot processes|Sub.*|Spike.*|Lamina rara externa|Fibrin|Cell of the crescent|Nucleus of a crescent cell)$/;
for(const id of ['',...cases.map(c=>c.id),'lupus','amyloid']){
  const he=read(id,'',0.25),em=read(id,'em',0.02),n=[0,0,0,0];
  he.forEach((q,k)=>{
    if(q.part==='Glomerular capillary'){n[0]++;if(INSIDE.test(em[k].part))n[1]++}
    if(q.part==='Urinary space'){n[2]++;if(OUTSIDE.test(em[k].part))n[3]++}
  });
  assert(n[2]>400&&n[3]>0.99*n[2]&&n[1]>=0.97*n[0],(id||'normal')+' is not in register: '+n)
}

// ---- the capillary wall, along rays from the middle of one loop ----
const LAMINA=/^Lamina /;
function wall(id){
  use(id,'em');const rays=[];
  for(let a=0;a<48;a++){
    const c=Math.cos(a*Math.PI/24),s=Math.sin(a*Math.PI/24),at=r=>E.identify(LOOP[0]+c*r,LOOP[1]+s*r,0.012).part;
    let r=2;while(r<20&&!LAMINA.test(at(r)))r+=0.05;
    if(r>=20)continue;
    let i=r;while(LAMINA.test(at(i-0.01)))i-=0.01;
    let o=r;while(LAMINA.test(at(o+0.01)))o+=0.01;
    rays.push({thick:o-i,out:at(o+0.03),far:at(o+0.35),inn:at(i-0.03),r:o,at})
  }
  rays.sort((p,q)=>p.thick-q.thick);
  // A ray meets the wall at an angle, so the thinnest quarter tells the thickness.
  const q=rays.slice(0,12);return {rays,thick:q.reduce((s,r)=>s+r.thick,0)/q.length,outer:re=>rays.filter(r=>re.test(r.out)).length/rays.length}
}
const FOOT=/^(?:Podocyte.*|Filtration slit|Slit diaphragm)$/;
{
  const normal=wall('');
  assert(normal.rays.length>44&&normal.thick>0.28&&normal.thick<0.4,'normal basement membrane '+normal.thick);
  assert(normal.outer(FOOT)>0.95);
  for(const id of ['iga-nephropathy','diabetic-nephropathy','lupus'])assert(wall(id).outer(FOOT)>0.9,id+' has lost its foot processes');
  // Effacement, on a membrane of the same thickness
  for(const id of ['mcd','fsgs']){const w=wall(id);assert(w.outer(/^Effaced foot processes$/)>0.85&&w.outer(/Podocyte foot process/)===0,id);assert(Math.abs(w.thick-normal.thick)<0.06,id+' '+w.thick)}
  // Deposits and spikes by turns on the outer face, and none on the inner
  const mn=wall('membranous');
  assert(mn.outer(/^(?:Subepithelial deposit|Glomerular basement membrane)$/)>0.95&&mn.outer(/^Subepithelial deposit$/)>0.5&&mn.rays.filter(r=>/^Spike/.test(r.far)).length>2);
  assert(mn.rays.every(r=>!/deposit/.test(r.inn)),'a deposit under the endothelium');
  const dn=wall('diabetic-nephropathy');assert(dn.thick>0.75&&dn.thick<1.1,'diabetic membrane '+dn.thick);
  assert(dn.rays.every(r=>!/deposit/.test(r.out+r.inn)));
  // Humps are few, and the feet between them stay.
  const hump=wall('pign');assert(hump.outer(/^Subepithelial hump$/)<0.35&&hump.outer(FOOT)>0.6,'humps '+hump.outer(/hump/))
}
{ // Once round the loop just outside the membrane, and once just inside it: about two slits and three pores per micrometer
  const round=(id,off,open)=>{
    use(id,'em');let r=9,k=0,was=true,l=0;
    for(let a=0;a<4200;a++){
      const c=Math.cos(a*Math.PI/2100),s=Math.sin(a*Math.PI/2100),lamina=q=>LAMINA.test(E.identify(LOOP[0]+c*q,LOOP[1]+s*q,0.01).part);
      // Stay on that face of the membrane from one ray to the next.
      if(!a){r=2;while(!lamina(r))r+=0.05}
      const d=off>0?0.02:-0.02;for(let n=0;n<40&&lamina(r+d);n++)r+=d;for(let n=0;n<40&&!lamina(r);n++)r-=d;
      const on=open.test(E.identify(LOOP[0]+c*(r+off),LOOP[1]+s*(r+off),0.004).part);if(on&&!was)k++;was=on;l+=r*Math.PI/2100}
    return k/l};
  const SLIT=/^(?:Filtration slit|Slit diaphragm|Urinary space)$/,PORE=/^(?:Endothelial fenestra|Capillary lumen)$/;
  const slits=round('',0.06,SLIT),pores=round('',-0.06,PORE),mcd=round('mcd',0.06,SLIT);
  assert(slits>1.4&&slits<2.6&&pores>1&&mcd<0.5,'slits '+slits+', pores '+pores+', slits in minimal change disease '+mcd+' per um')
}

// ---- light microscopy ----
{ // Minimal change disease is normal on every stain for the light microscope.
  const tile=(x,y)=>{const t=new Uint8ClampedArray(64*64*4);E.renderTile(x,y,1,64,t);return t};
  for(const stain of ['',...cases[0].stains.filter(s=>s!=='em')])for(let j=-2;j<=1;j++)for(let i=-2;i<=1;i++){
    use('',stain);const a=tile(SHOW[0]+i*64,SHOW[1]+j*64);use('mcd',stain);assert.deepEqual(tile(SHOW[0]+i*64,SHOW[1]+j*64),a,'minimal change disease on '+(stain||'H&E'))}
}
{
  const he=Object.fromEntries(['','fsgs','iga-nephropathy','diabetic-nephropathy','pign','lupus'].map(id=>[id,read(id,'',0.25)]));
  const nuclei=id=>{const q=read(id,'em',0.05);return share(q,'Mesangial cell nucleus')};
  // Neutrophils and other cells close the loops.
  assert(share(he.pign,'Glomerular capillary')<0.25*share(he[''],'Glomerular capillary')&&share(he.pign,'Neutrophil')>0.02);
  assert(nuclei('iga-nephropathy')>1.6*nuclei(''),'mesangial cells in IgA nephropathy');
  assert(share(he['diabetic-nephropathy'],/nodule/)>0.08,'nodules');
  // A scar takes one part of the tuft and reaches the capsule.
  const scar=share(he.fsgs,SCAR);assert(scar>0.045&&scar<0.4,'scar '+scar);
  use('fsgs');let bridge=0;for(let a=0;a<360;a++){const c=Math.cos(a*Math.PI/180),s=Math.sin(a*Math.PI/180);let r=60;while(r<130&&E.identify(SHOW[0]+c*r,SHOW[1]+s*r,0.25).part!=="Bowman's capsule")r+=0.5;if(SCAR.test(E.identify(SHOW[0]+c*(r-1.5),SHOW[1]+s*(r-1.5),0.25).part))bridge++}
  assert(bridge>6&&bridge<70,'adhesion over '+bridge+' degrees');
  assert(share(he.lupus,/Wire loop|Hyaline pseudothrombus/)>0.03);
  // Both arterioles of the vascular pole
  use('diabetic-nephropathy','pas');for(const [x,y] of [[-100280.8,752184.3],[-100261,752148.3]]){let n=0;for(let j=-12;j<=12;j++)for(let i=-12;i<=12;i++)if(E.identify(x+i*2,y+j*2,0.25).part==='Hyalinosis of the arteriole')n++;assert(n>25,'arteriole '+n)}
}
{ // Focal: some corpuscles of the guided stretch of cortex have a scar, the others none. From far off each tuft has the name of what it shows.
  use('fsgs');const tufts=[];
  for(let y=731317;y<733917;y+=40)for(let x=-102111;x<-99511;x+=40){
    const {part}=E.identify(x,y,20);if(!/tuft|segmental/.test(part))continue;
    const g=tufts.find(t=>Math.hypot(t.x-x,t.y-y)<190);if(g)g.n++;else tufts.push({x,y,n:1,hit:/segmental/.test(part)})}
  const hit=tufts.filter(t=>t.hit).length;assert(tufts.length>=10&&hit>0.25*tufts.length&&hit<0.65*tufts.length,'segmental scars in '+hit+' of '+tufts.length+' glomeruli')
}

// ---- immunofluorescence: where each reactant glows ----
{
  const glow=(id,stain)=>{const em=read(id,'em',0.02),q=read(id,stain,0.25),of=re=>{let n=0,s=0;em.forEach((p,k)=>{if(re.test(p.part)){n++;s+=q[k].rgb[1]}});return n?s/n:0};
    return {wall:of(/^(?:Lamina|Podocyte foot|Effaced)/),stalk:of(/^Mesangial (?:matrix|cell$|deposit)/),outer:of(/^(?:Subepithelial|Spike)/),inner:of(/^Subendothelial/),plug:of(/^(?:Hyalinosis|Hyaline)/),top:Math.max(...q.map(p=>p.rgb[1]))}};
  for(const id of ['','mcd'])for(const s of ['igg','iga','c3'])assert(glow(id,s).top<34,(id||'normal')+' glows for '+s);
  const mn=glow('membranous','igg'),iga=glow('iga-nephropathy','iga'),igg=glow('iga-nephropathy','igg'),dn=glow('diabetic-nephropathy','igg');
  assert(mn.outer>80&&mn.outer>4*mn.stalk,'membranous '+JSON.stringify(mn));
  assert(iga.stalk>90&&iga.stalk>2.5*iga.wall&&iga.stalk>2.5*igg.stalk,'IgA '+JSON.stringify([iga,igg]));
  assert(dn.wall>dn.stalk+8&&dn.top<110,'linear IgG '+JSON.stringify(dn));
  const c3=glow('pign','c3'),less=glow('pign','igg');assert(c3.top>150&&c3.wall+c3.stalk>1.2*(less.wall+less.stalk));
  const scar=glow('fsgs','c3');assert(scar.plug>60&&scar.wall<22,'C3 in the scar '+JSON.stringify(scar));
  for(const s of ['igg','iga','c3']){const g=glow('lupus',s);assert(g.stalk>60&&g.inner>90&&g.plug>90,'full house '+s+' '+JSON.stringify(g))}
}

// ---- silver: the spikes are those of the electron microscope ----
{
  const points=[];use('membranous','em');
  for(let a=0;a<720;a++){const c=Math.cos(a*Math.PI/360),s=Math.sin(a*Math.PI/360);let r=5;while(r<16&&!LAMINA.test(E.identify(LOOP[0]+c*r,LOOP[1]+s*r,0.012).part))r+=0.05;while(r<16&&LAMINA.test(E.identify(LOOP[0]+c*r,LOOP[1]+s*r,0.012).part))r+=0.02;
    const x=LOOP[0]+c*(r+0.28),y=LOOP[1]+s*(r+0.28),{part}=E.identify(x,y,0.012);points.push([x,y,part])}
  use('membranous','silver');const mean=label=>{const v=points.filter(p=>p[2]===label).map(([x,y])=>E.identify(x,y,0.08).rgb[1]);return [v.length,v.reduce((s,g)=>s+g,0)/v.length]};
  const [n,black]=mean('Spike of basement membrane'),[m,pink]=mean('Subepithelial deposit');
  assert(n>60&&m>200&&pink>black+35,'silver on spikes '+black+', between them '+pink)
}

// ---- tram tracks ----
{ // From the lumen outwards silver crosses a thin new membrane, a pale layer and the old membrane. The electron microscope shows what the pale layer holds.
  const lines=(id,k)=>{
    const c=Math.cos(k*Math.PI/60),s=Math.sin(k*Math.PI/60);let end=2,n=0,was=false;
    use(id);while(end<16&&!/^(?:Urinary space|Podocyte|Mesang.*)$/.test(E.identify(LOOP[0]+c*end,LOOP[1]+s*end,0.08).part))end+=0.1;
    use(id,'silver');
    for(let r=0;r<end+0.3;r+=0.08){const q=E.identify(LOOP[0]+c*r,LOOP[1]+s*r,0.08).rgb[0]<75;if(q&&!was)n++;was=q}
    return n};
  let split=0,single=0;for(let k=0;k<120;k++){if(lines('mpgn',k)===2)split++;if(lines('',k)===1)single++}
  assert(split>40&&single>100,'two lines in '+split+' of 120 directions, one line in Normal in '+single);
  const em=read('mpgn','em',0.02),wall=/^(?:Interposed mesangial cell|Subendothelial deposit|New basement membrane)$/;
  assert(share(em,'Interposed mesangial cell')>0.01&&share(em,'Subendothelial deposit')>0.008,'the layers of a split wall');
  assert.equal(share(read('','em',0.02),wall),0);
  const c3=read('mpgn','c3',0.25),none=read('mpgn','iga',0.25);
  assert(Math.max(...c3.map(q=>q.rgb[1]))>130&&Math.max(...none.map(q=>q.rgb[1]))<40,'C3 without IgA')
}
// ---- crescents ----
{
  const he=read('crescentic','',0.25),em=read('crescentic','em',0.02),normal=read('','',0.25);
  // The crescent takes urinary space and pushes the tuft away. It is not in the tuft.
  const taken=he.map((q,k)=>q.part==='Cellular crescent'?normal[k].part:'').filter(Boolean);
  assert(taken.length>250,'crescent of '+taken.length+' points');
  assert(share(he,'Fibrinoid necrosis')>0.01&&share(em,'Fibrin')>0.01,'fibrin');
  // The membrane is torn beside the crescent and nowhere else: fibrin reaches both of its sides there.
  use('crescentic','em');
  for(const [x,y] of [[-100339.3,752194.8],[-100341.9,752195.1],[-100366.5,752193.2],[-100405,752188.7]])assert.equal(E.identify(x,y,0.012).part,'Fibrin','the break at '+x+' '+y);
  const upper=grid.filter(([x,y])=>y<SHOW[1]-25);assert.equal(share(read('crescentic','em',0.02,upper),'Fibrin'),0,'fibrin far from the crescent');
  // IgG follows the membrane in a smooth line. The crescent stays dark.
  const igg=read('crescentic','igg',0.25);let on=0,line=0,off=0,rest=0;
  em.forEach((q,k)=>{if(LAMINA.test(q.part)){line++;if(igg[k].rgb[1]>120)on++}if(q.part==='Cell of the crescent'){rest++;if(igg[k].rgb[1]>34)off++}});
  assert(line>100&&on>0.9*line&&rest>150&&off<0.01*rest,'linear IgG on '+on+' of '+line+' points, on the crescent '+off+' of '+rest);
  // Most glomeruli have a crescent, some are spared, and red cells pack a share of the tubules.
  use('crescentic');const tufts=[];
  for(let y=731317;y<733917;y+=40)for(let x=-103111;x<-99511;x+=40){
    const {part}=E.identify(x,y,20);if(!/tuft|Crescentic/.test(part))continue;
    const g=tufts.find(t=>Math.hypot(t.x-x,t.y-y)<190);if(g)g.n++;else tufts.push({x,y,n:1,hit:/Crescentic/.test(part)})}
  const hit=tufts.filter(t=>t.hit).length;assert(tufts.length>=10&&hit>0.6*tufts.length&&hit<tufts.length,'crescents in '+hit+' of '+tufts.length);
  const field=[];for(let j=0;j<110;j++)for(let i=0;i<110;i++)field.push([-100760+i*4,752200+j*4]);
  const cast=share(read('crescentic','',0.5,field),'Red cell cast');assert(cast>0.008&&cast<0.09,'red cell casts '+cast);
  assert.equal(share(read('','',0.5,field),'Red cell cast'),0);
  // Most casts are solid: nearly every point of the plug is red, with no clear spaces between the cells.
  const plug=[];for(let j=-6;j<=6;j++)for(let i=-6;i<=6;i++)if(i*i+j*j<=36)plug.push([-100540+i*2,752276+j*2]);
  const red=read('crescentic','',0.25,plug).filter(q=>q.part==='Red cell cast'&&q.rgb[0]>200&&q.rgb[1]<95).length/plug.length;assert(red>0.95,'a solid cast '+red)
}

// ---- special findings under the electron microscope ----
for(const [id,finding,label] of [['lupus','subendothelial-deposits','Subendothelial deposit'],['lupus','tubuloreticular-inclusion','Tubuloreticular inclusion'],['amyloid','amyloid-fibrils','Amyloid fibrils'],
  ['pign','capillary-wall','Subepithelial hump'],['iga-nephropathy','mesangium-em','Mesangial deposit'],['membranous','capillary-wall','Spike of basement membrane']]){
  const st=E.pathologies.find(c=>c.id===id).stops.find(s=>s.id===finding),field=[];
  for(let j=-20;j<=20;j++)for(let i=-20;i<=20;i++)field.push([st.x*1000+i*st.w/50,st.y*1000+j*st.w/50]);
  const q=share(read(id,'em',st.w/900,field),label);assert(q>0.008,id+' / '+finding+' shows '+label+' in '+q);
  assert.equal(share(read('','em',st.w/900,field),label),0,label+' in normal tissue')
}

// ---- the tubules ----
{
  const field=[],tuft=[],rnd=rng(5);
  for(let j=-55;j<55;j++)for(let i=-55;i<55;i++)field.push([-103080+i*4,753720+j*4]);
  for(let k=0;k<1500;k++){const a=rnd()*6.283,r=80*Math.sqrt(rnd());tuft.push([-103172+r*Math.cos(a),753678+r*Math.sin(a)])}
  const normal=read('','',0.5,field),glom=read('','',0.5,tuft),whole=glom.map(q=>/^(?:Glomerular capillary.*|Mesangium|Podocyte)$/.test(q.part));
  assert(whole.filter(Boolean).length>700);
  for(const id of ['ati','ain']){
    const q=read(id,'',0.5,tuft);q.forEach((p,k)=>{if(whole[k])assert.deepEqual(p,glom[k],id+' changes the glomerulus')});
    // No other organ and no medulla
    for(const [x,y] of [[-80000,745000],[-109170,628617],[75675,499873]]){const p=[];for(let k=0;k<200;k++)p.push([x+(k%14)*9,y+(k*37%200)]);assert.deepEqual(read(id,'',0.5,p),read('','',0.5,p),id+' beyond the cortex')}
  }
  const ati=read('ati','',0.5,field),ain=read('ain','',0.5,field),label=l=>q=>q.part.endsWith(l);
  const among=(list,l,re)=>{let n=0,k=0;list.forEach((q,i)=>{if(label(l)(q)){n++;if(re.test(normal[i].part))k++}});return [n,k/n]};
  const [flat,prox]=among(ati,'flattened epithelium',/^Proximal/),[cast,distal]=among(ati,'granular cast',/^(?:Distal|Collecting)/),[shed,inside]=among(ati,'sloughed cell',/^Proximal/);
  assert(flat>900&&prox>0.95&&cast>60&&distal>0.95&&shed>40&&inside>0.97,'acute tubular injury '+[flat,prox,cast,distal,shed,inside]);
  const cells=l=>ain.filter(label(l)).length;
  assert(cells('lymphocyte')>600&&cells('tubulitis')>40&&cells('eosinophil')>40&&cells('plasma cell')>40&&cells('lymphocyte')>1.6*cells('eosinophil'),'interstitial nephritis '+['lymphocyte','tubulitis','eosinophil','plasma cell'].map(cells));
  // Both are patchy.
  for(const [id,l] of [['ati',/flattened epithelium/],['ain',/(?:lymphocyte|eosinophil|plasma cell)$/]]){
    use(id);const s=[];for(let j=0;j<9;j++)for(let i=0;i<9;i++){let n=0;for(let k=0;k<160;k++)if(l.test(E.identify(-104300+i*300+(k%13)*17,752500+j*300+(k*29%160)*1.3,0.5).part))n++;s.push(n/160)}
    s.sort((a,b)=>a-b);assert(s[4]<0.03&&s[72]>0.08,id+' is the same everywhere: '+s[4]+' to '+s[72])
  }
  // The brush border shows on PAS and is lost in tubular injury.
  const magenta=id=>{const q=read(id,'pas',0.5,field);let n=0;q.forEach((p,k)=>{if(normal[k].part==='Proximal tubule'&&p.rgb[0]-p.rgb[1]>70)n++});return n};
  const [a,b]=[magenta(''),magenta('ati')];assert(a>1.6*b,'brush border '+a+' and '+b)
}

// ---- tiles agree with single samples, whatever was drawn before ----
{
  const A=engine(),B=engine(),t=new Uint8ClampedArray(64*64*4);
  for(const [id,stain,x,y,w] of [['','em',-100429.8,752098.55,6],['mcd','em',-100429.7,752098.6,8],['membranous','em',-100429.7,752098.6,8],['pign','em',-100417.6,752115,14],['iga-nephropathy','em',-100411,752078,24],
    ['diabetic-nephropathy','em',-100377,752146,200],['lupus','em',-100390.48,752132.52,3],['amyloid','em',-100390.4,752134.3,1.8],['membranous','silver',-100429.7,752098.6,60],['ati','pas',-103080,753720,300],['ain','',-103080,753720,300]]){
    const px=w/192;for(const e of [A,B]){e.setPathology(id);e.setStain(stain)}
    for(let n=8;n>=0;n--){
      const X=x-w/2+n%3*64*px,Y=y-w/2+Math.floor(n/3)*64*px;A.renderTile(X,Y,px,64,t);
      for(let k=0;k<90;k++){const i=(k*37+n*5)%64,j=(k*53+n*11)%64,q=B.identify(X+(i+0.5)*px,Y+(j+0.5)*px,px),p=(j*64+i)*4;
        q.rgb.forEach((v,c)=>assert(Math.abs(Math.min(255,Math.max(0,v))-t[p+c])<1.01,[id||'normal',stain,q.part,i,j,n].join(' ')))}}
  }
  // Nor does a view depend on what was drawn at other magnifications before it. One engine goes from fine to coarse, the other from coarse to fine.
  const S=28,EM=[0.003,0.05,0.4,2],LM=[0.4,2.3,5,16];
  for(const [id,stain,x,y,sizes] of [['','em',-100429.8,752098.6,EM],['amyloid','em',-100390.4,752134.3,EM],['lupus','em',-100405,752121,EM],['','pas',-100430,752100,LM],
    ['ati','',-103077,753845,LM],['ain','',-103077,753845,LM],['ain','pas',-103080,753720,LM]]){
    const [up,down]=[[A,sizes],[B,sizes.slice().reverse()]].map(([e,list])=>{
      e.setPathology(id);e.setStain(stain);
      return new Map(list.map(px=>{const v=new Uint8ClampedArray(S*S*4);e.renderTile(x-S*px/2,y-S*px/2,px,S,v);return [px,v]}))});
    for(const px of sizes)up.get(px).forEach((v,k)=>assert(Math.abs(v-down.get(px)[k])<2,(id||'normal')+' '+stain+' at '+px+' um per pixel depends on the view before'))
  }
}

// ---- the same tone at every magnification ----
{
  const points=[],rnd=rng(8),mean=(id,stain,px)=>{const q=read(id,stain,px,points);return q.reduce((s,p)=>s+p.rgb[1],0)/q.length};
  for(let k=0;k<2600;k++){const a=rnd()*2*Math.PI,r=88*Math.sqrt(rnd());points.push([SHOW[0]+r*Math.cos(a),SHOW[1]+r*Math.sin(a)])}
  for(const [id,stain,scales,most] of [['','em',[0.03,0.3,1,4,12,40],9],['diabetic-nephropathy','em',[0.03,0.3,1,4,12,40],10],['pign','em',[0.03,0.3,1,4,12,40],8],
    ['','pas',[0.5,2,8,16,48],9],['membranous','silver',[0.5,2,8,16,48],9],['','silver',[0.5,2,8,16,48],9],['membranous','igg',[0.5,2,8,16,48],9]]){
    const v=scales.map(px=>mean(id,stain,px));assert(Math.max(...v)-Math.min(...v)<most,(id||'normal')+' '+stain+' changes tone: '+v.map(x=>x.toFixed(0)))}
}
use('');
console.log('The glomerulus in register on '+(cases[0].stains.length+1)+' stains, its capillary wall under the electron microscope in '+(cases.length+2)+' diseases, tram tracks, crescents, and two diseases of the tubules passed.');
