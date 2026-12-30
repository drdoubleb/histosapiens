// β-catenin in the bowel. Normal epithelium stains along its membranes, adenomas in the
// cytoplasm and in few nuclei, carcinoma in more nuclei the nearer its invasive front.
// Count the same points in H&E and in the stain. The shares are of area, not a score.
const assert=require('node:assert/strict'),{engine}=require('../lib'),E=engine();
const FIELDS=[ // case ('' for Normal), plane, tissue, x and y in µm, labels, stained share of the nuclei (least, most) and of the rest
  ['',0,'ascending colon',-133363,727150,/Crypt of|Surface epi/,[0,0.004],[0.2,0.42]],
  ['',0,'descending colon',135054,697999,/Crypt of|Surface epi/,[0,0.004],[0.2,0.42]],
  ['',1,'rectum',11600,858000,/Crypt of|Surface epi/,[0,0.004],[0.2,0.42]],
  ['',0,'appendix',-99100,840000,/Crypt of|Surface epi/,[0,0.004],[0.2,0.42]],
  ['',0,'duodenum',-43280,708700,/Crypt of|Villus epi|Paneth/,[0,0.004],[0.14,0.36]],
  ['',0,'jejunum',36800,724800,/Crypt of|Villus epi|Paneth/,[0,0.004],[0.2,0.45]],
  ['',0,'ileum',-101800,811200,/Crypt of|Villus epi|Paneth/,[0,0.004],[0.12,0.36]],
  ['fap',0,'crypts beside an adenoma',-133420,727110,/Crypt of|Surface epi/,[0,0.004],[0.2,0.42]],
  ['fap',0,'colonic adenoma',-132952,727450,/dysplastic (gland|surface)/,[0.01,0.12],[0.75,0.95]],
  ['fap',0,'pedunculated adenoma',126380,744700,/dysplastic|oblique/,[0.01,0.12],[0.75,0.95]],
  ['fap',0,'duodenal adenoma',-49660,704988,/dysplastic (tubule|frond)/,[0.01,0.12],[0.75,0.95]],
  ['fap',1,'well-formed malignant glands',-60502,677709,/well-formed/,[0.08,0.28],[0.7,0.95]],
  ['fap',1,'glands within the tumor',-56816,672466,/malignant glands/,[0.25,0.5],[0.7,0.95]],
  ['fap',1,'cribriform growth',-56500,675700,/cribriform growth/,[0.18,0.42],[0.7,0.95]],
  ['fap',1,'nests at the front',-51433,671561,/poorly diff/,[0.85,1],[0.9,1]],
  ['fap',1,'buds at the front',-51218,671491,/tumor bud/,[0.85,1],[0.9,1]],
  ['fap',1,'stroma at the front',-51433,671561,/desmopl/,[0,0],[0,0]]];
const dark=(r,b)=>r<122&&b-r<8,brown=([r,g,b])=>r-b>32&&r>g&&g>b;
function shares(X,Y,label,step){
  const points=[];
  E.setStain('');
  for(let y=Y-250;y<Y+250;y+=step)for(let x=X-250;x<X+250;x+=step){
    const q=E.identify(x,y,0.35);
    if(label.test(q.part))points.push([x,y,q.part,q.rgb[0]<122])
  }
  E.setStain('beta-catenin');
  const count=[0,0,0,0];
  for(const [x,y,part,nucleus] of points){
    const q=E.identify(x,y,0.35),k=nucleus?0:2;
    assert.equal(q.part,part,'the stain moves a border at '+x+','+y);
    count[k]++;
    if(brown(q.rgb)||nucleus&&dark(q.rgb[0],q.rgb[2]))count[k+1]++
  }
  return [count[0],count[1]/count[0],count[3]/count[2]]
}
for(const sex of [0,1]){
  E.setSex(sex);
  for(const [id,plane,site,X,Y,label,nuclei,rest] of FIELDS){
    E.setPlane(plane);E.setPathology(id);
    if(sex&&plane&&!id)continue;   // (the rectum lies elsewhere)
    const [n,a,b]=shares(X,Y,label,sex?7.3:3.7),what=(sex?'male, ':'female, ')+site;
    assert(n>(sex?8:40),what+': '+n+' points on nuclei');
    assert(a>=nuclei[0]&&a<=nuclei[1],what+': '+(100*a).toFixed(1)+'% of the nuclei stain');
    assert(b>=rest[0]&&b<=rest[1],what+': '+(100*b).toFixed(1)+'% of the cytoplasm stains')
  }
}
E.setSex(0);
// The same field is as dark, and as brown, from afar as from near.
const N=96,tile=new Uint8ClampedArray(N*N*4);
function light(X,Y,W,px){
  const c=[0,0,0],n=Math.ceil(W/(N*px));let k=0;
  for(let j=0;j<n;j++)for(let i=0;i<n;i++){
    E.renderTile(X-W/2+i*W/n,Y-W/2+j*W/n,W/n/N,N,tile);
    for(let q=0;q<tile.length;q+=4){for(let e=0;e<3;e++)c[e]+=tile[q+e];k++}
  }
  return c.map(v=>v/k)
}
for(const [id,plane,site,X,Y,W] of [['',0,'colon',-133700,727500,600],['fap',0,'adenoma',125100,744700,900],
  ['fap',1,'tumor',-58500,673500,1500],['fap',1,'cribriform growth',-56900,675700,900],['fap',1,'front',-51500,672600,1500]]){
  E.setPlane(plane);E.setPathology(id);E.setStain('beta-catenin');
  const near=light(X,Y,W,1);
  for(const px of [4,16,60]){
    const far=light(X,Y,W,px),off=Math.max(...near.map((v,e)=>Math.abs(v-far[e])));
    assert(off<13,site+' at '+px+' µm per pixel: '+far.map(Math.round)+', and '+near.map(Math.round)+' from near')
  }
}
// Every tile looks the same whichever is drawn first.
E.setPlane(1);E.setPathology('fap');E.setStain('beta-catenin');
const spots=[[-56816,672466],[-56500,675700],[-51433,671561],[-61250,677800]],draw=order=>{
  const out=[];
  for(const k of order){const [x,y]=spots[k>>2],px=[0.5,1,2,3][k&3];E.renderTile(x-N*px/2,y-N*px/2,px,N,tile);out[k]=Buffer.from(tile).toString('latin1')}
  return out
},order=[...Array(16).keys()],first=draw(order);
draw(order.slice().reverse()).forEach((t,k)=>assert(t===first[k],'tile '+k+' depends on what was drawn before it'));
// From far off no single cell of a villus is at hand, and the one that an earlier tile looked up makes no difference.
{
  const far=before=>{const e=engine(),n=64,t=new Uint8ClampedArray(n*n*4);e.setPlane(1);e.setPathology('fap');e.setStain('beta-catenin');
    if(before)e.renderTile(-62152,818694,8,n,t);e.renderTile(-32989,773201,16,n,t);return Buffer.from(t).toString('latin1')};
  assert(far(false)===far(true),'villi at 16 µm/px depend on what was drawn before them')
}
E.setStain('');E.setPathology('');E.setPlane(0);
console.log('β-catenin follows normal epithelium, adenoma and carcinoma in '+FIELDS.length+' fields, near and far.');
