// The normal abdominal wall, and a desmoid tumor in it and in the mesentery.
// Checks what each tumor replaces, pushes aside and spares, its cells and its
// nuclear β-catenin. All of it lies in the sagittal section. Distances in µm.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine();
E.setPlane(1);
const at=(x,y,px=0.5)=>E.identify(x,y,px),name=q=>q.organ+' / '+q.part;
const brown=({rgb:[r,,b]})=>r>b+18,blue=({rgb:[r,,b]})=>b>r+25,dark=q=>q.rgb[0]<150;
const D='Desmoid fibromatosis · ',tumor=q=>q.part.startsWith(D);
// The organs along a line from the skin to the bowel, thin ones included.
function layers(y,x0=-108000,x1=-70000,step=8){
  const found=[];
  for(let x=x0;x<=x1;x+=step){const {organ}=at(x,y,1);if(organ!=='Glass'&&organ!==found.at(-1))found.push(organ)}
  return found
}
const order=(y,list,what)=>{
  const found=layers(y),seen=list.map(o=>found.indexOf(o));
  seen.forEach((k,i)=>assert(k>=0&&(!i||k>seen[i-1]),what+' at '+y/1000+' mm: '+found.join(', ')))
};
// ----- the wall in Normal -----
for(const sex of [0,1]){
  E.setSex(sex);E.setPathology('');
  // Behind the muscle lies the posterior layer of the sheath as far down as the arcuate line, and only fascia below it.
  for(const y of [540000,597500,690000,752000,778000])order(y,['Skin','Subcutis','Rectus sheath','Rectus abdominis','Transversalis fascia'],'layers');
  const parts=(y,organ)=>{const s=new Set();for(let x=-94000;x<-78000;x+=15){const q=at(x,y,1);if(q.organ===organ)s.add(q.part)}return s};
  for(const y of [520000,597500,690000,778000])assert.deepEqual([...parts(y,'Rectus sheath')].sort(),['Anterior layer','Posterior layer'],'sheath at '+y);
  for(const y of [786000,810000,850000])assert.deepEqual([...parts(y,'Rectus sheath')],['Anterior layer'],'below the arcuate line at '+y);
  // Two bands of dense tissue cross the muscle, which ends on the pubis in a tendon.
  for(const y of [612000,728000])assert(parts(y,'Rectus abdominis').has('Tendinous intersection'),'intersection at '+y);
  for(const y of [570000,680000,760000,820000])assert(!parts(y,'Rectus abdominis').has('Tendinous intersection'),'no intersection at '+y);
  assert(parts(866000,'Rectus abdominis').has('Tendon'));
  assert.equal(name(at(-84720,797480)),'Inferior epigastric artery / Blood');
  assert.equal(name(at(-84720,798820)),'Inferior epigastric vein / Blood')
}
// ----- what the tumors leave alone -----
const views=[['desmoid',[[-86,700],[-86,728],[-86,730.5],[-86,798],[-86,830],[-60,764],[-64,774],[-100.3,725],[-99.3,802]]],
  ['desmoid-mesentery',[[-64,774],[-40.5,778],[-16,768],[-86,764],[-50.5,699.5],[-44,846],[-75,805],[-20,803]]]];
for(const [id,points] of views){
  const N=32,tile=(c,x,y,px)=>{E.setPathology(c);const t=new Uint8ClampedArray(N*N*4);E.renderTile(x*1000-N*px/2,y*1000-N*px/2,px,N,t);return t};
  E.setSex(0);
  for(const [x,y] of points)for(const px of [0.5,4])assert.deepEqual(tile(id,x,y,px),tile('',x,y,px),id+' changes '+x+', '+y);
  // Both are tumors of a woman. The male section stays as it was.
  E.setSex(1);
  for(const st of E.pathologies.find(c=>c.id===id).stops)for(const px of [1,30])
    assert.deepEqual(tile(id,st.x,st.y,px),tile('',st.x,st.y,px),id+' / '+st.id+' in the male')
}
E.setSex(0);
// ----- the abdominal wall -----
E.setPathology('desmoid');
for(const y of [745000,755000,764000,775000,785000])
  order(y,['Skin','Subcutis','Rectus sheath','Rectus abdominis','Transversalis fascia'],'layers over the mass');
{
  // The sheath, the skin and the peritoneum bow round the mass, which is about 5 cm long.
  const edge=(c,y,organ,last)=>{E.setPathology(c);let hit=NaN;for(let x=-110000;x<=-70000;x+=20)if(at(x,y,1).organ===organ){hit=x;if(!last)break}return hit};
  const skin=['','desmoid'].map(c=>edge(c,764000,'Skin')),front=['','desmoid'].map(c=>edge(c,764000,'Rectus sheath')),back=['','desmoid'].map(c=>edge(c,764000,'Transversalis fascia',true));
  assert(skin[0]-skin[1]>2000&&skin[0]-skin[1]<3500,'skin moves '+(skin[0]-skin[1]));
  assert(front[0]-front[1]>4000&&back[1]-back[0]>3500,'sheath moves '+(front[0]-front[1])+' and '+(back[1]-back[0]));
  E.setPathology('desmoid');
  let top=1e9,low=0;for(let y=730000;y<800000;y+=250)for(let x=-93000;x<-79000;x+=500)if(tumor(at(x,y,4))){top=Math.min(top,y);low=Math.max(low,y)}
  assert(low-top>44000&&low-top<58000,'length '+(low-top));
  // Toward the middle fewer and thinner fibers are left.
  const share=y=>{let n=0,m=0;for(let k=0;k<4;k++)for(let x=-91000;x<=-81500;x+=25){const q=at(x,y+k*90,2);if(q.organ!=='Rectus abdominis')continue;n++;if(/muscle/i.test(q.part))m++}return m/n};
  const s=[734000,742000,748000,764000,781000,787000].map(share);
  assert(s[0]>0.9&&s[1]<s[0]&&s[2]<s[1]&&s[3]<0.02&&s[4]>0.02&&s[5]>s[4],'share of muscle '+s.map(v=>v.toFixed(2)))
}
// ----- the mesentery -----
E.setPathology('desmoid-mesentery');
// Two loops and a node have moved, and nothing is left where they were.
for(const [x,y,dx,dy,part] of [[-60,801,-11,18.5,/Lumen/],[-36,805,7.4,16.5,/Lumen/],[-50,790,24.5,5,/./]]){
  E.setPathology('');const was=at(x*1000,y*1000,1);assert.match(was.part,part);
  E.setPathology('desmoid-mesentery');
  assert.equal(at((x+dx)*1000,(y+dy)*1000,1).organ,was.organ);assert(tumor(at(x*1000,y*1000,1))||x===-60,'tumor at '+x+', '+y)
}
// The vessels that led to them keep a whole wall within the tumor.
for(const [x,y,r,organ] of [[-35.62,792.6,900,'Ileal vein'],[-56.6,789.1,900,'Ileal vein']]){
  let c=0,X=0,Y=0;for(let v=-r;v<=r;v+=30)for(let u=-r;u<=r;u+=30)if(at(x*1000+u,y*1000+v,1).organ===organ){c++;X+=u;Y+=v}
  assert(c>150,organ+' near '+x);X=x*1000+X/c;Y=y*1000+Y/c;
  for(let k=0;k<24;k++)assert(tumor(at(X+560*Math.cos(k*Math.PI/12),Y+560*Math.sin(k*Math.PI/12),1)),organ+' is surrounded')
}
{
  // It grows into the muscle coat at the mesenteric border and no deeper. Go in from the outer surface.
  const cx=-28600,cy=821500,seen={};let deepest=0;
  for(let a=-3.1;a<=0;a+=0.01){
    let outer=0;for(let r=13000;r>7000;r-=20){const q=at(cx+r*Math.cos(a),cy+r*Math.sin(a),2);if(q.organ!=='Small intestine')continue;outer=outer||r;
      const p=tumor(q)?q.part.slice(D.length):q.part;seen[p]=(seen[p]||0)+1;
      if(tumor(q)&&!/smooth muscle/.test(p))deepest=Math.max(deepest,outer-r);
      if(/Submucosa|Mucosa|Crypt|Villus/.test(q.part))break}
  }
  assert(seen['trapped smooth muscle']>60&&seen.collagen>200&&seen['Muscularis propria']>3000,JSON.stringify(seen));
  assert(deepest>450&&deepest<800,'depth in the wall '+deepest);
  // Fat cells remain behind the front, and tumor stops short of the other loops.
  let fat=0;for(let y=815000;y<825000;y+=60)for(let x=-58000;x<-42000;x+=60)if(at(x,y,2).part===D+'trapped fat cell')fat++;
  assert(fat>250,'trapped fat '+fat);
  for(const [x,y,rx,ry,t] of [[-64,774,9.5,9,0.2],[-40.5,778,9.75,7.35,-0.22],[-71,819.5,9.5,8.5,0.2]])for(let k=0;k<180;k++){
    const a=k*Math.PI/90,u=(rx+1.62)*Math.cos(a),v=(ry+1.62)*Math.sin(a),q=at((x+u*Math.cos(t)-v*Math.sin(t))*1000,(y+u*Math.sin(t)+v*Math.cos(t))*1000,2);
    assert(!tumor(q),'tumor on the surface of a loop at '+x+', '+y)
  }
}
// ----- cells and β-catenin -----
// Outline each nucleus of a field from its label and its stain, and measure it.
function nuclei(X,Y,W,H,step){
  const n=Math.round(W/step),m=Math.round(H/step),Q=[],on=new Uint8Array(n*m);
  for(let j=0;j<m;j++)for(let i=0;i<n;i++){const q=at(X-W/2+i*step,Y-H/2+j*step,step);Q.push(q);on[j*n+i]=q.part===D+'spindle cell'&&dark(q)?1:0}
  const list=[];
  for(let k=0;k<n*m;k++)if(on[k]){
    const run=[k];on[k]=0;let whole=true,x=0,y=0,a=0,b=0,c=0;
    for(const p of run){const i=p%n,j=Math.floor(p/n);if(!i||!j||i===n-1||j===m-1){whole=false;continue}for(const q of [p+1,p-1,p+n,p-n])if(on[q]){on[q]=0;run.push(q)}}
    if(!whole||run.length*step*step<8)continue;
    for(const p of run){x+=p%n/run.length;y+=Math.floor(p/n)/run.length}
    for(const p of run){const u=p%n-x,v=Math.floor(p/n)-y;a+=u*u/run.length;b+=v*v/run.length;c+=u*v/run.length}
    const t=Math.atan2(2*c,a-b)/2,e=Math.sqrt((a-b)**2/4+c*c),l=4*Math.sqrt((a+b)/2+e)*step,w=4*Math.sqrt(Math.max(0,(a+b)/2-e))*step;
    list.push({l,w,t,x:X-W/2+x*step,y:Y-H/2+y*step,points:run.map(p=>[X-W/2+p%n*step,Y-H/2+Math.floor(p/n)*step])})
  }
  return {list,area:W*H/1e6}
}
const median=a=>[...a].sort((u,v)=>u-v)[a.length>>1];
for(const id of ['desmoid','desmoid-mesentery']){
  E.setPathology(id);E.setStain('');
  const st=E.pathologies.find(c=>c.id===id).stops.find(s=>s.id==='spindle-cells'),{list,area}=nuclei(st.x*1000,st.y*1000,340,280,0.5);
  const length=median(list.map(n=>n.l)),width=median(list.map(n=>n.w)),density=list.length/area;
  assert(density>500&&density<1800,id+' cells per mm²: '+density.toFixed(0));
  assert(length>13&&length<24&&width>1.8&&width<4.5,id+' nuclei '+length.toFixed(1)+' by '+width.toFixed(1));
  assert(Math.max(...list.map(n=>n.w))<7&&Math.max(...list.map(n=>n.l))<36,id+' uniform nuclei');
  // The nuclei of a fascicle lie within a few degrees of one direction.
  const C=list.reduce((s,n)=>s+Math.cos(2*n.t),0),S=list.reduce((s,n)=>s+Math.sin(2*n.t),0),mean=Math.atan2(S,C)/2;
  assert(median(list.map(n=>Math.abs(Math.atan2(Math.sin(2*(n.t-mean)),Math.cos(2*(n.t-mean)))/2)))<0.21,id+' nuclei are parallel');
  // Most of them stain, each as a whole, and the rest stay blue.
  E.setStain('beta-catenin');
  let yes=0,mixed=0;
  for(const n of list){const c=n.points.map(([x,y])=>at(x,y,0.5)),p=c.filter(brown).length/c.length;if(p>0.5)yes++;if(p>0.15&&p<0.6)mixed++}
  const share=yes/list.length;
  assert(share>0.65&&share<0.92,id+' share of brown nuclei '+share.toFixed(2));
  assert(mixed<=0.06*list.length,id+' half stained nuclei '+mixed);
}
// Fascicles sweep into one another. Where they meet, neighboring nuclei still run the same way, and none lies across another.
for(const [id,X,Y] of [['desmoid',-85250,753500],['desmoid',-84700,753900],['desmoid',-87300,768000],['desmoid-mesentery',-52600,798600],['desmoid-mesentery',-44800,802600],['desmoid-mesentery',-57500,806500]]){
  E.setPathology(id);E.setStain('');
  const list=nuclei(X,Y,760,560,1).list.filter(n=>n.l>9),near=[];
  for(let i=0;i<list.length;i++)for(let j=0;j<i;j++){const a=list[i],b=list[j];if(Math.hypot(a.x-b.x,a.y-b.y)<30)near.push(Math.abs(Math.sin(a.t-b.t)))}
  const across=near.filter(s=>s>0.6).length/near.length,wide=list.filter(n=>n.w>6.5).length/list.length;
  if(process.env.SHOW)console.log(id,X,Y,'nuclei',list.length,'pairs',near.length,'across',(100*across).toFixed(1)+'%','wide',(100*wide).toFixed(2)+'%');
  assert(near.length>150,id+' nuclei at '+X+', '+Y+': '+list.length);
  assert(across<0.02,id+' neighbors that cross at '+X+', '+Y+': '+(100*across).toFixed(1)+'%');
}
// Vessels, muscle and lymphocytes are the internal control.
function control(id,what,x0,y0,x1,y1,step){
  E.setPathology(id);const spots=[];
  E.setStain('');for(let y=y0;y<y1;y+=step)for(let x=x0;x<x1;x+=step){const q=at(x,y);if(what.test(q.part)&&q.rgb[0]<125)spots.push([x,y])}
  assert(spots.length>40,id+' shows '+what);
  E.setStain('beta-catenin');const off=spots.filter(([x,y])=>brown(at(x,y))).length,on=spots.filter(([x,y])=>blue(at(x,y))).length;
  assert.equal(off,0,id+' '+what+' stains');assert(on>0.8*spots.length,id+' '+what+' lacks its counterstain')
}
control('desmoid',/endothelial cell/,-85600,751700,-85000,752200,1.5);
control('desmoid',/trapped muscle fiber/,-86500,782500,-86000,783100,1.5);
control('desmoid-mesentery',/endothelial cell/,-48300,814750,-47600,815300,1.5);
control('desmoid-mesentery',/smooth muscle|Muscularis/,-36600,814300,-36100,814700,1.5);
control('desmoid-mesentery',/lymphocyte/,-38400,815000,-37600,815800,2);
// ----- magnification -----
// The mean color of the same points holds from single nuclei to the whole mass.
for(const [id,x0,y0,x1,y1] of [['desmoid',-88000,757000,-83000,771000],['desmoid-mesentery',-56000,794000,-40000,806000],['desmoid-mesentery',-56000,816000,-44000,823000],['desmoid',-88000,738000,-84000,748000]])
  for(const stain of ['','beta-catenin']){
    E.setPathology(id);E.setStain(stain);let seed=7,fine;const next=()=>(seed=seed*48271%2147483647)/2147483647,P=[];
    for(let k=0;k<2600;k++)P.push([x0+(x1-x0)*next(),y0+(y1-y0)*next()]);
    for(const px of [1,3,8,20,28,60,200]){
      const m=[0,0,0];for(const [x,y] of P)at(x,y,px).rgb.forEach((v,i)=>m[i]+=v/P.length);
      if(!fine)fine=m;else m.forEach((v,i)=>assert(Math.abs(v-fine[i])<4,id+' '+stain+' tone at '+px+' µm/px: '+m.map(v=>v.toFixed(1))+' beside '+fine.map(v=>v.toFixed(1))))
    }
  }
// ----- tiles -----
// A field comes out the same whatever was drawn before it, and in tiles of any size.
{
  const F=[['desmoid',-86215,782800],['desmoid',-86500,745000],['desmoid-mesentery',-47950,815025],['desmoid-mesentery',-49400,822200],['desmoid-mesentery',-36338,814458]],n=48,t=new Uint8ClampedArray(n*n*4),h=new Uint8ClampedArray(n*n);
  const draw=(e,[id,x,y],px)=>{e.setPathology(id);e.renderTile(x-n*px/2,y-n*px/2,px,n,t);return t.slice()};
  const A=engine(),B=engine();for(const e of [A,B])e.setPlane(1);
  const jobs=F.flatMap(f=>[0.5,2,12].map(px=>[f,px])),first=jobs.map(([f,px])=>draw(A,f,px));
  for(let k=jobs.length-1;k>=0;k--){
    const [f,px]=jobs[k];assert.deepEqual(draw(B,f,px),first[k],f+' at '+px+' depends on what was drawn before');
    B.renderTile(f[1],f[2],px,n/2,h);
    for(let j=0;j<n/2;j++)for(let i=0;i<2*n;i++)assert.equal(h[j*2*n+i],first[k][((j+n/2)*n+n/2)*4+i],f+' at '+px+' depends on the size of the tile')
  }
}
console.log('Desmoid tumors: normal abdominal wall, trapped fibers, displaced loops, invaded muscle coat, β-catenin with its controls, tone and tiles passed.');
