// Check the side branches and the colour of the lumina on the slide.
// Distances in um. The named lobular cells resolve at high power only.
const assert=require('node:assert/strict'),{engine,BUILD}=require('./lib');
const E=engine(BUILD),{ev}=require('./debug.js');
function trace(px,x,y,u,v,expected){
  const parts=[];
  for(let i=0;i<=200;i++){
    const X=x+(u-x)*i/200,Y=y+(v-y)*i/200,q=E.identify(X,Y,px);
    if(q.part!==parts.at(-1))parts.push(q.part);
    if(q.part.includes('duct')||q.part==='Follicular canal')
      assert(q.rgb[1]>185,'occluded '+q.part+' at '+X+', '+Y+' px '+px)}
  assert.deepEqual(parts,expected)
}
const levels=[0.5,1,1.99,2.01,4,4.99,5.01,7,11.99,12.01,16,24];
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);
  for(const px of levels){
    const at=(x,y)=>E.identify(x,y,px).part;
    assert.equal(at(-5670,740),px<=2?'Sebocyte':'Sebaceous gland');
    assert.equal(at(-5690,800),px<=2?'Germinative cell':'Sebaceous gland');
    trace(px,-5704,582,-5593,481,['Sebaceous duct',px<12?'Follicular canal':'Hair follicle']);
  }
  // Neither side of the duct should flash when the individual follicles disappear.
  for(const x of [-5654,-5639,-5624]){
    const a=E.identify(x,514,55.99),b=E.identify(x,514,56);
    assert.equal(a.part,'Sebaceous duct');
    assert.equal(b.part,'Dermis');
    assert(a.rgb.every((v,i)=>Math.abs(v-b.rgb[i])<2),'duct fade at '+x)
  }
  // Compare whole fields within the same lobules. The outer row must
  // be more basophilic, and the disintegrating centre must lose nuclei.
  const group={};
  for(let x=-5785;x<-5570;x+=2)for(let y=565;y<900;y+=2){
    const p=E.identify(x,y,0.5),g=group[p.part]||(group[p.part]=[]);
    g.push(p.rgb[0])
  }
  const mean=k=>group[k].reduce((a,b)=>a+b)/group[k].length;
  assert(mean('Germinative cell')+30<mean('Sebocyte'));
  assert(mean('Sebocyte')+4<mean('Sebum'));
  E.setPlane(1);
  for(const px of levels){
    const at=(x,y)=>E.identify(x,y,px).part;
    assert.equal(at(-86355.5,112393.9),'Gland of Zeis');
    assert.equal(at(-82560,108969),'Meibomian gland');
    if(px<12)trace(px,-108841,134635,-108812,134759,['Follicular canal','Sebaceous duct']);
    if(!sex){
      trace(px,-122494,422591,-122540,422711,
        ['Sebaceous gland','Sebaceous duct','Areolar gland · duct','Sebaceous duct','Sebaceous gland']);
      trace(px,-122905,422484.645,-122517,422648,
        ['','Areolar gland · opening','Areolar gland · duct'])
    }
  }
}
// The rows of dark cells around the lobes of a cluster and along the seams between them (sebWhole), for each pattern at three sizes, without its duct and with it.
// Only the places at the corners stay empty, which count for less in a large gland, and no two nuclei overlap.
for(let n=0;n<6;n++)for(const [G,least] of [[0.6,0.7],[1.2,0.8],[2.4,0.88]])for(const duct of [0,1]){
  const rows=ev(`(()=>{const q=SBL[${n}],G=${G},N=q.length/6,out=[];lbQ=q;lbB=SBS[${n}]||sebSeams(${n});lbG=G;lbC=1;lbS=0;lbO=40;
    lbH=0;if(${duct}){lbX=54+q[0]*G;lbY=14+q[1]*G+20;lbH=hyp(lbX,lbY);lbA=34;lbR=20;lbW=mn(12,5+7*G);lbT=mn(13,6+7*G)}
    for(let m=0;m<N;m++){
      const i=m*6,ru=q[i+2]*G,rv=q[i+3]*G,round=Math.round(PI*(ru+rv-8)/6.9);
      for(let k=0;k<round;k++){ // the outline of the lobe
        const a=TAU*((k+0.5)/round-0.5)-(rv-ru)/(ru+rv)*0.5*sin(2*TAU*((k+0.5)/round-0.5)),x=(ru-4)*cos(a),y=(rv-4)*sin(a),u=q[i]+(x*q[i+4]-y*q[i+5])/G,v=q[i+1]+(x*q[i+5]+y*q[i+4])/G;
        if(sebSpot(u,v)===i*8&&abs(lbD-4)<1)out.push([sebWhole(i*8,k+0.5,4,round,ru,rv,0),u*G,v*G])}
      for(let j=0;j<N;j++){if(j===m)continue; // and its seam with each of the others
        const o=(m*N+j)*4,X=lbB[o+2],Y=lbB[o+3],g=(q[j*6]-q[i])*-Y+(q[j*6+1]-q[i+1])*X<0?-1:1,key=i*8+j*6+1;
        for(let k=-40;k<40;k++){const u=lbB[o]+((k+0.5)*6.9*X+g*4*Y)/G,v=lbB[o+1]+((k+0.5)*6.9*Y-g*4*X)/G;
          if(sebSpot(u,v)===key&&abs(lbD-4)<1)out.push([sebWhole(key,k+0.5,4,round,ru,rv,g),u*G,v*G])}}}
    lbQ=null;return out})()`),full=rows.filter(r=>r[0]),what='pattern '+n+', size '+G+(duct?', with its duct':'');
  assert(full.length>least*rows.length,what+': '+full.length+' of '+rows.length+' nuclei stand');
  full.forEach(([,x,y],i)=>full.slice(i+1).forEach(([,u,v])=>assert(Math.hypot(x-u,y-v)>4.3,what+': two nuclei overlap at '+x.toFixed(0)+', '+y.toFixed(0))))
}
console.log('sebaceous: scalp maturation, rims of the lobes, follicular and areolar outlets, lid glands passed across zoom levels');
