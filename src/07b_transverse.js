// ===== the third slide: transverse sections of the brainstem and spinal cord, dorsal side up, mounted in rows from rostral to caudal =====
function buildTransverse(){
  ORG=[];seedOff=0;
  const both=f=>{f(1);f(-1)},more=[];
  const sec=(name,cx,cy,half,fn)=>{const sh=SP(mirrorHalf(half).map(p=>[cx+p[0],cy+p[1]]),3,fn!==midbrainT);more.push({sh});return add(name,sh,0,fn,{cx,cy,open:true})};
  const mid=sec('Midbrain · level of the superior colliculus',20,22,[[0,-12.4],[4.5,-13.2],[9,-11.2],[12.2,-7],[14.3,-2],[17,3],[16.1,7.6],[12.9,10.6],[7.1,12.6],[4.1,11.3],[2.4,7.1],[0,6.1]],midbrainT);
  S.nigT=mid;
  const pons=sec('Pons · level of the facial colliculus',66,22,[[0,-8.45],[3.5,-9.65],[6.1,-8.7],[9.5,-8.4],[15,-9.2],[19.6,-5.5],[20.2,1],[17,8.2],[11,13],[4.5,14.6],[0,14.1]],ponsT);
  const med=sec('Medulla oblongata · level of the olive',21.5,51,[[0,-6.4],[3,-7],[6.6,-6.2],[9.6,-4.5],[10,0],[9,3.2],[6.3,6.1],[4.7,6.3],[3.6,7.7],[1.2,7.9],[0,6.8]],medullaT);
  // A paramedian loop of VII round VI and the folded inferior olive.
  // Store each contour once, in local coordinates, on the two sides.
  pons.seventh=mkShape(strokeP([[6.4,-4.6],[4.9,-5.3],[2.4,-5.45],[1.8,-6.8],[2.4,-8],[3.55,-8.42],
    [4.65,-7.9],[6.9,-5.82],[8.65,-3],[10.1,-2],[12.6,-1.6]],radS([0.18,0.23,0.35,0.26,0.24]),0.15),0.5,0.06);
  med.olive=mkShape(crSpline([[2.95,1.75],[3.85,1.05],[4.18,1.68],[4.72,1.15],[4.55,0.42],[5.18,0.1],[5.68,0.76],
    [6.23,0.11],[6.74,-0.19],[7.13,0.48],[6.77,1.22],[7.43,1.39],[8.04,0.89],[8.33,1.62],[7.62,2.35],
    [8,2.96],[7.44,3.45],[6.9,2.98],[6.4,3.34],[6.75,4.15],[6.15,4.8],[5.6,4.36],[5.78,3.65],
    [5.15,3.43],[4.94,4.13],[4.16,4.01],[4.25,3.42],[3.56,3.35],[3.04,2.81]],true,0.11),0.8,0.05);
  // Cervical cord with its roots: the dorsal root swells into its ganglion; the ventral root joins beyond it to form the spinal nerve.
  const cx=58.5,cy=51;
  function rt(n,s,P,R,course){
    const pts=P.map(([u,v])=>[cx+s*u,cy+v]),sh=mkShape(strokeP(pts,R,0.25),1,0.06);
    // Extend the fibre coordinate past the cut ends to keep the axons running through them.
    const end=(a,b)=>[2*a[0]-b[0],2*a[1]-b[1]];
    const cv=course||mkCurve(crSpline([end(pts[0],pts[1]),...pts,end(pts[pts.length-1],pts[pts.length-2])],false,0.14),1.5,0.08);
    more.push({sh});add(n,sh,0,rootT,{cv,open:true});return sh}
  let expanded;
  function cordAt(name,x,y,g){
    const sh=EL(x,y,g.rx,g.ry,0,3),grey=mkShape(crSpline(mirrorHalf(g.grey),true,0.12),0.5,0.06);
    if(g===CORD.C)expanded=addSpinalEpendymoma(x,y,sh,grey);
    more.push({sh});return add(name,sh,0,cordT,{cx:x,cy:y,g,grey,open:true})}
  cordAt('Spinal cord · cervical enlargement',cx,cy,CORD.C);
  both(s=>{
    // One fibre coordinate from the dorsal root through its ganglion
    // to the mixed nerve. The capsule opens over both connected ends.
    const dorsal=[[2.6,-3.75],[3.84,-4.63],[5.6,-5],[7.1,-5.27],[8.6,-5.4]],
      spinal=[[12.6,-5],[14.6,-4.5],[16.5,-3.72],[18,-3.2]],
      path=[[1.36,-2.87],...dorsal,[10.4,-5.88],...spinal,[19.5,-2.68]],
      cv=mkCurve(crSpline(path.map(([u,v])=>[cx+s*u,cy+v]),false,0.14),2.7,0.08);
    const g=EL(cx+s*10.8,cy-5.3,2.7,1.75,s*-0.12,2);more.push({sh:g});
    const dr=add('Dorsal root ganglion',g,0,ganglion,{drg:1,open:true,cv});
    dr.roots=[rt('Spinal nerve',s,spinal,[0.7,0.86,0.95,0.9],cv),
      rt('Dorsal root',s,dorsal,[0.28,0.42,0.54,0.6],cv)];
    rt('Ventral root',s,[[3.1,3.45],[5.3,3.46],[7.4,2.88],[10.5,0.4],[13.35,-2.84],[14.68,-4.17]],[0.3,0.48,0.54,0.52])});
  // Third row: the cord at three lower levels. The sacral cord is shown as it lies, in the dural sac among the roots of the cauda equina.
  cordAt('Spinal cord · thoracic',21.4,71.5,CORD.T);cordAt('Spinal cord · lumbar enlargement',41.3,71.5,CORD.L);
  const sac=EL(64.4,71.5,8.2,6.8,0,3,true);cordAt('Spinal cord · sacral',64.4,71.5,CORD.S);more.pop();more.push({sh:sac});   // the cord lies inside the sac, whose outline stands for both
  add('Dural sac · cauda equina',sac,0,caudaT,{cx:64.4,cy:71.5,g:CORD.S,open:true});
  // Beside the cord, a block of vastus lateralis cut across.
  const block=myOutline();more.push({sh:block});
  myO=add('Vastus lateralis \u00b7 cut across',block,0,myoSection,{open:true});myFurnish();
  return finishPlane({name:'Transverse',get sub(){return pathOn('ependymoma')?expanded:null},body:mid.sh,ORG,wall:(x,y,px)=>{if(x>76000&&y>62000){gOrg=myO.name;gLab='Epimysium'}else{gOrg='Meninges';gLab=sdf(sac,x/1000,y/1000)<0.5?'Dura mater':'Pia mater'}oE+=0.48;oH+=0.08},apps:[],more:more.slice(1)});
}
