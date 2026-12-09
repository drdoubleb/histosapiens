// ===== the third slide: transverse sections of the brainstem and spinal cord, dorsal side up, mounted in rows from rostral to caudal =====
function buildTransverse(){
  ORG=[];seedOff=0;
  const both=f=>{f(1);f(-1)},more=[];
  const sec=(name,cx,cy,half,fn)=>{const sh=SP(mirrorHalf(half).map(p=>[cx+p[0],cy+p[1]]),3);more.push({sh});return add(name,sh,0,fn,{cx,cy,open:true})};
  const mid=sec('Midbrain · level of the superior colliculus',20,22,[[0,-12.4],[4.5,-13.2],[9,-11.2],[12.2,-7],[14.3,-2],[17,3],[16.6,8],[13,12],[7,12.6],[3,9.6],[0,9.1]],midbrainT);
  sec('Pons · level of the facial colliculus',66,22,[[0,-8.8],[4.5,-9.7],[9.5,-8.2],[15,-9.2],[19.6,-5.5],[20.2,1],[17,8.2],[11,13],[4.5,14.6],[0,14.1]],ponsT);
  sec('Medulla oblongata · level of the olive',21.5,51,[[0,-6.4],[3,-7],[6.6,-6.2],[9.2,-3.4],[10,0],[9.4,3],[7.6,6],[4.6,7.6],[1.2,7.9],[0,6.8]],medullaT);
  // Cervical cord with its roots: the dorsal root swells into its ganglion; the ventral root joins beyond it to form the spinal nerve.
  const cx=58.5,cy=51,rt=(n,pts,R,ang)=>{const sh=ST(pts,R,2);more.push({sh});add(n,sh,0,rootT,{ca:Math.cos(ang),sa:Math.sin(ang),open:true})};
  const cord=EL(cx,cy,6.5,4.6,0,3);more.push({sh:cord});add('Spinal cord · cervical enlargement',cord,0,cordT,{cx,cy,open:true});   // listed first, so the roots end at its surface
  both(s=>{const g=EL(cx+s*10.8,cy-5.3,2.7,1.75,s*-0.12,2);more.push({sh:g});add('Dorsal root ganglion',g,0,ganglion,{drg:1,open:true});
    rt('Spinal nerve',[[cx+s*13,cy-5],[cx+s*15.5,cy-4.2],[cx+s*18,cy-3.2]],[0.8,0.95,0.95],s*0.3);   // listed before the roots, so the ventral root ends inside it
    rt('Dorsal root',[[cx+s*2.5,cy-4],[cx+s*5.6,cy-5],[cx+s*8.6,cy-5.4]],0.5,s*-0.25);
    rt('Ventral root',[[cx+s*3.2,cy+3.6],[cx+s*7,cy+2.6],[cx+s*11.5,cy-1.2],[cx+s*14.7,cy-4.3]],0.5,s*-0.6)});
  return finishPlane({name:'Transverse',body:mid.sh,ORG,wall:(x,y,px)=>{gOrg='Meninges';gLab='Pia mater';oE+=0.45;oH+=0.2},apps:[],more:more.slice(1)});
}
