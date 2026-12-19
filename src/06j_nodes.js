// Selected profiles in two distinct maps, cervical levels and IASLC stations.
// Narrow cuts miss the hilum. In fuller sections the short axis points
// from the hilum into the medulla. Reflect that axis with the neck grid.
function nodeHilum(x,y,short,angle,side=1){
  if(short<=1.6)return null;
  const dx=-sin(angle),dy=cos(angle);
  return [side*(x+short*dx),y+short*dy,-side*dx,-dy]}

function neckNodes(sagittal){
  function site(level,name,x,y,long,short,angle,rim){
    const sh=EL(x,y,long,short,angle,2);
    function register(side,shape){
      const pos=sagittal?'':side<0?'Right ':'Left ';
      const label=(level?'Level '+level+' · ':'')+pos+name+' node';
      const hil=nodeHilum(x,y,short,angle,side);
      const ptcSite=side<0&&(level==='VI'||level==='IV')?
        {x:-1000*x,y:1000*y,name:label+' · metastatic papillary thyroid carcinoma'}:null;
      NEW(add(label,shape,rim,cervicalNode,{level,hil,ptcSite}))}
    register(1,sh);
    if(!sagittal)register(-1,mirS(sh))}
  if(sagittal){
    site('IA','Submental',-65,215,3.5,1.93,-0.11,0.48);
    site('VI','Prelaryngeal (Delphian)',-43.5,247,2.6,1.48,-1.33,0.25);
    return}
  site('','periparotid',58.1,171,3.6,2.03,1.31,0.62);
  site('IB','submandibular',30.5,201.3,3.55,2.09,0.23,0.55);
  site('II','upper jugular',51.9,204,5.28,2.5,1.68,0.54);
  site('III','mid jugular',52.8,230,3.62,1.34,1.47,0.17);
  site('IV','lower jugular',53.85,269,3.7,1.22,1.65,0);
  site('VB','supraclavicular',65,287.7,4.24,2.31,0.22,0);
  site('VI','paratracheal',13.04,297.52,2.75,1.56,1.22,0.21)}

// A little of the surrounding fat comes into the cut where the neck
// would otherwise show uninterrupted skeletal muscle up to the capsule.
function cervicalNode(x,y,px,d,o){
  if(d>=0){gOrg='Perinodal fat';fatLob(x,y,px,d*1000);return}
  // Ipsilateral paratracheal and lower jugular deposits. Preserve
  // the capsule and enough lymphoid tissue to identify the host node.
  if(o.ptcSite&&pathOn('ptc')&&d<-0.06){
    const din=ptcNodeDepth(x,y,o,d);
    if(din>0){
      if(din<15&&px<6){
        // Lymphocytes at the edge fade into the sclerotic stroma.
        lymphNode(x,y,px,d,o);
        const h=oH,e=oE,k=sstep(0,15,din);
        oH=0;oE=0;ptc(x,y,px,din,o);oH=mix(h,oH,k);oE=mix(e,oE,k);return
      }
      ptc(x,y,px,din,o);return
    }
  }
  lymphNode(x,y,px,d,o)}
function ptcNodeDepth(x,y,o,d){
  const central=o.level==='VI',u=x-o.ptcSite.x,v=y-o.ptcSite.y;
  const r=central?hyp(u+0.35*v+230,(v+610)*0.72):hyp(u-0.08*v-360,(v+1280)*0.58);
  const depth=(central?1040:680)+250*(vnoise(x/410,y/410,301)-0.5)+95*(vnoise(x/150,y/150,313)-0.5)-r;
  return mn(depth,-d*1000-60)
}

function thoracicNodes(){
  function site(station,name,x,y,long,short,angle,tissue=lymphNode){
    const hil=nodeHilum(x,y,short,angle);
    return NEW(add('Station '+station+' · '+name+' node',EL(x,y,long,short,angle,2),0,tissue,{station,hil}))}
  // The cava and arch lie close to the airway in this section. Only
  // narrow profiles of the lower right and subcarinal groups are visible.
  // The arch itself occupies the space where 4L would project here.
  site('2R','Upper paratracheal',-15.8,307.4,3.27,2.11,0.48);
  site('2L','Upper paratracheal',15.4,319,4.4,2.65,1.39);
  site('4R','Lower paratracheal',-11.76,330,3.02,0.84,-1.56);
  site('6','Para-aortic',39.6,339.5,3.9,2.16,0.87);
  site('7','Subcarinal',-11.44,375,3.94,1.28,-1.5,thoracicNode);
  // Retain both original hilar profiles, including the plane of the cut
  // through each (no hilum). The interlobar profiles sit in the forks.
  function hilar(station,x,y,angle){
    return NEW(add('Station '+station+' · Hilar node',EL(x,y,2.6,3.2,angle,2),0,thoracicNode,{station}))}
  const right=[hilar('10R',-46.5,393,0.2),
    site('11Rs','Interlobar',-53,375.9,3.44,2.04,-0.22,thoracicNode),
    site('11Ri','Interlobar',-73,427.6,3.3,2.03,0.36,thoracicNode)];
  const left=[hilar('10L',55.5,392.5,-0.2),
    site('11L','Interlobar',75.85,395.62,2.86,1.45,0.49,thoracicNode)];
  return {right,left}}

// Carbon in the sinuses of nodes draining the lungs.
function thoracicNode(x,y,px,d,o){
  lymphNode(x,y,px,d,o);
  const md=gLab==='Medullary sinus'||gLab==='Medullary cord';
  if(md||gLab==='Paracortex'){
    const k=sstep(md?0.47:0.6,md?0.58:0.69,0.6*vnoise((x+30*sin(y/140))/90,(y+30*sin(x/155+1))/90,621)+0.4*vnoise((x+y)/127,(x-y)/127,623));
    if(k>0)oK+=k*2.4*sstep(0.42,0.62,vnoise(x/3.4,y/3.4,622))}}
