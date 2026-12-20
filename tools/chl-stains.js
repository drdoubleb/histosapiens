// Compare the same cells in the left supraclavicular node through a full panel.
// All positions are in µm in the coronal section.
const {engine}=require('./lib.js'),assert=require('node:assert/strict');
const E=engine(),c=E.pathologies.find(c=>c.id==='chl');
E.setPathology(c.id);
const score=(mode,pt,px=0.25)=>{
  E.setStain(mode);
  const [r,,b]=E.identify(...pt,px).rgb;
  return r-b
};
const marks=['cd20','cd3','cd10','bcl2','ki67','cd30','cd15','pax5'];
for(const mode of marks)assert(c.stains.includes(mode),mode);
for(const sex of [0,1]){
  E.setSex(sex);
  const smallB=[64873,286928],control=score('pax5',smallB);
  assert(control>42);
  // Glimpse the nucleus, cell margin and Golgi region of each guided profile.
  for(const [type,nucleus,rim,golgi,cd15] of [
    ['Reed–Sternberg cell',[64892.5,286901.5],[64916.25,286896.25],[64901.75,286905.25],true],
    ['mononuclear Hodgkin cell',[64768.25,286812.75],[64774.25,286833.25],[64773,286826.75],false],
    ['lacunar cell',[64768,286896.5],[64759.25,286911.5],[64762.25,286898.5],true]
  ]){
    for(const point of [nucleus,rim,golgi])assert(E.identify(...point,0.25).part.endsWith(type),type);
    assert(score('cd30',rim)>48&&score('cd30',golgi)>48&&score('cd30',nucleus)<-20,type+' membrane and Golgi');
    assert.equal(score('cd15',golgi)>32,cd15,type+' CD15');
    const weak=score('pax5',nucleus);
    assert(weak>6&&weak<control-8&&score('pax5',rim)<6,type+' dim nuclear PAX5');
    assert(score('ki67',nucleus)>48&&score('ki67',golgi)<6,type+' nuclear Ki-67');
    for(const mode of ['cd3','cd20','cd10','bcl2'])assert(score(mode,rim)<6&&score(mode,golgi)<6,type+' '+mode)
  }
  assert(score('cd30',[64758,286913.25])<6,'clear lacuna outside the contracted cell');
  const eos=[64873,286938],t=[64875,286909],b=[64873,286913];
  assert.equal(E.identify(...eos,0.25).part,'Eosinophil');
  assert(score('cd15',eos)>40&&score('cd30',eos)<14,'granulocyte control');
  assert(score('cd3',t)>50&&score('cd20',t)<10&&score('bcl2',t)>40);
  assert(score('cd20',b)>50&&score('cd3',b)<10&&score('bcl2',b)>40);
  // Repeat shifted crops across the fades from cell to nodule to overview.
  const big=new Uint8ClampedArray(24*24*4),small=new Uint8ClampedArray(12*12*4);
  for(const mode of marks)for(const p of [0.25,1,4,8,16,32,64]){
    E.setStain(mode);E.renderTile(64900-12*p,286899-12*p,p,24,big);
    E.setStain();E.setPathology('');E.identify(64900,286899,1);
    E.setPathology(c.id);E.setStain(mode);E.renderTile(64900-6*p,286899-6*p,p,12,small);
    for(let j=0;j<12;j++)assert.deepEqual(small.subarray(j*48,j*48+48),big.subarray(j*96+600,j*96+648),mode+' at '+p)
  }
}
console.log('Classic Hodgkin lymphoma passed. Three large cell variants, internal controls and shifted crops in eight stains.')
