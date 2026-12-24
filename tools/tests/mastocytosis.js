// A clone in both iliac wings and a cutaneous macule. Coordinates in µm.
const assert=require('node:assert/strict'),{engine}=require('../lib.js'),E=engine();
const at=(x,y)=>E.identify(x,y,0.25);
for(const sex of [0,1]){
  E.setSex(sex);E.setPlane(0);E.setPathology('');E.setStain('');
  const control=()=>[
    at(123750,858114),at(123684,858001),at(123693,857984),at(124000,858000),
    at(156933,693249),at(156947,693301),at(156300,693276),at(156761,691105)
  ];
  const normal=control(),fat=at(123684,857730),basal=at(157040,693315);
  assert.deepEqual(normal.map(z=>z.part),['Trabecular bone','Osteoblasts','Haematopoietic marrow',
    'Haematopoietic marrow','Capillary','Capillary','Reticular dermis','Papillary dermis']);
  assert.equal(at(123674,857938).part,'Marrow sinusoid');
  E.setPathology('sm');
  assert.deepEqual(control(),normal);
  assert(fat.rgb[1]-at(123684,857730).rgb[1]>40,'aggregate replaces an adipocyte');
  assert(at(123674,857938).part.endsWith('narrowed sinusoid'));
  assert(at(157040,693315).part.endsWith('basal hyperpigmentation'));
  assert(basal.rgb[2]-at(157040,693315).rgb[2]>50);
  // Count separated nuclear profiles in the paratrabecular aggregate,
  // a distinct interstitial focus and the contralateral iliac wing.
  for(const [x,y] of [[123684,857730],[122570,857676],[-124340,857900]]){
    const nuclei=[];
    for(let j=y-74;j<=y+74;j+=2)for(let i=x-74;i<=x+74;i+=2){
      const {part,rgb}=at(i,j);
      if(rgb[0]<110&&/(ovoid|spindled) mast cell$/.test(part)&&
        nuclei.every(([a,b])=>(i-a)**2+(j-b)**2>140))nuclei.push([i,j])
    }
    assert(nuclei.length>=15,'dense mast cell focus at '+x)
  }
  // Membranous CD25 in the aggregates. The single mast cell beyond
  // the sinusoid retains granular tryptase and lacks the brown rim.
  for(const [x,y,part,tryptase,cd25] of [
    [123683.5,857730.5,'spindled mast cell',true,true],
    [122570,857676,'ovoid mast cell',true,true],
    [123681.5,857734.5,'spindled mast cell',false,false], // nucleus
    [123771,857520,'scattered mast cell',true,false],
    [123669.5,857762.5,'eosinophil',false,false],
    [123678,857701,'lymphocyte',false,false],
    [156947,693283,'perivascular mast cell',true,null],
    [156881,693273,'interstitial mast cell',true,null]
  ]){
    const he=at(x,y);
    assert.equal(he.part,'Systemic mastocytosis · '+part);
    for(const [id,positive] of [['tryptase',tryptase],['cd25',cd25]]){
      if(positive===null)continue;
      E.setStain(id);
      const q=at(x,y);
      assert.equal(q.part,he.part);
      assert.equal(q.rgb[0]-q.rgb[2]>32,positive,id+' at '+x+', '+y)
    }
    E.setStain('');assert.deepEqual(at(x,y),he)
  }
  E.setPathology('');assert.deepEqual(at(123684,857730),fat);assert.deepEqual(at(157040,693315),basal)
}
console.log('Systemic mastocytosis marrow aggregates, skin, stains and spared controls passed.');
