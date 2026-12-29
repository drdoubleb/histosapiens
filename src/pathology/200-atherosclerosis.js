register([
  {id:'athero',name:'Atherosclerosis',short:'Atherosclerosis',type:'Conditions',system:'Cardiovascular',
    aliases:'atheroma plaque coronary artery disease stenosis aorta carotid lipid cholesterol foam cells calcification',
    summary:'Compare an early fatty streak with raised plaques in the coronary, carotid and abdominal aortic walls.',
    quiz:{ask:['right-coronary-stenosis','fibrous-cap','cholesterol-clefts'],wrong:['Giant cell arteritis','Fibromuscular dysplasia','Mönckeberg medial calcification','Polyarteritis nodosa'],core:true,
      history:'A 66-year-old man has chest pain when he climbs stairs.',
      click:[
        {at:'fibrous-cap',find:'the fibrous cap',w:3200,clue:'Look for the layer between the blood and the crumbly part of the plaque.',core:true},
        {at:'right-coronary-stenosis',find:'the necrotic core',parts:['Atheroma · necrotic core','Atheroma · cholesterol cleft'],clue:'Look for the pale, crumbly area deep in the plaque.',core:true},
        {at:'cholesterol-clefts',find:'a cholesterol cleft',clue:'Look for an empty, needle-shaped space.',core:true}]},
    stops:[
      {id:'circumflex-fatty-streak',t:"Circumflex · fatty streak",site:"Circumflex artery",x:67.951,y:441.4,w:6950,pl:0,
        s:"A low mound of lipid-laden cells expands the intima. Most of the arterial lumen remains open."},
      {id:'foam-cells',t:"Foam cells",x:68.042,y:441.4,w:183,pl:0,
        s:"Lipid removed in processing leaves many small pale vacuoles in the cytoplasm of each macrophage."},
      {id:'right-coronary-stenosis',t:"Right coronary stenosis",site:"Right coronary artery",x:-34.92,y:446.56,w:5290,pl:0,
        s:"An eccentric plaque occupies most of the original lumen. Trace the surviving channel of blood and the ring of smooth muscle outside the plaque."},
      {id:'fibrous-cap',t:"Fibrous cap",x:-34.703,y:446.56,w:778,pl:0,
        s:"The cap of pink collagen and spindle cells separates circulating blood from the necrotic core."},
      {id:'cholesterol-clefts',t:"Cholesterol clefts",x:-35.428,y:446.56,w:502,pl:0,
        s:"Narrow, angular spaces in granular debris mark dissolved cholesterol crystals. Notice how few intact cells remain here."},
      {id:'carotid-bulb',t:"Carotid bulb",site:"Carotid bifurcation",x:43.14,y:222.5,w:18100,pl:0,
        s:"Follow the long axis of the internal carotid artery. A raised plaque narrows its lumen along the outer wall just beyond the bifurcation."},
      {id:'abdominal-aortic-plaque',t:"Abdominal aortic plaque",site:"Infrarenal aorta",x:1.112,y:782.2,w:23500,pl:0,
        s:"Just above the iliac bifurcation, dark mineral deposits interrupt the pale core of a large plaque."},
      {id:'dystrophic-calcification',t:"Dystrophic calcification",x:0.756,y:782.2,w:1740,pl:0,
        s:"Confluent basophilic calcium deposits form an irregular plate within the damaged intima."}
    ]}
]);
