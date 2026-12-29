// Use the same optics as the pre-existing clear cell RCC findings. Each
// comparison is a different diagnosis at the same left upper pole site.
function renalCase(c,overview,architecture,cells,extra){
  return {...c,type:'Tumors',system:'Urinary',compareGroup:'renal-tumors',stains:renalPanel,
    stops:[
      {id:'left-upper-pole',t:'Left upper pole',site:c.short,x:69,y:713,w:44100,pl:0,s:overview},
      {id:'renal-pseudocapsule',t:'Compressed renal cortex',x:71.35,y:700.67,w:1830,pl:0,
        s:'Follow the fibrous rim between the mass below and the compressed tubules above. Switch to Normal to see the original cortex. CK7 highlights distal profiles and AMACR highlights proximal tubules.'},
      {id:'renal-architecture',x:70,y:713,w:1020,pl:0,t:architecture[0],s:architecture[1]},
      {id:'renal-cells',x:70,y:713,w:188,pl:0,t:cells[0],s:cells[1]},
      ...extra
    ]}
}
function oncocyticPanel(chromophobe){
  return [
    {id:'renal-ck7',t:chromophobe?'Widespread CK7':'Scattered CK7-positive cells',x:69.888,y:713.11,w:408,pl:0,stain:'ck7',
      s:chromophobe?'Most tumor cells stain for CK7, often more strongly toward their edges. Compare the isolated positive cells in the oncocytoma at the same magnification.':
        'Find the occasional brown cell among many negative oncocytes. Compare chromophobe RCC. CK7 can be more extensive near a scar, so assess several areas.'},
    {id:'renal-cd117',t:'CD117 in oncocytic tumors',x:69.886,y:713.14,w:204,pl:0,stain:'cd117',
      s:chromophobe?'CD117 accentuates the cell borders. Both chromophobe RCC and oncocytoma can express KIT. Compare the nuclei on H&E and the distribution of CK7.':
        'CD117 highlights membranes and some cytoplasm throughout the nests. The intervening vessels stay pale. Switch to chromophobe RCC to see why CD117 alone cannot distinguish the two.'}
  ]
}
function renalAMACR(papillary){
  return {id:'renal-amacr',t:papillary?'Granular AMACR':'Variable AMACR',x:70,y:713,w:478,pl:0,stain:'amacr',
    s:papillary?'Granular brown staining follows the tumor cells along both sides of the papillae. The pale cores contain small vessels and groups of foamy macrophages. Compare CK7 and TFE3.':
      'AMACR varies from nest to nest in this example and can also stain papillary RCC. Compare the distribution of CK7 and the nuclear TFE3 stain.'}
}
register([
  renalCase({id:'chromophobe',name:'Chromophobe renal cell carcinoma',short:'Chromophobe RCC',compareLabel:'ChRCC',
    aliases:'chRCC chrRCC kidney chromophobe RCC oncocytic eosinophilic raisinoid nuclei perinuclear halo CK7 KIT CD117',
    summary:'Compare this classic chromophobe RCC with oncocytoma. Look for irregular nuclear contours and pale halos among the large polygonal cells. Both tumors can express CD117.',
    quiz:{ask:['renal-cells','renal-architecture'],wrong:['uc-bladder','aml-renal'],core:true,
      history:'A 58-year-old woman has a mass in the left kidney, found by chance on CT.'}},
    'The solid tumor replaces cortex and medulla. Compare its broad sheets with the smaller nests and central scar of the oncocytoma.',
    ['Sheets of polygonal cells','Delicate vascular partitions divide the sheets into broad groups. Pale and more eosinophilic cells mingle within the same group.'],
    ['Wrinkled nuclei and pale halos','Trace the distinct borders of the large cells. Some nuclei have folded, raisin-like contours. Compare the round nuclei and granular cytoplasm of the oncocytoma.'],
    [{id:'binucleate-cell',t:'Binucleation',x:70.332,y:713.146,w:141,pl:0,
      s:'Find two nuclei within a single cell. Look for clearing around them and compare their contours with those of the surrounding nuclei.'},...oncocyticPanel(true)]),
  renalCase({id:'oncocytoma',name:'Renal oncocytoma',short:'Oncocytoma',compareLabel:'Onco',
    aliases:'kidney benign oncocytic neoplasm mitochondria granular eosinophilic oncocytes stellate scar KIT CD117 CK7',
    summary:'This benign renal tumor forms nests of cells packed with mitochondria. Compare the nuclear shape, stroma and CK7 pattern with chromophobe RCC.',
    quiz:{ask:['stellate-scar','renal-cells'],wrong:['uc-bladder','aml-renal'],core:true,
      history:'A 66-year-old man has a well-defined mass in the left kidney, found by chance on CT.',
      click:[
        {at:'stellate-scar',find:'the central scar',w:30000,clue:'Look for a pale, star-shaped area in the tumor.',core:true}]}},
    'A circumscribed pink mass replaces part of the upper pole. Look for a pale central scar. Its presence alone cannot establish the diagnosis.',
    ['Nests and small tubules','Pale vascular stroma separates rounded groups of oncocytes. Some groups enclose a small lumen. Compare the broader sheets of chromophobe RCC.'],
    ['Granular eosinophilic cytoplasm','The oncocytes have round, fairly uniform nuclei and abundant finely granular pink cytoplasm. The granularity reflects the many mitochondria.'],
    [...oncocyticPanel(false),{id:'stellate-scar',t:'Stellate scar',x:67,y:711,w:10800,pl:0,
      s:'Follow the pale fibrous bands radiating from the center into the tumor. Some oncocytomas lack a scar, and other renal tumors can have one.'}]),
  renalCase({id:'prcc',name:'Papillary renal cell carcinoma',short:'Papillary RCC',compareLabel:'PRCC',
    aliases:'papillary RCC pRCC kidney renal cancer classic type 1 foamy macrophages histiocytes psammoma bodies CK7 AMACR P504S',
    summary:'Follow the branching papillae of a classic low-grade papillary RCC. Compare the size of the tumor cells and the stain panel with TFE3-rearranged RCC.',
    quiz:{ask:['renal-architecture','foamy-macrophages'],wrong:['uc-bladder','aml-renal'],core:true,
      history:'A 62-year-old man has a mass in the left kidney that hardly enhances on CT.',
      click:[
        {at:'foamy-macrophages',find:'foamy macrophages',w:700,clue:'Look for a cluster of pale, bubbly cells inside a papilla.',core:true},
        {at:'papillary-calcification',find:'a psammoma body',w:460,clue:'Look for a round, dark purple deposit with rings.',core:true}]}},
    'The upper pole contains a sharply demarcated mass. Zoom in to resolve the dark branching profiles inside the rim.',
    ['Fibrovascular cores','Follow the thin blood vessels through the pink cores. A layer of small tumor cells covers the cores. Round profiles represent papillae cut across.'],
    ['Low-grade papillary lining','Small, relatively uniform nuclei line the papillae. Compare the larger clear and eosinophilic cells and prominent nucleoli in the TFE3 case.'],
    [{id:'foamy-macrophages',t:'Foamy macrophages',x:69.944,y:713.004,w:253,pl:0,
      s:'Pale, vacuolated macrophages expand the papillary core beneath the epithelial lining. CK7 highlights the surface cells and spares the macrophages.'},
     {id:'papillary-calcification',t:'Psammoma body',x:70.39,y:712.951,w:264,pl:0,
      s:'Look for concentric layers of mineral in a round blue deposit. Similar calcifications can occur in TFE3-rearranged RCC.'},renalAMACR(true)]),
  renalCase({id:'tfe3rcc',name:'TFE3-rearranged renal cell carcinoma',short:'TFE3 RCC',compareLabel:'TFE3',
    aliases:'TFE3 translocation RCC Xp11.2 Xp11 MiT family kidney fusion renal cancer psammoma bodies',
    summary:'A less common renal carcinoma with papillary and nested growth. This example assumes molecular confirmation of a TFE3 rearrangement. Nuclear staining alone cannot establish that diagnosis.',
    quiz:{ask:['renal-architecture','renal-cells'],wrong:['uc-bladder','aml-renal'],
      history:'A 23-year-old woman has a mass in the left kidney, found during a scan for abdominal pain.'}},
    'This upper pole mass has both papillary and solid areas. Compare it with papillary RCC and clear cell RCC at this site.',
    ['Papillae and nests','Look for papillae covered by large cells and for more solid groups nearby. Thin vessels run within the papillary cores.'],
    ['Clear to eosinophilic cells','Look for abundant cytoplasm and open nuclei with conspicuous nucleoli. Compare the smaller cells of classic papillary RCC.'],
    [{id:'tfe3-nests',t:'Nested growth',x:69.734,y:712.841,w:520,pl:0,
      s:'Closely packed cells form solid nests. Compare the capillary network and the complete membrane staining for CAIX in conventional clear cell RCC.'},
     {id:'tfe3-calcification',t:'Laminated calcification',x:70.269,y:712.98,w:277,pl:0,
      s:'Find the round blue psammoma body among the tumor cells. This clue overlaps with papillary RCC.'},
     renalAMACR(false),
     {id:'nuclear-tfe3',t:'Nuclear TFE3',x:70,y:713,w:240,pl:0,stain:'tfe3',
      s:'Strong brown staining is concentrated in tumor nuclei. The vascular cores remain pale. TFE3 immunostaining can be misleading. A break-apart FISH assay or RNA fusion test can confirm the rearrangement.'}]),
  renalCase({id:'ccprct',name:'Clear cell papillary renal cell tumor',short:'Clear cell papillary tumor',compareLabel:'CCPRCT',
    aliases:'CCPRCT clear cell papillary RCC ccpRCC clear cell tubulopapillary kidney renal cell tumour CAIX CA9 cup shaped CK7 reverse polarity',
    summary:'This indolent tumor shows bland clear cells with nuclei aligned toward the lumen. Compare the open CAIX pattern and diffuse CK7 with conventional clear cell RCC.',
    quiz:{ask:['renal-cells','renal-caix'],wrong:['uc-bladder','aml-renal'],
      history:'A 61-year-old woman has a partly cystic mass in the left kidney, found by chance on CT.'}},
    'A well-defined pale nodule occupies the upper pole. The fine tubular and cystic spaces become easier to see as you zoom in.',
    ['Tubules, folds and cysts','Find elongated tubules and larger cystic spaces with short folds in the lining. Compare the fine capillary network between solid nests in clear cell RCC.'],
    ['Nuclei toward the lumen','Bland nuclei line up near the luminal surface. A clear band of cytoplasm separates them from the underlying stroma.'],
    [{id:'renal-caix',t:'Cup-shaped CAIX staining',x:70,y:713,w:248,pl:0,stain:'caix',
      s:'CAIX marks the basal and lateral membranes and spares the luminal edge. Compare the closed outlines of conventional clear cell RCC. Switch to CK7 to see widespread cytoplasmic positivity.'}])
]);
