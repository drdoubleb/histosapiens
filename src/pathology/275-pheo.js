register([
  {id:'pheochromocytoma',name:'Adrenal pheochromocytoma',short:'Pheochromocytoma',detail:'Adrenal medulla',type:'Tumors',system:'Endocrine',
    stains:['chga','s100'],
    aliases:'pheochromocytoma phaeochromocytoma pheo neuroendocrine tumor catecholamines zellballen chromaffin VHL von Hippel Lindau chromogranin A CgA S100 sustentacular cells',
    summary:'Pheochromocytomas arise from chromaffin cells of the adrenal medulla. This example shows the vascular capsule and patches of clear cells described in von Hippel–Lindau disease.',
    quiz:{answer:'Pheochromocytoma',ask:['zellballen','chromaffin-tumor-cells'],wrong:['acc','Adrenocortical adenoma','Neuroblastoma','Adrenal myelolipoma'],core:true,
      history:'A 39-year-old man has spells of headache, sweating and a racing heart.'},
    stops:[
      {id:'adrenal-pheochromocytoma',t:"Right adrenal nodule",site:"Pheochromocytoma",x:-62.001,y:683.8,w:33900,h:33900,pl:0,
        s:"The tumor expands the apex of the right adrenal. Switch to Normal to see the thin band of medulla between the two faces of the cortex. The right adrenal vein still leaves the gland on the right of the image."},
      {id:'compressed-adrenal-cortex',t:"Compressed adrenal cortex",x:-61,y:673.2,w:3640,pl:0,
        s:"Follow the pale cortex as it thins and curves over the tumor. A thick pink capsule containing small vessels separates the cortex from the tumor nests."},
      {id:'zellballen',t:"Zellballen",x:-61,y:680,w:1060,pl:0,
        s:"The tumor cells form rounded nests called zellballen. Fine bands of connective tissue carrying small blood vessels encircle the nests."},
      {id:'chromaffin-tumor-cells',t:"Chromaffin tumor cells",x:-61.006,y:680.004,w:220,pl:0,
        s:"The cytoplasm is granular and stains both pink and purple (amphophilic). Look for finely stippled chromatin in the round nuclei and flattened endothelial nuclei along the capillaries."},
      {id:'pheochromocytoma-clear-cells',t:"Clear cells in the adrenal",x:-61.288,y:679.507,w:353,pl:0,
        s:"Patches of clear cytoplasm can occur in VHL-associated pheochromocytoma. Compare the pale nests here with the darker granular cells in the previous field."},
      {id:'pheo-chromogranin',stain:'chga',t:"Chromogranin A",x:-62.001,y:683.801,w:405,pl:0,
        s:"Brown granules fill the chromaffin cell cytoplasm. Nuclei and capillaries remain unstained. Switch to Normal to see chromogranin A in the adrenal medulla."},
      {id:'pheo-sustentacular',stain:'s100',t:"S100 in sustentacular cells",x:-61.993,y:683.783,w:237,pl:0,
        s:"Slender supporting cells extend brown processes partway around the nests. Their distribution varies. Switch to CgA to highlight the chromaffin cells inside the nests."}
    ]}
]);
