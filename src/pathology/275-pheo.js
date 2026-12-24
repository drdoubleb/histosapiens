register([
  {id:'pheochromocytoma',name:'Adrenal pheochromocytoma',short:'Pheochromocytoma',detail:'Adrenal medulla',type:'Individual lesions',system:'Endocrine',
    aliases:'pheochromocytoma phaeochromocytoma pheo neuroendocrine tumor catecholamines zellballen chromaffin VHL von Hippel Lindau',
    summary:'Pheochromocytomas arise from chromaffin cells of the adrenal medulla. This example shows the vascular capsule and patches of clear cells described in von Hippel–Lindau disease.',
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
        s:"Patches of clear cytoplasm can occur in VHL-associated pheochromocytoma. Compare the pale nests here with the darker granular cells in the previous field."}
    ]}
]);
