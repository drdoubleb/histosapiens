register([
  {id:'gout',name:'Gout',short:'Gout',type:'Conditions',system:'Musculoskeletal',detail:'Tophaceous gout · left knee',stains:['urate'],
    aliases:'gouty arthritis uric acid hyperuricemia hyperuricaemia monosodium urate MSU tophi tophus negatively birefringent needles crystal arthritis polarized light',
    summary:'A tophus erodes the medial femoral condyle in the left knee. The first metatarsophalangeal joint is a classic site of gout. The knee is another common site.',
    stops:[
      {id:'tophi',t:"Tophaceous gout",site:"Left knee",x:69,y:1255.05,w:91000,h:52100,pl:0,
        s:"Look for a pale lobulated mass at the inner margin of the knee. The weight-bearing cartilage below it is still intact. Switch to Normal to find the synovial recess beside the femur."},
      {id:'erosion',t:"Marginal erosion",x:72.48,y:1252.5,w:21200,h:14900,pl:0,
        s:"Trace the pink rim of bone around the tophus. The deposit extends through a break in the cortex into the marrow. Above the opening, a lip of bone overhangs the erosion."},
      {id:'tophus',t:"Urate deposits",x:69.83,y:1254.65,w:2650,h:1780,pl:0,
        s:"Fibrous septa separate irregular deposits of pale granular material. A band of histiocytes and scattered giant cells borders each deposit. Together these form a tophus."},
      {id:'giant-cell',t:"Foreign body giant cell",x:69.808,y:1254.77,w:220,h:148,pl:0,
        s:"Several oval nuclei share a single expanse of pink cytoplasm at the edge of the deposit. Compare the smaller histiocytes beside it."},
      {id:'clefts',t:"Needle-shaped clefts",x:69.765,y:1254.735,w:128,h:90,pl:0,
        s:"Routine formalin fixation often dissolves monosodium urate. The pale, feathery clefts mark the sites of the crystals. Switch to Polars for a simulated preparation that preserves them."},
      {id:'urate-crystals',t:"Negative birefringence",x:69.765,y:1254.735,w:128,h:90,pl:0,stain:'urate',
        s:"With the compensator’s slow axis horizontal, parallel needles appear yellow and perpendicular needles appear blue. This negative birefringence is characteristic of monosodium urate."}
    ]}
]);
