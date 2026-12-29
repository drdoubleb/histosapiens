register([
  {id:'gout',name:'Gout',short:'Gout',type:'Conditions',system:'Musculoskeletal',detail:'Tophaceous gout · left knee',stains:['urate'],
    compareGroup:'crystal-arthritis',compareLabel:'Gout',
    aliases:'gouty arthritis uric acid hyperuricemia hyperuricaemia monosodium urate MSU tophi tophus negatively birefringent needles crystal arthritis polarized light',
    summary:'A tophus erodes the medial femoral condyle in the left knee. The first metatarsophalangeal joint is a classic site of gout. The knee is another common site.',
    quiz:{clue:'Fibrous septa separate irregular deposits of pale, granular material. Histiocytes and scattered giant cells line the edge of each one.',
      ask:['tophus','urate-crystals','clefts'],wrong:['ra','Septic arthritis','Tumoral calcinosis','oa'],core:true,
      history:'A 63-year-old man has had repeated attacks of pain and swelling in his left knee.',
      click:[
        {at:'giant-cell',find:'a multinucleated giant cell',clue:'Look for a large pink cell with many nuclei at the edge of the deposit.',core:true}]},
    stops:[
      {id:'tophi',compareId:'knee',t:"Tophaceous gout",site:"Left knee",x:69,y:1255.05,w:91000,h:52100,pl:0,
        s:"A lobulated mass pushes the synovial folds against the capsule. The weight-bearing cartilage below it is still intact. Compare the same knee in CPPD and Normal."},
      {id:'erosion',t:"Marginal erosion",x:72.48,y:1252.5,w:21200,h:14900,pl:0,
        s:"Trace the pink rim of bone around the tophus. The deposit extends through a break in the cortex into the marrow. Above the opening, a lip of bone overhangs the erosion."},
      {id:'tophus',t:"Urate deposits",x:69.83,y:1254.65,w:2650,h:1780,pl:0,
        s:"Fibrous septa separate irregular deposits of pale granular material. A band of histiocytes and scattered giant cells borders each deposit. Together these form a tophus."},
      {id:'giant-cell',t:"Foreign body giant cell",x:69.808,y:1254.77,w:220,h:148,pl:0,
        s:"Several oval nuclei share a single expanse of pink cytoplasm at the edge of the deposit. Compare the smaller histiocytes beside it."},
      {id:'clefts',compareId:'crystal-shape',t:"Needle-shaped clefts",x:66.15,y:1254.515,w:128,h:90,pl:0,
        s:"Routine formalin fixation often dissolves monosodium urate. The pale, feathery clefts mark the sites of the crystals. Switch to Polars for a simulated preparation that preserves them."},
      {id:'urate-crystals',compareId:'birefringence',t:"Negative birefringence",x:66.15,y:1254.515,w:128,h:90,pl:0,stain:'urate',
        s:"Urate needles parallel to the horizontal slow axis appear yellow. Perpendicular needles appear blue. Switch to CPPD to see the weaker, reversed colors of short rods and rhomboids."}
    ]}
]);
