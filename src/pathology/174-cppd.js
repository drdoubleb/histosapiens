register([
  {id:'cppd',name:'Pseudogout',short:'CPPD',type:'Conditions',system:'Musculoskeletal',detail:'Acute CPP crystal arthritis · left knee',compareGroup:'crystal-arthritis',compareLabel:'CPPD',stains:['urate'],
    aliases:'calcium pyrophosphate dihydrate deposition disease CPPD pseudogout chondrocalcinosis positively birefringent rhomboid crystals meniscus synovial fluid polarized light',
    summary:'Calcium pyrophosphate (CPP) crystals accumulate in cartilage. When crystals enter the joint fluid they can trigger a painful flare of acute arthritis, also called pseudogout.',
    quiz:{answer:'Pseudogout (CPPD)',ask:['cartilage','positive-birefringence','cpp-crystals'],wrong:['ra','Septic arthritis','oa','Osteonecrosis'],core:true,
      history:'A 76-year-old woman has sudden pain and swelling in her left knee.',
      click:[
        {at:'cartilage',find:'calcium pyrophosphate deposits',clue:'Look for dark purple, granular material in the cartilage.',core:true}]},
    stops:[
      {id:'knee',t:"Pseudogout",site:"Left knee",x:69,y:1255.05,w:91000,h:52100,pl:0,
        s:"Find the joint space between the rounded femur and the flatter tibia below. Two dark streaks lie just below the inner edge of the femur. Switch to Gout to see a tophus eroding the bone above them."},
      {id:'meniscus',t:"Meniscal deposits",x:72.3,y:1264.9,w:11400,h:7240,pl:0,
        s:"The pink wedge is the medial meniscus. Purple clumps of calcium pyrophosphate run through its fibrocartilage. Follow the wedge towards its tip on the right."},
      {id:'cartilage',t:"Chondrocalcinosis",x:81,y:1266.86,w:5850,h:3980,pl:0,
        s:"A broken band of mineral lies inside the tibial cartilage, parallel to its smooth surface. Compare with Normal. Cartilage calcification alone can be asymptomatic."},
      {id:'synovitis',t:"Acute synovitis",x:65.82,y:1252.99,w:990,h:670,pl:0,
        s:"A fold of synovium projects into the joint. Look for neutrophils with dark lobed nuclei both within the fold and in the fluid around it."},
      {id:'cpp-crystals',compareId:'crystal-shape',t:"CPP crystals",x:66.15,y:1254.515,w:128,h:90,pl:0,
        s:"Look for pale rhomboids and short rods in the joint fluid. Some neutrophils have engulfed crystals. They can be hard to see on H&E. Switch to Polars to examine the same field."},
      {id:'positive-birefringence',compareId:'birefringence',t:"Weak positive birefringence",x:66.15,y:1254.515,w:128,h:90,pl:0,stain:'urate',
        s:"With the slow axis horizontal, parallel CPP crystals appear blue and perpendicular ones yellow. Many are faint. Switch to Gout to see the colors reverse in the long urate needles."}
    ]}
]);
