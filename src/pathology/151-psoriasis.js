register([
  {id:'psoriasis',name:'Psoriasis with psoriatic arthritis',short:'Psoriasis',type:'Conditions',system:'Skin',detail:'Left knee skin · left index finger',
    aliases:'plaque psoriasis vulgaris parakeratosis acanthosis Munro microabscesses rete ridges PsA psoriatic arthritis enthesitis musculoskeletal synovitis joint erosion osteoclast woven bone distal interphalangeal joint',
    summary:'Some people with psoriasis develop inflammatory arthritis. Start at a scaly plaque on the outside of the left knee, then examine the joint nearest the tip of the left index finger.',
    stops:[
      {id:'plaque',t:"Plaque psoriasis",site:"Left knee skin",x:147.61,y:1255.98,w:3790,h:2650,pl:0,
        s:"Follow the skin down the outer side of the knee. A raised plaque begins where the epidermis thickens and a dense pink scale covers its surface. Switch to Normal to compare the same margin."},
      {id:'rete',t:"Elongated rete ridges",site:"Epidermis",x:147.26,y:1260.06,w:1500,h:1080,pl:0,
        s:"Broad tongues of epidermis extend left into the dermis. Their similar lengths and club-shaped ends give this pattern of epidermal thickening its name, psoriasiform hyperplasia."},
      {id:'papilla',t:"Dilated capillary",site:"Dermal papilla",x:147.27,y:1260.37,w:389,h:247,pl:0,
        s:"Follow the red cells around a capillary loop in a dermal papilla. Only a few layers of living keratinocytes cover its tip. Removing the scale can cause pinpoint bleeding here (Auspitz sign)."},
      {id:'scale',t:"Parakeratosis",site:"Stratum corneum",x:147.38,y:1260.51,w:351,h:225,pl:0,
        s:"Flattened purple nuclei persist in the pink scale. The usual dark granular layer beneath it is missing. Switch to Normal to see the thin surface layer without nuclei."},
      {id:'munro',t:"Munro microabscess",site:"Stratum corneum",x:147.329,y:1260.964,w:209,h:154,pl:0,
        s:"A small cluster of neutrophils lies within the scale. Compare their dark, segmented nuclei with the thin nuclei of the surrounding parakeratotic cells."},
      {id:'dip',t:"Psoriatic arthritis",site:"Left index finger",x:325.18,y:961.06,w:18200,h:13600,pl:0,
        s:"Find the curved cleft of the distal interphalangeal (DIP) joint. On the right, compare bone loss above the cleft with new bone below it. Only this joint is affected in this example."},
      {id:'synovitis',t:"Vascular synovitis",site:"DIP joint",x:328.567,y:960.562,w:842,h:555,pl:0,
        s:"Follow the joint space on the left. Beneath the lining, numerous winding vessels contain red cells. Lymphocytes cluster around some vessels. Synovitis can look similar in rheumatoid arthritis."},
      {id:'erosion',t:"Marginal erosion",site:"Middle phalanx",x:327.622,y:958.316,w:3620,h:2660,pl:0,
        s:"Inflamed tissue breaks through the rim of the middle phalanx and extends into fatty marrow. Switch to Normal to follow the missing arc of bone."},
      {id:'osteoclast',t:"Bone resorption",site:"Erosion margin",x:327.752,y:957.645,w:198,h:128,pl:0,
        s:"Look for a large pink cell with several nuclei in a shallow hollow on the underside of the bone. This osteoclast resorbs bone at the edge of the erosion."},
      {id:'enthesitis',t:"Enthesitis",site:"Distal phalanx",x:329.994,y:962.052,w:2860,h:2600,pl:0,
        s:"The collateral ligament attaches to the distal phalanx here. Inflammation at this attachment is called enthesitis. Switch to Normal to trace the pink fibers that new bone now separates."},
      {id:'new-bone',t:"New bone formation",site:"Ligament attachment",x:329.913,y:962.596,w:533,h:385,pl:0,
        s:"Small spaces in the branching pink bone contain osteocytes. The combination of new bone and nearby erosions is a useful clue to psoriatic arthritis."}
    ]}
]);
