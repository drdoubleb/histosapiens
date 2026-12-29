// Six matched fields follow the same neck, individual trabeculae and
// vertebral body. The dense-bone case also visits the distal femur.
const hip={id:'proximal-femur',site:"Left hip",x:114,y:926,w:106000,h:82500,pl:0},
  cortex={id:'superior-cortex',x:130.94,y:919,w:4520,h:3500,pl:0},
  bridge={id:'trabecular-bridge',x:113.93,y:926.6,w:2260,h:1710,pl:0},
  matrix={id:'lamellae',x:114.12,y:926.38,w:484,h:405,pl:0},
  spine={id:'lumbar-vertebra',site:"L3",x:21,y:683,w:62600,h:50300,pl:1},
  marrow={id:'vertebral-marrow',x:21,y:683,w:4520,h:3650,pl:1};
register([
  {id:'osteoporosis',name:'Osteoporosis',short:'Osteoporosis',type:'Conditions',system:'Musculoskeletal',detail:'Loss of bone mass',
    compareGroup:'bone-density',compareLabel:'Osteoporosis',
    aliases:'bone loss fragility fracture hip spine low bone mass thin trabeculae cortical thinning',
    summary:'Less bone remains inside the same outer contour. Compare the hip and lumbar spine with Normal and with osteopetrosis, another cause of fragile bones.',
    quiz:{ask:['trabecular-bridge','proximal-femur','vertebral-marrow'],wrong:['Paget disease of bone','Osteomyelitis','myeloma'],core:true,
      history:'A 78-year-old woman has lost 5 cm in height and breaks her wrist in a minor fall.'},
    stops:[
      {...hip,t:"Proximal femur",
        s:"Follow the neck from the femoral head into the shaft. The pale interior contains fewer pink struts than in Normal. This intact hip is susceptible to fracture."},
      {...cortex,t:"Thin superior cortex",
        s:"The narrow pink band separates the marrow from the hip joint. Switch to Normal and watch the inner margin of the cortex. The outer surface stays in place."},
      {...bridge,t:"Interrupted trabeculae",
        s:"Trace the gaps between the pink struts in the center. In Normal, a branch crosses the fatty marrow here. Loss of these connections weakens the neck."},
      {...matrix,t:"Residual lamellar bone",
        s:"The surviving trabecula still contains osteocytes in narrow lacunae. Compare its width with Normal. Osteoporosis reduces the amount of bone while the remaining matrix mineralizes normally."},
      {...spine,t:"Lumbar spine",
        s:"The third lumbar vertebral body has sparse trabeculae between its endplates. Its height is preserved here. Loss of support increases the risk of a compression fracture."},
      {...marrow,t:"Wide marrow spaces",
        s:"Compare the thin branches with Normal. Blood-forming marrow and clear fat cells occupy the enlarged spaces. A single section does not measure bone mineral density."}
    ]},
  {id:'osteopetrosis',name:'Osteopetrosis',short:'Osteopetrosis',type:'Conditions',system:'Musculoskeletal',detail:'Adult form · impaired resorption',
    compareGroup:'bone-density',compareLabel:'Osteopetrosis',
    aliases:'marble bone disease Albers-Schönberg CLCN7 osteosclerosis high bone mass impaired resorption',
    summary:'In this adult example, osteoclasts are present but resorb bone poorly. Bone accumulates, yet fractures can still occur.',
    quiz:{ask:['cartilage-core','trabecular-bridge'],wrong:['Paget disease of bone','Fibrous dysplasia','Osteoid osteoma'],core:true,
      history:'A 35-year-old man has had three broken bones after minor injuries. His x-rays show very dense bone.',
      click:[
        {at:'cartilage-core',find:'a core of calcified cartilage',clue:'Look for a purple strip that remains inside the bone.',core:true}]},
    stops:[
      {...hip,t:"Dense proximal femur",
        s:"Follow the dense pink bone from the femoral head down the neck. Switch to osteoporosis to see how differently the same bone can become fragile."},
      {...cortex,t:"Thick superior cortex",
        s:"Broad trabeculae merge with the inner surface of the cortex. Small vascular canals remain visible in the compact bone."},
      {...bridge,t:"Confluent trabeculae",
        s:"In Normal, slender branches separate several large spaces. Thick plates of bone now meet across the intervening marrow, leaving small pockets of fat."},
      {...matrix,t:"Expanded bone matrix",
        s:"Osteocytes occupy lacunae throughout the pink matrix. Switch to Normal to see how much of this field used to be marrow."},
      {id:'cartilage-core',t:"Retained calcified cartilage",site:"Distal femur",x:98.845,y:1207,w:1040,h:847,pl:0,
        s:"Follow the curved lavender core inside the thick trabecula. Remnants of calcified cartilage persist when osteoclasts fail to remove the early scaffold of bone."},
      {id:'osteoclast',t:"Multinucleated osteoclast",x:98.59,y:1230.514,w:213,h:180,pl:0,
        s:"Farther down the femur, several nuclei share a large cell against the bone surface. Some forms of osteopetrosis have abundant but ineffective osteoclasts. Other forms have very few."},
      {...spine,t:"Dense vertebral endplates",
        s:"Look for dense bands of bone just beneath the upper and lower endplates of L3. The central trabeculae are also thicker than in Normal."},
      {...marrow,t:"Narrow marrow spaces",
        s:"Bulky branches surround small islands of blood-forming marrow. Marrow failure is a particular concern in severe infantile forms of osteopetrosis."}
    ]}
]);
