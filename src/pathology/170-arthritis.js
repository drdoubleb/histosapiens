register([
  {id:'oa',name:'Osteoarthritis',short:'Osteoarthritis',type:'Conditions',system:'Musculoskeletal',detail:'Knee · DJD',
    aliases:'OA DJD degenerative joint disease arthrosis gonarthrosis knee medial compartment cartilage fibrillation eburnation geode osteophyte bone spur',
    summary:'Advanced osteoarthritis (degenerative joint disease) affects the medial compartment of this left knee. Compare the loss of cartilage under load with the growth of new bone at the joint margin.',
    stops:[
      {id:'medial-compartment',t:"Medial joint space loss",site:"Left knee",x:81,y:1265.998,w:121000,h:68700,pl:0,
        s:"The femur and tibia nearly touch at the center of the field. The lateral compartment to the right still has two broad bands of cartilage. Switch to Normal to compare the joint spaces."},
      {id:'fissures',t:"Cartilage fissures",site:"Tibial plateau",x:75.365,y:1266.125,w:4590,h:2830,pl:0,
        s:"Follow the cartilage on the tibia as it thins toward the right. Deep clefts extend down from the joint surface. Some reach the underlying bone."},
      {id:'fibrillation',t:"Surface fibrillation",site:"Frayed cartilage",x:75.465,y:1266.035,w:697,h:450,pl:0,
        s:"Fine splits separate wisps of matrix between the deeper fissures. Compare the pale, frayed surface with the smooth contour in Normal."},
      {id:'clusters',t:"Chondrocyte clusters",site:"Chondrocyte cluster",x:74.475,y:1266.185,w:249,h:163,pl:0,
        s:"Several chondrocytes crowd together in a single patch of darker matrix. These clusters reflect an attempt to repair the damaged cartilage."},
      {id:'duplicated-tidemark',t:"Duplicated tidemark",site:"Tidemark",x:74.86,y:1267.15,w:625,h:390,pl:0,
        s:"Trace the two wavy blue lines just above the pink bone. The upper line marks the current limit of cartilage calcification. The lower one records an earlier position."},
      {id:'eburnation',t:"Eburnation",site:"Exposed bone",x:81.31,y:1265.94,w:1340,h:811,pl:0,
        s:"Both surfaces have lost their entire cartilage covering here. Repeated contact polishes the exposed bone. Only a thin white cleft separates the smooth pink surfaces."},
      {id:'sclerosis',t:"Subchondral sclerosis",site:"Thickened bone plate",x:81,y:1264.85,w:19700,h:13100,pl:0,
        s:"Dense plates of bone flank the joint. Switch to Normal to compare their thickness, then follow the thickened trabeculae into the marrow."},
      {id:'geode',t:"Subchondral cyst",site:"Tibial geode",x:82.1,y:1271.84,w:12100,h:8760,pl:0,
        s:"A pale cavity interrupts the trabeculae beneath the damaged tibial surface. A rim of dense bone outlines this cavity, also called a geode."},
      {id:'cyst-wall',t:"Fibrous cyst wall",site:"Geode wall",x:82.1,y:1273.8,w:1840,h:1190,pl:0,
        s:"A few cells and flecks of debris lie along the floor of the cavity. The wall consists of fibrous tissue without an epithelial lining."},
      {id:'osteophyte',t:"Marginal osteophyte",site:"Tibial osteophyte",x:66.31,y:1265.8,w:15600,h:11900,pl:0,
        s:"A spur projects upward at the medial edge of the tibial plateau. Follow the trabeculae and marrow spaces from the tibia into the spur."},
      {id:'cartilage-cap',t:"Cartilage cap",site:"Osteophyte cap",x:66.31,y:1265.04,w:2290,h:1600,pl:0,
        s:"Cartilage covers the tip of the osteophyte. A dark tidemark separates uncalcified cartilage from the narrow zone of calcified cartilage next to bone."}
    ]}
]);
