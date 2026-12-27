register([
  {id:'idc',name:'Invasive ductal carcinoma',short:'Breast carcinoma',type:'Tumors',system:'Breast',sex:0,
    aliases:'IDC NST invasive breast carcinoma of no special type mammary ductal cancer breast cancer DCIS axillary lymph node metastasis calcification',
    summary:'Compare invasive breast carcinoma of no special type with carcinoma confined to nearby ducts. Follow the invasive component to the right axilla.',
    stops:[
      {id:'spiculated-mass',t:"Spiculated breast mass",site:"Right breast primary",x:-97,y:409.65,w:40100,pl:1,
        s:"In this projection of the right breast, an irregular mass lies above the nipple. Follow the radiating projections of tumor and dense collagen into the surrounding fat."},
      {id:'breast-fat-invasion',t:"Invasion of breast fat",x:-104.25,y:409.92,w:1360,pl:1,
        s:"Small groups of malignant cells infiltrate between clear adipocytes. The dense pink collagen around these nests is a stromal reaction called desmoplasia."},
      {id:'tubules-and-nests',t:"Angular tubules and nests",x:-97.68,y:407.42,w:1120,pl:1,
        s:"Some invasive cells form irregular tubules with open lumina. Others grow in solid nests and cords among the collagen bundles."},
      {id:'atypia-and-mitosis',t:"Atypia and mitosis",x:-97.8301,y:408.3207,w:138,pl:1,
        s:"Compare the sizes and shapes of the nuclei. Several have conspicuous nucleoli. At the center is a mitosis in metaphase, a dark bar with a ragged edge and no nuclear membrane."},
      {id:'dcis',t:"Ductal carcinoma in situ",site:"Adjacent DCIS",x:-91.16,y:405.52,w:2490,pl:1,
        s:"The largest duct contains central necrosis and dark calcifications. Punched-out spaces give nearby ducts a cribriform pattern. Zoom in to see the flattened myoepithelial cells at their edges."},
      {id:'right-axillary-node',t:"Right axillary node",site:"Axillary metastasis",x:-151,y:398.4,w:17600,pl:0,
        s:"Metastatic carcinoma replaces part of the draining axillary node on the same side. A rim of lymphoid tissue remains beneath the capsule."},
      {id:'nodal-deposit',t:"Nodal deposit",x:-150.034,y:396.25,w:1390,pl:0,
        s:"Compare the small, dark lymphocytes above with the larger tumor cells below. The metastasis forms angular tubules and cohesive nests like those in the breast."}
    ]}
]);
