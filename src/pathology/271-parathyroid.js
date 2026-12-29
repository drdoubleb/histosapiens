register([
  {id:'parathyroid-hyperplasia',name:'Multigland parathyroid hyperplasia',short:'Parathyroid hyperplasia',detail:'Four glands',type:'Conditions',system:'Endocrine',
    stains:['chga'],
    aliases:'parathyroid hyperplasia primary hyperparathyroidism PTH multigland multiple endocrine neoplasia MEN1 MEN2A chief cells parathormone chromogranin A CgA',
    summary:'All four parathyroid glands enlarge to different degrees. Crowded chief cells replace much of the stromal fat. Multigland disease can accompany MEN1 or MEN2A.',
    quiz:{answer:'Parathyroid hyperplasia',site:'Parathyroid glands',ask:['parathyroids'],wrong:['Parathyroid adenoma','Parathyroid carcinoma','Follicular adenoma','mtc'],
      history:'A 47-year-old woman has kidney stones and a high calcium.'},
    stops:[
      {id:'parathyroids',t:'Four enlarged parathyroids',site:'Parathyroid hyperplasia',x:0,y:276,w:69800,h:62300,pl:0,
        s:'Find a superior parathyroid beside the airway and an inferior one at the lower pole of each thyroid lobe. Switch to Normal to compare their sizes.'},
      {id:'inferior-parathyroid',t:'Left inferior gland',x:20.8,y:296,w:13000,pl:0,
        s:'This gland is the largest. The chief cells form broad, irregular nodules separated by delicate connective tissue.'},
      {id:'superior-parathyroid',t:'Reduced stromal fat',x:-13,y:262.6,w:1770,pl:0,
        s:'Compare this smaller superior gland with Normal. The clear spaces left by adipocytes are much less frequent among the crowded chief cells.'},
      {id:'parathyroid-interface',t:'Compressed thyroid follicles',x:16.138,y:262.6,w:1570,pl:0,
        s:'At the edge of the left superior gland, two thin pink capsules meet. The adjacent thyroid follicles flatten against the gland and retain their pink colloid.'},
      {id:'parathyroid-chief-cells',t:'Chief cell cords',x:-13.1535,y:262.41325,w:156,pl:0,
        s:'Small polygonal cells with round nuclei form short cords and nests. Narrow capillaries carrying red cells run between them.'},
      {id:'parathyroid-chromogranin',stain:'chga',t:'Chromogranin A in chief cells',x:-13.1535,y:262.41325,w:156,pl:0,
        s:'Brown secretory granules fill the cytoplasm. Nuclei and capillaries remain pale or blue. Normal chief cells also express chromogranin A.'}
    ]}
]);
