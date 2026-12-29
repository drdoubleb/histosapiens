register([
  {id:'lung',name:'Lung adenocarcinoma',short:'Lung cancer',type:'Tumors',system:'Respiratory',
    aliases:'primary lung cancer invasive pulmonary adenocarcinoma NSCLC non-small cell acinar papillary lepidic',
    summary:'Follow a peripheral right upper lobe adenocarcinoma from growth along preserved air spaces to invasive glands and papillae.',
    quiz:{ask:['acinar-growth','lepidic-growth','papillary-growth'],wrong:['Squamous cell carcinoma','Small cell carcinoma','Mesothelioma','Organizing pneumonia'],core:true,
      history:'A 62-year-old woman who has never smoked has a nodule in the right upper lobe of the lung.',
      click:[
        {at:'lepidic-growth',find:'lepidic growth',clue:'Look for tumor cells that line intact alveolar walls.'}]},
    stops:[
      {id:'right-upper-lobe-nodule',t:"Right upper lobe nodule",site:"Lung primary",x:-114,y:351.5,w:19800,pl:0,
        s:"A dense center fades into the surrounding lung. Follow the air spaces at the edge of the nodule."},
      {id:'lepidic-growth',t:"Lepidic growth",x:-114.1,y:347.004,w:1420,pl:0,
        s:"Trace a thin septum from the top of the field into the thicker purple lining below. Tumor cells spread along existing alveolar walls and leave the air spaces open."},
      {id:'alveolar-septum',t:"Tumor on an alveolar septum",x:-114.102,y:347,w:320,pl:0,
        s:"Plump cells with enlarged nuclei wrap around the free end of an alveolar wall. The thin pink septum runs between the two rows of cells."},
      {id:'invasion-into-lung',t:"Invasion into lung",x:-111.25,y:349.59,w:1560,pl:0,
        s:"The open alveolar network gives way to irregular glands in dense pink stroma. This fibrous reaction to invasion is called desmoplasia."},
      {id:'acinar-growth',t:"Acinar growth",x:-111.95,y:350.402,w:750,pl:0,
        s:"Each invasive gland surrounds a small lumen. Compare the shapes of the glands and the uneven spacing between them."},
      {id:'acinar-atypia',t:"Atypia in an acinus",x:-112.961,y:350.932,w:125,pl:0,
        s:"The tumor nuclei vary in size and overlap in places. Look for dark nucleoli and compare the small round lymphocytes in the adjacent stroma."},
      {id:'papillary-growth',t:"Papillary growth",x:-115.57,y:351.06,w:754,pl:0,
        s:"In another part of the nodule, tumor cells cover branching projections into open spaces. Follow the pink tissue down the middle of each projection."},
      {id:'fibrovascular-core',t:"Fibrovascular core",x:-115.574,y:351.061,w:193,pl:0,
        s:"Red cells mark a capillary in the connective tissue core of a papilla. Compare this broad branching core with the delicate septum at the lepidic edge."}
    ]}
]);
