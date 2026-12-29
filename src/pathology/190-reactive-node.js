register([
  {id:'reactive',name:'Reactive follicular hyperplasia',short:'Reactive node',type:'Conditions',system:'Blood & marrow',
    compareGroup:'nodes',compareLabel:'Reactive',stains:nodePanel,
    aliases:'Reactive lymph node follicular hyperplasia reactive lymphadenopathy benign secondary follicles tingible body macrophage immunoblast CD20 CD3 CD10 BCL2 Ki-67 CD30 CD15 PAX5',
    summary:'Compare the same node during a reactive immune response and in follicular lymphoma. Follow the expanded follicles and check which lymphocytes take up each stain.',
    quiz:{ask:['follicle-comparison'],wrong:['chl','Kikuchi disease'],core:true,
      history:'A 19-year-old woman has a tender, enlarged lymph node above her left collarbone.'},
    stops:[
      {id:'supraclavicular-node',t:"Left supraclavicular node",site:"Reactive node",x:64.65,y:286.8004,w:23600,pl:0,
        s:"Enlarged follicles occupy the cortex. The medullary cords and pale sinuses still lead to the hilum below. Compare the architecture with Normal and with FL."},
      {id:'b-and-t-zones',stain:'cd20',t:"B and T cell compartments",x:68.837,y:288.466,w:2580,pl:0,
        s:"CD20 outlines B cells in the follicles. PAX5 marks their nuclei. CD3 highlights the T cells between follicles. Select Normal to see two small primary follicles near the capsule."},
      {id:'follicle-comparison',stain:'ki67',t:"Polarized germinal center",x:67.771,y:289.423,w:1000,pl:0,
        s:"Ki-67 highlights cycling cells concentrated in the dark zone above. CD10 marks the germinal center. With BCL2, the center is pale against the positive mantle and paracortex. Compare follicular lymphoma."},
      {id:'tingible-body-macrophage',t:"Tingible body macrophage",x:67.779,y:289.4108,w:95,pl:0,
        s:"On H&E, find dark fragments of engulfed nuclei within the pale macrophage. Compare CD3 and BCL2 to find scattered positive T cells among the germinal center B cells."},
      {id:'immunoblast',stain:'cd30',t:"Reactive immunoblast",x:68.31061,y:290.13908,w:119,pl:0,
        s:"This activated B cell has a prominent nucleolus. CD30 stains its rim and Golgi region. Look for strong nuclear PAX5 and retained CD20. CD30 alone cannot identify a Hodgkin cell."},
      {id:'granulocyte',stain:'cd15',t:"CD15 in a neutrophil",x:68.34786,y:290.13983,w:117,pl:0,
        s:"Find the segmented nucleus of this granulocyte. The cytoplasm stains with CD15. Compare the CD30-positive immunoblast to the left, which lacks CD15."}
    ]}
]);
