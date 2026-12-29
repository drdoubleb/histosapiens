register([
  {id:'pannet',name:'Pancreatic neuroendocrine tumors',short:'PanNETs',detail:'Multifocal, well differentiated',type:'Tumors',system:'Endocrine',
    stains:['chga'],
    aliases:'pancreatic neuroendocrine tumor tumour PanNET pNET well differentiated MEN1 multiple endocrine neoplasia type 1 islet cell tumor microadenoma salt and pepper chromatin chromogranin A CgA',
    summary:'Three well-differentiated neuroendocrine tumors lie in the pancreatic body. Multiple tumors can occur in MEN1. Their appearance alone cannot establish hormone secretion or grade.',
    quiz:{answer:'Well-differentiated neuroendocrine tumor',ask:['organoid-nests','stippled-chromatin'],wrong:['pdac','Acinar cell carcinoma','Solid pseudopapillary neoplasm','serous-cystadenoma'],core:true,
      history:'A 50-year-old woman has three small masses in the pancreas, found by chance on CT.'},
    stops:[
      {id:'pancreatic-nodules',t:'Multiple pancreatic nodules',site:'Pancreatic neuroendocrine tumors',x:24.856,y:693.8569,w:31100,h:26600,pl:0,
        s:'Find the large nodule above the open pancreatic duct, a second below it to the right and a much smaller focus on the left. All three lie within the gland.'},
      {id:'compressed-acini',t:'Compressed acini',x:19.22,y:693.52,w:1540,pl:0,
        s:'A pink fibrous pseudocapsule separates the tumor from the acini. Switch to Normal to see how the growing nodule bows and flattens the adjacent lobules.'},
      {id:'organoid-nests',t:'Nests and trabeculae',x:24.856,y:693.8569,w:1170,pl:0,
        s:'Rounded nests of tumor cells give way to narrower cords called trabeculae. A network of delicate capillaries runs between them.'},
      {id:'stippled-chromatin',t:'Salt-and-pepper chromatin',x:24.8558,y:693.8655,w:148,pl:0,
        s:'The cells are similar in size. Fine dark granules alternate with paler areas inside round to oval nuclei. The cytoplasm is lightly granular.'},
      {id:'pannet-chromogranin',t:'Chromogranin A in tumor cells',x:24.856,y:693.8569,w:284,pl:0,stain:'chga',
        s:'The brown cytoplasmic granules support neuroendocrine differentiation. The nuclei remain blue and the capillaries do not stain.'},
      {id:'pancreatic-microadenoma',t:'Pancreatic microadenoma',x:15.6122,y:695.3333,w:4140,pl:0,
        s:'The smallest nodule is less than 5 mm across. These neuroendocrine microadenomas can occur alongside larger pancreatic tumors in MEN1.'},
      {id:'islet-control',t:'Normal islet control',x:15.9901,y:695.7535,w:1490,h:1220,pl:0,stain:'chga',
        s:'Compare the tumor at upper left with a smaller normal islet at lower right. Both show granular staining. The exocrine acini remain negative.'}
    ]}
]);
