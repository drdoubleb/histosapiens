register([
  {id:'cmtc',name:'Cribriform-morular thyroid carcinoma',short:'CMTC',detail:'Thyroid · Wnt pathway',type:'Tumors',system:'Endocrine',
    stains:['beta-catenin'],
    aliases:'CMTC cribriform morular thyroid carcinoma CMV-PTC cribriform morular variant of papillary thyroid carcinoma APC familial adenomatous polyposis beta catenin morules',
    summary:'Cribriform-morular thyroid carcinoma (CMTC) is rare and can be the first sign of familial adenomatous polyposis. Multiple tumors in both lobes raise suspicion for FAP. Sporadic cases also occur.',
    quiz:{site:'Thyroid',ask:['cribriform-bridges','squamoid-morule'],wrong:['ptc','mtc','ftc','Anaplastic thyroid carcinoma'],
      history:'A 27-year-old woman has several nodules in both lobes of the thyroid.',
      click:[
        {at:'squamoid-morule',find:'a squamoid morule',w:460,clue:'Look for a round whorl of paler, spindled cells.'}]},
    stops:[
      {id:'multifocal-cmtc',t:"Multifocal thyroid tumors",site:"Cribriform-morular thyroid carcinoma",x:0,y:271,w:70400,h:55400,pl:0,
        s:"The largest nodule lies in the right thyroid lobe. Look for smaller nodules in both lobes. This multifocal pattern can be a clue to familial adenomatous polyposis."},
      {id:'cmtc-capsule',t:"Compressed thyroid follicles",x:-22.1,y:260.86,w:1660,pl:0,
        s:"Follow the thin fibrous capsule. Outside it the compressed follicles retain pink colloid. Switch to Normal to see the same region before displacement."},
      {id:'cribriform-bridges',t:"Cribriform architecture",x:-22.1,y:270,w:845,pl:0,
        s:"Branching bridges of crowded tumor cells enclose irregular spaces. The spaces lack colloid, and many of the bridges contain no intervening stroma."},
      {id:'squamoid-morule',t:"Squamoid morule",x:-22.19,y:270.054,w:255,pl:0,
        s:"Paler spindle cells form a solid whorl between the darker columnar cells. Look for clear vacuoles in some nuclei. The morule lacks keratinization."},
      {id:'cmtc-beta-catenin',stain:'beta-catenin',t:"Nuclear β-catenin",x:-22.115,y:260.965,w:802,h:674,pl:0,
        s:"Tumor nuclei and cytoplasm stain brown. In normal follicles, staining outlines cell membranes. Nuclear staining reflects Wnt pathway activation and can also occur in sporadic tumors."}
    ]}
]);
