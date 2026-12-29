register([
  {id:'pbl',name:'Plasmablastic lymphoma',short:'PBL',detail:'Hard palate · EBV-positive',type:'Tumors',system:'Blood & marrow',
    aliases:'PBL plasmablastic lymphoma lymphoma of the oral cavity palate mouth plasma cell plasmablast EBV Epstein-Barr EBER in situ hybridization CD138 CD20 Ki-67',
    summary:'This aggressive B-cell lymphoma often arises outside lymph nodes. A mass in the hard palate shows plasma cell differentiation and Epstein–Barr virus (EBV) in tumor nuclei. EBV-negative cases also occur.',
    quiz:{ask:['pbl-cd138','pbl-plasmablast'],wrong:['Diffuse large B-cell lymphoma','Burkitt lymphoma','tonguescc','Kaposi sarcoma']},
    stains:['cd138','cd20','ki67','eber'],
    stops:[
      {id:'palatal-mass',t:"Mass in the hard palate",site:"Plasmablastic lymphoma",x:-71,y:158,w:23800,h:15400,pl:1,
        s:"Find the blue-purple mass in the roof of the mouth. It narrows the space above the tongue. Switch to Normal to see the displaced oral lining and the intact bone above."},
      {id:'palatal-lining',t:"Thinned oral lining",x:-71,y:160.702,w:1630,pl:1,
        s:"A thin, continuous sheet of squamous epithelium covers the bulge. The tumor extends between pink collagen bundles above it. On Normal, this field lies in the oral cavity."},
      {id:'palatal-fat',t:"Infiltration of fat",x:-71.993,y:155.593,w:1600,pl:1,
        s:"Follow the deep edge into the fatty layer of the palate. Sheets of large cells separate and compress individual adipocytes. Compare the intact lobule on Normal."},
      {id:'pbl-turnover',t:"Tingible body macrophages",x:-70.938,y:157.989,w:566,pl:1,
        s:"Pale macrophages containing fragments of dead cells punctuate the diffuse infiltrate. They give parts of this rapidly growing tumor a starry sky appearance."},
      {id:'pbl-plasmablast',t:"Plasmablast",x:-70.984,y:158.004,w:123,pl:1,
        s:"Compare the size of a plasmablast with a small lymphocyte. Look for a large, often eccentric nucleus with a striking nucleolus, basophilic cytoplasm and occasional binucleate forms."},
      {id:'pbl-mitosis',t:"Mitosis and apoptosis",x:-70.9539,y:158.0451,w:131,pl:1,
        s:"The chromosomes of a dividing cell form a dark bar with short, blunt projections and no nuclear membrane. Look nearby for apoptotic cells, whose dense nuclear fragments are small, round and smooth."},
      {id:'pbl-cd138',stain:'cd138',t:"Plasma cell differentiation",x:-71.022,y:158.005,w:183,pl:1,
        s:"CD138 outlines the large cells and stains some of their cytoplasm. Switch to CD20 and see which cells retain that B-cell marker."},
      {id:'pbl-cd20',stain:'cd20',t:"Scattered small B cells",x:-70.983,y:157.97,w:172,pl:1,
        s:"Small B lymphocytes stain brown and serve as an internal control. The large plasmablasts lack CD20 in this example."},
      {id:'pbl-ki67',stain:'ki67',t:"High proliferation index",x:-71.006,y:157.998,w:302,pl:1,
        s:"Ki-67 highlights most of the large tumor nuclei. The smaller resting lymphocytes remain blue."},
      {id:'pbl-eber',stain:'eber',t:"EBV in tumor nuclei",x:-70.984,y:158.004,w:164,pl:1,
        s:"In situ hybridization detects EBV-encoded RNA (EBER) in many tumor nuclei. This supports the diagnosis. Distinguishing plasmablastic lymphoma from plasmablastic myeloma also requires clinical and laboratory findings."}
    ]}
]);
