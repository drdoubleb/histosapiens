register([
  {id:'mastocytoma',name:'Solitary cutaneous mastocytoma',short:'Mastocytoma',detail:'Left flank',type:'Tumors',system:'Skin',
    compareGroup:'mastocytosis',compareLabel:'Mastocytoma',stains:['tryptase'],
    aliases:'cutaneous mastocytosis skin solitary mast cell tumor tumour plaque nodule tryptase mastocytoma of the skin',
    summary:'A solitary plaque contains dense sheets of mast cells in the dermis. This form of cutaneous mastocytosis usually presents in infancy. Compare the flat macule in Systemic, a separate example with marrow involvement.',
    quiz:{answer:'Cutaneous mastocytoma',tells:'mast',ask:['pigmented-macule','dermal-mast-cells','dermal-tryptase'],wrong:['Langerhans cell histiocytosis','Intradermal nevus','Juvenile xanthogranuloma','Cutaneous T-cell lymphoma'],alone:true,
      history:'An 8-month-old girl has a single raised, tan plaque on her left flank.'},
    stops:[
      {id:'flank-skin',t:"Raised plaque",site:"Solitary cutaneous mastocytoma",x:157,y:692,w:13600,h:15000,pl:0,
        s:"On the left flank, trace the raised skin surface. The purple infiltrate expands the dermis and spares the fat beneath it. Compare the profile with Normal and Systemic."},
      {id:'follicle-displacement',t:"Displaced follicles",x:157.79,y:693.355,w:2870,pl:0,
        s:"Follow the two hair follicles from their openings to their bulbs. Switch to Normal to see how the expanding dermis has carried both follicles outward with the epidermis."},
      {id:'plaque-epidermis',t:"Basal pigmentation",x:158.259,y:691.339,w:464,pl:0,
        s:"Brown melanin accentuates the rete ridges. Between the ridges, small capillaries lie in a narrow band of pink collagen above the main infiltrate."},
      {id:'pigmented-macule',t:"Dense dermal sheets",x:157.04,y:693.315,w:1270,h:1520,pl:0,
        s:"Bundles of collagen and small vessels pass through sheets of mast cells. Switch to Systemic to see how close this field is to the surface in the flat macule."},
      {id:'dermal-mast-cells',t:"Mast cells",x:156.947,y:693.283,w:233,pl:0,
        s:"Most cells have round to oval nuclei and abundant pale cytoplasm with fine basophilic granules. Look for occasional elongated forms."},
      {id:'plaque-eosinophils',t:"Admixed eosinophils",x:156.996,y:693.337,w:117,pl:0,
        s:"Compare the coarse red granules of the bilobed eosinophils with the finer purple granules of the mast cells. Only the mast cells stain with tryptase."},
      {id:'dermal-tryptase',stain:'tryptase',t:"Tryptase in the plaque",x:156.881,y:693.273,w:412,pl:0,
        s:"Tryptase highlights closely packed mast cells. Compare the smaller groups and scattered cells in Systemic. Skin histology alone cannot determine whether other organs are involved."},
      {id:'plaque-margin',t:"Deep margin",x:156.293,y:692.25,w:1100,pl:0,
        s:"Follow the infiltrate to the left into the deeper dermis. The sheets break up into small groups of mast cells between thick collagen bundles."}
    ]}
]);
