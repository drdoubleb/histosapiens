register([
  {id:'nlphl',name:'Nodular lymphocyte-predominant Hodgkin lymphoma',short:'NLPHL',detail:'Nodular pattern',type:'Tumors',system:'Blood & marrow',
    compareGroup:'hodgkin',compareLabel:'NLPHL',stains:hodgkinPanel,
    aliases:'NLP Hodgkin NLPHL NLPBL NLPBCL nodular lymphocyte predominant B cell lymphoma lymphocyte predominance LP popcorn cells PD-1 rosettes supraclavicular cervical',
    summary:'Find sparse lymphocyte-predominant (LP) cells within B-cell nodules. The International Consensus Classification calls this nodular lymphocyte-predominant B-cell lymphoma. Compare the same node with classic Hodgkin lymphoma.',
    quiz:{ask:['reed-sternberg-cell','t-cell-rosette'],wrong:['fl','reactive','Diffuse large B-cell lymphoma','sll'],
      history:'A 37-year-old man has had one enlarged, painless lymph node above his left collarbone for two years.',
      click:[
        {at:'reed-sternberg-cell',find:'an LP (popcorn) cell',clue:'Look for a large, pale nucleus folded into lobes.'}]},
    stops:[
      {id:'supraclavicular-node',t:"Left supraclavicular node",site:"Nodal lymphoma",x:64.65,y:286.8004,w:23600,pl:0,
        s:"The enlarged node above the clavicle has lost its usual cortical and medullary pattern. Look for vague nodules. Compare the broad bands of collagen in nodular sclerosis cHL."},
      {id:'nlphl-capsule',t:"Compressed perinodal fat",x:68.1,y:282.258,w:1520,pl:0,
        s:"Trace the thin pink capsule. Fat cells flatten against its outer surface. Switch to Normal to see the original fat lobules at this site."},
      {id:'b-cell-nodules',stain:'cd20',t:"B-cell nodules",x:64.4,y:286.6,w:4150,pl:0,
        s:"CD20 brings out the outlines of large irregular nodules of small B cells. CD3 highlights the intervening T-cell zones. Compare the subtler boundaries on H&E."},
      {id:'follicle-comparison',t:"Nodule edge",x:67.771,y:289.423,w:1000,pl:0,
        s:"Switch between CD20 and CD3 to trace the transition from a B-cell nodule into a T-cell-rich area. The small B cells in the nodule surround rare large tumor cells."},
      {id:'mixed-infiltrate',t:"Lymphocyte-rich background",x:64.8,y:286.86,w:365,pl:0,
        s:"Look for larger pale cells among the small lymphocytes. Some are histiocytes. Find cells with folded, lobulated nuclei and compare the mix of cells in cHL."},
      {id:'reed-sternberg-cell',t:"LP versus Reed–Sternberg cell",x:64.9006,y:286.899,w:109,pl:0,
        s:"The LP cell has a single lobulated “popcorn” nucleus with small nucleoli. Switch to cHL to compare a binucleate Reed–Sternberg cell with prominent pink nucleoli at this spot."},
      {id:'lp-cell-markers',stain:'pax5',t:"Strong B-cell markers",x:64.86133,y:286.89063,w:137,pl:0,
        s:"PAX5 stains the lobes of the LP nuclei as strongly as the surrounding small B cells. CD20 outlines the large cells. In this example the LP cells lack CD30 and CD15."},
      {id:'t-cell-rosette',stain:'pd1',t:"T-cell rosette",x:64.99779,y:286.78079,w:111,pl:0,
        s:"PD-1 highlights an irregular ring of follicular helper T cells around the pale LP cell. Compare CD3, which marks a broader population of T cells. These rosettes are a useful clue but can also occur in other conditions."}
    ]}
]);
