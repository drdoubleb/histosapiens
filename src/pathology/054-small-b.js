// One nodal station and the same pale focus across the differential.
const node={id:'supraclavicular-node',t:'Left supraclavicular node',x:64.65,y:286.8004,w:23600,pl:0},
  focus={id:'follicle-comparison',x:67.771,y:289.423,w:1000,pl:0},
  field={id:'architecture',x:67.31,y:288.75,w:4230,pl:0};
register([
  {id:'mcl',name:'Mantle cell lymphoma',short:'MCL',detail:'Mantle zone pattern',type:'Tumors',system:'Blood & marrow',
    compareGroup:'nodes',compareLabel:'MCL',stains:smallBPanel,
    aliases:'MCL small B cell lymphoma non-Hodgkin mantle zone cyclin D1 CCND1 t(11;14) CD5 CD20 supraclavicular node',
    summary:'Neoplastic B cells expand mantle zones around residual germinal centers. Despite its small cells, mantle cell lymphoma often follows an aggressive course.',
    quiz:{tells:'mantle',ask:['cyclind1','architecture'],wrong:['chl','Burkitt lymphoma'],
      history:'A 67-year-old man has enlarged lymph nodes at several sites and a large spleen.',
      click:[
        {at:'follicle-comparison',find:'the residual germinal center',parts:['MCL · residual germinal center','MCL · germinal center cell','MCL · centroblast'],clue:'Look for a small, pale island within the expanded dark zone.'}]},
    stops:[
      {...node,site:'Mantle cell lymphoma',s:'Compare the enlarged node with Normal. Follow its capsule down to the hilum. Much of the medulla has given way to vague nodules.'},
      {...field,t:'Expanded mantle zones',s:'Broad cuffs of small cells encircle pale residual germinal centers. Some nodules merge and others have lost their centers. Compare the much thinner mantles in Reactive.'},
      {...focus,t:'Residual germinal center',s:'Find the small pale center in the darker cuff. CD10 highlights the residual germinal center. In FL the neoplastic follicles themselves express CD10.'},
      {id:'irregular-cells',compareId:'small-cells',t:'Irregular nuclear contours',x:68.0285,y:289.416,w:108,pl:0,
        s:'The small to medium-sized cells have scant cytoplasm and irregular, angulated nuclei. Compare the rounder, more densely clumped nuclei in CLL/SLL.'},
      {...focus,id:'cd5',t:'CD5 on B cells',stain:'cd5',s:'CD5 outlines cells throughout the expanded mantle. Compare CD20, then CD3. The scattered T cells account for only a fraction of the CD5 staining.'},
      {...focus,id:'cyclind1',t:'Nuclear cyclin D1',stain:'cyclind1',s:'Cyclin D1 labels nuclei throughout the expanded mantle and spares the residual center. Compare the same field in CLL/SLL. Most conventional mantle cell lymphomas carry an IGH::CCND1 rearrangement.'}
    ]},
  {id:'sll',name:'Chronic lymphocytic leukemia / small lymphocytic lymphoma',short:'CLL/SLL',detail:'Node, marrow and blood',type:'Tumors',system:'Blood & marrow',
    compareGroup:'nodes',compareLabel:'CLL/SLL',stains:smallBPanel,
    aliases:'CLL SLL CLL/SLL chronic lymphocytic leukaemia small lymphocytic lymphoma non-Hodgkin B cell proliferation centers pseudofollicles paraimmunoblast CD5 CD23 CD20 lymphocytosis peripheral blood bone marrow',
    summary:'CLL and SLL are presentations of the same disease. Follow the small lymphocytes from a lymph node to the iliac marrow and circulating blood in this example of CLL.',
    quiz:[
      {ask:['architecture','follicle-comparison'],wrong:['chl','Burkitt lymphoma'],
        history:'A 71-year-old man has painless, enlarged lymph nodes in his neck. His white cell count is raised.',
        click:[
          {at:'paraimmunoblast',find:'a paraimmunoblast',clue:'Look for a larger cell with an open nucleus and one central nucleolus.'}]},
      {site:'Blood',ask:['blood','circulating-lymphocyte'],wrong:['Acute lymphoblastic leukemia','cml','Infectious mononucleosis','aml'],alone:true,core:true,
        history:'A 71-year-old man feels well. A routine blood count shows 48 × 10⁹/L white cells.'}],
    stops:[
      {...node,site:'CLL/SLL',s:'Small lymphocytes fill the node and obscure the normal cortex and medulla. Scattered pale patches give the section a mottled appearance.'},
      {...field,t:'Proliferation centers',s:'Pale, poorly defined islands of larger cells lie in a dark background. Compare their soft edges with the more distinct follicles in FL.'},
      {...focus,t:'A proliferation center',s:'Look for larger lymphoid cells in the pale patch. Unlike a reactive germinal center, this focus lacks a mantle and the cells are CD10 negative.'},
      {id:'small-cells',t:'Clumped chromatin',x:68.0285,y:289.416,w:108,pl:0,
        s:'Small round lymphocytes with coarse blocks of dark chromatin sit close together. Most have barely visible nucleoli and very little cytoplasm.'},
      {id:'paraimmunoblast',t:'Paraimmunoblast',x:67.7775,y:289.4295,w:96,pl:0,
        s:'Find the larger cell with open chromatin and a prominent central nucleolus. Smaller prolymphocytes and scattered paraimmunoblasts give the proliferation center its pale appearance.'},
      {...focus,id:'ki67',t:'Cycling cells',stain:'ki67',s:'Ki-67 highlights clusters of proliferating cells in the pale center. Only occasional nuclei stain in the surrounding small-cell population.'},
      {...focus,id:'cd5',stain:'cd5',t:'CD5 and weak CD20',s:'CD5 labels the neoplastic B cells and admixed T cells. Compare CD3 and then CD20. The small neoplastic B cells show weaker CD20 than the mantle cell lymphoma.'},
      {...focus,id:'cd23',stain:'cd23',t:'CD23 on lymphoma cells',s:'CD23 labels many individual cells, with stronger staining in the proliferation center. Compare the delicate meshwork in Reactive. Cyclin D1 is negative in this example.'},
      {id:'iliac-marrow',t:'Iliac marrow',site:'Marrow involvement',x:124.6,y:857.75,w:5330,pl:0,
        s:'Small lymphocytes form nodules between trabeculae and extend in patches among residual marrow cells. Compare the paratrabecular bands in FL and the mixed infiltrate in LPL.'},
      {id:'marrow-nodule',t:'Marrow nodule',x:123.7,y:857.625,w:710,pl:0,
        s:'Follow the edge of the nodule into the surrounding fat and blood-forming cells. The pink plates of bone remain intact.'},
      {id:'marrow-cells',t:'Small B cells in marrow',x:123.701,y:857.626,w:155,pl:0,stain:'cd23',
        s:'Compare CD23 with CD5, dim CD20 and nuclear PAX5. Only scattered background T cells stain for CD3. The small lymphocytes resemble those outside the nodal proliferation centers.'},
      {id:'blood',t:'Circulating lymphocytosis',site:'Ventricular blood',x:45.806,y:477.831,w:360,pl:0,
        s:'Compare the blood in the left ventricle with Normal. Numerous small, dark lymphocytes circulate among the red cells. A blood count and flow cytometry are needed to quantify the clonal B cells.'},
      {id:'circulating-lymphocyte',t:'Small circulating lymphocytes',x:45.7122,y:477.7805,w:84,pl:0,
        s:'Look for a round nucleus with clumped chromatin and scant cytoplasm. Compare the segmented neutrophil to the left. CD5 and CD23 label the small B cells here as in the marrow and node.'}
    ]},
  {id:'nmzl',name:'Nodal marginal zone lymphoma',short:'NMZL',type:'Tumors',system:'Blood & marrow',
    compareGroup:'nodes',compareLabel:'NMZL',stains:smallBPanel,
    aliases:'MZL NMZL nodal marginal zone lymphoma small B cell non-Hodgkin monocytoid B cells follicular colonization colonisation CD20 BCL2',
    summary:'Pale B cells expand the marginal zones and invade some residual follicles. A nodal diagnosis also requires clinical assessment for a splenic or extranodal primary.',
    quiz:{tells:'marginal',ask:['architecture','monocytoid-cells'],wrong:['chl','Burkitt lymphoma'],
      history:'A 62-year-old woman has painless, enlarged lymph nodes in her neck. No other organ is involved.'},
    stops:[
      {...node,site:'Nodal marginal zone lymphoma',s:'The capsule surrounds an enlarged node with irregular pale nodules. Compare the preserved medulla in Reactive and the close-packed follicles of FL.'},
      {...field,t:'Expanded marginal zones',s:'Broad pale zones surround residual follicles and extend between them. Look for remnants of darker mantles just inside these zones.'},
      {...focus,t:'Follicular colonization',s:'Marginal zone cells extend across the attenuated mantle into a residual germinal center. Compare CD10, BCL2 and Ki-67 to separate the two populations.'},
      {id:'monocytoid-cells',compareId:'small-cells',t:'Monocytoid B cells',x:68.0285,y:289.416,w:108,pl:0,
        s:'Pale cytoplasm separates the small, irregular or indented nuclei. This monocytoid appearance can be focal. Compare the scant cytoplasm of the cells in MCL.'},
      {...focus,id:'cd10',t:'Residual center cells',stain:'cd10',s:'Only residual germinal center cells stain for CD10. Switch to CD20 to appreciate how far the B-cell population extends beyond this focus.'},
      {id:'bcl2',x:67.771,y:289.363,w:266,pl:0,t:'Two populations',stain:'bcl2',s:'BCL2-positive lymphoma cells mingle with negative germinal center cells. Ki-67 highlights many of the residual center cells. In FL, BCL2 and CD10 label the same neoplastic follicles.'},
      {...focus,id:'cd23',t:'Dendritic meshwork',stain:'cd23',s:'CD23 reveals a residual follicular dendritic network. Compare the much more widespread staining of individual lymphoma cells in CLL/SLL.'}
    ]}
]);
