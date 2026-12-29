register([
  {id:'myxoma',name:'Cardiac myxoma',short:'Myxoma',detail:'Left atrium',type:'Tumors',system:'Cardiovascular',
    aliases:'heart atrial myxoma left atrial mass benign cardiac tumor tumour perivascular lepidic cells myxoid stroma',
    summary:'A benign tumor projects into the left atrium on a stalk. Most cardiac myxomas arise near the fossa ovalis on the interatrial septum. This section shows the medial atrial wall. The fossa itself is outside the section.',
    quiz:{ask:['myxoid-matrix','lepidic-cuff','atrial-mass'],wrong:['pfe','Mural thrombus','Cardiac rhabdomyoma','Angiosarcoma'],core:true,
      history:'A 52-year-old woman has fainting spells and becomes breathless when she changes position. Echocardiography shows a mass in the left atrium.',
      click:[
        {at:'hemosiderin',find:'hemosiderin',parts:['Cardiac myxoma · hemosiderin','Cardiac myxoma · siderophage'],clue:'Look for coarse, golden-brown granules inside cells.',core:true}]},
    stops:[
      {id:'atrial-mass',t:"Left atrial mass",site:"Myxoma",x:39.5,y:424,w:30000,pl:0,
        s:"Trace the lobulated outline of the pale mass in the blood pool. Follow its narrow stalk down and to the left to find the point of attachment. The mitral inlet remains open below."},
      {id:'stalk-vessel',t:"Vascular stalk",x:33,y:429.5,w:5900,pl:0,
        s:"A winding vessel runs through the stalk. Follow the pink collagen from the atrial wall into the paler, more cellular body of the tumor."},
      {id:'attachment',t:"Endocardial attachment",x:31.8,y:430.427,w:664,pl:0,
        s:"Switch to Normal to find the thin lining of the atrium. At the base of the stalk the collagen blends into the endocardium. The deeper cardiac muscle remains intact."},
      {id:'myxoid-matrix',t:"Myxoid matrix",x:38.7,y:421.05,w:1040,pl:0,
        s:"Pale blue and pink matrix separates widely scattered stellate and spindle cells. Look for clusters of darker cells around small vessels."},
      {id:'lepidic-cuff',t:"Perivascular cuffs",x:38.747,y:420.92,w:227,pl:0,
        s:"Outside the flattened endothelial lining, plump myxoma cells form irregular rings. These are called lepidic cells. Compare their bland oval nuclei with those of the isolated cells nearby."},
      {id:'hemorrhage',t:"Focal hemorrhage",x:42.9,y:426.4,w:1950,pl:0,
        s:"Red cells have escaped into the matrix. At the edge of the hemorrhage, look for small groups of brown cells."},
      {id:'hemosiderin',t:"Hemosiderin",x:42.331,y:425.601,w:268,pl:0,
        s:"Macrophages contain coarse golden brown granules of hemosiderin, evidence of earlier bleeding."}
    ]}
]);
