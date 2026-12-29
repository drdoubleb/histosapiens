register([
  {id:'cortical-tuber',name:'Cortical tuber',short:'Cortical tuber',type:'Conditions',system:'Nervous',
    aliases:'TSC tuberous sclerosis complex cortical dysplasia dysmorphic neurons giant balloon cells cerebral cortex seizures',
    summary:'Cortical tubers are focal malformations of the brain in tuberous sclerosis complex. They can be a source of seizures.',
    quiz:{accept:['Focal cortical dysplasia'],ask:['tuber-giant-cell','dysmorphic-neuron'],wrong:['Oligodendroglioma','gbm','old-infarct','Progressive multifocal leukoencephalopathy'],
      history:'A 6-year-old boy has had seizures since infancy. Drugs have not controlled them.',
      click:[
        {at:'tuber-giant-cell',find:'a giant (balloon) cell',w:300,clue:'Look for a large, rounded pink cell without processes.'},
        {at:'dysmorphic-neuron',find:'a dysmorphic neuron',w:320,clue:'Look for a large, angular cell with coarse purple clumps.'}]},
    stops:[
      {id:'cortical-tuber',t:"Cortical tuber",site:"Cortical tuber",x:-17,y:16.6,w:16800,pl:0,
        s:"Switch to Normal to trace the darker core of white matter in this right cerebral gyrus. The tuber raises the crest and blurs the boundary between gray and white matter. Gliosis extends into the white matter."},
      {id:'disordered-cortex',t:"Disordered cortex",x:-17,y:14.8,w:1220,pl:0,
        s:"Compare the orderly pyramidal neurons on Normal with the enlarged cells here. They point in different directions and mingle with small glial nuclei. The usual cortical layers are hard to follow."},
      {id:'dysmorphic-neuron',t:"Dysmorphic neuron",x:-16.984,y:15.075,w:193,pl:0,
        s:"Look for a large angular neuron with tapering processes, coarse purple clumps of Nissl substance and a prominent nucleolus. Compare its size with the nearby glial nuclei."},
      {id:'tuber-giant-cell',t:"Binucleate giant cell",x:-17.127,y:15.83,w:188,pl:0,
        s:"Near the gray–white junction, the giant cell in the center has two nuclei in abundant pink cytoplasm. Compare its rounded outline with the angular neurons on either side."}
    ]},
  {id:'subependymal-nodule',name:'Subependymal nodules',short:'Subependymal nodules',type:'Conditions',system:'Nervous',
    aliases:'TSC tuberous sclerosis complex SEN candle guttering calcification caudothalamic groove lateral ventricles ependyma',
    summary:'Small, often calcified nodules along the lateral ventricles are characteristic of tuberous sclerosis complex.',
    quiz:{tells:'nodule nodular',answer:'Subependymal nodule',accept:['Subependymal giant cell astrocytoma'],ask:['subependymal-nodules','nodule-calcification'],wrong:['ependymoma','Choroid plexus papilloma','Central neurocytoma','Subependymoma'],
      history:'A 12-year-old girl has seizures. CT shows small calcified bumps along the lateral ventricles.',
      click:[
        {at:'nodule-calcification',xy:[-13.5415,64.2111],find:'calcification',w:700,clue:'Look for an irregular, dark purple deposit.'}]},
    stops:[
      {id:'subependymal-nodules',t:"Subependymal nodules",site:"Subependymal nodule",x:-13.35,y:64.16,w:9500,pl:0,
        s:"The larger nodule projects into the right lateral ventricle near the caudothalamic groove. Switch to Normal to locate its base, then zoom out to find a smaller nodule on the left."},
      {id:'displaced-ependyma',t:"Displaced ependyma",x:-13.35,y:62.673,w:258,pl:0,
        s:"The thin layer of ependymal cells follows the dome of the nodule. On Normal the entire field lies in the fluid space of the lateral ventricle."},
      {id:'nodule-calcification',t:"Nodular calcification",x:-13.68,y:64.213,w:312,pl:0,
        s:"Irregular dark purple calcium deposits interrupt the pink fibrillary background. Look for large cells with abundant cytoplasm among the smaller, elongated glial nuclei."}
    ]}
]);
