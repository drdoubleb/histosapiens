register([
  {id:'mucosal-neuroma',name:'Mucosal neuromas',short:'Mucosal neuromas',detail:'Upper and lower lips',type:'Tumors',system:'Oral cavity',
    aliases:'MEN2B MEN 2B multiple endocrine neoplasia oral mucosal neuromas labial lip nerve fascicles Schwann cells perineurium S100',
    summary:'Multiple mucosal neuromas of the lips or tongue can be an early clue to MEN2B. Look beneath the intact epithelium for enlarged, tortuous nerves with conspicuous perineurial sheaths.',
    quiz:{answer:'Mucosal neuroma',ask:['mucosal-neuroma','perineurium'],wrong:['cutaneous-neurofibroma','vestibular-schwannoma','Granular cell tumor','Mucocele'],
      history:'A 17-year-old girl has several small, soft bumps on both lips.'},
    stains:['s100'],
    stops:[
      {id:'lip-nodules',t:'Nodules on both lips',site:'Mucosal neuromas',x:-94.78,y:173.52,w:9080,h:6990,pl:1,
        s:'Two small swellings face each other across the oral vestibule. Switch to Normal to see how each nodule lifts the lining.'},
      {id:'mucosal-neuroma',t:'Enlarged nerve bundles',x:-94.78,y:175.31,w:2710,pl:1,
        s:'Below the intact squamous lining of the lower lip, the section cuts enlarged nerves at different angles. Loose connective tissue separates the bundles.'},
      {id:'perineurium',t:'Thickened perineurium',x:-94.77,y:175.512,w:485,pl:1,
        s:'Follow the layers of flattened cells around each bundle. Inside the sheath, the elongated nuclei of Schwann cells follow the undulating nerve fibers.'},
      {id:'neuroma-s100',t:'Schwann cells',x:-94.77,y:175.512,w:485,pl:1,stain:'s100',
        s:'S100 highlights Schwann cells within the bundles. The thick perineurium remains pale. Compare the same bundle in H&E.'}
    ]}
]);
