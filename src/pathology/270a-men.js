// One neck section frames the same four parathyroid sites and both
// thyroid lobes. The other stops follow the lesions in each syndrome.
const men={type:'Syndromes',system:'Multisystem',compareGroup:'men'};
const neck={id:'men-neck',x:0,y:273,w:76400,h:64300,pl:0};
const parathyroids={from:'parathyroid-hyperplasia',findings:['inferior-parathyroid','superior-parathyroid','parathyroid-interface','parathyroid-chief-cells','parathyroid-chromogranin']};
const medullary={from:'mtc',findings:['mtc-margin','mtc-nests','mtc-cells','mtc-calcitonin','mtc-amyloid','mtc-congo','mtc-polarized','c-cell-hyperplasia']};
const adrenal={from:'pheochromocytoma',findings:['adrenal-pheochromocytoma','compressed-adrenal-cortex','zellballen','chromaffin-tumor-cells','pheo-chromogranin','pheo-sustentacular']};
const men2Stains=['calcitonin','chga','congo','polarized','s100'];
register([
  {...men,id:'men1',name:'Multiple endocrine neoplasia type 1',short:'MEN1',compareLabel:'MEN1',detail:'MEN1 · Menin',
    aliases:'MEN1 MEN 1 MEN I Wermer syndrome menin gene primary hyperparathyroidism multigland disease',
    summary:'MEN1 results from loss of menin function. This example brings together multigland parathyroid disease, pancreatic neuroendocrine tumors, duodenal gastrinomas and a prolactinoma. Compare the gastrin-positive duodenal nodules with the gastrin-negative pancreatic tumors. Primary hyperparathyroidism is often the first manifestation.',
    quiz:{show:['parathyroid-chief-cells','organoid-nests','gastrinoma-nests','pituitary-margin'],wrong:['men2a','men2b','vhl','Carney complex'],core:true,
      history:'A 38-year-old man has kidney stones and repeated duodenal ulcers. His sister was treated for a pituitary tumor.'},
    members:['parathyroid-hyperplasia','pannet','gastrinoma','pitnet'],stains:['chga','gastrin','reticulin','prolactin'],
    stops:[
      {...neck,t:'Four enlarged parathyroids',site:'Parathyroid hyperplasia',
        s:'Look beside the airway and at the lower poles of the thyroid. The four parathyroids differ in size. Compare MEN2A to see bilateral thyroid tumors in addition to enlarged parathyroids.'},
      parathyroids,'pannet','gastrinoma','pitnet'
    ]},
  {...men,id:'men2a',name:'Multiple endocrine neoplasia type 2A',short:'MEN2A',compareLabel:'MEN2A',detail:'MEN2A · RET',
    aliases:'MEN2 MEN 2 MEN 2A MEN2A MEN IIA Sipple syndrome RET medullary thyroid carcinoma pheochromocytoma primary hyperparathyroidism',
    summary:'An activating germline RET variant predisposes to medullary thyroid carcinoma in MEN2A. Pheochromocytoma and primary hyperparathyroidism occur in some families. This example includes all three findings.',
    quiz:{show:['mtc-nests','parathyroid-chief-cells','zellballen'],wrong:['men1','vhl','nf1','Carney complex'],core:true,
      history:'A 33-year-old woman has a lump in her neck, a high calcium and spells of pounding headache. Her father died of a thyroid tumor.'},
    members:['mtc','parathyroid-hyperplasia','pheochromocytoma'],stains:men2Stains,
    stops:[
      {...neck,t:'Thyroid and parathyroid disease',site:'Thyroid and parathyroids',
        s:'Find four medullary carcinomas across both thyroid lobes. The largest is on the left of the image. Switch to MEN2B and watch the enlarged parathyroids beside the airway and at the lower poles.'},
      medullary,parathyroids,adrenal
    ]},
  {...men,id:'men2b',name:'Multiple endocrine neoplasia type 2B',short:'MEN2B',compareLabel:'MEN2B',detail:'MEN2B · RET',
    aliases:'MEN2 MEN 2 MEN 2B MEN2B MEN IIB MEN III RET M918T medullary thyroid carcinoma pheochromocytoma mucosal neuromas lips oral',
    summary:'In MEN2B, an activating germline RET variant, most often p.Met918Thr, predisposes to very early medullary thyroid carcinoma. Pheochromocytoma can also occur. Mucosal neuromas may be evident in childhood. Look for them in the lips on the sagittal section.',
    quiz:{show:['mtc-nests','zellballen','mucosal-neuroma'],wrong:['men1','nf1','cowden','Marfan syndrome'],core:true,
      history:'A 16-year-old boy is tall and thin and has bumps on both lips. He has a lump in his neck and spells of sweating.'},
    members:['mtc','pheochromocytoma','mucosal-neuroma'],stains:men2Stains,
    stops:[
      {...neck,t:'Thyroid tumors with spared parathyroids',site:'Medullary thyroid carcinoma',
        s:'The thyroid tumors match MEN2A in this comparison. Switch between the two at the lower poles of the thyroid. Primary hyperparathyroidism is unusual in MEN2B.'},
      medullary,adrenal,'mucosal-neuroma'
    ]}
]);
