register([
  {id:'mtc',name:'Medullary thyroid carcinoma',short:'MTC',detail:'Thyroid C cells',type:'Tumors',system:'Endocrine',
    stains:['calcitonin','chga','congo','polarized'],
    aliases:'MTC MEN2A MEN2B MEN 2 multiple endocrine neoplasia RET hereditary medullary thyroid carcinoma C-cell hyperplasia CCH parafollicular calcitonin chromogranin A neuroendocrine amyloid Congo red',
    summary:'Medullary thyroid carcinoma arises from parafollicular C cells. Multiple tumors in both lobes with background C-cell hyperplasia suggest hereditary disease. Germline RET testing can establish the inherited predisposition.',
    quiz:{site:'Thyroid',near:['Hyalinizing trabecular tumor'],ask:['mtc-nests','mtc-amyloid'],wrong:['ptc','ftc','Anaplastic thyroid carcinoma','Hashimoto thyroiditis'],core:true,
      history:'A 45-year-old man has hard nodules in both lobes of the thyroid and chronic diarrhea.',
      click:[
        {at:'mtc-amyloid',find:'stromal amyloid',w:760,clue:'Look for smooth pink material between the nests.',core:true}]},
    stops:[
      {id:'mtc-thyroid',t:'Bilateral thyroid tumors',site:'Medullary thyroid carcinoma',x:0,y:265,w:70700,h:45600,pl:0,
        s:'The largest tumor lies in the right lobe, on the left of the image. Find a smaller focus below it and two more in the opposite lobe.'},
      {id:'mtc-margin',t:'Entrapped follicles',x:-27.462,y:264.892,w:2190,pl:0,
        s:'The tumor compresses adjacent thyroid and grows between follicles. Some intact follicles with pink colloid lie within the tumor. Switch to Normal to compare the same region.'},
      {id:'mtc-nests',t:'Nests and cords',x:-22.4,y:264.8,w:1070,pl:0,
        s:'Fine vessels and pink fibrous bands separate irregular groups of tumor cells. The tumor itself forms no colloid-filled follicles.'},
      {id:'mtc-cells',t:'Neuroendocrine cells',x:-22.401,y:264.799,w:205,pl:0,
        s:'Look for granular cytoplasm and finely stippled nuclear chromatin, often called salt and pepper. Some cells have an eccentric nucleus.'},
      {id:'mtc-calcitonin',t:'Calcitonin in tumor cells',stain:'calcitonin',x:-22.401,y:264.799,w:205,pl:0,
        s:'Granular brown staining varies in intensity across the tumor cell cytoplasm. Calcitonin supports C-cell differentiation.'},
      {id:'mtc-chromogranin',t:'Chromogranin A',stain:'chga',x:-22.401,y:264.799,w:205,pl:0,
        s:'Chromogranin A highlights neuroendocrine granules in the cytoplasm. Other neuroendocrine tumors also express it. Compare calcitonin in these cells.'},
      {id:'mtc-amyloid',t:'Stromal amyloid',x:-22.481,y:264.943,w:473,pl:0,
        s:'Amorphous pink deposits separate the nests. Amyloid in this tumor can form from calcitonin-related peptides. Its abundance varies and some tumors lack visible deposits.'},
      {id:'mtc-congo',t:'Red-orange deposits',stain:'congo',x:-22.481,y:264.943,w:473,pl:0,
        s:'Congo red stains the extracellular amyloid red-orange. The surrounding tumor cells and adjacent collagen lack this color.'},
      {id:'mtc-polarized',t:'Amyloid under crossed polars',stain:'polarized',x:-22.481,y:264.943,w:473,pl:0,
        s:'The same deposits show apple-green to yellow-green birefringence. Compare the outlines with brightfield Congo red.'},
      {id:'c-cell-hyperplasia',t:'C-cell hyperplasia',stain:'calcitonin',x:24.998,y:275.568,w:765,pl:0,
        s:'Clusters of calcitonin-positive C cells expand the basal part of the follicular lining. The colloid-facing cells remain unstained. Switch to Normal to compare the sparse C cells.'}
    ]}
]);
