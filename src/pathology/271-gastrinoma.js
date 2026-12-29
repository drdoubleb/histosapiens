register([
  {id:'gastrinoma',name:'Duodenal gastrinomas',short:'Gastrinomas',detail:'Multifocal · proximal duodenum',type:'Tumors',system:'Endocrine',
    aliases:'gastrinoma duodenal neuroendocrine tumor NET MEN1 multiple endocrine neoplasia Zollinger-Ellison syndrome ZES gastrin G cell chromogranin A CgA',
    stains:['gastrin','chga'],
    summary:'Two small neuroendocrine tumors arise in the proximal duodenum. In MEN1, gastrinomas are often multiple and can be tiny. This example assumes inappropriate gastrin secretion with gastric acid hypersecretion, the basis of Zollinger–Ellison syndrome.',
    quiz:{answer:'Well-differentiated neuroendocrine tumor',ask:['gastrinoma-nests','gastrinoma-margin'],wrong:['Duodenal adenocarcinoma','Gastrointestinal stromal tumor','duodenal-adenoma','Extranodal marginal zone lymphoma'],
      history:'A 43-year-old man has had several duodenal ulcers despite treatment.'},
    stops:[
      {id:'duodenal-gastrinomas',t:'Two duodenal nodules',site:'Duodenal gastrinomas',x:12.019,y:667.585,w:11100,h:8100,pl:0,
        s:'Look beneath the villi for a purple nodule in the pale Brunner glands. A smaller focus lies to the left in the next fold. Switch to Normal to see how the larger tumor lifts the mucosa.'},
      {id:'gastrinoma-margin',t:'Brunner glands at the edge',x:12.6,y:666.8,w:2290,h:1860,pl:0,
        s:'Follow the pale mucous glands along the irregular border of the tumor. The deeper pink muscle layer at the top of the field remains intact.'},
      {id:'gastrinoma-nests',t:'Nests and ribbons',x:12.019,y:667.585,w:880,pl:0,
        s:'Similar small cells form rounded nests and winding cords separated by delicate vessels. Compare chromogranin A and gastrin in the same field.'},
      {id:'gastrinoma-gastrin',t:'Gastrin in tumor cells',x:12.019,y:667.585,w:298,pl:0,stain:'gastrin',
        s:'Brown granules fill the cytoplasm around blue nuclei. Gastrin staining identifies the hormone in these cells. Clinical and biochemical findings establish whether the tumor causes acid hypersecretion.'},
      {id:'gastrinoma-second',t:'A second small focus',x:8.8,y:668.563,w:2410,pl:0,stain:'gastrin',
        s:'Gastrin highlights a second nodule less than a millimeter across among the pale Brunner glands. Switch to H&E to trace its outline. Use the antral G cell control to compare isolated normal cells.'}
    ]}
]);
