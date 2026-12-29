register([
  {id:'pitnet',name:'Prolactinoma (lactotroph PitNET)',short:'Prolactinoma',detail:'Anterior pituitary · microadenoma',type:'Tumors',system:'Endocrine',
    aliases:'PitNET pituitary neuroendocrine tumor pituitary adenoma microadenoma pars distalis adenohypophysis MEN1 multiple endocrine neoplasia reticulin chromogranin A CgA prolactin PRL sparsely granulated lactotroph hyperprolactinemia Golgi',
    summary:'In this example, a lactotroph microadenoma and persistent hyperprolactinemia support a prolactinoma. The stain shows stored hormone. Clinical assessment and serum testing help exclude other causes of raised prolactin, including medications and pituitary stalk compression.',
    quiz:{tells:'microadenoma',answer:'Pituitary adenoma (PitNET)',ask:['pituitary-margin','pituitary-reticulin','pituitary-microadenoma'],wrong:['Craniopharyngioma','Rathke cleft cyst','Germinoma','Lymphocytic hypophysitis'],core:true,
      stains:['reticulin','chga','prolactin'],
      history:'A 31-year-old woman has stopped having periods and has a milky discharge from both breasts.'},
    stains:['prolactin','reticulin','chga'],
    stops:[
      {id:'pituitary-microadenoma',t:"Pituitary microadenoma",site:"Prolactinoma",x:-15.6,y:112.08,w:15300,h:9200,pl:1,
        s:"Find the rounded purple nodule in the anterior lobe. The paler posterior lobe on the right and the stalk above it are spared. A pituitary tumor under 10 mm is called a microadenoma."},
      {id:'pituitary-margin',t:"Compressed anterior lobe",x:-17.19,y:112.08,w:1420,pl:1,
        s:"At left, mixed pink and purple cells of the residual gland crowd along the curved border. Compare them with the more uniform cells to the right."},
      {id:'pituitary-reticulin',t:"Interrupted reticulin network",x:-17.19,y:112.08,w:930,pl:1,stain:'reticulin',
        s:"Black fibers outline small groups of cells in the residual gland. Within the tumor the acinar pattern disappears, leaving delicate strands along vessels. Hyperplasia would expand the acini while preserving their reticulin framework."},
      {id:'pituitary-cells',t:"Monotonous cell population",x:-15.608,y:112.081,w:232,pl:1,
        s:"Sheets of cells with round to oval nuclei and finely stippled chromatin surround thin vessels. The pale cytoplasm is typical of a sparsely granulated lactotroph tumor. CgA staining varies between cells."},
      {id:'pituitary-prolactin',t:"Prolactin in the Golgi region",x:-15.598,y:112.08,w:141,pl:1,stain:'prolactin',
        s:"The cytoplasm varies from nearly clear to finely granular and tan. Look for darker brown dots and short crescents beside the nuclei. This Golgi accentuation is typical of sparsely granulated lactotroph tumors. Compare the broader staining with CgA."},
      {id:'pituitary-lactotrophs',t:"Residual lactotrophs",x:-17.304,y:112.078,w:424,pl:1,stain:'prolactin',
        s:"In the compressed anterior lobe, scattered lactotrophs show broader cytoplasmic staining among unstained cells. Compare the darker Golgi foci against faint cytoplasmic staining in the tumor on the right. Switch to Normal to see the distribution before compression."}
    ]}
]);
