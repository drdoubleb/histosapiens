register([
  {id:'pitnet',name:'Pituitary neuroendocrine tumor',short:'PitNET',detail:'Anterior pituitary · microadenoma',type:'Individual lesions',system:'Endocrine',
    aliases:'PitNET pituitary adenoma microadenoma pars distalis adenohypophysis MEN1 multiple endocrine neoplasia reticulin chromogranin A CgA',
    summary:'A small tumor distorts the anterior pituitary. The reticulin stain helps to distinguish it from a focus of hyperplasia, which would retain the acinar framework. The cell lineage and hormonal function are unspecified.',
    stains:['reticulin','chga'],
    stops:[
      {id:'pituitary-microadenoma',t:"Pituitary microadenoma",site:"PitNET",x:-15.6,y:112.08,w:15300,h:9200,pl:1,
        s:"Find the rounded purple nodule in the anterior lobe. The paler posterior lobe on the right and the stalk above it are spared. A pituitary tumor under 10 mm is called a microadenoma."},
      {id:'pituitary-margin',t:"Compressed anterior lobe",x:-17.19,y:112.08,w:1420,pl:1,
        s:"At left, mixed pink and purple cells of the residual gland crowd along the curved border. Compare them with the more uniform cells to the right."},
      {id:'pituitary-reticulin',t:"Interrupted reticulin network",x:-17.19,y:112.08,w:930,pl:1,stain:'reticulin',
        s:"Black fibers outline small groups of cells in the residual gland. Within the tumor the acinar pattern disappears, leaving delicate strands along vessels. Switch to Normal to follow the network across the field."},
      {id:'pituitary-cells',t:"Monotonous cell population",x:-15.608,y:112.081,w:232,pl:1,
        s:"Sheets of cells with round to oval nuclei and finely granular chromatin surround thin vessels. Switch to CgA for variable cytoplasmic staining. Hormone and transcription factor stains would help assign a lineage."}
    ]}
]);
