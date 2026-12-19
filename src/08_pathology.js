// One selection per engine. A composite case enables its constituent lesions
// in the same section. The anatomy grids are shared with the normal slide.
// Finding coordinates are in mm, field widths in um, as in the main tour.
const pathologies=[
  {id:'ptc',name:'Papillary thyroid carcinoma',short:'Thyroid carcinoma',type:'Tumors',system:'Endocrine',
    aliases:'PTC thyroid cancer microcarcinoma cervical lymph node metastases',
    summary:'Follow a small primary in the right lobe to the central and lateral neck. Look for the same papillae in the nodes.',
    stops:[
      {t:"Right thyroid lobe",site:"Thyroid primary",x:-24.5,y:279,w:5200,pl:0,
        s:"A small papillary carcinoma interrupts the colloid-filled follicles. Trace its rim of dense collagen."},
      {t:"Fibrovascular cores",x:-24.5,y:279,w:680,pl:0,
        s:"Follow the red cells through branching papillae. Look to the right for a concentrically laminated psammoma body."},
      {t:"Papillary carcinoma nuclei",x:-24.471,y:278.976,w:115,pl:0,
        s:"Look for overlapping pale nuclei with longitudinal grooves and a round intranuclear cytoplasmic pseudoinclusion near the centre."},
      {t:"Level VI · central neck",site:"Level VI metastasis",x:-13.05,y:296.91,w:6600,pl:0,
        s:"Papillae replace part of a right paratracheal node. Compare their pale spaces with the dark residual lymphoid tissue."},
      {t:"Level IV · lateral neck",site:"Level IV metastasis",x:-53.59,y:267.72,w:5300,pl:0,
        s:"The same tumour appears in a right lower jugular node. This case illustrates lymphatic spread to both central and lateral compartments."}
    ]},
  {id:'colon',name:'Colon adenocarcinoma',short:'Colon cancer',type:'Tumors',system:'Digestive',
    aliases:'colorectal cancer carcinoma CRC liver hepatic brain cerebral lymph node metastases',
    summary:'Compare the invasive glands with their deposits in regional nodes and liver. Brain involvement is uncommon and shown here in advanced disease.',
    stops:[
      {t:"Transverse colon primary",site:"Colon primary",x:-57,y:673,w:31000,pl:1,
        s:"An ulcerated mass interrupts the bowel wall. Follow its irregular outer edge through the taenia coli into mesocolic fat."},
      {t:"Invasive glands",x:-56.85,y:672.46,w:610,pl:1,
        s:"Crowded, dark nuclei line irregular glands in a desmoplastic stroma. Several lumina contain granular debris and nuclear fragments, the “dirty necrosis” of colorectal adenocarcinoma."},
      {t:"Middle colic nodes",site:"Nodal metastasis",x:-52.45,y:664.9,w:8500,pl:1,
        s:"Glands replace part of a draining lymph node. A second, smaller deposit lies farther along the middle colic vessels toward the mesenteric root."},
      {t:"Liver metastasis",site:"Liver metastasis",x:-93,y:578,w:22200,pl:0,
        s:"Portal venous drainage makes the liver a common site of spread. A rim of malignant glands surrounds central necrosis in this larger of two deposits."},
      {t:"Brain metastasis",site:"Brain metastasis",x:40.2,y:43.6,w:11300,pl:0,
        s:"A rounded deposit straddles the cerebral grey–white junction. Compare its glands with the colonic primary. Brain involvement is uncommon in colorectal cancer."}
    ]},
  {id:'aml',detail:'t(8;21)',name:'Acute myeloid leukemia',short:'AML · t(8;21)',type:'Tumors',system:'Blood & marrow',
    aliases:'AML t(8;21) RUNX1::RUNX1T1 leukaemia myeloblasts Auer rods',
    summary:'This example of t(8;21) AML has circulating blasts. Identifying the RUNX1::RUNX1T1 fusion requires genetic testing.',
    stops:[
      {t:"Hypercellular vertebral marrow",site:"Leukemic marrow",x:4,y:675,w:2500,pl:1,
        s:"In the L3 vertebral body, dense cellular cords fill the spaces between pink trabeculae. Few adipocytes remain."},
      {t:"Myeloblasts in a rib",site:"Rib marrow",x:144.36,y:409.899,w:132,pl:0,
        s:"Look for large blasts with fine chromatin, prominent nucleoli and granular cytoplasm. Smaller cells with folded or segmented nuclei show residual granulocytic maturation."},
      {t:"Circulating blasts",site:"Aortic blood",x:18.967,y:409.157,w:195,pl:1,
        s:"The same large blasts circulate among red cells in the descending aorta. In this example, platelets are scarce."},
      {t:"An Auer rod",site:"Ventricular blood",x:45.806,y:477.831,w:95,pl:0,
        s:"In the left ventricular blood, find the red needle in the lower left of the central blast. Auer rods support myeloid differentiation."}
    ]},
  {id:'lupus',name:'Systemic lupus erythematosus',short:'Lupus',type:'Conditions',system:'Multisystem',
    aliases:'SLE lupus autoimmune nephritis Libman–Sacks mitral endocarditis interface dermatitis wire loops',
    summary:'Explore immune-mediated injury in several organs in one example of active lupus. Findings vary between patients.',
    stops:[
      {t:"Proliferative lupus nephritis",site:"Lupus nephritis",x:-100.377,y:752.146,w:340,pl:0,
        s:"Compare the crowded tuft with a normal glomerulus. Extra cells narrow the capillary lumina. Many glomeruli in both kidneys are involved."},
      {t:"Wire loops",x:-100.3763,y:752.1373,w:112,pl:0,
        s:"Bulky subendothelial deposits thicken the capillary walls into pink wire loops. In some loops, hyaline material fills the lumen."},
      {t:"Forearm · interface dermatitis",site:"Interface dermatitis",x:271,y:696,w:760,pl:0,
        s:"Follow the lymphocytes along the wavy epidermal junction and around small dermal vessels. The same injury affects both forearms and the bridge of the nose."},
      {t:"Nose · basal injury",site:"Basal injury",x:-98.9807,y:120.8923,w:175,pl:1,
        s:"Look for pale vacuoles in the basal row. A shrunken, intensely pink keratinocyte with a condensed nucleus lies near the centre."},
      {t:"Libman–Sacks endocarditis",site:"Mitral vegetations",x:41.76,y:455.03,w:8500,pl:0,
        s:"Broad, sterile vegetations sit on both faces of the anterior mitral leaflet. Zoom in to see fibrin trapping red cells above a band of fibrinoid injury."}
    ]},
  {id:'cowden',detail:'Cowden syndrome',name:'PTEN hamartoma tumor syndrome',short:'Cowden syndrome',type:'Syndromes',system:'Multisystem',
    aliases:'Cowden syndrome PHTS PTEN hamartoma cancer predisposition',
    summary:'This example of Cowden syndrome combines five lesions. Each can occur separately. The combination illustrates a variable inherited predisposition.',
    members:['trichilemmoma','papilloma','polyp','nodules','lhermitte']},
  {id:'trichilemmoma',name:'Trichilemmoma',short:'Trichilemmoma',type:'Individual lesions',system:'Skin',
    aliases:'hair follicle outer root sheath facial skin papule Cowden PTEN',
    stops:[
      {t:"Facial trichilemmomas",site:"Trichilemmomas",x:-109,y:135.4,w:5100,pl:1,
        s:"Two lobulated growths descend from the epidermis on the bridge of the nose. The smaller one is farther down the slope."},
      {t:"Outer root sheath differentiation",x:-108.62,y:135.58,w:420,pl:1,
        s:"Look for clear polygonal cells, a peripheral palisade of darker cells and a thick pink basement membrane."}
    ]},
  {id:'papilloma',name:'Oral papilloma',short:'Oral papilloma',type:'Individual lesions',system:'Oral cavity',
    aliases:'mucosa papillomatosis mouth Cowden PTEN',
    stops:[
      {t:"Oral papillomatosis",site:"Oral papules",x:-60,y:160,w:7400,pl:1,
        s:"Broad rounded papules give the tongue a cobblestone surface. Compare the slender filiform papillae on either side."},
      {t:"Papillary cores",x:-60,y:159.5,w:1340,pl:1,
        s:"Bland stratified squamous epithelium folds over connective tissue cores with fine vessels."}
    ]},
  {id:'polyp',name:'Hamartomatous polyps',short:'GI polyps',type:'Individual lesions',system:'Digestive',
    aliases:'gastrointestinal bowel polyp Cowden PTEN',
    stops:[
      {t:"Ascending colon polyps",site:"Colonic polyps",x:-119,y:755.84,w:8800,pl:0,
        s:"Follow the stalk into the mucosa. Zoom out to find a smaller polyp below. PTEN-associated polyps vary in type. These show a juvenile pattern."},
      {t:"Cystic glands",x:-120.2,y:755.6,w:1180,pl:0,
        s:"Dilated glands retain mucus. Between the glands the lamina propria is expanded and inflamed."}
    ]},
  {id:'nodules',name:'Multinodular thyroid',short:'Thyroid nodules',type:'Individual lesions',system:'Endocrine',
    aliases:'goiter goitre nodular hyperplasia Cowden PTEN',
    stops:[
      {t:"Thyroid nodules",site:"Thyroid nodules",x:-22.9,y:267.4,w:39800,pl:0,
        s:"A large colloid-rich nodule and a smaller microfollicular nodule lie in the right lobe. Zoom out to find two more in the left lobe."},
      {t:"Microfollicular nodule",x:-19.2,y:279.5,w:890,pl:0,
        s:"Closely spaced small follicles have cuboidal lining cells. Compare the flattened cells of the distended follicles in the larger nodule."}
    ]},
  {id:'lhermitte',detail:'Lhermitte–Duclos disease',name:'Dysplastic gangliocytoma',short:'Gangliocytoma',type:'Individual lesions',system:'Nervous',
    aliases:'cerebellum cerebellar Lhermitte-Duclos disease Cowden PTEN',
    stops:[
      {t:"Dysplastic cerebellar folia",site:"Gangliocytoma",x:40,y:127.6,w:33000,pl:0,
        s:"In the left hemisphere the dark granular band gives way to a broad, pale layer. Follow the folds medially to compare with preserved cortex."},
      {t:"Dysplastic ganglion cells",x:42,y:129.7,w:285,pl:0,
        s:"Large neurons with conspicuous nucleoli replace the small granule cells. The normal single row of Purkinje cells is lost."}
    ]}
];
const casesById=new Map(pathologies.map(c=>[c.id,c]));
for(const c of pathologies)if(c.members)c.stops=c.members.flatMap(id=>casesById.get(id).stops);
let activeDisease=null;
function setPathology(id){
  if(!id){activeDisease=null;return}
  if(!casesById.has(id))throw new RangeError('Unknown pathology '+id);
  activeDisease=casesById.get(id)}
function pathOn(id){
  return activeDisease!==null&&(activeDisease.id===id||!!activeDisease.members&&activeDisease.members.includes(id))}
