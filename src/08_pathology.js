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
    aliases:'colorectal cancer carcinoma CRC liver hepatic brain cerebral lymph node metastases tumour tumor budding',
    summary:'Trace the change from dysplastic tubules at the surface to small infiltrating nests at the deep edge. Compare the primary with its metastases.',
    stops:[
      {t:"Transverse colon primary",site:"Colon primary",x:-57,y:673,w:31000,pl:1,
        s:"An ulcerated mass interrupts the bowel wall. Follow its irregular outer edge through the taenia coli into mesocolic fat."},
      {t:"Adenomatous shoulder",x:-61.39,y:677.7,w:1520,pl:1,
        s:"Residual adenoma lines the raised edge of the ulcer. Compare the crowded dysplastic tubules near the lumen with the irregular glands beneath them."},
      {t:"Well-formed invasive glands",x:-60.51,y:677.693,w:750,pl:1,
        s:"Beneath the adenoma, separate glands of unequal size lie at different angles in reactive stroma. Many still have a recognizable lumen."},
      {t:"Invasive glands",x:-56.844,y:672.466,w:610,pl:1,
        s:"Crowded, dark nuclei line irregular glands in a desmoplastic stroma. Several lumina contain granular debris and nuclear fragments, the “dirty necrosis” of colorectal adenocarcinoma."},
      {t:"Cribriform growth",x:-56.5,y:675.7,w:840,pl:1,
        s:"Near the center of the mass, fused glands form broad sheets of malignant epithelium. Look for several punched-out lumina with no stroma between them."},
      {t:"Invasive front",x:-51.433,y:671.561,w:900,pl:1,
        s:"At this deep edge, fewer tumor cells form recognizable glands. Small nests and isolated buds infiltrate the fibrous stroma."},
      {t:"Tumor budding",x:-51.218,y:671.491,w:182,pl:1,
        s:"Look for a cluster of four malignant cells near the center. A tumor bud is an isolated cell or a cluster of up to four cells at the invasive front."},
      {t:"Middle colic nodes",site:"Nodal metastasis",x:-52.45,y:664.9,w:8500,pl:1,
        s:"Metastatic carcinoma replaces part of a draining lymph node. The darker rim of residual lymphoid tissue helps outline the deposit."},
      {t:"Nodal cribriform growth",x:-51.16,y:665.857,w:1250,pl:1,
        s:"Separate glands give way to fused groups with small punched-out spaces. Compare these with the cribriform areas of the primary."},
      {t:"Second middle colic node",site:"Second nodal metastasis",x:-44.5,y:656.47,w:4250,pl:1,
        s:"Farther along the middle colic vessels, this smaller deposit has more well-formed, open glands. Zoom in to compare them with the first node."},
      {t:"Liver metastasis",site:"Larger liver metastasis",x:-93,y:578,w:22200,pl:0,
        s:"Portal drainage helps explain the frequency of liver spread. A rim of viable tumor with many open glands surrounds central necrosis in this larger deposit."},
      {t:"Second liver metastasis",site:"Smaller liver metastasis",x:-118,y:637,w:16500,pl:0,
        s:"The smaller deposit is more poorly differentiated. Dark solid areas alternate with cribriform growth and scattered glands. The next two fields compare the deposits at the same power."},
      {t:"Liver · gland-forming rim",x:-96.169,y:579.865,w:1250,pl:0,
        s:"In the larger deposit, elongated nuclei line well-formed glands. Some lumina are open and others contain granular debris and nuclear fragments."},
      {t:"Liver · poorly differentiated nests",x:-114.93,y:636.208,w:1250,pl:0,
        s:"In the smaller deposit, fibrous stroma separates solid nests. Look for rounded, disordered nuclei and few recognizable lumina. Compare with the invasive front of the primary."},
      {t:"Brain metastasis",site:"Brain metastasis",x:40.2,y:43.6,w:11300,pl:0,
        s:"A rounded deposit straddles the cerebral grey–white junction. Brain involvement is uncommon in colorectal cancer."},
      {t:"Brain · fused glands",x:41.415,y:43.473,w:1250,pl:0,
        s:"Look for irregular glands containing dirty necrosis beside cribriform sheets. Both patterns recur in the primary and in the other deposits."}
    ]},
  {id:'adenoma',name:'Tubular adenoma',short:'Adenoma',type:'Tumors',system:'Digestive',detail:'Colon',
    aliases:'tubular adenomas colonic adenomatous polyps colorectal low grade dysplasia benign neoplasm',
    summary:'Two adenomas in the descending colon show low-grade dysplasia. Compare their shapes and the orderly relationship of the glands to the underlying wall.',
    stops:[
      {t:"Pedunculated adenoma",site:"Pedunculated adenoma",x:124,y:745,w:10500,pl:0,
        s:"Follow the stalk from the polyp head to the colonic mucosa. The dysplastic glands stay within the mucosa."},
      {t:"Stalk to head",x:122.35,y:745.19,w:3850,pl:0,
        s:"Follow the short, evenly spaced crypts on both sides of the stalk. Where the head flares outward, the lining changes to crowded dysplastic tubules."},
      {t:"Crowded tubules",x:124.41,y:744.7,w:850,pl:0,
        s:"In the head, a cut across the tubules shows round and oval gland profiles. Only narrow strips of lamina propria separate them."},
      {t:"Low-grade dysplasia",x:126.38,y:744.7,w:240,pl:0,
        s:"Dark, elongated nuclei lie at staggered heights. They retain basal polarity. Look for occasional pale goblet cells among the dysplastic cells."},
      {t:"Sessile adenoma",site:"Sessile adenoma",x:132,y:757.5,w:7700,pl:0,
        s:"This adenoma sits on a broad base. Compare its crowded glands with the parallel crypts of the adjacent mucosa."}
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
    summary:'This case combines glomerular injury, patchy inflammation of sun-exposed skin and vegetations on the mitral valve.',
    stops:[
      {t:"Proliferative lupus nephritis",site:"Lupus nephritis",x:-100.377,y:752.146,w:340,pl:0,
        s:"Compare the crowded tuft with a normal glomerulus. Extra cells narrow the capillary lumina. Many glomeruli in both kidneys are involved."},
      {t:"Wire loops",x:-100.3763,y:752.1373,w:112,pl:0,
        s:"Bulky subendothelial deposits thicken the capillary walls into pink wire loops. In some loops, hyaline material fills the lumen."},
      {t:"Forearm · interface dermatitis",site:"Interface dermatitis",x:271,y:696,w:760,pl:0,
        s:"Follow lymphocytes along the wavy epidermal junction and around small vessels. This photosensitive pattern affects both forearms and the bridge of the nose. Other patients have more widespread disease."},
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
        s:"Two growths descend from the nasal epidermis. Compare the larger, deeply lobulated lesion with the smaller one farther down the slope."},
      {t:"Lobules and a keratin plug",x:-108.81,y:134.97,w:2440,pl:1,
        s:"A keratin plug dips into the growth from the surface. Follow the epidermal connection into the irregular lobules, separated by septa of dermis."},
      {t:"Outer root sheath differentiation",x:-108.56,y:135.54,w:420,pl:1,
        s:"Compare the polygonal clear cells with the pink whorl of compact keratin. A peripheral palisade of darker cells sits on a thick basement membrane."},
      {t:"Desmoplastic trichilemmoma",x:-110.67,y:137.06,w:1420,pl:1,
        s:"In this smaller lesion, bland epithelial strands extend into dense pink stroma. Look for the typical clear cells at the periphery."}
    ]},
  {id:'papilloma',name:'Oral papillomatosis',short:'Oral papules',type:'Individual lesions',system:'Oral cavity',
    aliases:'oral papilloma oral papillomas mucosa mouth tongue hard palate Cowden PTEN',
    stops:[
      {t:"Tongue papules",site:"Tongue papules",x:-60,y:160,w:7400,pl:1,
        s:"Several rounded papules merge on the dorsal tongue. Compare their lobulated surfaces with the slender filiform papillae on either side."},
      {t:"Branching papillary cores",x:-61.32,y:159.37,w:1260,pl:1,
        s:"A row of basal cells follows the branching connective tissue cores. Look for capillary loops and flattened squamous cells near the surface."},
      {t:"Capillary loop",x:-61.342,y:159.376,w:310,pl:1,
        s:"Follow the red cells in the small capillary that loops near the tip of this papillary core."},
      {t:"Hard palate papule",site:"Palatal papule",x:-69.45,y:158.18,w:5700,pl:1,
        s:"Compare this low, broad-based papule with the taller projections on the tongue. Dense fibrous tissue supports its surface."},
      {t:"Palatal rete ridges",x:-69.83,y:158.66,w:1020,pl:1,
        s:"Follow the irregular epithelial ridges into the fibrous core. The surface has a thicker layer of keratin with scattered retained nuclei."}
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
