function ovCase(c,intro,fields,other=false){
  return {...c,type:'Tumors',system:'Female reproductive',sex:0,
    compareGroup:other?'ovarian-other':'ovarian-epithelial',
    stops:[
      {id:other?'right-ovarian-mass':'right-ovary',t:'Right ovarian mass',site:c.short,x:other?-50:-54,y:other?837:836,w:other?43800:52400,...(other?{h:42000}:{}),pl:0,s:intro},
      {id:'residual-ovary',compareId:'slct-capsule',t:'Residual ovary',x:-39.56,y:846,w:4950,pl:0,
        s:'Trace the fibrous rim beside the remaining ovary. Compare the vessels and the large antral follicle to the right with Normal.'},
      ...fields
    ]}
}
function field(id,t,s,x,y,w,stain){
  return {id,t,s,x,y,w,pl:0,...(stain?{stain}:{})}
}
function glandFields(clear){
  const gland=(id,t,s,w,stain)=>field(id,t,s,-53.1021,835.07411,w,stain);
  return [
    gland('ov-glands',clear?'Tubulocystic growth':'Confluent glands',clear?
      'Cysts of varying sizes lie among smaller tubules in dense pink stroma. Switch to EnOC to see how much more closely the glands fit together there.':
      'Irregular glands crowd together and fuse, leaving little stroma between them. Compare the more open spaces and thick pink septa in ovarian clear cell carcinoma (OCCC).',1310),
    gland('ov-cells',clear?'Hobnail cells':'Pseudostratified lining',clear?
      'Find the dark nucleus projecting into the lumen at the center. Follow the lining to see other hobnail cells alternating with cells full of clear cytoplasm.':
      'Follow the dark elongated nuclei. They sit at different heights along the lining of these closely packed glands, much as they do in endometrioid carcinoma of the uterus.',210),
    ...clear?[]:[field('morule','Squamous morule','A rounded whorl of bland spindle cells projects into a gland. Squamous differentiation is a useful clue to endometrioid histology.',-52.8501,834.48611,314)],
    gland('ov-er','Estrogen receptor',clear?
      'The tumor nuclei retain their blue counterstain. Compare the brown nuclei at the same site in EnOC, then look for an internal positive control in the endometriosis nearby.':
      'Most nuclei in the glandular epithelium stain brown. Keep ER selected and switch to OCCC to compare the clear cell lining.',440,'er'),
    gland('ov-napsin','Napsin A',clear?
      'Brown granules cluster in the cytoplasm of the lining cells. The amount varies from cell to cell. Look back at H&E to see their clear cytoplasm.':
      'The glands here lack the granular cytoplasmic staining seen in the clear cell example. Interpret the panel together with the shape of the glands and their lining.',440,'napsin-a'),
    field('endometriosis','Adjacent endometriosis','Look just below the tumor for a cyst with old hemorrhage in the lumen. A band of cellular endometrial stroma follows the folded lining along the upper wall.',-53.92,839.074,1740),
    field('old-blood','Blood and hemosiderin','Find the brown pigment in macrophages near the single layer of endometrial epithelium. Switch to ER to see nuclear staining in the lining and stroma.',-53.92,839.074,430)
  ]
}
function ovLobules(s){return field('slct-lobules','Cellular lobules',s,-54.534,834.79,5680)}
function ovCord(id,t,s){return {...field(id,t,s,-53.1081,834.78011,272),compareId:'sertoli-cords'}}
function ovInhibin(s){return field('inhibin-field','Inhibin α',s,-53.1081,834.78011,380,'inhibin')}
register([
  ovCase({id:'ov-serous',name:'Ovarian serous cystadenoma',short:'Serous cystadenoma',compareLabel:'Serous',stains:['p53'],
    aliases:'benign epithelial ovarian cyst unilocular tubal ciliated',
    summary:'Trace a single cavity around a fold in the wall. Compare its delicate ciliated lining with the branching papillae of a serous borderline tumor.'},
    'Start at the left edge and follow the fold into this large, single cyst. Its smooth lining surrounds a nearly clear space.',[
      field('cyst-wall','Smooth cyst wall',
        'Look along the upper surface of the pink fibrous wall. The thin purple line follows its gentle curves. Switch to SBT to see papillae growing into the same space.',-57.8,833,2460),
      field('cyst-fold','Fold in the wall',
        'Follow the lining around the blunt tip of the fold. The spaces above and below it belong to the same cavity. Compare the small, separate locule here in the mucinous cystadenoma.',-55.92,833.32,1180),
      field('cyst-lining','Ciliated lining',
        'A single row of uniform nuclei runs beneath the surface. Look for a fine fringe of cilia on some cells, as in the fallopian tube.',-57.8,833,223),
      field('cyst-p53','Sparse nuclear staining',
        'Most nuclei remain blue. Occasional brown nuclei along the lining fit a wild-type p53 pattern. Compare the dense nuclear staining in HGSC.',-57.8,833,540,'p53')
    ]),
  ovCase({id:'ov-mucinous',name:'Ovarian mucinous cystadenoma',short:'Mucinous cystadenoma',compareLabel:'Mucinous',stains:['p53'],
    aliases:'benign epithelial ovarian cyst multilocular mucin septa columnar',
    summary:'Follow the septa between mucin-filled spaces, then find the single row of nuclei beneath the pale mucin in each cell.'},
    'Thin pink septa separate cysts of different sizes. The mucin varies in color from one space to the next.',[
      field('cyst-wall','Septum between locules',
        'Follow the thin purple lining along the upper edge of the pink septum. The next space below it also contains pale mucin.',-57.8,833,2460),
      field('cyst-fold','Small locule',
        'A small cyst occupies a junction between larger spaces. Trace the lining all the way around it. Compare the fold in the serous cystadenoma.',-55.92,833.32,1180),
      field('cyst-lining','Tall mucinous cells',
        'The tall cells contain pale mucin above a single row of dark, oval nuclei. Compare their height and the position of the nuclei with the serous cystadenoma.',-57.8,833,223),
      field('cyst-p53','Scattered positive nuclei',
        'Look near the base of the cells for occasional brown nuclei among many blue ones. This pattern fits wild-type p53.',-57.8,833,540,'p53')
    ]),
  ovCase({id:'sbot',name:'Serous borderline tumor of the ovary',short:'Serous borderline tumor',compareLabel:'SBT',stains:['p53'],
    aliases:'SBT SBOT atypical proliferative serous tumor APST epithelial ovarian low malignant potential papillae',
    summary:'Follow a broad papilla to its smallest branches. Look for epithelial tufts and cell clusters shed into the cyst, with no destructive stromal invasion in this section.'},
    'Branches project from the wall into the cyst. Compare this predominantly cystic tumor with the solid and cystic high-grade serous carcinoma.',[
      field('cyst-wall','Papillary projections',
        'Follow the purple lining up and around the pink cores of the papillae. The epithelium grows toward the lumen. The underlying wall remains intact.',-57.8,833,2460),
      field('branches','Branching papillae',
        'Trace the broad stalk into smaller branches on either side, then into delicate terminal fronds. This hierarchy is typical of a serous borderline tumor.',-56.8,831.4,1950),
      field('sbt-core','Fibrovascular core',
        'Find the red cells in a capillary within the pink core. Several layers of epithelium cover the surface.',-57.93,832.696,387),
      field('cyst-lining','Stratified lining',
        'The nuclei stack up in several rows and vary modestly in size. Compare the single layer in the serous cystadenoma and the much greater atypia in HGSC.',-57.8,833,223),
      field('tufts','Detached epithelial tufts',
        'Look for little mounds of epithelium along the surface and small clusters of cells floating free in the lumen.',-57.885,832.807,346),
      field('cyst-p53','Variable nuclear staining',
        'Scattered nuclei stain brown with different intensities. This wild-type p53 pattern contrasts with the strong, uniform staining in this example of HGSC.',-57.8,833,540,'p53')
    ]),
  ovCase({id:'ov-endometrioid',name:'Ovarian endometrioid carcinoma',short:'Endometrioid carcinoma',compareLabel:'EnOC',stains:['p53','er','napsin-a'],
    aliases:'EnOC ovarian endometrioid adenocarcinoma endometriosis squamous morule ER estrogen receptor Napsin A',
    summary:'Compare a low-grade gland-forming carcinoma with ovarian clear cell carcinoma. Both examples have adjacent endometriosis. Look for a squamous morule in the endometrioid glands.'},
    'A largely solid mass expands the right ovary above a blood-filled cyst. Follow the edge down to the remaining ovary on the right.',glandFields(false)),
  ovCase({id:'ov-clear',name:'Ovarian clear cell carcinoma',short:'Ovarian clear cell carcinoma',compareLabel:'OCCC',stains:['p53','er','napsin-a'],
    aliases:'OCCC clear cell adenocarcinoma of ovary ovarian endometriosis hobnail cells Napsin A ER estrogen receptor',
    summary:'Follow a tubulocystic clear cell carcinoma to an adjacent endometriotic cyst. Compare the hobnail cells, Napsin A and ER with the endometrioid example.'},
    'Find the dark blood-filled cyst in the lower part of the right ovarian mass. The paler tissue above it contains small cysts and tubules.',glandFields(true)),
  ovCase({id:'dermoid',name:'Mature cystic teratoma of the ovary',short:'Mature cystic teratoma',compareLabel:'Dermoid',
    aliases:'ovarian dermoid cyst mature teratoma benign germ cell tumor hair sebaceous glands sebum Rokitansky protuberance',
    summary:'Trace a hair follicle to the surface of this dermoid cyst. Look deeper in the mural nodule for respiratory epithelium, fat and cartilage, all mature tissues.'},
    'A large cyst occupies the right ovary. Look for a solid nodule projecting into its lumen from below.',[
      {...field('mural-nodule','Rokitansky protuberance','Start in the fat of the mural nodule. Skin covers the upper surface. A second small cyst and a plate of cartilage lie deeper in the nodule.',-58.1,835.8,12600),h:9800},
      field('skin','Skin lining the cyst','Loose hair shafts and layers of shed keratin lie above the squamous lining. Trace a shaft to a follicle in the wall.',-57.8,833,2460),
      field('epidermis','Keratinizing epithelium','Follow maturation from the basal layer at the bottom through the polygonal spinous cells to a thin granular layer and surface keratin.',-57.8,833.018,420),
      {...field('hair','Pilosebaceous unit','Follow the long axis of the follicle to the cyst. Pale lobules of sebaceous glands open into the side of the follicle.',-56.435,833.605,1840),h:1500},
      field('sebaceous','Sebaceous gland','The dark reserve cells around the edge give way to mature sebocytes with bubbly cytoplasm toward the center of each lobule.',-56.33,833.71,610),
      {...field('deep-cyst','A second lining','Find the smaller cyst in the fat below the skin. A plate of cartilage hugs its lower left side.',-58.43,838.29,4460),h:3600},
      field('respiratory','Respiratory epithelium','The nuclei lie at different levels. Look for pale goblet cells and the fringe of cilia facing the lumen below.',-58.33,837.45,295),
      field('cartilage','Hyaline cartilage','Chondrocytes sit in lacunae within the smooth matrix. Find the fibrous perichondrium along the lower edge.',-59.25,839.77,562)
    ],true),
  ovCase({id:'dysgerminoma',name:'Ovarian dysgerminoma',short:'Dysgerminoma',compareLabel:'Dysgerm.',stains:['oct4','cd117','inhibin'],
    aliases:'ovary dysgerminoma malignant ovarian germ cell tumor OCT4 OCT3/4 KIT CD117',
    summary:'Compare this ovarian germ cell tumor with testicular seminoma. Both have large clear cells, lymphocytes along delicate septa and nuclear OCT3/4 staining.'},
    'A solid lobulated mass fills most of the right ovary. Find the remaining ovarian tissue at the lower right.',[
      ovLobules('Thin pink septa divide broad sheets of cells into irregular lobules. Look for small dark cells along the septa.'),
      ovCord('germ-cells','Large clear cells','Large nuclei with prominent nucleoli sit in abundant clear cytoplasm. Compare their size with the small dark lymphocytes.'),
      field('lymphocytes','Lymphocytes in septa','Follow the thin connective tissue septum through the sheets of germ cells. Small dark lymphocytes cluster along it.',-53.1321,834.46811,440),
      field('dys-oct4','Nuclear OCT3/4','The large germ cell nuclei stain brown. Small lymphocyte nuclei in the septum remain blue.',-53.1321,834.46811,440,'oct4'),
      field('dys-kit','CD117','Compare the accentuation along the cell membrane and the variable cytoplasmic staining with the nuclear pattern of OCT3/4.',-53.1321,834.46811,440,'cd117'),
      ovInhibin('The large germ cells are negative. Compare the cytoplasmic staining in the adult granulosa cell tumor (AGCT).')
    ],true),
  ovCase({id:'agct',name:'Adult granulosa cell tumor of the ovary',short:'Granulosa cell tumor',compareLabel:'AGCT',stains:['inhibin'],
    aliases:'AGCT ovarian adult granulosa cell tumour sex cord stromal microfollicular Call Exner bodies coffee bean grooved nuclei inhibin alpha',
    summary:'Find tiny Call–Exner bodies and longitudinal nuclear grooves in an adult granulosa cell tumor. Compare its microfollicles with Sertoli cords and tubules in the Sertoli–Leydig cell tumor.'},
    'A solid mass expands the right ovary. Follow the lobules to the rim of residual ovary below and to the right.',[
      ovLobules('Fibrous septa separate densely cellular lobules. Zoom in on the tiny pale spaces among the cells.'),
      ovCord('call-exner','Call–Exner bodies','Granulosa cells surround a minute space containing pink material. Compare these microfollicles with the larger cords and tubules in the Sertoli–Leydig cell tumor (SLCT).'),
      field('grooves','Nuclear grooves','Look for a pale line running along the long axis of some oval nuclei. The fold gives them a coffee bean appearance.',-53.1261,834.76811,102),
      ovInhibin('Brown staining varies across the cytoplasm. The pink centers of the microfollicles on H&E remain pale. Compare the unstained germ cells in dysgerminoma.')
    ],true)
]);
