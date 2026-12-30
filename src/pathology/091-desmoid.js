// One tumor at two sites. Matching findings share an ID and a field width, and
// compareSite takes the reader from one to the other. The mesenteric tumor also
// belongs to familial adenomatous polyposis.
const shared={type:'Tumors',system:'Musculoskeletal',sex:0,compareGroup:'desmoid',stains:['beta-catenin']},
  terms='desmoid tumor desmoid-type fibromatosis aggressive fibromatosis deep fibromatosis DF CTNNB1 beta catenin Wnt spindle cell ';
const widths={'desmoid-overview':62000,fascicles:5200,'spindle-cells':360,'gaping-vessels':1200,'infiltrating-edge':4800,'trapped-muscle':1200,'nuclear-beta-catenin':360};
const at=(id,x,y,t,s,more)=>({id,x,y,w:widths[id],pl:1,t,s,...more});
register([
  {...shared,id:'desmoid',name:'Desmoid fibromatosis of the abdominal wall',short:'Desmoid of the abdominal wall',detail:'Sporadic',compareLabel:'Abdominal wall',compareSite:'Abdominal wall',
    aliases:terms+'rectus abdominis sheath pregnancy postpartum trapped skeletal muscle',
    summary:'A desmoid tumor grows between the fibers of the rectus abdominis in a young woman. Follow its uniform spindle cells from the long fascicles in the middle to the trapped muscle at the edge, then check β-catenin. The site buttons lead to the matching findings in the mesentery.',
    quiz:{answer:'Desmoid fibromatosis',ask:['trapped-muscle','infiltrating-edge'],accept:['Aggressive fibromatosis'],near:['Fibromatosis'],
      wrong:['lgfms','Nodular fasciitis','Leiomyosarcoma','Dermatofibrosarcoma protuberans'],
      history:'A 31-year-old woman has a firm lump in the abdominal wall that has grown slowly since the birth of her child last year.',
      click:[
        {at:'trapped-muscle',find:'a trapped muscle fiber',clue:'Look for a bright pink band that narrows to a point.'}]},
    stops:[
      at('desmoid-overview',-86,764,'Rectus abdominis','A pale mass about 5 cm long lies in the rectus abdominis below the umbilicus, with the skin on the left. The sheath bows around it and the muscle fans out at both ends. Choose Mesentery to see the same tumor among loops of ileum.',{h:70000,site:'Desmoid fibromatosis'}),
      at('fascicles',-86.2,764,'Long, sweeping fascicles','Broad bundles of spindle cells sweep in several directions and curve into one another without a border. Pink collagen fills the space between the cells. A few areas are paler and myxoid.'),
      at('spindle-cells',-84.0965,763.757,'Uniform spindle cells','Slender nuclei with tapered ends lie parallel in wavy collagen, at fairly even distances. They vary little in size and chromatin. Marked pleomorphism or dark, crowded nuclei would suggest a sarcoma.'),
      at('gaping-vessels',-90.078,750.675,'Thin-walled vessels','Small vessels stand open along the fascicles. Their walls are little more than a row of flat endothelial cells, and a pale rim of loose collagen surrounds several of them.'),
      at('infiltrating-edge',-86.5,745,'Between the muscle fibers','The tumor has no capsule. At its upper end it spreads the muscle fibers apart and interrupts many of them. Extensions like these make the edge hard to judge at surgery.'),
      at('trapped-muscle',-86.215,782.8,'Trapped muscle fibers','Single skeletal muscle fibers thin out and end in points among the spindle cells. Several keep rows of small dark nuclei. Such remnants can be mistaken for multinucleated tumor cells.'),
      at('nuclear-beta-catenin',-85.752,747.698,'Nuclear β-catenin','Most spindle cell nuclei are brown. The nuclei of the muscle fibers and of the mast cells stay blue. In about one in five sporadic tumors nuclear staining is absent, so a negative result does not exclude the diagnosis.',{stain:'beta-catenin'})
    ]},
  {...shared,id:'desmoid-mesentery',name:'Desmoid fibromatosis of the mesentery',short:'Mesenteric desmoid',detail:'Associated with FAP',compareLabel:'Mesentery',compareSite:'Mesentery',
    aliases:terms+'mesenteric fibromatosis intra-abdominal small intestine ileum Gardner syndrome FAP APC keloid staghorn vessels',
    summary:'A desmoid tumor in the mesentery displaces two loops of ileum, surrounds small vessels and grows into the muscle coat of one loop. About half of the desmoid tumors in familial adenomatous polyposis (FAP) lie within the abdomen, often after colectomy. The site buttons lead to the matching findings in the abdominal wall.',
    quiz:{answer:'Desmoid fibromatosis',ask:['trapped-muscle','gaping-vessels'],accept:['Aggressive fibromatosis','Mesenteric fibromatosis'],near:['Fibromatosis'],
      wrong:['Gastrointestinal stromal tumor','Sclerosing mesenteritis','Leiomyosarcoma','Inflammatory myofibroblastic tumor'],
      history:'A 29-year-old woman has cramping abdominal pain. CT shows a solid mass in the mesentery of the small intestine.',
      click:[
        {at:'gaping-vessels',find:'an open, branching vessel',parts:['Desmoid fibromatosis · vessel lumen','Desmoid fibromatosis · vessel wall','Desmoid fibromatosis · endothelial cell'],clue:'Look for a clear, angular space with a very thin wall and a few red cells.'}]},
    stops:[
      at('desmoid-overview',-49.5,804,'Mesentery of the ileum','A pale mass about 4 cm across fills the mesentery. Two loops of ileum have been pushed apart and down, and the arteries and veins that led to them now run through the tumor. Select Normal to see where the loops were.',{h:70000,site:'Mesenteric desmoid'}),
      at('fascicles',-51.9,805.88,'Fascicles and pale stroma','Fascicles fan out and curve around patches of pale, myxoid stroma. Open vessels are more numerous and wider than in most tumors of the abdominal wall.'),
      at('spindle-cells',-50.188,800.0915,'Uniform spindle cells','Small tapered nuclei with even chromatin lie parallel in wavy collagen, without crowding. Sporadic tumors of the abdominal wall have the same cells.'),
      at('gaping-vessels',-47.95,815.025,'Gaping, branching vessels','Wide, crooked vessels with pointed branches stand open in the collagen. Their walls are thin for their size. These staghorn shapes are more common in mesenteric desmoids and can suggest a solitary fibrous tumor.'),
      at('infiltrating-edge',-49.4,822.2,'Into the mesenteric fat','Tumor runs along the septa and between the fat cells, and leaves single cells and small groups behind. On gross examination such a mass can look well circumscribed.'),
      at('trapped-muscle',-36.338,814.458,'Growth into the muscle coat','Tumor has crossed the serosa of the ileum. Pale strands part the outer coat of smooth muscle into islands and reach the inner coat. The submucosa is intact. A mass attached to the bowel wall like this can be mistaken for a gastrointestinal stromal tumor (GIST).'),
      at('nuclear-beta-catenin',-36.6265,814.615,'Nuclear β-catenin','Most tumor nuclei are brown, while those in the islands of smooth muscle stay blue. Both this tumor and GIST can stain for CD117. Nuclear β-catenin favors desmoid fibromatosis.',{stain:'beta-catenin'}),
      at('keloid-like-collagen',-41.5505,794.7325,'Keloid-like collagen','Glassy, bright pink fibers lie between the spindle cells. Compare their width with the fine, wavy collagen around them. This pattern is also more common in the mesentery.',{w:1200})
    ]}
]);
