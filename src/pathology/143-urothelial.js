// One disease at four sites. Every site has the same findings at the same
// field widths, each with its own place on the slide. compareSite tells the
// viewer to take the reader to the matching finding rather than keep the field.
const shared={type:'Tumors',system:'Urinary',sex:1,compareGroup:'urothelial',stains:['gata3','ck7','ck20','p53']},
  terms='transitional cell carcinoma TCC UC urothelial cancer invasive high-grade papillary carcinoma in situ CIS flat GATA3 CK7 CK20 p53 ';
const widths={'uc-overview':42000,'uc-wall':6000,'uc-papillary':1500,'uc-cells':300,'uc-lamina':2400,'uc-muscle':1800,'uc-deep':2600,'uc-mimic':900};
const at=pl=>(id,x,y,t,s,more)=>({id,x,y,w:widths[id],pl,t,s,...more});
const front=at(0),side=at(1);
register([
  {...shared,id:'uc-pelvis',name:'Urothelial carcinoma of the renal pelvis',short:'Renal pelvis carcinoma',compareLabel:'Pelvis',compareSite:'Renal pelvis',
    detail:'Extends into the kidney',
    aliases:terms+'UTUC upper tract pyelocalyceal kidney calyx papilla collecting duct spread sinus fat pT3',
    summary:'A high-grade papillary tumor crosses the thin wall of the renal pelvis into sinus fat and kidney. Compare true invasion with carcinoma in situ in the collecting ducts. The site buttons lead to the matching finding in the ureter, bladder and male urethra.',
    stops:[
      front('uc-overview',71,745,'Renal pelvis','A papillary tumor projects into the renal pelvis just below a papilla. Its base has replaced the wall and extends into the kidney. Choose another site to follow the same carcinoma through a different wall.',{h:30000,site:'Urothelial carcinoma',at:[72.4,747]}),
      front('uc-wall',70.5,752.6,'A thin wall','The uninvolved pelvis below the tumor is about 1 mm thick. Lamina propria, a narrow band of muscle and adventitia separate the lumen from sinus fat. Compare the bladder at this magnification.'),
      front('uc-papillary',72,747.6,'Fused papillae','Slender cores with congested capillaries branch through broad sheets of carcinoma. Neighboring papillae have fused, leaving a few narrow clefts.'),
      front('uc-cells',72,747.6,'High-grade nuclei','Nuclei vary in size, shape and chromatin, and the cells no longer mature toward the surface. Look for mitoses and shrunken, red apoptotic cells.'),
      front('uc-lamina',74.4,746.3,'Loss of the wall','Broad, irregular nests in scar have replaced the lamina propria and muscle. The pockets of fat among them belong to the renal sinus.'),
      front('uc-muscle',76.35,743.7,'Sinus fat beneath a calyx','The muscle at the top belongs to the adjoining calyx. Tumor has crossed the pelvic wall nearby and spreads through the sinus fat beneath it. At the left, small clusters reach the muscle from outside. Tumor in this fat is pT3.'),
      front('uc-deep',77.8,745.3,'Into the kidney','Nests and thin cords cross scarred medulla and approach the glomeruli. Trapped tubules narrow and close at their ends. Invasion of the renal parenchyma is also pT3.'),
      front('uc-situ',77.4,740,'Carcinoma in situ on the papilla','Flat carcinoma covers the papilla and extends down several collecting ducts. The ducts keep their course and the medulla between them is unchanged. Such spread alone does not count as renal invasion.',{w:4500,site:'Carcinoma in situ'}),
      front('uc-mimic',76,739.8,'Collecting ducts filled with carcinoma','Large dark nuclei replace the lining of the ducts and nearly close their lumens. The contours are smooth, and the adjacent loops and vessels run undisturbed. Compare the ragged nests and scar in the invasive tumor.'),
      front('uc-marker',77.8,739.52,'CK20 where the carcinoma ends','CK20 marks the carcinoma and stops where normal collecting duct cells take over. Normal ducts also stain for CK7 and GATA3, so those markers cannot show this border.',{w:420,stain:'ck20'}),
      front('uc-fornix',78.4,741.8,'From papilla to calyx','Over the papilla the lining rests almost directly on the medulla. Beyond the bend, lamina propria and muscle appear beneath it. Invasion through the lining of a papilla therefore enters the kidney at once.',{w:1500})
    ]},
  {...shared,id:'uc-ureter',name:'Urothelial carcinoma of the ureter',short:'Ureteral carcinoma',compareLabel:'Ureter',compareSite:'Ureter',
    detail:'Extends into fat',
    aliases:terms+'UTUC upper tract ureteral ureteric obstruction hydroureter dilated von Brunn nests periureteral fat pT3',
    summary:'A high-grade papillary tumor obstructs the left ureter and crosses its whole wall into periureteral fat. Benign von Brunn nests in the opposite wall show a pattern that can imitate invasion.',
    stops:[
      front('uc-overview',52,800,'Left ureter','A papillary tumor fills the ureter and breaks through one side of its wall into fat. The ureter above it is dilated.',{h:36000,site:'Urothelial carcinoma',at:[50.4,803]}),
      front('uc-wall',54.6,793.5,'A narrow muscular tube','Just above the tumor the wall measures about 1.4 mm. A thin lamina propria lies directly on longitudinal and circular muscle. With no muscularis mucosae here, smooth muscle around tumor is muscularis propria.'),
      front('uc-papillary',49.6,803.4,'Branching papillae','Follow the thin vascular cores through the thick epithelium. Papillae have fused into sheets around small, irregular spaces.'),
      front('uc-cells',50.4,803,'High-grade nuclei','Large and small nuclei crowd both sides of a vascular core. Look for mitoses at several levels of the epithelium and for red apoptotic cells.'),
      front('uc-lamina',52,802.4,'Base of the tumor','The papillae and their slender cores lie on the left. On the right, broad nests pass between blocks of surviving muscle. No layer of lamina propria remains between the two.'),
      front('uc-muscle',51.6,806.5,'Muscularis propria','Nests cut through the longitudinal and circular muscle at the edge of the tumor. Scar and lymphocytes replace the fibers around them. Invasion that stops in this layer is pT2.'),
      front('uc-deep',54.5,801.7,'Periureteral fat','Rounded nests and thin cords extend past the last pale remnants of muscle and adventitia. Dense collagen and spindle cells surround them. Tumor in periureteral fat is pT3.'),
      front('uc-situ',49.9,809,'Flat carcinoma at the margin','Below the tumor, flat high-grade carcinoma ends beside normal urothelium. Compare the large dark nuclei with the small even nuclei and the row of umbrella cells.',{w:900}),
      front('uc-mimic',47.55,799.65,'Von Brunn nests','Round, smooth nests lie at an even depth in the lamina propria opposite the tumor. Their nuclei match the normal surface and the stroma around them is unchanged. In a small biopsy such nests can be mistaken for invasion.'),
      front('uc-marker',54.5,801.7,'GATA3 in the deepest nests','GATA3 stains most tumor nuclei in the fat and supports a urothelial origin. Fibroblasts and fat cells are negative.',{w:1100,stain:'gata3'}),
      front('uc-dilated',57.5,778,'Dilated ureter above the tumor','Obstruction has widened the lumen and flattened the folds. Switch to Normal to compare the caliber.',{w:9000})
    ]},
  {...shared,id:'uc-bladder',name:'Urothelial carcinoma of the bladder',short:'Bladder carcinoma',compareLabel:'Bladder',compareSite:'Bladder',
    detail:'With carcinoma in situ',
    aliases:terms+'bladder cancer MIBC muscle-invasive detrusor muscularis propria perivesical fat pT3a TURBT denuding cystitis clinging von Brunn nests cystitis cystica urine cytology',
    summary:'A high-grade papillary tumor invades the detrusor and reaches the surrounding fat. Separate flat carcinoma in situ lies on the floor of the bladder. Trace both, then compare the same carcinoma in the renal pelvis, ureter and male urethra.',
    stops:[
      front('uc-overview',3,881,'Urinary bladder','A papillary tumor grows from the dome through the thick detrusor into fat. Flat carcinoma in situ on the floor of the bladder is almost invisible at this power.',{h:33000,site:'Urothelial carcinoma',at:[9.5,872]}),
      front('uc-wall',3.6,870,'A thick wall','Beside the tumor, interlacing bundles of detrusor extend beyond the top of the field. Lamina propria with thin strands of muscularis mucosae fills the folds beneath the urothelium. Compare the narrow muscle of the ureter and renal pelvis.'),
      front('uc-papillary',9,874,'Papillae on vascular cores','Long cores with congested capillaries support thick sheets of carcinoma. Clefts mark the spaces between neighboring papillae.'),
      front('uc-cells',9.4,874.4,'High-grade nuclei','The nuclei differ in size, shape and chromatin on both sides of the core. Mitoses occur throughout the epithelium, and there is no row of umbrella cells.'),
      front('uc-lamina',9.2,870.8,'Lamina propria','The smooth outlines of the papillae give way to branching nests in dense collagen. Tumor confined to the lamina propria is pT1.'),
      front('uc-muscularis-mucosae',4.67,869.204,'Muscularis mucosae and detrusor','Thin, frayed strands of muscularis mucosae lie in the lamina propria beside a large vein. Detrusor, at the top, forms thick bundles with smooth contours. The nests among the strands are still pT1. In a small biopsy, strands like these do not show that detrusor was sampled.',{w:1900}),
      front('uc-muscle',7,868.6,'Detrusor muscle','Tumor spreads between large bundles of detrusor and isolates some of them. Look for spindle cells and lymphocytes around the nests. Invasion of the detrusor is pT2.'),
      front('uc-deep',11,865.9,'Fat around the bladder','Small nests in scar lie among fat cells beyond the last muscle bundles. Microscopic extension into perivesical fat is pT3a.'),
      front('uc-situ',-3.4,890.85,'Flat carcinoma in situ','Crowded dark nuclei replace the full thickness of a flat lining. Dilated vessels and inflammation lie beneath it, and such areas can look red at cystoscopy.',{w:900,site:'Carcinoma in situ'}),
      front('uc-mimic',-2.3,891.08,'Carcinoma in a von Brunn nest','Carcinoma in situ extends from the surface into a von Brunn nest. The nest keeps a smooth contour, so this remains in situ disease. Compare the irregular nests in the detrusor.'),
      front('uc-marker',-1.25,891.03,'CK20 where carcinoma in situ begins','CK20 fills the carcinoma from base to surface on the left. In the normal urothelium on the right it is limited to umbrella cells. Switch to p53, which also changes at this border.',{w:420,stain:'ck20'}),
      front('uc-denuded',-5.4,890.38,'Denuded surface','Poorly cohesive tumor cells have come away. A few still cling to the basement membrane, singly or in short rows. The loose cells can appear in urine cytology. When a biopsy looks inflamed and bare, search its edges and any nests for carcinoma.',{w:500}),
      front('uc-benign-nest',-0.5,891.15,'Benign von Brunn nest','This nest beneath normal urothelium has small even nuclei and a central space, the pattern of cystitis cystica. Compare its cells with those of the involved nest.',{w:420})
    ]},
  {...shared,id:'uc-urethra',name:'Urothelial carcinoma of the male urethra',short:'Urethral carcinoma',compareLabel:'Urethra',compareSite:'Male urethra',
    detail:'Bulbar urethra',
    aliases:terms+'urethral cancer bulbar bulb prostatic urethra prostatic ducts corpus spongiosum erectile tissue tunica albuginea pT2',
    summary:'A high-grade papillary tumor of the bulbar urethra invades the corpus spongiosum. Separate carcinoma in situ lines the prostatic urethra and extends into a prostatic duct. Squamous cell carcinoma is another important diagnosis in this part of the urethra.',
    stops:[
      side('uc-overview',-52,906,'Male urethra','This sagittal section follows the urethra through the prostate and into the penis. A papillary tumor narrows the bulbar urethra. Carcinoma in situ lies higher up, in the prostatic urethra.',{h:32000,site:'Urothelial carcinoma',at:[-58.9,911.8]}),
      side('uc-wall',-54.6,911.2,'Erectile tissue beneath the lining','Vascular spaces of the corpus spongiosum begin just below a thin lamina propria. They take the place of the muscle coat found at the other sites. Tunica albuginea and skeletal muscle lie above.'),
      side('uc-papillary',-59.1,911.9,'Papillary surface','Broad, fused papillae border the narrowed lumen. Small congested vessels run through their cores.'),
      side('uc-cells',-58.6,911.6,'High-grade nuclei','Crowded nuclei vary in size and chromatin. Mitoses are easy to find. Look for keratin or intercellular bridges before calling a urethral tumor squamous. None are present here.'),
      side('uc-lamina',-58.7,910.7,'Beneath the papillae','Tumor extends from the bases of the papillae into scar as irregular nests. The first vascular spaces of the corpus spongiosum appear at the top right.'),
      side('uc-muscle',-58.1,910.2,'Corpus spongiosum','Nests and cords grow between vascular spaces filled with blood. Scar and inflammation narrow the spaces closest to the tumor. Invasion of the corpus spongiosum is pT2.'),
      side('uc-deep',-57.2,908.9,'Tunica albuginea spared','The deepest nests end within the corpus spongiosum. Open vascular spaces and the tunica albuginea separate them from the tissue above. Invasion of the corpus cavernosum would be pT3.'),
      side('uc-situ',-41.3,897,'Carcinoma in situ of the prostatic urethra','Flat carcinoma lines the prostatic urethra and turns into a prostatic duct. The surrounding glands and fibromuscular stroma are normal.',{w:4500,site:'Carcinoma in situ'}),
      side('uc-mimic',-40.6,897.3,'Carcinoma within a prostatic duct','High-grade cells replace the lining of the duct, with necrotic debris in its lumen. The outline stays smooth and the stroma shows no reaction. Growth out of the duct into prostatic stroma would be pT2.'),
      side('uc-marker',-41,897.2,'p53 in the duct','Strong p53 staining marks nearly every tumor nucleus. The debris, stroma and nearby prostatic glands are unstained.',{w:1300,stain:'p53'})
    ]}
]);
