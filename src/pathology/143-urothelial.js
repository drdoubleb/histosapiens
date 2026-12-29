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
    quiz:{answer:'Urothelial carcinoma',ask:['uc-papillary','uc-deep'],wrong:['rcc','prcc','Squamous cell carcinoma','Pyelonephritis'],
      history:'A 69-year-old man has blood in his urine. CT shows a mass in the left renal pelvis.'},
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
    quiz:{answer:'Urothelial carcinoma',ask:['uc-papillary','uc-muscle'],wrong:['Squamous cell carcinoma','Fibroepithelial polyp','Endometriosis','Ureteritis cystica'],
      history:'A 71-year-old man has blood in his urine and a swollen left kidney. A mass blocks the left ureter.'},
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
    quiz:[
      {answer:'Urothelial carcinoma',ask:['uc-papillary','uc-muscle','uc-lamina'],wrong:['Squamous cell carcinoma','Cystitis glandularis','Nephrogenic adenoma','pca'],core:true,
        history:'A 70-year-old man who used to smoke has painless blood in his urine.',
        click:[
          {at:'uc-muscularis-mucosae',find:'the muscularis mucosae',w:2600,clue:'Look for thin, wavy strands of muscle in the lamina propria. The detrusor lies deeper.'}]},
      {answer:'Urothelial carcinoma in situ',tells:'carcinoma',ask:['uc-situ','uc-marker'],wrong:['Cystitis cystica','Interstitial cystitis','Squamous metaplasia','Nephrogenic adenoma'],core:true,
        history:'A 66-year-old man has urgency and burning, but his urine cultures are negative. Cystoscopy shows a red patch in the bladder.',
        click:[
          {at:'uc-benign-nest',find:'a von Brunn nest',parts:['Von Brunn nest','Von Brunn nest · lumen'],w:900,clue:'Look for a smooth, rounded nest of bland urothelium beneath the surface.'}]}],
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
    detail:'Extends into the prostate',
    aliases:terms+'urethral cancer prostatic urethra prostate prostatic stroma prostatic ducts pT2',
    summary:'A high-grade papillary tumor of the prostatic urethra invades the stroma between benign prostatic glands. Separate carcinoma in situ lines the opposite wall and extends into a prostatic duct. Carcinomas farther along the urethra, in the bulb and penis, are more often squamous.',
    quiz:{answer:'Urothelial carcinoma',ask:['uc-papillary','uc-muscle'],wrong:['pca','Squamous cell carcinoma','Condyloma acuminatum','Benign prostatic hyperplasia'],
      history:'A 74-year-old man has blood in his urine and a weak stream. Cystoscopy shows a growth in the prostatic urethra.'},
    stops:[
      side('uc-overview',-43,895.5,'Male urethra','This sagittal section follows the urethra from the bladder through the prostate. A papillary tumor on the front wall nearly fills the lumen and spreads into the gland. Carcinoma in situ lines the back wall just below it.',{h:32000,site:'Urothelial carcinoma',at:[-41.9,890.5]}),
      side('uc-wall',-44,896.9,'Glands beneath a thin lining','Below the tumor the lamina propria is only about 0.2 mm thick and blends with the fibromuscular stroma. The first prostatic glands lie less than 1 mm from the lumen. Invasion passes from the lamina propria straight into the prostate.'),
      side('uc-papillary',-39.6,890.8,'Papillary surface','Broad papillae with slender, congested cores have fused into sheets. A narrow space separates them from the normal lining of the back wall.'),
      side('uc-cells',-39.7,890.55,'High-grade nuclei','Crowded nuclei vary in size and chromatin. Mitoses are easy to find. Look for keratin or intercellular bridges before calling a urethral tumor squamous. None are present here.'),
      side('uc-lamina',-42.9,893.7,'Lamina propria','At the lower edge of the tumor, small nests have entered the lamina propria. Scar and lymphocytes surround them, and the first glands lie just behind. Tumor confined to this layer is pT1.'),
      side('uc-muscle',-43.6,889.4,'Prostatic stroma','Nests and cords cross the fibromuscular stroma between glands that keep their two rows of nuclei. Some glands are slightly flattened. Invasion of the prostatic stroma is pT2.'),
      side('uc-deep',-44.6,888.6,'The deepest nests','Small clusters in scar lie among the glands on the right. The glands and stroma on the left are normal. About 3 mm of prostate separate the tumor from the capsule, and growth beyond the capsule would be pT3.'),
      side('uc-situ',-41.3,897,'Carcinoma in situ of the back wall','Flat carcinoma lines the urethra just below the tumor and turns into a prostatic duct. The surrounding glands and fibromuscular stroma are normal.',{w:4500,site:'Carcinoma in situ'}),
      side('uc-mimic',-40.6,897.3,'Carcinoma within a prostatic duct','High-grade cells replace the lining of the duct, with necrotic debris in its lumen. The outline stays smooth and the stroma shows no reaction. Growth out of the duct into prostatic stroma would be pT2. Compare the ragged nests of the invasive tumor.'),
      side('uc-marker',-43.6,889.4,'GATA3 between benign glands','GATA3 stains most nuclei in the nests and leaves the prostatic glands almost clear. High-grade prostatic adenocarcinoma can look similar with H&E and is rarely positive.',{w:1300,stain:'gata3'}),
      side('uc-duct-end',-37.75,896.35,'p53 where the carcinoma ends','Strong p53 staining follows the carcinoma past a fork of the duct and stops where two even rows of normal nuclei take over. The normal lining is negative.',{w:1100,stain:'p53'})
    ]}
]);
