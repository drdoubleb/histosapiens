// Page and tools use the whole catalogue. A rendering worker only needs
// the IDs and which modes use the immunostain counterstain.
function stainLibrary(){
  return new Map([
    ['',{name:'H&E',title:'Hematoxylin and eosin'}],
    ['congo',{name:'Congo red',title:'Congo red in brightfield',
      scope:'Only amyloid deposits take up Congo red in this model.'}],
    ['polarized',{name:'Polarized Congo red',label:'Polarized',title:'Congo red under crossed polarizers',
      scope:'Only amyloid birefringence is modeled.'}],
    ['pas',{name:'PAS',title:'Periodic acid–Schiff with hematoxylin',
      scope:'Basement membranes, mesangial matrix and the brush border of proximal tubules take up the magenta. Modeled in the kidney.'}],
    ['silver',{name:'Jones silver',label:'Silver',title:'Jones methenamine silver with hematoxylin and eosin',
      scope:'Basement membranes and mesangial matrix are black. Immune deposits and amyloid stay unstained. Modeled in the kidney.'}],
    ['igg',{dark:true,name:'IgG',label:'IgG IF',title:'Immunofluorescence for IgG',
      scope:'Deposits in the glomeruli glow. A normal glomerulus stays dark.'}],
    ['iga',{dark:true,name:'IgA',label:'IgA IF',title:'Immunofluorescence for IgA',
      scope:'Deposits in the glomeruli glow. A normal glomerulus stays dark.'}],
    ['c3',{dark:true,name:'C3',label:'C3 IF',title:'Immunofluorescence for complement C3',
      scope:'Deposits in the glomeruli glow. A normal glomerulus stays dark.'}],
    ['em',{reveals:true,name:'EM',title:'Transmission electron microscopy',
      scope:'Modeled in the glomeruli and in thigh muscle cut across. Zoom in for the detail. Other tissue stays as gray as the light microscope shows it.'}],
    // Keep the original public stain ID on shared gout links.
    ['urate',{name:'Compensated polars',label:'Polars',title:'Compensated polarized light · horizontal slow axis',
      scope:'This simulated preparation preserves crystals. Parallel to the horizontal slow axis, urate appears yellow and calcium pyrophosphate appears blue. Only these crystals show birefringence here.'}],
    ['cd61',{ihc:true,name:'CD61',title:'CD61 · megakaryocytes and platelets',
      scope:'Megakaryocytes in marrow and splenic hematopoiesis, and platelets in circulating blood.'}],
    ['reticulin',{name:'Reticulin',title:'Reticulin · silver stain',
      scope:'Silver highlights fibers in marrow, around anterior pituitary acini and between nodules in desmoplastic/nodular medulloblastoma.'}],
    ['abeta',{ihc:true,name:'Amyloid-β',title:'Amyloid-β · extracellular deposits',
      scope:'Plaques in the affected cerebral cortex and hippocampus in this section.'}],
    ['ptau',{ihc:true,name:'Phospho-tau',title:'Phosphorylated tau',
      scope:'Tangles, neuropil threads and dystrophic neurites in the affected cortex and hippocampus.'}],
    ['asyn',{ihc:true,name:'α-Synuclein',title:'α-Synuclein · Lewy bodies and neurites',
      scope:'Aggregated α-synuclein in the brainstem, cortex and hippocampus. The faint synaptic staining seen with some antibodies is left out. Neuromelanin keeps its own brown color.'}],
    ['hpl',{ihc:true,name:'hPL',title:'hPL · human placental lactogen',
      scope:'Cytoplasmic staining in the uterine trophoblast examples.'}],
    ['p63',{ihc:true,name:'p63',title:'p63 · nuclear expression',
      scope:'Nuclear staining in the uterine trophoblast examples.'}],
    ['hcg',{ihc:true,name:'β-hCG',title:'β-hCG · human chorionic gonadotropin',
      scope:'Cytoplasmic staining of selected trophoblast populations in these tissue sections.'}],
    ['p57',{ihc:true,name:'p57',title:'p57 · nuclear expression',
      scope:'Check decidua first, then villous cytotrophoblast and stromal nuclei.'}],
    ['ck7',{ihc:true,name:'CK7',title:'Cytokeratin 7',
      scope:'Cytoplasmic staining in renal tumors, distal tubules, collecting ducts, urothelium and the urothelial carcinomas.'}],
    ['ck20',{ihc:true,name:'CK20',title:'Cytokeratin 20',
      scope:'Modeled in urothelium and its carcinomas only. Normally the umbrella cells alone take up the stain.'}],
    ['gata3',{ihc:true,name:'GATA3',title:'GATA3 · nuclear expression',
      scope:'Nuclei of urothelium and of these carcinomas, with weaker staining of renal collecting ducts. Other cells that express GATA3, such as T cells, are not modeled.'}],
    ['cd117',{ihc:true,name:'CD117',title:'CD117 · KIT',
      scope:'Membrane and cytoplasmic staining in selected renal and germ cell tumors. Weaker staining in cortical tubules and some spermatogonia.'}],
    ['caix',{ihc:true,name:'CAIX',title:'Carbonic anhydrase IX',
      scope:'Membranes in clear cell RCC and clear cell papillary renal cell tumor. Compare the luminal surface.'}],
    ['amacr',{ihc:true,name:'AMACR',title:'AMACR · P504S',
      scope:'Granular cytoplasmic staining in proximal tubules and selected renal tumors.'}],
    ['tfe3',{ihc:true,name:'TFE3',title:'TFE3 · nuclear expression',
      scope:'Strong nuclear staining in this TFE3-rearranged renal carcinoma. Molecular testing confirms the rearrangement.'}],
    ['ini1',{ihc:true,name:'INI1',title:'INI1 (SMARCB1) · nuclear expression',
      scope:'Modeled in the renal medulla. Tubular, stromal and inflammatory nuclei retain INI1. The carcinoma loses it.',
      example:{label:'renal medulla',x:-90.386,y:754.708,zoom:15}}],
    ['prolactin',{ihc:true,reveals:true,name:'Prolactin',title:'Prolactin · lactotrophs',
      scope:'Variable cytoplasmic staining with darker Golgi foci in the prolactinoma. Scattered lactotrophs stain in the anterior pituitary.'}],
    ['gastrin',{ihc:true,reveals:true,name:'Gastrin',title:'Gastrin · G cells',
      scope:'Duodenal gastrinomas and scattered G cells in the gastric antrum and proximal duodenum. The pancreatic tumors in this MEN1 example are negative.',
      example:{label:'antral G cells',x:48.326,y:673.933,zoom:35}}],
    ['calcitonin',{ihc:true,reveals:true,name:'Calcitonin',title:'Calcitonin · thyroid C cells',
      scope:'Scattered normal C cells, C-cell hyperplasia and medullary thyroid carcinoma. Follicular cells do not stain.'}],
    ['chga',{ihc:true,reveals:true,name:'Chromogranin A',label:'CgA',title:'Chromogranin A · neuroendocrine granules',
      scope:'Selected endocrine cells and their tumors in the adrenal medulla, anterior pituitary, pancreas, parathyroids, duodenum and thyroid C-cell population.'}],
    ['hmb45',{ihc:true,name:'HMB-45',title:'HMB-45 · melanocytic differentiation',
      scope:'Patchy granular cytoplasmic staining in the myoid cells of renal angiomyolipoma.'}],
    ['sma',{ihc:true,name:'SMA',title:'Smooth muscle actin · myoid differentiation',
      scope:'Myoid cells and thick vessel walls in renal angiomyolipoma, plus arterioles at the glomerular pole.',
      example:{label:'glomerular arteriole',x:-100.272,y:752.193,zoom:36}}],
    ['beta-catenin',{ihc:true,name:'β-catenin',title:'β-catenin · nuclear localization',
      scope:'Thyroid, bowel lining and desmoid tumors. Normal epithelium stains along the cell membranes. Nuclei stain in most desmoid tumor cells, in cribriform-morular thyroid carcinoma and in colon cancer, most of all at the invasive front. Most adenoma nuclei stay blue.'}],
    ['oct4',{ihc:true,name:'OCT3/4',title:'OCT3/4 · nuclear expression',
      scope:'Tumor nuclei in seminoma, dysgerminoma and embryonal carcinoma, and atypical germ cells in involved seminiferous tubules.'}],
    ['afp',{ihc:true,name:'AFP',title:'Alpha-fetoprotein',
      scope:'Patchy cytoplasmic staining in the yolk sac component. The slide illustrates tissue expression.'}],
    ['inhibin',{ihc:true,name:'Inhibin',title:'Inhibin α',
      scope:'Cytoplasm in sex cord-stromal tumors and selected normal ovarian and testicular cells.'}],
    ['er',{ihc:true,name:'ER',title:'Estrogen receptor',
      scope:'Nuclei in the breast, its carcinomas and their nodal deposits, and in the ovarian endometrioid carcinoma. A minority of normal luminal cells stain. The uterus and other tissues are not modeled.'}],
    ['pr',{ihc:true,name:'PR',title:'Progesterone receptor',
      scope:'Nuclei in the breast, its carcinomas and their nodal deposits. A minority of normal luminal cells stain. The uterus and other tissues are not modeled.'}],
    ['her2',{ihc:true,name:'HER2',title:'HER2 (ERBB2) · membrane staining',
      scope:'Breast carcinomas only. The four examples score 0, 1+, 2+ and 3+. Normal ducts are negative.'}],
    ['e-cadherin',{ihc:true,name:'E-cadherin',label:'E-cad',title:'E-cadherin · cell adhesion',
      scope:'Cell membranes of the mammary epithelium and of the breast carcinomas. Lobular carcinoma has lost it. Skin is not modeled.'}],
    ['her2-fish',{name:'HER2 FISH',title:'Dual-color fluorescence in situ hybridization for HER2 (ERBB2) and the chromosome 17 centromere',
      channels:[['HER2','red'],['CEP17','green'],['DAPI','blue']],
      scope:'Probe signals are modeled in the epithelium of the breast and its carcinomas at high power. Score at least 20 tumor cells in practice.'}],
    ['napsin-a',{ihc:true,name:'Napsin A',title:'Napsin A',
      scope:'Granular cytoplasmic staining in ovarian clear cell carcinoma. Compare the endometrioid tumor.'}],
    ['p53',{ihc:true,name:'p53',title:'p53 · nuclear expression',
      scope:'Compare overexpression in high-grade serous carcinoma, STIC and the urothelial carcinomas with the scattered nuclear staining of normal urothelium and of the other epithelial ovarian cases.'}],
    ['p16',{ihc:true,name:'p16',title:'p16 · nuclear and cytoplasmic expression',
      scope:'Cervical squamous lesions only. Block staining supports a transforming HPV infection. Assess grade and invasion on H&E.'}],
    ['hpv-hr',{ihc:true,name:'HR HPV ISH',title:'High-risk HPV · E6/E7 RNA in situ hybridization',
      scope:'All three examples contain high-risk HPV. CIN1 can also be negative. Brown dots and clusters mark viral RNA without identifying the genotype.'}],
    ['mdm2',{ihc:true,name:'MDM2',title:'MDM2 · nuclear expression',
      scope:'Patchy nuclear staining in the atypical lipomatous tumor. Use FISH to assess gene amplification.'}],
    ['cdk4',{ihc:true,name:'CDK4',title:'CDK4 · nuclear expression',
      scope:'Nuclear labeling in the atypical lipomatous tumor. Expression varies between cells and between tumors.'}],
    ['mdm2-fish',{name:'MDM2 FISH',title:'Dual-color fluorescence in situ hybridization for MDM2 and the chromosome 12 centromere',
      channels:[['MDM2','red'],['CEP12','green'],['DAPI','blue']],
      scope:'Only septal stromal cells and lipoblasts in ALT have modeled probe signals. Compare several intact nuclei.',
      example:{label:'high-power field',x:144.91526,y:1079.7377,zoom:58}}],
    ['muc4',{ihc:true,name:'MUC4',title:'MUC4 · cytoplasmic expression',
      scope:'Of the three thigh tumors, only the low-grade fibromyxoid sarcoma shows cytoplasmic staining here.'}],
    ['tryptase',{ihc:true,name:'Tryptase',title:'Mast cell tryptase',
      scope:'Mast cell granules in the involved marrow, the skin macule and the solitary cutaneous mastocytoma.'}],
    ['cd25',{ihc:true,name:'CD25',title:'CD25 · IL-2 receptor α chain',
      scope:'Aberrant staining of mast cells in the marrow aggregates. Skin and other CD25-positive cells are outside this model.'}],
    ['eber',{ihc:true,name:'EBER ISH',title:'EBV-encoded RNA · in situ hybridization',
      scope:'EBV-encoded RNA in the nuclei of plasmablasts in this EBV-positive lymphoma. This is an RNA probe.'}],
    ['pd1',{ihc:'node',name:'PD-1',title:'PD-1 · follicular helper T cells',
      scope:'Selected T cells in lymph nodes. In NLPHL, look for rosettes around LP cells.'}],
    ['cd20',{ihc:'node',name:'CD20',title:'CD20 · B cells',
      scope:'B cells in nodes, marrow lymphoma, CLL blood and the lymphoid follicles of Graves disease. In oral plasmablastic lymphoma, only scattered background B cells stain.'}],
    ['cd3',{ihc:'node',name:'CD3',title:'CD3 · T cells',
      scope:'T cells in nodes, marrow lymphoma, aplastic marrow, CLL blood, Graves thyroid and eye muscle, and the modeled duodenal mucosa. The few T cells of normal marrow are not modeled.'}],
    ['cd5',{ihc:'node',name:'CD5',title:'CD5 · T cells and selected B-cell lymphomas',
      scope:'Compare CD3 and CD20. T cells and the neoplastic B cells in these MCL and CLL/SLL cases express CD5.'}],
    ['cd23',{ihc:'node',name:'CD23',title:'CD23 · CLL/SLL cells and follicular dendritic networks',
      scope:'Look for variable staining of individual CLL/SLL cells. In follicles, CD23 can highlight a meshwork of dendritic cells.'}],
    ['cyclind1',{ihc:'node',name:'Cyclin D1',title:'Cyclin D1 · nuclear expression',
      scope:'Nuclear staining in the mantle cell lymphoma. This model shows lymphoid cells only.'}],
    ['cd10',{ihc:'node',name:'CD10',title:'CD10 · germinal center phenotype',
      scope:'Germinal center cells and selected lymphoma cells only.'}],
    ['bcl2',{ihc:'node',name:'BCL2',title:'BCL2 · cytoplasmic expression',
      scope:'Lymphoid cells in nodes, marrow lymphoma and CLL blood.'}],
    ['ki67',{ihc:'node',name:'Ki-67',title:'Ki-67 · proliferation',
      scope:'Cycling nuclei in nodes, breast and its carcinomas, marrow lymphoma, oral plasmablastic lymphoma and uterine trophoblast.'}],
    ['cd30',{ihc:'node',name:'CD30',title:'CD30 · membrane and Golgi staining',
      scope:'Embryonal carcinoma, Hodgkin cells and selected activated lymphocytes in nodes.'}],
    ['cd15',{ihc:'node',name:'CD15',title:'CD15 · Hodgkin cells and granulocytes',
      scope:'Selected Hodgkin cells and granulocytes in nodes.'}],
    ['pax5',{ihc:'node',name:'PAX5',title:'PAX5 · nuclear B-cell marker',
      scope:'B-cell nuclei in nodes, marrow lymphoma and CLL blood.'}],
    ['s100',{ihc:true,name:'S100',title:'S100 · nuclear and cytoplasmic expression',
      scope:'Schwann cells in mucosal neuromas, sustentacular cells in pheochromocytoma, Langerhans cells in lesions and skin, and large Rosai–Dorfman histiocytes. Normal adrenal, other nerves, melanocytes, fat and cartilage are outside this model.'}],
    ['cd1a',{ihc:true,name:'CD1a',title:'CD1a · Langerhans cell membranes',
      scope:'Langerhans cells in lesions and in normal epidermis. Cortical thymocytes are not modeled.'}],
    ['langerin',{ihc:true,name:'Langerin',title:'Langerin (CD207) · Birbeck granule protein',
      scope:'Granular cytoplasmic staining of Langerhans cells in lesions and in normal epidermis.'}],
    ['cd163',{ihc:true,name:'CD163',title:'CD163 · macrophages and histiocytes',
      scope:'Histiocytes of Erdheim–Chester and Rosai–Dorfman disease, macrophages within the lesions and in a healing cerebral infarct, and sinus histiocytes of normal nodes. Other resident macrophages are not modeled.'}],
    ['gram',{name:'Gram',title:'Tissue Gram stain · Brown–Hopps',
      scope:'Gram-positive cocci in the mitral vegetation and Gram-positive diplococci in the meninges. The stain shows their shape and Gram reaction but cannot establish the species or viability.'}],
    ['afb',{reveals:true,name:'Ziehl–Neelsen AFB',label:'AFB',title:'Ziehl–Neelsen stain for acid-fast bacilli',
      scope:'Bacilli are modeled in pulmonary tuberculosis. Histoplasma is negative. AFB staining cannot identify the species.'}],
    ['giemsa',{name:'Giemsa',title:'Giemsa stain for organisms',
      scope:'Modeled for Giardia in the duodenum, Helicobacter in the gastric antrum and Naegleria in the nose and brain, with the surrounding tissue.'}],
    ['hpylori',{ihc:true,name:'H. pylori',label:'H. pylori IHC',title:'Helicobacter pylori · immunostain',
      scope:'Only the organisms in the antral mucus and pits are modeled.'}],
    ['warthin-starry',{name:'Warthin–Starry',title:'Warthin–Starry silver stain',
      scope:'Only Helicobacter in the gastric antrum takes up the silver in this model.'}],
    ['gms',{reveals:true,name:'GMS',title:'Grocott methenamine silver',
      scope:'Only Histoplasma in the lung, adrenal glands and liver takes up the silver in this model.'}],
    ['naegleria',{ihc:true,name:'Naegleria',label:'Naegleria IHC',title:'Naegleria fowleri · immunostain',
      scope:'Only the trophozoites in the olfactory mucosa, meninges and frontal cortex are modeled.'}],
    ['hsv',{ihc:true,name:'HSV-1/2',title:'Herpes simplex virus types 1 and 2',
      scope:'Infected squamous cells of the esophagus and infected neurons and glia of the temporal cortex. The antibody does not separate the two types.'}],
    ['gomori',{name:'Gomori trichrome',label:'Trichrome',title:'Modified Gomori trichrome',
      scope:'Modeled in the cross section of vastus lateralis. Muscle fibers are blue-green, and mitochondria, rimmed vacuoles and nuclei are red to purple.'}],
    ['cox-sdh',{reveals:true,name:'COX–SDH',title:'Cytochrome c oxidase and succinate dehydrogenase · sequential enzyme stains',
      scope:'Modeled in the cross section of vastus lateralis. COX is brown. Where it is missing, the blue SDH reaction shows through. Slow (type I) fibers are normally the darker brown ones.'}],
    ['atpase',{reveals:true,name:'ATPase pH 9.4',label:'ATPase',title:'Myofibrillar ATPase after preincubation at pH 9.4',
      scope:'Modeled in the cross section of vastus lateralis. Slow (type I) fibers are pale and fast (type II) fibers are dark.'}],
    ['nadh',{reveals:true,name:'NADH-TR',label:'NADH',title:'NADH-tetrazolium reductase',
      scope:'Modeled in the cross section of vastus lateralis. Slow (type I) fibers are darker because they hold more mitochondria.'}],
    ['mhc1',{ihc:true,name:'MHC class I',label:'MHC-I',title:'MHC class I · HLA-ABC',
      scope:'Modeled in the cross section of vastus lateralis. Vessels normally stain and muscle fibers do not. Lymphocytes are also positive.'}],
    ['cd8',{ihc:true,name:'CD8',title:'CD8 · cytotoxic T cells',
      scope:'T cells in the inflammatory myopathies only. Normal muscle in this model contains none.'}],
    ['mxa',{ihc:true,name:'MxA',title:'MxA · myxovirus resistance protein A',
      scope:'Muscle fibers and capillaries in dermatomyositis. The skin is not modeled.'}],
    ['c5b9',{ihc:true,name:'C5b-9',title:'C5b-9 · membrane attack complex',
      scope:'Capillaries in dermatomyositis and necrotic muscle fibers in all of the muscle cases.'}],
    ['p62',{ihc:true,name:'p62',title:'p62 (SQSTM1) · protein aggregates',
      scope:'Aggregates in the muscle fibers of inclusion body myositis.'}],
    ['dystrophin',{ihc:true,name:'Dystrophin',title:'Dystrophin · muscle fiber membrane',
      scope:'Modeled in the cross section of vastus lateralis. Every normal fiber has a continuous outline.'}],
    ['spectrin',{ihc:true,name:'Spectrin',title:'β-Spectrin · control for the muscle fiber membrane',
      scope:'Modeled in the cross section of vastus lateralis. Intact fibers stain whether or not they contain dystrophin. Necrotic fibers do not.'}],
    ['cd138',{ihc:true,name:'CD138',title:'CD138 (syndecan-1)',
      scope:'Plasma cells, plasmablastic lymphoma and selected squamous linings.',
      example:{label:'esophagus',x:37.202,y:565.999,zoom:32}}],
    ['kappa',{ihc:true,name:'Kappa',symbol:'κ',title:'Kappa light chain',
      scope:'Plasma cells and selected plasmacytoid cells. In LPL, look for kappa in Dutcher bodies.'}],
    ['lambda',{ihc:true,name:'Lambda',symbol:'λ',title:'Lambda light chain',
      scope:'Modeled only in plasma cells, casts and AL deposits.'}]
  ])
}

// One selection per engine. A composite case enables its constituent lesions
// in the same section. The anatomy grids are shared with the normal slide.
// Finding coordinates are in mm, field widths in um, as in the main tour.
// An optional stain ID selects the guided view of a finding. Morphology
// fields default to H&E. A composite inherits the stains of shared stops.
// Use one section where possible. Keep stops in each section together
// so that the viewer can fly directly between them.
// Case and finding IDs are public links. Keep them when editing or moving a
// finding. IDs must also stay unique in any syndrome that combines these lists.
function pathologyLibrary(){
const renalPanel=['ck7','cd117','caix','amacr','tfe3'];
const smallBPanel=['cd20','cd3','cd5','cd23','cyclind1','cd10','bcl2','ki67','pax5'];
const nodePanel=[...smallBPanel,'cd30','cd15'];
const hodgkinPanel=['cd20','cd3','pd1','cd30','cd15','pax5','cd10','bcl2','ki67'];
const kidneyPanel=['pas','silver','em','igg','iga','c3'];
const histioPanel=['s100','cd1a','langerin','cd163'];
const pathologies=[],casesById=new Map();
function register(group){
  for(const c of group){
    if(!c.id||casesById.has(c.id))throw new Error('Missing or duplicate case ID '+c.id);
    casesById.set(c.id,c);pathologies.push(c)
  }
}
// src/assemble.cjs inserts the files from src/pathology/ here.
// __CASE_MODULES__
// Keep the anatomy requirement with the case, including when its
// findings are reached through search or reused in a syndrome.
for(const c of pathologies)if(c.sex!==undefined&&!c.members)for(const st of c.stops)st.sex=c.sex;
// Members switch on the tissues. A composite case can interleave its own
// findings with whole member tours or named stops from a shared lesion.
for(const c of pathologies)if(c.members)c.stops=(c.stops||c.members).flatMap(st=>{
  if(typeof st==='string')return casesById.get(st).stops;
  if(!st.from)return st;
  const src=casesById.get(st.from).stops;
  return st.findings.map(id=>src.find(s=>s.id===id))
});
return casesById
}
