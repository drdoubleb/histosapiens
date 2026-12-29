// Five different specimens, aligned on the anterior wall of the lower
// uterine corpus. Keep the coordinates and the stain on each comparison.
function uterineTrophoblastCases(){
  return ['eps','pstt','ett','psn','choriocarcinoma'].map((id,i)=>{
    const short=i===4?'Choriocarcinoma':id.toUpperCase();
    // The nodule is confined to the endometrium. Align all four stains
    // on a field containing viable cells in all five specimens.
    const cells={x:-21.396,y:851.106,pl:1};
    return {id,short,name:['Exaggerated placental site','Placental site trophoblastic tumor','Epithelioid trophoblastic tumor','Placental site nodule','Gestational choriocarcinoma'][i],
      type:i===0||i===3?'Conditions':'Tumors',system:'Female reproductive',sex:0,compareGroup:'trophoblast',compareLabel:short,
      aliases:short+' gestational trophoblastic disease GTD uterus trophoblast hPL human placental lactogen p63 Ki-67 β-hCG beta hCG human chorionic gonadotropin '+
        ['intermediate trophoblast exaggerated implantation site reaction benign','intermediate trophoblast placental site trophoblastic tumour implantation site neoplasia GTN',
         'intermediate trophoblast epithelioid trophoblastic tumour chorionic type neoplasia GTN','intermediate trophoblast placental site plaque typical nodule benign remnant',
         'gestational choriocarcinoma chorio carcinoma GTN gestational trophoblastic neoplasia cytotrophoblast syncytiotrophoblast'][i],
      stains:['hpl','p63','ki67','hcg'],
      summary:[
        'This benign reaction follows a recent pregnancy. Compare the implantation site with a placental site trophoblastic tumor (PSTT) and an epithelioid trophoblastic tumor (ETT).',
        'Compare this implantation-site tumor with exaggerated placental site (EPS) and epithelioid trophoblastic tumor (ETT). Start with the growth pattern, then compare the same cells across stains.',
        'This tumor resembles chorionic-type intermediate trophoblast. Compare it with the much smaller placental site nodule (PSN). Both can show nuclear p63.',
        'This typical placental site nodule (PSN) is a benign remnant of chorionic-type intermediate trophoblast. Compare its size, cellularity and proliferation with epithelioid trophoblastic tumor (ETT).',
        'A gestational choriocarcinoma invades the uterine wall. Look for viable trophoblast along the edges of blood and necrosis. Compare its mixed cell populations with the intermediate trophoblast lesions.'
      ][i],
      quiz:[
        {ask:['cytology','surface'],wrong:['Endometrial carcinoma'],
          history:'A 30-year-old woman has a curettage for bleeding after a miscarriage.'},
        {ask:['edge','cytology'],wrong:['Leiomyosarcoma'],
          history:'A 34-year-old woman has irregular bleeding two years after a normal delivery. Her hCG is slightly raised.'},
        {ask:['glands','architecture'],wrong:['cervixscc'],
          history:'A 38-year-old woman has irregular bleeding five years after her last pregnancy. Ultrasound shows a mass in the uterus.'},
        {tells:'nodule',ask:['endometrium','glands'],wrong:['Leiomyoma'],
          history:'A 36-year-old woman has a hysterectomy for heavy periods. This tiny, firm area was found by chance.'},
        {ask:['cytology','architecture'],wrong:['invasive-mole','Endometrial carcinoma','Leiomyosarcoma'],core:true,
          history:'A 26-year-old woman coughs up blood and has vaginal bleeding three months after a delivery. Her hCG is very high.',
          click:[{at:'cytology',xy:[-21.2816,851.1913],find:'a syncytiotrophoblast',parts:['Choriocarcinoma · syncytiotrophoblast'],clue:'Look for dark pink cytoplasm with many nuclei and no borders between cells.',core:true}]}
      ][i],
      stops:[
        {id:'uterine-wall',t:'Uterine wall',site:'Uterus',x:-19.5,y:849.6,w:37400,h:32900,pl:1,
          s:[
            'Follow the anterior lining into the inner muscle. The wall retains its architecture without a discrete mass. Normal shows the resting uterus for orientation.',
            'A broad proliferation extends from the lining into the anterior myometrium. Compare the permeative edge with the rounder nodule in ETT. Normal shows the resting uterus.',
            'A rounded nodule occupies the anterior wall of the lower uterine corpus. Find the pale areas within it. Compare the less distinct margins of PSTT. Normal shows the resting uterus.',
            'The uterus retains its contour. The small pale focus in the anterior endometrium is easy to overlook at this power. Compare the mass formed by ETT.',
            'A hemorrhagic mass extends from the cavity into the anterior wall. Compare the largely solid growth of PSTT and the circumscribed nodule of ETT.'
          ][i]},
        {id:'architecture',t:['Preserved architecture','Infiltrative growth','Nests and necrosis','Small superficial focus','Hemorrhagic mass'][i],x:-19.5,y:849.6,w:9900,h:8200,pl:1,
          s:[
            'Implantation-site trophoblast is conspicuous in decidua and superficial myometrium. Glands and muscle bundles remain recognizable between the cells.',
            'Confluent sheets give way to cords of tumor cells that separate the smooth muscle bundles. Compare the much more open pattern in EPS.',
            'Rounded nests surround irregular islands of pale geographic necrosis. Dense pink hyaline material can resemble keratin. Look for the rims of viable cells.',
            'Find the tiny pink nodule in the lining. The muscle beneath it remains intact. Switch to ETT and compare the scale of the two lesions.',
            'Red pools of blood alternate with pale necrosis. Darker bands of viable tumor remain between them. Look for the ragged edge where tumor enters muscle.'
          ][i]},
        {id:'surface',t:['Implantation bed','Gland loss','Displaced lining','Intact lining','Surface erosion'][i],x:-21.5,y:852.2,w:11100,h:7520,pl:1,
          s:[
            'Follow the glands from the cavity into decidua. They vary in caliber and course, but the implantation site forms no discrete mass. Switch to the tumors at this same level.',
            'Most glands disappear into sheets of tumor. Look for a few narrow profiles in residual islands of stroma and among the tumor cells. Compare the gland-rich decidua in EPS.',
            'The nodule bows the lining into the cavity. Glands shorten over its crown and fan out at its shoulders. Switch to Normal to trace the original contour of both walls.',
            'The surface is intact over a small, well-defined focus. Compare the much greater displacement of the lining over ETT.',
            'Follow the surface until the gland openings give way to blood and fibrin. The tumor has eroded the lining here. Compare the intact covering over ETT.'
          ][i]},
        {id:'endometrium',t:['Decidual reaction','Endometrial replacement','Viable nests','Hyalinized nodule','Viable borders'][i],x:-20.84,y:851.71,w:3780,h:3280,pl:1,
          s:[
            'Large cells lie among coiled glands throughout the decidua. Compare this distributed reaction with the sharply localized placental site nodule.',
            'Sheets of tumor occupy much of this field. Look for the few remaining glands and islands of endometrial stroma.',
            'Look for groups of viable cells around islands of necrosis. Compare the proportion of cells to pink extracellular material in PSN.',
            'The entire nodule fits in this field. Follow its scalloped edge and the glands bending around it. Sparse cells lie in abundant pink hyaline material.',
            'Find the viable cells at the edges of hemorrhage and necrosis. Unlike a molar gestation, this tumor contains no chorionic villi.'
          ][i]},
        {id:'glands',t:['Glands in decidua','Entrapped gland','Cohesive nests','Scalloped edge','Hemorrhage'][i],x:-20.472,y:852.61,w:972,pl:1,
          s:[
            'Follow the intact epithelium past groups of large trophoblastic cells. The winding glands and pale luminal secretion reflect recent pregnancy and are not specific to EPS.',
            'Trace the compressed gland to its rounded end. Some stroma clings to it, but the tumor also comes right up to the gland. Compare the much broader glands in EPS.',
            'At this depth the nodule has replaced the glands. Look at the pink material between nests of viable tumor cells. The residual lining lies closer to the cavity.',
            'Follow the edge of the nodule. Small groups of cells lie in dense pink material next to the remaining endometrium. Compare the more cellular nests of ETT.',
            'This pool contains extravasated red cells. Trace its irregular edge to find viable tumor. Switch to PSTT to see a residual gland at this location.'
          ][i]},
        {id:'lining',t:['Preserved glands','Confluent sheets','Geographic necrosis','Deep endometrium','Tumor necrosis'][i],x:-21.7062,y:849.6253,w:1160,pl:1,
          s:[
            'The plane of section catches the coiled glands at different angles. Follow the epithelium around each profile. Decidua and implantation-site trophoblast lie between them.',
            'Sheets of intermediate trophoblast replace the glandular tissue here. Look for islands of pink fibrinoid. Switch to EPS to see the preserved glands.',
            'Trace the irregular border between pale necrotic tissue and viable nests. Look for nuclear debris and dense pink hyaline material along the rim.',
            'Here the section has passed beyond the nodule. The deeper glands and intervening stroma remain recognizable. Compare their loss in the malignant tumors.',
            'Nuclear debris and ghost outlines mark dead tumor. Look for surviving cells at its margin. Compare the distribution of necrosis in ETT.'
          ][i]},
        {id:'edge',t:['Beyond the reaction','Dissecting the muscle','Nodular border','Spared muscle','Myometrial invasion'][i],x:-16.9885,y:845.8335,w:7200,h:6800,pl:1,
          s:[
            'Beyond the superficial reaction the myometrium remains intact. Follow the uninterrupted fascicles and compare PSTT.',
            'Irregular columns and smaller groups of tumor cells extend between pink muscle bundles. Switch to ETT and follow the contour of the nodule.',
            'Follow the smooth muscle bundles curving around the nodule. Compare this pushing border with the irregular tongues of PSTT.',
            'This muscle lies well beyond the small endometrial nodule. Compare the infiltrative fronts of PSTT and choriocarcinoma in this field.',
            'Irregular groups of tumor cells extend into the myometrium among residual muscle bundles. Look for intervening hemorrhage.'
          ][i]},
        {id:'vessel',t:['Vessel wall','Vessel wall','Vessel in a nest','Uninvolved wall','Vascular invasion'][i],x:-19.26,y:849.38,w:1370,pl:1,
          s:[
            'Trophoblast and fibrinoid enter a remodeled maternal vessel wall. Vessel involvement can occur in a benign implantation site. Check the surrounding architecture and Ki-67.',
            'Large mononuclear cells replace much of this vessel wall with a cuff of fibrinoid. Follow the tumor into adjacent muscle. Compare EPS at the same location.',
            'A small vessel lies within a viable nest. Compare the larger vessels with mural implantation-site trophoblast in PSTT and EPS.',
            'The nodule is confined to the lining. Compare the intact muscle here with the remodeled vessels of EPS and the vascular invasion in choriocarcinoma.',
            'Tumor disrupts a vessel wall beside the blood. Trace the residual smooth muscle and compare the orderly remodeling in EPS.'
          ][i]},
        {id:'cytology',t:['Multinucleated cells','Implantation-site cells','Epithelioid cells','Scattered trophoblast','Biphasic growth'][i],...cells,w:312,
          s:[
            'Look for abundant pink cytoplasm with several nuclei in one cell. Even striking nuclear variation can occur in this benign reaction.',
            'Most cells have a single enlarged, irregular nucleus with conspicuous nucleoli and abundant cytoplasm. Compare the multinucleated forms in EPS.',
            'Relatively uniform polygonal cells have distinct outlines and pale to eosinophilic cytoplasm. Compare their size and cohesion with PSTT.',
            'Scattered chorionic-type intermediate cells have variable amounts of pale or pink cytoplasm. Some degenerating cells have large, dark nuclei. Compare the crowded nests of ETT.',
            'Paler mononuclear cytotrophoblast lies against dark, multinucleated syncytiotrophoblast. Intermediate cells also occur. Trace the shared rim of cytoplasm around clusters of nuclei.'
          ][i]},
        {id:'hpl',stain:'hpl',t:'Placental lactogen',...cells,w:775,
          s:[
            'Human placental lactogen (hPL) strongly labels the cytoplasm of implantation-site trophoblast. Compare PSTT, which shares this pattern.',
            'Extensive cytoplasmic hPL supports implantation-site differentiation. Compare EPS and check proliferation before interpreting the large cells.',
            'Only scattered cells show brown cytoplasmic hPL here. Compare the extensive staining in PSTT.',
            'Look for weak, focal cytoplasmic hPL in the sparse cells. Compare the much stronger reaction in EPS.',
            'Some cells show focal hPL staining. Compare the strong, widespread reaction in PSTT and the distribution of β-hCG in this tumor.'
          ][i]},
        {id:'p63',stain:'p63',t:'Nuclear p63',...cells,w:568,
          s:[
            'Implantation-site trophoblast nuclei remain blue. Switch to PSN or ETT for nuclear p63 in chorionic-type cells.',
            'These tumor nuclei lack p63. Compare ETT and PSN, which both show positive nuclei.',
            'Brown nuclei support chorionic-type differentiation. PSN and squamous carcinoma can also express p63. Use the growth pattern and the rest of the panel.',
            'Nuclei of chorionic-type intermediate cells stain brown. ETT shares this marker. Compare the cellularity, necrosis and Ki-67 staining in the two lesions.',
            'Most nuclei are blue. Occasional mononuclear cells can express p63. Compare the extensive nuclear reaction in ETT.'
          ][i]},
        {id:'ki67',stain:'ki67',t:'Proliferation',...cells,w:472,
          s:[
            'The implantation-site cells are essentially Ki-67 negative despite their size and nuclear variation. Compare the cycling nuclei in PSTT.',
            'A subset of tumor nuclei stains brown. Compare the nearly absent labeling in EPS and the numerous cycling cells in choriocarcinoma.',
            'A subset of tumor nuclei stains brown. Compare the sparse labeling in a typical PSN.',
            'Very few trophoblast nuclei label in this typical nodule. An unusually cellular or proliferative lesion warrants closer assessment for atypical features.',
            'Many mononuclear tumor cells have brown nuclei. Compare them with the adjacent multinucleated syncytiotrophoblast, which shows little proliferative activity.'
          ][i]},
        {id:'hcg',stain:'hcg',t:'β-hCG',...cells,w:568,
          s:[
            'Implantation-site trophoblast shows no appreciable β-hCG here. Compare the abundant hPL in the same cells.',
            'Rare cells can express β-hCG in PSTT. Compare the much stronger staining of syncytiotrophoblast in choriocarcinoma.',
            'Scattered tumor cells show focal cytoplasmic β-hCG. Compare the strong syncytial pattern in choriocarcinoma.',
            'This nodule shows no appreciable β-hCG staining. Switch to choriocarcinoma to identify the cells that produce it in abundance.',
            'The brown cytoplasm highlights syncytiotrophoblast. Compare the Ki-67 stain to see how proliferation and hormone production are distributed between different cell populations.'
          ][i]}
      ]}
  })
}

register([
  ...uterineTrophoblastCases()
]);
