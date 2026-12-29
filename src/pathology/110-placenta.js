// All four placental views share the same specimen and slide coordinates.
// Keep the original accreta itinerary and its published finding IDs.
function placentalCases(){
  const normal=[
      {id:'gravid-uterus',t:'Gravid uterus',x:-32,y:809,w:186000,h:175000,pl:1,
        s:"The placenta lines the anterior wall of the enlarged uterus, on the left. Follow the amniotic cavity down to the cervix. The bladder lies in front of the cervix and the rectum behind it."},
      {id:'placental-disc',t:'Placental disc',site:'Placenta',x:-66.5,y:783,w:32000,pl:1,
        s:"The maternal basal plate lies against the uterine wall on the left. Short septa project into the villous tissue. The fetal chorionic plate faces the cavity on the right, where the cord inserts."},
      {id:'cord-insertion',t:'Umbilical cord insertion',x:-51.56651,y:783.4567,w:21600,pl:1,
        s:"Two thick-walled arteries flank a wide vein in this lengthwise section of a short segment of cord. Pale Wharton's jelly surrounds all three vessels. Follow them back toward the chorionic plate."},
      {id:'chorionic-plate',t:'Chorionic plate',x:-58.75566,y:792.97732,w:2020,pl:1,
        s:"A fetal vessel runs through the connective tissue of the chorionic plate. Villi lie to the left. The thin amnion covers the surface on the right."},
      {id:'amnion',t:'Amnion',x:-58.21366,y:792.97506,w:290,pl:1,
        s:"A single row of cuboidal cells faces the amniotic cavity. Look beneath the epithelium for a compact pink band of collagen and scattered spindle cells deeper in the stroma."},
      {id:'fetal-membranes',t:'Free membranes',x:-8,y:834,w:650,pl:1,
        s:"Across the cavity on the posterior wall, the fluid is now on the left. Trace the layers from amnion through smooth chorion and its small trophoblasts to the larger polygonal cells of decidua parietalis."},
      {id:'chorionic-villi',t:'Chorionic villi',x:-66.255,y:783.34,w:1080,pl:1,
        s:"A branching stem villus carries larger fetal vessels near the center. Smaller villi contain capillaries. The red cells scattered in the intervillous space belong to the mother."},
      {id:'villous-trophoblast',t:'Villous trophoblast',x:-66.958,y:783.012,w:208,pl:1,
        s:"Dark nuclei cluster in the continuous outer syncytiotrophoblast. Look for paler individual cytotrophoblasts just beneath it. Compare red cells in the fetal capillaries with those outside the villus."},
      {id:'hofbauer-cell',t:'Hofbauer cell',x:-66.375,y:783.025,w:180,pl:1,
        s:"The large pale cell near the center of the villous stroma is a fetal macrophage. Compare its plump nucleus with the thin nuclei of endothelial cells around the nearby capillaries."},
      {id:'decidua-basalis',t:'Decidua basalis',x:-74.99399,y:788.56684,w:2860,pl:1,
        s:"Here the placental bed is intact in all four views. A broad band of pale decidua separates the myometrial bundles on the left from the bright pink fibrinoid and villi on the right."},
      {id:'anchoring-villus',t:'Anchoring villus',x:-74.42254,y:788.54168,w:570,pl:1,
        s:"Follow the vessels of the anchoring villus toward the left. A column of closely packed trophoblasts meets the fibrinoid of the basal plate. Large decidual cells lie beyond it."},
  ];
  return ['accreta','increta','percreta'].map((id,i)=>{
    const short=['Accreta','Increta','Percreta'][i],deeper=i>0,through=i===2;
    const summary=[
      'Explore a midgestation placenta from cord to uterine wall. Find repeated points of direct attachment along the inner surface of the muscle.',
      'Trace groups of villi to different depths between the muscle bundles. Look for the continuous outer wall.',
      'Trace a broad area of abnormal attachment to a central break in the serosa. Look for enlarged vessels on both sides.'
    ][i]+' The fetus is omitted.';
    const wall={id:'wall-depth',t:'Depth of implantation',site:deeper?short:undefined,x:-73.9,y:816.2,w:34600,h:40500,pl:1,
      s:[
        'Trace the pale decidual band down the inner edge of the pink muscle. Only small remnants persist over a long stretch. The muscle keeps its full thickness. Compare Normal placenta, then Increta.',
        'Follow the pale villi from the right into the pink uterine wall. Their depth varies along the bed. Trace the remaining muscle down the left side, between the deepest villi and the serosa.',
        'The muscle thins around a broad central gap. Villi extend into fat on the left. Above and below the gap, look for large red vessels and stretches where the villi stop within muscle.'
      ][i]};
    const bed=[
      {id:'placental-bed',t:'Loss of decidua',x:-73.35,y:802.22,w:13300,h:12400,pl:1,
        s:"Start at the top where pale decidua separates the placenta on the right from the pink muscle on the left. Follow the band down to where it thins and disappears. Compare Normal placenta."},
      {id:'absent-decidua',t:'Placental bed',x:-71.39,y:814.22,w:2780,pl:1,
        s:deeper?"The villous tissue continues across the usual inner border of the myometrium. Select Accreta to locate that border, then Normal placenta to find the intervening decidua.":"Compare the distance from the villi to the pink bundles of myometrium. In accreta the villi reach the muscle surface. Switch views and watch the decidua return while the muscle stays in place."},
      {id:'direct-attachment',t:deeper?'Inner margin of the wall':'Direct attachment',site:deeper?undefined:short,x:-71.90662,y:814.22147,w:540,pl:1,
        s:deeper?"Small villi and intervillous space occupy the site where an anchoring villus touches muscle in accreta. Compare all four views here, then follow the villi deeper into the wall.":"An anchoring villus lies directly against the myometrium without intervening decidua. Switch to Normal placenta to see the large decidual cells that ordinarily occupy this field."},
      {id:'muscle-interface',t:deeper?'Superficial villi':'Villus against muscle',x:-71.93,y:814.243,w:188,pl:1,
        s:deeper?"The dark trophoblast rim and soft stromal core identify a villus. Increta and percreta look alike here. To distinguish them, find the outer limit of the villi at lower power.":"Follow the dark trophoblast nuclei along the edge of the villus. Elongated smooth muscle nuclei lie just to their left. The villus stays on the muscle surface without penetrating it."}
    ];
    const depth=[
      {id:'lower-bed',t:'Lower placental bed',x:-69.2051,y:823.26759,w:660,pl:1,
        s:deeper?"About 9 mm farther down the bed, villi again occupy the inner edge of the wall. Switch to Accreta to find an anchoring villus on the muscle surface here.":"A second anchoring villus meets the muscle about 9 mm below the first site. Follow its trophoblast rim to the left. Compare the decidual cells at this level in Normal placenta."},
      {id:'intramural-villi',t:'Mid myometrium',x:-74.41,y:814.83,w:3830,pl:1,
        s:deeper?"Trace the narrow pink muscle bundles between groups of villi. Some bundles appear isolated where the section cuts across them. Switch to Accreta to see the uninterrupted muscle here.":"The myometrial bundles run in several directions. They are intact throughout this field. Compare this level in Increta to see villi between the bundles."},
      {id:'muscle-bundle',t:'Crossing muscle bundles',x:-74.62661,y:814.88518,w:880,pl:1,
        s:deeper?"An island of muscle lies among the villi. Its nuclei look round where a bundle is cut across on the left, and long where one runs lengthwise on the right. Look below it for a stem villus with a dark rim of trophoblast and vessels full of fetal red cells.":"The bundle on the left is cut across, and its nuclei look round. The one beside it runs lengthwise. In Increta and Percreta, villi surround much of the same muscle."},
      {id:'deep-margin',t:'Deep myometrium',x:-75.9,y:815.17,w:1200,pl:1,
        s:[
          'Bundles run lengthwise at the top left and lower right. Others between them are cut across. Compare Increta and Percreta here to see where the two profiles diverge.',
          'Intact muscle bundles border the villous tissue on the left. This group of villi ends here. Switch to Percreta and follow them farther toward the serosa.',
          'The villi extend past the point where they end in increta. Trace them toward the left, then step back to check how much wall remains.'
        ][i]},
      {id:'outer-wall',t:'Outer uterine wall',x:-76.88,y:815.84,w:19100,h:21800,pl:1,
        s:through?"A few pink muscle bundles remain among the villi. Trace the serosa from the top left to its interruption. Enlarged maternal vessels flank the break.":"Follow the continuous muscle out to the thin serosa on the left. In Percreta the villi cross this part of the wall."},
      {id:'wall-vessels',t:'Myometrial vessels',x:-75.47864,y:823.81056,w:6040,h:5330,pl:1,
        s:through?"Below the gap, a dilated thin-walled vein runs through the remaining muscle. Compare its irregular outline with the rounder, thicker-walled artery on the right. These vessels carry maternal blood.":"Trace the muscle bundles near the outer surface. Switch to Percreta to see prominent maternal vessels in the same stretch of wall."},
      {id:'serosal-surface',t:'Serosal surface',x:-79.04,y:815.95,w:11000,h:10300,pl:1,
        s:through?"Find the two ends of the interrupted serosa where muscle meets fat. A group of villi projects through the gap, with a rim of bright pink fibrin along its outer edge.":"The pink serosal band runs between the muscle on the right and fat on the left. Follow it from top to bottom and compare its continuity with Percreta."},
      {id:'serosal-edge',t:'Edge of the serosa',x:-79.81554,y:812.31218,w:815,pl:1,
        s:through?"The serosa descends from the top of the field and ends beside the villi. Look for dark trophoblast nuclei and small fetal capillaries just below it.":"The serosa continues past the edge of this field. Compare the same spot in Percreta to see the upper end of the break."}
    ];
    if(through)depth.push({id:'beyond-serosa',t:'Villi beyond the uterus',x:-80.88,y:815.17,w:580,pl:1,
      s:"A thin layer of fibrin separates the outermost villi from pale fat cells. Switch to Normal placenta to confirm that this field is outside the uterine wall."});
    return {id,short,name:'Placenta '+id,type:'Conditions',system:'Female reproductive',sex:0,
      normalCase:'placenta',normalLabel:'Normal placenta',compareGroup:'pas',compareLabel:short,
      aliases:'placenta accreta spectrum PAS placental pathology pregnancy pregnant uterus gravid '+(deeper?'myometrial invasion uterine serosa':'normal placenta decidua chorionic villi umbilical cord'),
      summary,quiz:{ask:['wall-depth',{accreta:'direct-attachment',increta:'intramural-villi',percreta:'beyond-serosa'}[id]],wrong:['invasive-mole','pstt'],core:true,
        history:{
          accreta:'A 35-year-old woman bleeds heavily at 22 weeks of pregnancy. She has had two cesarean deliveries.',
          increta:'A 37-year-old woman is 22 weeks pregnant and has had two cesarean deliveries. Ultrasound shows a thin uterine wall.',
          percreta:'A 39-year-old woman is 22 weeks pregnant and has had three cesarean deliveries. She has sudden abdominal pain.'
        }[id],
        click:deeper?[]:[
          {at:'hofbauer-cell',xy:[-66.3749,783.0284],find:'a Hofbauer cell',clue:'Look for a macrophage with pale cytoplasm in the loose stroma of a villus.'},
          {at:'amnion',find:'the amniotic epithelium',clue:'Look for a single row of cuboidal cells on the fetal surface.',core:true}]},
      stops:deeper?[wall,...bed,...depth,...normal]:[...normal,...bed,wall,...depth]}
  })
}

// Both sections are oriented like the normal placental comparison.
// Shared finding IDs let the reader change cases at the same location.
function molarCases(){
  return ['complete-mole','partial-mole','invasive-mole'].map(id=>{
    const partial=id==='partial-mole',invasive=id==='invasive-mole',
      kind=invasive?'Invasive':partial?'Partial':'Complete';
    return {id,short:kind+' mole',name:invasive?'Invasive mole':kind+' hydatidiform mole',type:invasive?'Tumors':'Conditions',system:'Female reproductive',sex:0,
      normalCase:'placenta',normalLabel:'Normal placenta',compareGroup:'moles',compareLabel:kind,stains:['p57'],
      aliases:'molar pregnancy gestational trophoblastic disease GTD placenta gravid uterus hydropic chorionic villi cisterns p57 '+
        (invasive?'invasive hydatidiform mole chorioadenoma destruens gestational trophoblastic neoplasia GTN myometrial invasion':partial?'partial mole PHM triploidy scalloping pseudoinclusions':'complete mole CHM androgenetic'),
      summary:invasive?'This invasive mole arose from a complete mole. Follow the swollen villi from the uterine cavity into muscle. Compare the same wall in Complete, Partial and Normal placenta.':partial?'Compare two populations of villi. Look for irregular outlines, focal trophoblast proliferation and nucleated fetal red cells. Check p57 alongside the complete mole.':
        'Follow diffuse villous swelling from the uterine cavity to individual cisterns. Compare the proliferating trophoblast and villous p57 expression with a partial mole.',
      quiz:{tells:invasive?'invasion':'',near:partial?['Hydropic abortus']:[],ask:invasive?['myometrial-invasion','invasive-front']:['villous-pattern',partial?'villous-contour':'trophoblast'],
        wrong:['choriocarcinoma',...invasive?['increta','pstt','partial-mole']:[partial?'complete-mole':'partial-mole','accreta','Hydropic abortus']],alone:true,core:true,
        history:invasive?'A 27-year-old woman has heavy vaginal bleeding. Her hCG is still rising ten weeks after a uterine evacuation.':
          partial?'A 28-year-old woman has a miscarriage at 13 weeks. Her hCG is slightly raised.':
          'A 19-year-old woman has vaginal bleeding at 11 weeks of pregnancy. Her uterus is larger than expected, and her hCG is very high.',
        click:invasive?[]:[partial?
          {at:'villous-contour',find:'a trophoblastic pseudoinclusion',reach:30,clue:'Look for a ring of trophoblast that seems to lie inside the villus.'}:
          {at:'cisterns',find:'a cistern',clue:'Look for an empty, fluid-filled space inside a swollen villus.',core:true}]},
      stops:[
        {id:'gravid-uterus',t:'Gravid uterus',x:-32,y:809,w:186000,h:175000,pl:1,
          s:invasive?'Swollen villi fill the cavity. Look for a hemorrhagic focus interrupting the anterior wall on the left. The outer surface of the uterus remains intact.':partial?'An amniotic cavity and a short segment of cord remain in this example. Look for large pale villi in the disc at left. Switch to Complete to see the extent of the change.':
            'Swollen villi fill the uterine cavity. There is no amniotic sac or cord. Follow the inner edge of the muscular wall to see that the villi stay inside the cavity.'},
        {id:'villous-pattern',t:partial?'Two villous populations':'Diffuse villous swelling',site:'Chorionic villi',x:-66.5,y:783,w:13100,h:8700,pl:1,
          s:invasive?'These hydropic villi resemble those in Complete. To distinguish the two specimens, follow the villi to the implantation site.':partial?'Large pale villi with deeply indented borders lie among groups of much smaller villi. Switch to Complete and compare the distribution of swelling.':
            'Scan across the field. Most villi are enlarged, with round or lobulated outlines and conspicuous dark rims. Compare the size range in Partial and Normal placenta.'},
        {id:'cisterns',t:'Stromal cisterns',x:-70.357,y:781.734,w:3650,h:2850,pl:1,
          s:'Look for empty spaces opening up within the edematous villous stroma. Unlike blood vessels these cavities have no endothelial lining.'},
        {id:'villous-contour',t:partial?'Trophoblastic pseudoinclusion':'Villous outline',x:-65.092,y:782.033,w:910,pl:1,
          s:partial?'Follow the folded surface into a deep cleft. A fold cut across can leave an apparent island of trophoblast inside the villus.':'Follow the thick, irregular bands of trophoblast on either side of the maternal blood. In Partial, look for a ring of trophoblast within the villus.'},
        {id:'trophoblast',t:'Villous trophoblast',x:-69.941,y:784.685,w:455,pl:1,
          s:partial?'Look for a small tuft of proliferating trophoblast. The covering thins again along most of the surface.':
            'Dark multinucleated syncytiotrophoblast overlies pale individual cytotrophoblasts. Compare the thickness of this mantle with Partial.'},
        {id:'villous-stroma',t:partial?'Fetal capillary':'Avascular stroma',x:-65.59826,y:785.82529,w:226,pl:1,
          s:partial?'Find a nucleated red cell inside a fetal capillary in the smaller villus. Maternal red cells lie outside the villus.':
            'Scattered stromal cells lie in loose edematous tissue. Look for the absence of patent fetal vessels in these villi.'},
        {id:'implantation-site',t:invasive?'Disrupted implantation site':'Implantation site',site:'Uterine wall',x:-71.7,y:816.8,w:24100,h:22600,pl:1,
          s:invasive?'Trace the decidua between villi and smooth muscle. The boundary breaks up around irregular tongues of molar tissue and hemorrhage. Switch to Complete to see the intact boundary.':
            'Follow the decidua between the villi and the muscle. Villi stay on the cavity side of this boundary. Switch to Invasive to see the interruption in the same section.'},
        {id:'myometrial-invasion',t:invasive?'Villi in myometrium':'Underlying myometrium',x:-74.6,y:816,w:6200,pl:1,
          s:invasive?'Hydropic chorionic villi with proliferating trophoblast lie deep among smooth muscle bundles. Their presence in the myometrium establishes invasion in this specimen.':
            'Trace the interlacing smooth muscle bundles. No molar villi are present at this depth. Compare the same field in Invasive.'},
        {id:'invasive-front',t:invasive?'Invasive front':'Preserved muscle',x:-71.15,y:824.85,w:1010,pl:1,
          s:invasive?'Look for a villous stromal core, its trophoblastic covering and adjacent muscle. Recognizable chorionic villi help distinguish invasive mole from choriocarcinoma.':
            'The muscle here remains intact. Switch to Invasive to find the edge of a villus with its trophoblastic covering at this depth.'},
        {id:'p57-control',stain:'p57',t:'p57 control',site:'p57',x:-74.754,y:782.827,w:430,pl:1,
          s:'Brown p57 staining in maternal decidual nuclei provides an internal positive control in all three cases. Check these cells before assessing nuclear staining in the villi.'},
        {id:'p57-villus',stain:'p57',t:'Villous p57',x:-69.94,y:784.68,w:247,pl:1,
          s:invasive?'Villous cytotrophoblast and stromal nuclei lack p57, as in Complete. This pattern supports a complete mole origin. The wall sections show whether the villi invade.':partial?'With p57, cytotrophoblast and stromal nuclei stain brown here and in Normal placenta. Genotyping can distinguish a partial mole from a nonmolar gestation.':
            'With p57, cytotrophoblast and villous stromal nuclei remain blue in this typical complete mole. Compare Partial. Syncytiotrophoblast is negative in both.'}
      ]}
  })
}

// The maternal and fetal responses are read in separate compartments.
function chorioamnionitisCase(){
  return {id:'chorioamnionitis',name:'Acute chorioamnionitis with funisitis',short:'Chorioamnionitis',
    compareLabel:'Inflamed',type:'Conditions',system:'Female reproductive',sex:0,
    normalCase:'placenta',normalLabel:'Normal placenta',
    aliases:'acute chorioamnionitis amnionitis funisitis chorionitis placental inflammation umbilical cord phlebitis arteritis neutrophils maternal fetal inflammatory response fetal membranes',
    summary:"Inspect the free membranes for a maternal response, then follow the fetal response from the umbilical vessels into Wharton's jelly. H&E alone cannot establish a microbial cause.",
    quiz:{answer:'Acute chorioamnionitis',ask:['amnion','free-membranes'],wrong:['Chronic villitis','Placental abruption','Meconium staining','Chronic deciduitis'],core:true,
      history:'A 25-year-old woman has a fever in labor. Her membranes ruptured three days ago.',
      click:[
        {at:'amnion',find:'a neutrophil',clue:'Look for a small, dark nucleus with several lobes.',core:true}]},
    stops:[
      {id:'free-membranes',t:'Maternal response',x:-8.095,y:834,w:2600,pl:1,
        s:'Find the free membranes along the posterior wall. The amniotic cavity is on the left. Compare the band of dark nuclei with Normal placenta.'},
      {id:'amnion',t:'Acute chorioamnionitis',x:-8.11,y:834,w:550,pl:1,
        s:'Maternal neutrophils have crossed the chorion and reached the amnion. Look beneath the single layer of amniotic epithelium.'},
      {id:'neutrophils',t:'Neutrophils',x:-8.10809,y:833.99923,w:157,pl:1,
        s:'Look for dark, segmented nuclei in the connective tissue. Contrast their lobes with the longer, paler stromal nuclei.'},
      {id:'cord',t:'Fetal response',x:-51.57,y:783.46,w:14500,h:13000,pl:1,
        s:"Two thick-walled arteries flank the wide vein in this lengthwise section of cord. The inflammatory cells in the cord come from the fetal circulation."},
      {id:'phlebitis',t:'Umbilical phlebitis',x:-51,y:784.8,w:1150,pl:1,
        s:'Trace the neutrophils through the wall of the vein. Cells in the vessel wall establish phlebitis. Circulating neutrophils alone would be insufficient.'},
      {id:'arteritis',t:'Umbilical arteritis',x:-51,y:785.9,w:1560,pl:1,
        s:'Follow the neutrophils between smooth muscle bundles of the lower artery. Return to the cord overview to compare the spared upper artery.'},
      {id:'funisitis',t:"Wharton's jelly",x:-51,y:785.08,w:350,pl:1,
        s:"Neutrophils extend beyond the vessel wall into pale Wharton's jelly. This is acute funisitis. Compare the sparse stellate cells in the normal cord."}
    ]}
}

register([
  ...placentalCases(),
  ...molarCases(),
  chorioamnionitisCase()
]);
