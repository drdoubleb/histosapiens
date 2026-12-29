// Keep the camera, finding links and stain panel in register on all three slides.
const fields=[
  {id:'anterior-lip',site:'Anterior cervical lip',x:-10.89,y:883.45,w:8600,h:5100},
  {id:'maturation',x:-11.13,y:883.41,w:895,h:660},
  {id:'surface',x:-11.11,y:883.486,w:175,h:132},
  {id:'margin',x:-12.32,y:883.31,w:1190,h:800},
  {id:'interface',x:-11.12,y:883.32,w:1800,h:1730},
  {id:'p16',x:-11.13,y:883.285,w:1770,h:1320,stain:'p16'},
  {id:'hpv-rna',x:-11.13,y:883.495,w:210,h:165,stain:'hpv-hr'}
];
function cervicalCase(id,label,name,aliases,summary,quiz,views,extra=[]){
  return {id,name,short:label,type:'Tumors',system:'Female reproductive',sex:0,
    compareGroup:'cervical-squamous',compareLabel:label,detail:id==='cervixscc'?'Anterior lip':'Cervix · anterior lip',stains:['p16','hpv-hr'],
    aliases:'cervix cervical transformation zone ectocervix squamocolumnar junction high risk human papillomavirus HPV HR RNA ISH E6 E7 p16 '+aliases,
    summary,quiz,stops:views.map(([t,s],i)=>({...fields[i],pl:1,t,s})).concat(extra)}
}
register([
  cervicalCase('cin1','CIN1','CIN1 · Low-grade squamous intraepithelial lesion (LSIL)',
    'CIN 1 CIN I cervical intraepithelial neoplasia mild dysplasia koilocytosis',
    'CIN1 can result from low-risk or high-risk HPV. This example shows a productive high-risk HPV infection with preserved squamous maturation. Most CIN1 lesions regress.',
    {answer:'Low-grade squamous intraepithelial lesion (CIN1)',ask:['surface','maturation'],wrong:['Squamous metaplasia','Endocervical adenocarcinoma in situ','Atrophy'],core:true,
      history:'A 24-year-old woman has a mildly abnormal Pap test. Colposcopy shows a faint white area on the cervix.',
      click:[{at:'surface',find:'a binucleate koilocyte',clue:'Look for two nuclei that share one clear halo.',core:true}]},[
      ['CIN1 at the external os','The cervical canal opens into the vagina between the two rounded lips. Follow the squamous lining on the left from the last endocervical gland around the anterior lip. Compare the opposite lip.'],
      ['Lower third atypia','Start at the pink stroma above. Crowded cells with dark nuclei occupy the lower third. Follow them downward as the cells gain cytoplasm and flatten. Scattered cells near the surface have clear halos.'],
      ['Koilocytes','Look for sharply outlined clear spaces around enlarged, irregular dark nuclei. A dense rim of cytoplasm surrounds each halo. Some cells have two nuclei.'],
      ['Return to mature squamous epithelium','Follow the lining to the left as the expanded basal compartment narrows and the koilocytes disappear. Switch to Normal to trace the same ridges.'],
      ['Intact epithelial base','Follow the wavy border of the squamous epithelium against the pink stroma above. Compare the same ridges in CIN3, then look for separate nests in invasive SCC.'],
      ['Patchy p16','Scattered groups of squamous cells stain brown. They leave gaps along the base. This example lacks the continuous block of staining seen in CIN3.'],
      ['HR HPV RNA ISH in surface cells','Brown clusters and dots mark high-risk HPV E6/E7 RNA in maturing cells. CIN1 can also be negative, including lesions caused by low-risk HPV alone. A positive result does not establish HSIL.']
    ]),
  cervicalCase('cin3','CIN3','CIN3 · High-grade squamous intraepithelial lesion (HSIL)',
    'CIN 3 CIN III cervical intraepithelial neoplasia severe dysplasia carcinoma in situ',
    'HSIL usually reflects a transforming high-risk HPV infection. In this CIN3, atypia extends through nearly the full thickness of the lining. Compare the preserved maturation in CIN1.',
    {answer:'High-grade squamous intraepithelial lesion (CIN3)',ask:['maturation','surface'],wrong:['Squamous metaplasia','Endocervical adenocarcinoma in situ','Endocervical polyp'],core:true,
      history:'A 33-year-old woman has an abnormal Pap test. Her HPV 16 test is positive.'},[
      ['CIN3 at the external os','Find the dark band around the left lip of the cervix beside the opening of the canal. Compare the paler squamous lining on the opposite lip and the glands higher in the canal.'],
      ['Full-thickness atypia','Crowded cells with little cytoplasm extend from the wavy base above to the surface below. Switch to CIN1 and compare the upper two thirds.'],
      ['Loss of maturation','Dark irregular nuclei remain large relative to the scant cytoplasm even near the surface. Look for dark bars and clumps of condensed chromosomes in dividing cells well above the basal layer.'],
      ['Edge of the HSIL','Follow the dark epithelium to the left. The superficial cells flatten and become pale as normal maturation resumes. The surface and the basal contour continue across the junction.'],
      ['No stromal invasion','Even the deepest ridges remain part of the lining. Compare the pink stroma above them with the cords and detached nests at this site in invasive SCC.'],
      ['Block-positive p16','Strong nuclear and cytoplasmic staining forms a continuous brown band from the basal layer upward. Stromal cells remain blue. Compare the patchy pattern in CIN1.'],
      ['HR HPV RNA ISH in HSIL','Fine brown dots mark E6/E7 transcripts in nuclei and cytoplasm. Zoom out to follow the signal through the epithelium. The large superficial clusters of the CIN1 example are less conspicuous here.']
    ]),
  cervicalCase('cervixscc','Invasive SCC','Invasive squamous cell carcinoma of the cervix',
    'cervix SCC cervical SCC cervical cancer HPV-associated nonkeratinizing stromal invasion desmoplasia',
    'An HPV-associated squamous cell carcinoma (SCC) invades the anterior cervical lip beneath a high-grade surface lesion. Compare the same field in CIN3 to locate the original epithelial base.',
    {answer:'Squamous cell carcinoma',clue:'The surface faces down. Irregular cords extend up from the base of the lining into fibrous stroma.',tells:'hsil',
     ask:['interface','invasive-front'],wrong:['Endocervical adenocarcinoma','Endocervical polyp','Squamous metaplasia'],core:true,
      history:'A 46-year-old woman bleeds after intercourse. Her last Pap test was 15 years ago.',
      click:[{at:'invasive-front',xy:[-11.2159,882.5009],find:'an invasive nest',w:1800,clue:'Look for an irregular island of dark cells in the stroma, with lymphocytes around it.',core:true}]},[
      ['Invasive cervical SCC','On the left of the canal, dark tongues extend from the squamous lining into the pink stroma of the anterior lip. Compare the uninvolved lip on the right.'],
      ['From HSIL to invasion','The surface faces down. A high-grade squamous intraepithelial lesion (HSIL) covers the tumor. Follow the irregular cords upward into stroma and switch to CIN3 to locate the original boundary.'],
      ['High-grade surface component','These crowded surface cells resemble their counterparts in CIN3. To establish invasion, follow the lesion into the underlying stroma.'],
      ['Intraepithelial shoulder','The high-grade surface component extends beyond the invasive nests. Follow its left edge to the paler, maturing squamous lining.'],
      ['Stromal invasion','Irregular cords and separate nests of malignant squamous cells lie in reactive fibrous stroma. Follow the pink collagen around the nests and look for small dark lymphocytes between them.'],
      ['p16 in invasive nests','Strong nuclear and cytoplasmic staining extends from the surface lesion into irregular nests in the stroma. Both HSIL and carcinoma can be block positive. Assess invasion on H&E.'],
      ['HR HPV RNA ISH in HSIL','Brown dots mark viral transcripts in the high-grade surface component. Compare the invasive nests in the final field.']
    ],[
      {id:'invasive-front',pl:1,x:-11.27,y:882.46,w:610,h:520,t:'Deep invasive nests',
        s:'Small islands and narrow cords lie apart from the surface in this cut. Fibrous tissue and scattered lymphocytes separate them. A single section cannot establish the full extent of the tumor.'},
      {id:'nest-rna',pl:1,x:-11.27,y:882.46,w:248,h:190,stain:'hpv-hr',t:'HR HPV RNA in carcinoma',
        s:'Look for punctate brown signal in the cells of the nest. The surrounding spindle cells and lymphocytes provide a negative comparison.'}
    ])
]);
