register([
  {id:'endocarditis',name:'Infective endocarditis',short:'Endocarditis',detail:'Acute bacterial · native mitral valve',type:'Infections',system:'Cardiovascular',
    compareGroup:'mitral',compareLabel:'IE',stains:['gram'],
    aliases:'IE infectious endocarditis bacterial vegetation heart atrioventricular anterior mitral leaflet fibrin colonies neutrophils Gram stain Brown–Hopps',
    summary:'An acute bacterial vegetation erodes the atrial face of the anterior mitral leaflet. Compare the same site with a papillary fibroelastoma (PFE).',
    quiz:{answer:'Infective endocarditis',ask:['mass-detail','mitral-valve','attachment'],wrong:['Rheumatic heart disease','Libman–Sacks endocarditis','Myxomatous mitral valve','myxoma'],core:true,
      history:'A 45-year-old man feels unwell for a week and then has a stroke. Echocardiography shows a mass on the mitral valve.',
      click:[
        {at:'mass-detail',find:'a bacterial colony',w:480,clue:'Look for dense, fine, blue-purple granules within the pink fibrin.',core:true}]},
    stops:[
      {id:'mitral-valve',t:"Mitral vegetation",site:"Vegetation",x:43.3,y:454.25,w:14800,pl:0,
        s:"A ragged mass projects from the atrial face of the open leaflet near its free edge. Fragments can embolize into the systemic circulation. Compare the fine fronds of the fibroelastoma."},
      {id:'attachment',t:"Destructive attachment",x:42.11,y:455.72,w:2350,pl:0,
        s:"Follow the dark band of inflammation into the leaflet. Switch to Normal to trace the missing atrial surface. The PFE attaches by a narrow stalk and preserves the underlying valve."},
      {id:'neutrophils',t:"Acute valvulitis",x:41.82,y:455.82,w:192,pl:0,
        s:"Neutrophils with lobulated nuclei and smaller fragments of nuclear debris infiltrate the leaflet. In Normal this field lies within the loose middle layer, the spongiosa."},
      {id:'fibrin',t:"Platelet–fibrin thrombus",x:42.1,y:455.357,w:750,pl:0,
        s:"Wavy pink strands of fibrin trap pockets of red cells. Look for dark purple clumps among the inflammatory cells on the left."},
      {id:'mass-detail',t:"Bacterial colonies",x:44.36,y:455.015,w:260,pl:0,
        s:"Compare the finely granular purple colonies with the much larger nuclear lobes of the surrounding neutrophils. Switch to Gram to see which structures retain the violet stain."},
      {id:'gram-positive-cocci',t:"Gram-positive cocci",x:41.945,y:453.692,w:108,pl:0,stain:'gram',
        s:"Tiny blue-violet cocci cluster among strands of fibrin at the edge of this vegetation. Switch to H&E to trace the same colony beside the red cells. The Gram stain cannot establish the species or viability."}
    ]}
]);
