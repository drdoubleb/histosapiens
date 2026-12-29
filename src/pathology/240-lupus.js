register([
  {id:'lupus',name:'Systemic lupus erythematosus',short:'Lupus',type:'Conditions',system:'Multisystem',
    aliases:'SLE lupus autoimmune nephritis Libman–Sacks mitral endocarditis interface dermatitis wire loops',
    summary:'This case combines glomerular injury, patchy inflammation of sun-exposed skin and vegetations on the mitral valve.',
    quiz:[
      {answer:'Lupus nephritis',ask:['proliferative-nephritis','wire-loops'],wrong:['Diabetic nephropathy','Minimal change disease','Amyloidosis','Acute pyelonephritis'],area:'Urinary',core:true,
        history:'A 26-year-old woman has swollen ankles, joint pain and blood in her urine.',
        click:[
          {at:'wire-loops',find:'a wire loop',w:210,parts:['Wire loop','Hyaline pseudothrombus'],clue:'Look for a capillary with a thick, rigid, bright pink wall.',core:true}]},
      {answer:'Libman–Sacks endocarditis',ask:['libman-sacks-endocarditis'],wrong:['endocarditis','pfe','Myxomatous mitral valve','myxoma'],area:'Cardiovascular',
        history:'A 33-year-old woman with joint pain has a stroke. Echocardiography shows small growths on the mitral valve.'},
      {answer:'Cutaneous lupus erythematosus',near:['dermatomyositis'],ask:['nose-basal-injury','forearm-interface-dermatitis'],wrong:['psoriasis','eczema','Bullous pemphigoid','Actinic keratosis'],area:'Skin',
        history:'A 26-year-old woman has a red rash on her nose and forearms. It gets worse in the sun.',
        click:[
          {at:'nose-basal-injury',find:'an apoptotic keratinocyte',clue:'Look for a shrunken, bright pink cell in the lowest row of the epidermis.',core:true}]}],
    stops:[
      {id:'proliferative-nephritis',t:"Proliferative lupus nephritis",site:"Lupus nephritis",x:-100.377,y:752.146,w:340,pl:0,
        s:"Compare the crowded tuft with a normal glomerulus. Extra cells narrow the capillary lumina. Many glomeruli in both kidneys are involved."},
      {id:'wire-loops',t:"Wire loops",x:-100.3763,y:752.1373,w:112,pl:0,
        s:"Bulky subendothelial deposits thicken the capillary walls into pink wire loops. In some loops, hyaline material fills the lumen."},
      {id:'libman-sacks-endocarditis',t:"Libman–Sacks endocarditis",site:"Mitral vegetations",x:41.76,y:455.03,w:8500,pl:0,
        s:"Broad, sterile vegetations sit on both faces of the anterior mitral leaflet. Zoom in to see fibrin trapping red cells above a band of fibrinoid injury."},
      {id:'forearm-interface-dermatitis',t:"Forearm · interface dermatitis",site:"Interface dermatitis",x:271,y:696,w:760,pl:0,
        s:"Follow lymphocytes along the wavy epidermal junction and around small vessels. This photosensitive pattern affects both forearms and the bridge of the nose. Other patients have more widespread disease."},
      {id:'nose-basal-injury',t:"Nose · basal injury",site:"Basal injury",x:-98.9807,y:120.8923,w:175,pl:1,
        s:"Look for pale vacuoles in the basal row. A shrunken, intensely pink keratinocyte with a condensed nucleus lies near the centre."}
    ]}
]);
