register([
  {id:'lupus',name:'Systemic lupus erythematosus',short:'Lupus',type:'Conditions',system:'Multisystem',
    stains:kidneyPanel,
    aliases:'SLE lupus autoimmune nephritis Libman–Sacks mitral endocarditis interface dermatitis wire loops full house subendothelial deposits tubuloreticular inclusions electron microscopy EM',
    summary:'This case combines glomerular injury, patchy inflammation of sun-exposed skin and vegetations on the mitral valve.',
    quiz:[
      {answer:'Lupus nephritis',ask:['proliferative-nephritis','wire-loops'],wrong:['diabetic-nephropathy','mcd','Amyloidosis','membranous'],near:['pign','iga-nephropathy'],area:'Urinary',core:true,
        history:'A 26-year-old woman has swollen ankles, joint pain and blood in her urine.',
        click:[
          {at:'wire-loops',find:'a wire loop',w:210,parts:['Wire loop','Hyaline pseudothrombus'],clue:'Look for a capillary with a thick, rigid, bright pink wall.',core:true},
          {at:'subendothelial-deposits',find:'a subendothelial deposit',clue:'Look for a dark, homogeneous band between the basement membrane and the lumen.'}]},
      {answer:'Libman–Sacks endocarditis',ask:['libman-sacks-endocarditis'],wrong:['endocarditis','pfe','Myxomatous mitral valve','myxoma'],area:'Cardiovascular',
        history:'A 33-year-old woman with joint pain has a stroke. Echocardiography shows small growths on the mitral valve.'},
      {answer:'Cutaneous lupus erythematosus',near:['dermatomyositis'],ask:['nose-basal-injury','forearm-interface-dermatitis'],wrong:['psoriasis','eczema','Bullous pemphigoid','Actinic keratosis'],area:'Skin',
        history:'A 26-year-old woman has a red rash on her nose and forearms. It gets worse in the sun.',
        click:[
          {at:'nose-basal-injury',find:'an apoptotic keratinocyte',clue:'Look for a shrunken, bright pink cell in the lowest row of the epidermis.',core:true}]}],
    stops:[
      {id:'proliferative-nephritis',t:"Proliferative lupus nephritis",site:"Lupus nephritis",x:-100.377,y:752.146,w:340,pl:0,
        s:"Compare the crowded tuft with a normal glomerulus. Extra cells narrow the capillary lumina. Many glomeruli in both kidneys are involved."},
      {id:'wire-loops',t:"Wire loops",x:-100.4058,y:752.1218,w:112,pl:0,
        s:"Bulky subendothelial deposits thicken the capillary walls into pink wire loops. In some loops, hyaline material fills the lumen. Switch to EM to see the deposit in the loop at the center."},
      {id:'full-house',stain:'igg',t:"Full house",x:-100.377,y:752.146,w:290,pl:0,
        s:"IgG glows in the stalks, along the walls and in the plugged lumens. Switch to IgA and C3. When IgG, IgA, IgM, C3 and C1q are all positive, the pattern is called full house and points to lupus."},
      {id:'subendothelial-deposits',stain:'em',t:"Subendothelial deposits",x:-100.4058,y:752.1218,w:30,pl:0,
        s:"In the loop at the center a thick, dark band lies between the basement membrane and the endothelium. This is a wire loop. More deposits sit beneath the membrane of the stalk at the bottom. Compare the subepithelial deposits of membranous nephropathy."},
      {id:'tubuloreticular-inclusion',stain:'em',t:"Tubuloreticular inclusion",x:-100.39048,y:752.13252,w:3,pl:0,
        s:"A cluster of fine tubules, each about 25 nm wide, lies in the endothelial cell below its nucleus. Interferon induces these inclusions. They also occur in viral infections such as HIV."},
      {id:'libman-sacks-endocarditis',t:"Libman–Sacks endocarditis",site:"Mitral vegetations",x:41.76,y:455.03,w:8500,pl:0,
        s:"Broad, sterile vegetations sit on both faces of the anterior mitral leaflet. Zoom in to see fibrin trapping red cells above a band of fibrinoid injury."},
      {id:'forearm-interface-dermatitis',t:"Forearm · interface dermatitis",site:"Interface dermatitis",x:271,y:696,w:760,pl:0,
        s:"Follow lymphocytes along the wavy epidermal junction and around small vessels. This photosensitive pattern affects both forearms and the bridge of the nose. Other patients have more widespread disease."},
      {id:'nose-basal-injury',t:"Nose · basal injury",site:"Basal injury",x:-98.9807,y:120.8923,w:175,pl:1,
        s:"Look for pale vacuoles in the basal row. A shrunken, intensely pink keratinocyte with a condensed nucleus lies near the centre."}
    ]}
]);
