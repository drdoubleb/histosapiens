// Hypertension: what it does to the kidney, the heart and the deep parts of the brain. Each organ is a case of its own. The last entry shows them
// together and adds the plaques of the atherosclerosis case.
register([
  {id:'nephrosclerosis',name:'Hypertensive nephrosclerosis',short:'Nephrosclerosis',type:'Conditions',system:'Urinary',detail:'Kidney',stains:['pas','silver'],
    aliases:'arterionephrosclerosis benign nephrosclerosis arteriolar hyalinosis hyaline arteriolosclerosis fibroelastic intimal thickening global glomerulosclerosis thyroidization tubular atrophy interstitial fibrosis IFTA hypertension high blood pressure chronic kidney disease CKD',
    summary:'Narrowed arteries and arterioles starve the cortex, which shrinks into small scars beneath the capsule. The nephrons between the scars are preserved. Aging and diabetes add to the same changes.',
    quiz:{accept:['Arterionephrosclerosis','Benign nephrosclerosis'],ask:['scar','subcapsular-scars'],wrong:['diabetic-nephropathy','fsgs','ain','Chronic pyelonephritis'],core:true,
      history:'A 66-year-old woman has a slowly rising creatinine and a trace of protein in her urine. Both kidneys are small, and their surface is finely granular.',
      click:[{at:'scar',find:'a globally sclerosed glomerulus',xy:[-107.8655,757.6915],parts:['Globally sclerosed glomerulus',"Collagen within Bowman's capsule"],clue:'Look for a round, solid, pale pink structure larger than any tubule.',core:true},
        {at:'scar',find:'a hyalinized arteriole',xy:[-107.8265,757.4425],parts:['Hyaline arteriolosclerosis'],clue:'Look for a small ring with a smooth, glassy pink wall and a narrow lumen.',core:true}]},
    stops:[
      {id:'subcapsular-scars',t:'Scars beneath the capsule',site:'Nephrosclerosis',x:-107.9,y:757.7,w:5000,pl:0,
        s:'A pale wedge with its base at the capsule interrupts the cortex, and the surface dips over it. Many such dips make the kidney finely granular. The cortex on either side is preserved.'},
      {id:'scar',t:'Inside a scar',x:-107.9,y:757.6,w:420,pl:0,
        s:'Everything has shrunk. A glomerulus has turned into a solid ball. Atrophic tubules lie apart in collagen, some filled with pink casts like thyroid follicles. Arterioles have thick, glassy walls. Lymphocytes are common in such scars and do not mean active nephritis.'},
      {id:'sclerosed-glomerulus',stain:'pas',t:'Global sclerosis',x:-107.825,y:751.348,w:190,pl:0,
        s:'PAS shows the tuft as a small knot of folded membranes. Pale collagen fills the space between it and Bowman’s capsule. Atrophic tubules nearby have thick, magenta basement membranes.'},
      {id:'ischemic-glomerulus',stain:'silver',t:'Ischemic glomerulus',x:-109.372,y:762.948,w:240,pl:0,
        s:'Too little blood reaches this glomerulus. The tuft has shrunk and its membranes are wrinkled, as the black lines show. Bowman’s capsule is thick and layered. In time the tuft becomes solid.'},
      {id:'afferent-arteriole',t:'Hyaline in the afferent arteriole',x:-100.262,y:752.16,w:120,pl:0,
        s:'Smooth pink hyaline replaces the muscle on one side of the afferent arteriole, below, and narrows its lumen. The efferent arteriole, above, is spared. Compare diabetic nephropathy at the same place, where both are affected.'},
      {id:'arcuate-artery',stain:'pas',t:'Intimal thickening',x:-99.519,y:734.37,w:420,pl:0,
        s:'The intima of this arcuate artery is as thick as its media. Magenta lines are split layers of the elastic lamina with collagen between them. Switch to Normal to see how wide the lumen should be.'},
      {id:'spared-glomerulus',t:'A spared glomerulus',x:-100.377,y:752.146,w:290,pl:0,
        s:'Away from the scars most glomeruli stay open. They take over the work of those that are lost and become larger. Compare the size with Normal.'}
    ]},
  {id:'hypertensive-heart',name:'Hypertensive heart disease',short:'Hypertensive heart',type:'Conditions',system:'Cardiovascular',detail:'Heart',
    aliases:'left ventricular hypertrophy LVH concentric hypertrophy cardiac hypertrophy boxcar nuclei interstitial fibrosis hypertension high blood pressure heart failure preserved ejection fraction',
    summary:'The left ventricle adapts to a high pressure. Its wall thickens at the expense of the chamber as the muscle cells grow wider. The thick, stiff wall fills poorly and needs more blood than the coronary arteries can bring.',
    quiz:{accept:['Left ventricular hypertrophy'],ask:['boxcar-nuclei','wide-fibers'],wrong:['Amyloidosis','Viral myocarditis','Dilated cardiomyopathy','Healed myocardial infarct'],near:['Hypertrophic cardiomyopathy'],core:true,
      history:'A 61-year-old man is short of breath when he climbs stairs. His ECG shows high voltages, and the wall of his left ventricle is 20 mm thick.',
      click:[{at:'boxcar-nuclei',find:'a boxcar nucleus',xy:[75.7068,499.8842],parts:['Enlarged cardiomyocyte nucleus'],clue:'Look for a large, dark nucleus with square ends in the middle of a fiber.',core:true}]},
    stops:[
      {id:'thick-wall',t:'Concentric hypertrophy',site:'Hypertensive heart',at:[69,480],x:46,y:480,w:92000,pl:0,
        s:'The free wall of the left ventricle is about 20 mm thick, and the septum is thick too. The chamber has become narrow, while the outline of the heart has hardly changed. Switch to Normal and compare the walls.'},
      {id:'boxcar-nuclei',t:'Boxcar nuclei',x:75.6755,y:499.8738,w:240,pl:0,
        s:'The muscle fibers are half as wide again as normal. Many nuclei are large, dark and squared off like a boxcar. The cells have grown but not divided.'},
      {id:'wide-fibers',t:'Wide fibers, cut across',x:73.2015,y:485.9685,w:290,pl:0,
        s:'In cross section the muscle cells are wide and angular, with dark nuclei of uneven size. The capillaries now lie farther from the middle of each cell.'},
      {id:'interstitial-fibrosis',t:'Interstitial fibrosis',x:73.55,y:485.75,w:290,pl:0,
        s:'Pale pink collagen fills the gaps between the cells and stiffens the wall. Compare cardiac amyloidosis, where the walls are thick because of deposits between shrunken fibers.'}
    ]},
  {id:'hypertensive-brain',name:'Hypertensive intracerebral hemorrhage',short:'Deep hemorrhage',type:'Conditions',system:'Nervous',detail:'Brain',
    aliases:'hypertensive hemorrhage hemorrhagic stroke putamen basal ganglia lenticulostriate perforating arteries hyaline arteriolosclerosis arteriolosclerosis lipohyalinosis Charcot–Bouchard lacune lacunar infarct cerebral small vessel disease hypertension high blood pressure',
    summary:'Small arteries that perforate the deep nuclei harden and narrow. If one ruptures, blood splits the putamen or its neighbors. If one closes, a small infarct is left, a lacune. Both are shown here, one on each side.',
    quiz:[
      {answer:'Hypertensive hemorrhage',accept:['Hypertensive intracerebral hemorrhage','Putaminal hemorrhage'],ask:['deep-hemorrhage'],wrong:['caa','acute-infarct','gbm','Cavernous malformation'],core:true,
        history:'A 58-year-old man collapses in his garden. His left arm and leg are paralyzed, and he dies the next day.'},
      {answer:'Hyaline arteriolosclerosis',accept:['Arteriolosclerosis'],ask:['hyaline-arteriole'],wrong:['caa','Fibrinoid necrosis','Primary angiitis of the central nervous system','CADASIL'],core:true,
        history:'A 74-year-old woman has grown slow and unsteady over several years. MRI shows many small lesions in the deep nuclei.',
        click:[{at:'hyaline-arteriole',find:'the hyaline wall of an arteriole',xy:[34.553,73.178],parts:['Hyaline arteriolosclerosis'],clue:'Look for smooth, bright pink material around a small lumen.',core:true}]}],
    stops:[
      {id:'deep-hemorrhage',t:'Hemorrhage in the putamen',site:'Deep hemorrhage',x:-28,y:76,w:66000,pl:0,
        s:'Fresh blood splits the right putamen and pushes the globus pallidus, internal capsule and insula aside. Compare the lobar hemorrhage of cerebral amyloid angiopathy, which lies just beneath the cortex.'},
      {id:'clot-edge',t:'Edge of the clot',x:-21.7,y:77.7,w:1100,pl:0,
        s:'Red cells and layers of platelets and fibrin end at pale, swollen brain. Red cells track into the tissue. No macrophages or iron pigment have appeared yet, so the blood is fresh.'},
      {id:'hyaline-arteriole',t:'Hyaline arteriolosclerosis',x:34.553,y:73.153,w:260,pl:0,
        s:'Glassy pink material has replaced the muscle of this arteriole in the left putamen, and little of the lumen is left. The clear space around it has widened. Switch to Normal to see the same vessel with a thin, muscular wall.'},
      {id:'lacune',t:'Lacune',x:31.1,y:79.8,w:8000,pl:0,
        s:'A cavity about 4 mm long is what remains of a small infarct in the left putamen. A few strands cross it. Lacunes in the internal capsule, pons and thalamus cause pure weakness or pure loss of sensation.'},
      {id:'lacune-wall',t:'Wall of the lacune',x:30.2,y:78.6,w:700,pl:0,
        s:'Glial fibers and reactive astrocytes line the cavity. Macrophages linger inside. Some hold brown hemosiderin, because a little blood escaped as the tissue died.'}
    ]},
  {id:'hypertension',name:'Hypertension',short:'Hypertension',type:'Conditions',system:'Multisystem',stains:['pas','silver'],
    members:['nephrosclerosis','hypertensive-heart','hypertensive-brain','athero'],
    aliases:'high blood pressure hypertensive disease arterial hypertension hypertensive end-organ damage arteriolosclerosis',
    summary:'Years of high blood pressure thicken the heart, harden the arterioles of the kidney and brain, and speed up atherosclerosis in the large arteries. Follow one patient from organ to organ.',
    quiz:false,   // each organ has its own questions
    stops:[
      {from:'hypertensive-heart',findings:['thick-wall','boxcar-nuclei']},
      {from:'nephrosclerosis',findings:['subcapsular-scars','scar','afferent-arteriole','arcuate-artery']},
      {from:'hypertensive-brain',findings:['deep-hemorrhage','hyaline-arteriole','lacune']},
      {from:'athero',findings:['carotid-bulb','right-coronary-stenosis']}
    ]}
]);
