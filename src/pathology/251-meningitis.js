// Paired with Naegleria (250). The base of the frontal lobe and a field of the exudate match cell by cell, apart from the organisms.
register([
  {id:'bacterial-meningitis',name:'Bacterial meningitis',short:'Bacterial meningitis',type:'Infections',system:'Nervous',stains:['gram'],compareLabel:'Bacterial',
    aliases:'acute purulent meningitis pyogenic leptomeningitis pneumococcal pneumococcus Streptococcus pneumoniae Gram-positive diplococci neutrophils fibrin pus exudate convexity Virchow–Robin perivascular space phlebitis thrombophlebitis vein thrombosis',
    summary:'Pus fills the subarachnoid space over the whole brain, while the pia keeps it out of the cortex. Follow it into the sulci, along small vessels and around a clotted vein. A Gram stain shows the bacteria, pneumococci in this example.',
    quiz:{ask:['purulent-exudate','sulcus','gram-positive-diplococci'],wrong:['Cryptococcal meningitis','Tuberculous meningitis','Viral meningitis','Subarachnoid hemorrhage'],alone:true,core:true,
      history:'A 64-year-old man has a fever, a stiff neck and confusion that worsen within hours.'},
    stops:[
      {id:'convexity',t:"Pus over the brain",site:"Purulent exudate",x:-14,y:50,w:150000,pl:1,at:[-40,31],
        s:"A gray-violet layer covers the surface of the brain and dips into every sulcus. It is thickest over the convexity. In Normal the same space is clear."},
      {id:'sulcus',t:"Pus in a sulcus",x:-17,y:22,w:12000,pl:1,
        s:"The exudate fills this sulcus from bank to bank and surrounds its arteries and veins. The cortex on either side keeps its normal thickness."},
      {id:'frontal-base',t:"Base of the frontal lobe",x:-60,y:97,w:18000,pl:1,
        s:"Pus lies between the pink dura below and the brain above. The cortex is intact. Select Naegleria to see the same exudate with necrosis and hemorrhage above it."},
      {id:'purulent-exudate',t:"Neutrophils and fibrin",x:-60.0958,y:94.9019,w:170,pl:1,
        s:"Neutrophils lie in a mesh of pink fibrin threads, with a few macrophages and lymphocytes among them. Tiny gray-blue pairs between the cells are bacteria. H&E barely shows them."},
      {id:'gram-positive-diplococci',stain:'gram',t:"Gram-positive diplococci",x:-60.15,y:95.09,w:84,pl:1,
        s:"Pneumococci stain violet and lie in pairs, with the two cocci tapering away from each other. Some lie over neutrophils. After antibiotics they may lose the violet stain or disappear."},
      {id:'intact-pia',t:"The pia as a barrier",x:-45.55,y:26.05,w:420,pl:1,
        s:"The exudate stops at the pia. The outer cortex below it is swollen and full of small holes but contains no neutrophils. Pus within the brain itself would indicate cerebritis or an abscess."},
      {id:'perivascular-spread',t:"Along a vessel into the cortex",x:-45.05,y:25.8,w:260,pl:1,
        s:"Neutrophils line both sides of an arteriole that runs down from the pia. They have followed the space around it, known as the Virchow–Robin space, and stay within it."},
      {id:'vein-thrombosis',t:"Clotted vein",x:-30.917,y:15.252,w:900,pl:1,
        s:"Layers of platelets, fibrin and red cells fill this inflamed vein. Clotting of the veins and spasm of the arteries can add an infarct to the infection. Compare the open vessel on the right."}
    ]}
]);
