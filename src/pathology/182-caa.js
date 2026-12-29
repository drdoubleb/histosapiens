// The arteries and arterioles are those of the normal slide. The shared comparison with Alzheimer's disease shows where the amyloid lies:
// in vessels here, in plaques there.
register([
  {id:'caa',name:'Cerebral amyloid angiopathy',short:'Amyloid angiopathy',type:'Conditions',system:'Nervous',stains:['congo','polarized','abeta'],
    compareGroup:'neurodegeneration',compareLabel:'CAA',
    aliases:'CAA congophilic angiopathy amyloid beta Aβ lobar hemorrhage intracerebral haemorrhage bleed stroke double barrel vessel within a vessel leptomeningeal artery arteriole microbleed hemosiderin',
    summary:'Amyloid-β replaces the muscle of small arteries in the meninges and cortex. The brittle vessels leak or rupture, here with a lobar hemorrhage. Compare H&E, Congo red, polarized light and the immunostain in the same vessels.',
    quiz:{ask:['split-wall','congo-red','birefringence'],wrong:['Hyaline arteriolosclerosis','Primary angiitis of the CNS','Arteriovenous malformation','athero'],alone:true,core:true,
      history:'A 79-year-old woman has a sudden headache and weakness. CT shows a large bleed near the surface of the brain.'},
    stops:[
      {id:'lobar-hemorrhage',t:"Lobar hemorrhage",site:"Lobar hemorrhage",x:-34,y:42,w:62000,pl:0,
        s:"A blood clot splits the white matter of the right hemisphere, on your left, and bends the sulci around it. The basal ganglia and thalamus are spared. Bleeding from hypertension favors those deep nuclei."},
      {id:'clot-edge',t:"Edge of the clot",x:-23.2,y:42,w:1600,pl:0,
        s:"Red cells alternate with pale layers of platelets and fibrin. Beyond them, red cells track into swollen, vacuolated white matter. The glial nuclei next to the clot are flattened."},
      {id:'meningeal-arteries',t:"Arteries in a sulcus",site:"Meningeal arteries",x:41.9,y:35.45,w:1600,pl:0,
        s:"The walls of these arteries look smooth, pink and glassy. Switch to Normal to see the rows of dark muscle nuclei that amyloid has replaced."},
      {id:'split-wall',t:"Vessel within a vessel",x:42.0383,y:35.0893,w:520,pl:0,
        s:"The thickened wall has split into two rings. No muscle nuclei remain, but flat endothelial nuclei still line the lumen. Splitting marks severe disease."},
      {id:'congo-red',stain:'congo',t:"Orange-red amyloid",x:42.0383,y:35.0893,w:520,pl:0,
        s:"Both rings of the same artery take up Congo red. The thin adventitia outside them does not. Compare the neighboring arteries at lower power."},
      {id:'birefringence',stain:'polarized',t:"Apple-green birefringence",x:42.0383,y:35.0893,w:520,pl:0,
        s:"Under crossed polarizers the amyloid turns apple green. The fibrils run around the lumen, so the ring darkens where it lies along either polarizer."},
      {id:'early-amyloid',stain:'abeta',t:"Early involvement",x:41.761,y:35.7691,w:460,pl:0,
        s:"Amyloid-β forms a ring in the outer part of this wall. Inside it, blue nuclei of surviving muscle cells remain. Amyloid first appears here, between the muscle and the adventitia."},
      {id:'cortical-arteriole',stain:'abeta',t:"Arteriole entering the cortex",site:"Cortical arteriole",x:53.45,y:42.05,w:560,pl:0,
        s:"Follow the brown wall from the pia into the upper layers. Fine projections run from its outer edge into the neuropil. Select AD to see amyloid in plaques instead of vessels."},
      {id:'capillary-amyloid',stain:'abeta',t:"Capillary amyloid",x:50.6093,y:40.8662,w:130,pl:0,
        s:"A brown cuff surrounds the capillary at the center. Amyloid reaches the capillaries in only some patients."},
      {id:'old-bleed',t:"Old microhemorrhage",x:54.3604,y:45.8678,w:190,pl:0,
        s:"Macrophages filled with golden-brown hemosiderin gather around a thick-walled arteriole. They record an earlier leak. On MRI such deposits appear as small dark spots in the cortex."}
    ]}
]);
