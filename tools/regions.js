// The places tools/scan.js renders. Each group was written when its part of the body was built or changed, and stays as a guard on it.
// A group is {name, about, px (the pixel sizes to try, um), tiles (per pixel size and place), and either
//   areas:  [[plane, sex, x_mm, y_mm, half_width_mm, label], ...]   tiles scattered over the area (ySpan stretches or squeezes it vertically), or
//   points: [[plane, sex, x_mm, y_mm, label], ...]                  tiles centred on the point at every pixel size, shifted a few pixels each time}.
// Pixel sizes sit on both sides of the sizes where a tissue changes its level of detail (5.9 and 6, 49 and 50, ...): that is where seams and
// missing labels turn up. When you add a tissue, add a group with a point on each of its parts and each of its borders.
const both=(plane,list)=>list.flatMap(([x,y,n])=>[[plane,0,x,y,n],[plane,1,x,y,n+' (m)']]);
const bothAreas=(plane,list)=>list.flatMap(([x,y,r,n])=>[[plane,0,x,y,r,n],[plane,1,x,y,r,n+' (m)']]);
const COARSE=[0.5,2,8,32,128,512],WIDE=[0.3,1,2,4,8,13,16,25,32,40,64,128,256,512];
const FINE=[0.15,0.3,0.6,1,1.5,2,3,4,5,5.9,6,8,9.9,10,11.9,12,16,20,30,40,49,50,55.9,56,60,100,149,151,250,251,400,1000];

module.exports=[
  {name:'brain-coronal',about:'cerebrum, deep nuclei, midbrain, temporal lobe',px:COARSE,tiles:14,
    areas:[[0,0,0,70,60,'cerebrum'],[0,0,25,78,22,'deep nuclei'],[0,0,0,105,22,'midbrain'],[0,0,28,100,14,'temporal lobe']]},
  {name:'brainstem-coronal',about:'pons, medulla, cord, cerebellum',px:COARSE,tiles:12,
    areas:[[0,0,0,125,18,'pons'],[0,0,0,158,14,'medulla'],[0,0,0,195,10,'cord'],[0,0,0,105,14,'midbrain'],[0,0,25,126,20,'cerebellum']]},
  {name:'brain-sagittal',about:'cerebrum, midline structures, posterior fossa, calcarine cortex',px:COARSE,tiles:14,
    areas:[[1,0,0,65,70,'cerebrum'],[1,0,10,95,25,'midline'],[1,0,20,125,25,'posterior fossa'],[1,0,55,72,12,'calcarine']]},
  {name:'transverse',about:'every section on the transverse slide',px:[0.3,1,2,5,8,13,16,25,32,64,128,512],tiles:10,ySpan:0.6,
    areas:bothAreas(2,[[20,22,18,'midbrain'],[66,22,21,'pons'],[21.5,51,10,'medulla'],[58.5,51,19,'cervical cord'],[21.4,71.5,5,'thoracic cord'],[41.3,71.5,6,'lumbar cord'],[64.4,71.5,8.5,'sacral cord']])},
  {name:'junctions',about:'appendix and ileum into the caecum; craniocervical junction',px:[0.4,1,2,5,8,13,20,32,64,128,400],tiles:14,
    areas:[[0,0,-112,829,6,'appendix mouth'],[0,0,-112,804,7,'ileocaecal'],[0,0,-122,820,16,'caecum'],[1,0,16,155,14,'craniocervical'],[1,0,15,115,22,'brainstem']]},
  {name:'neck-abdomen',about:'neck, caecum, abdomen, choroid plexuses, bladder necks, folded gut',px:[0.3,1,2,4,8,13,16,25,32,64,128,256,512],tiles:12,
    areas:[[0,0,0,255,35,'neck'],[0,0,-108,825,28,'caecum'],[0,0,0,760,150,'abdomen'],[0,0,6,66,6,'plexus, lateral ventricle'],[0,0,27,96.4,3,'plexus, temporal horn'],
      [1,0,-45,888,12,'bladder'],[1,1,-36,878,12,'bladder (m)'],[1,0,29,132,9,'plexus, fourth ventricle'],[1,0,6,58.5,14,'plexus, third ventricle'],[1,0,-30,700,60,'gut, sagittal'],[1,1,-20,900,40,'pelvis (m)'],[1,0,-28,300,40,'neck, sagittal']]},
  {name:'neck-sagittal',about:'larynx, trachea, mouth',px:WIDE,tiles:16,
    areas:[[1,0,-27,250,32,'larynx'],[1,1,-27,250,32,'larynx (m)'],[1,0,-22,340,50,'trachea'],[1,1,-22,340,50,'trachea (m)'],[1,0,-40,190,40,'mouth']]},
  {name:'pharynx-nose',about:'craniocervical junction, pharynx, nose, tongue base, adenoid, palate',px:WIDE,tiles:14,
    areas:[[0,0,0,180,36,'craniocervical'],[0,1,0,180,36,'craniocervical (m)'],[0,0,0,216,24,'pharynx'],[0,1,0,216,24,'pharynx (m)'],[1,0,-55,145,45,'nose'],[1,1,-55,145,45,'nose (m)'],
      [1,1,-28,200,14,'tongue base'],[1,0,-25,130,10,'adenoid'],[1,1,-38,160,12,'palate']]},
  {name:'ear',about:'outer, middle and inner ear; organ of Corti',px:WIDE,tiles:14,
    areas:[[0,0,62,140,34,'ear'],[0,1,-62,140,34,'ear, other side (m)'],[0,0,46,148,9,'inner ear'],[0,1,-46,148,9,'inner ear, other side (m)'],[0,0,41.6,153,0.6,'organ of Corti']]},
  {name:'skin-areas',about:'scalp, arm, sole, face, groin',px:WIDE,tiles:14,
    areas:[[0,0,0,6,30,'scalp'],[1,1,40,20,60,'scalp, sagittal (m)'],[0,1,250,460,20,'arm (m)'],[0,0,130,1712,40,'sole'],[1,0,-95,170,30,'face'],[0,1,0,950,60,'groin (m)']]},
  {name:'skin-parts',about:'hair bulb, sebaceous gland and duct, arrector, Meissner and Pacinian corpuscles',tiles:4,
    px:[0.15,0.3,0.6,1,1.5,2,3,4,6,8,10,11.9,12,13,16,25,32,35,36,40,47,48,50,59,60,64,128,256,512],
    points:[[0,0,-7.11,1.6,'hair bulb'],[0,0,-7.6,0.62,'sebaceous gland'],[0,0,-7.57,0.54,'sebaceous duct'],[0,0,-7.74,0.62,'arrector'],[0,0,128.38,1705.35,'Meissner'],[0,0,128.17,1708.37,'Pacinian'],
      [0,1,-269.9,695.3,'arm (m)'],[1,1,-1.79,0.53,'scalp, sagittal (m)'],[1,0,-2.31,1.51,'hair bulb, sagittal'],[0,1,132.21,1714.25,'Pacinian 2 (m)']]},
  {name:'tongue',about:'circumvallate, fungiform and filiform papillae, taste buds, glands, the seams with the mouth floor',tiles:4,
    px:[0.15,0.3,0.6,1,1.5,2,3,4,5,6,7,8,10,11.9,12,13.9,14,16,24,25,32,40,50,69,70,71,100,128,159,160,161,256,512],
    points:[[1,1,-39.3,168.6,'circumvallate'],[1,1,-40.25,168.05,'trench'],[1,1,-40.33,167.78,'taste bud'],[1,1,-40.52,168.71,'duct'],[1,0,-40.6,170.7,'glands'],[1,1,-47,165,'filiform'],[1,1,-44.4,165.4,'fungiform'],
      [1,0,-80.6,166.2,'tip'],[1,1,-37.9,169.2,'seam, back'],[1,0,-83.55,169.4,'seam, front'],[1,1,-34.5,171.2,'boundary, back'],[1,1,-84.3,169.3,'boundary, front'],[1,0,-60,160.3,'mid']]},
  {name:'knee',about:'cartilage, menisci, cruciate and collateral ligaments, entheses, synovium; both legs',tiles:3,
    px:[0.15,0.3,0.6,1,1.5,2,3,4,5,6,7.9,8,10,12,16,20,29,30,31,40,60,100,159,161,200,251,300,512,1000],
    points:[[99.5,1262,'knee'],[81,1264.75,'cartilage'],[73,1265.3,'meniscus'],[99.5,1258,'cruciates'],[94.95,1253.15,'enthesis'],[65.6,1254.2,'synovium'],[64.5,1280,'medial collateral'],[135.5,1262,'lateral'],
      [134,1298,'lateral collateral, end'],[66,1240,'medial collateral, top'],[91.5,1262,'synovial fat'],[100,1266,'eminence'],[67,1310,'medial collateral, end'],[100,1238,'cut end']]
      .flatMap(([x,y,n])=>[[0,0,x,y,n],[0,1,-x,y,n+', other leg (m)']])},
  {name:'eye',about:'lids, conjunctiva, lacrimal gland, cornea, angle, iris, lens, ciliary body, ora',px:FINE,tiles:2,
    points:both(1,[[-80,117.5,'eye'],[-85,110.3,'upper lid'],[-86.9,112.3,'lid margin'],[-83.4,109.6,'meibomian'],[-79.8,107.4,'fornix'],[-86.2,105.9,'lacrimal'],[-84,126.5,'lower lid'],[-80.6,128.2,'lower fornix'],
      [-81.95,111.25,'angle'],[-80.4,110.6,'ciliary body'],[-80.8,113.6,'lens'],[-82.6,114.6,'iris'],[-77.6,107.4,'ora'],[-89.5,119,'wall'],[-85.95,118,'cornea'],[-82.9,111.4,'limbus'],[-81.9,125.2,'angle, lower'],[-77,128.9,'ora, lower']])},
  {name:'olfactory',about:'olfactory mucosa and the cribriform plate',px:FINE,tiles:2,
    points:both(1,[[-54,129.3,'mid'],[-53.05,129,'epithelium'],[-53.05,128.75,'lamina propria'],[-52.3,128,'plate'],[-51.42,127.25,'hole'],[-61,131.5,'front'],[-47,126.7,'back'],[-64.5,132,'plate, front'],
      [-44.5,124.6,'plate, back'],[-54,127.6,'top'],[-57.5,130.5,'front 2'],[-49.5,127.6,'back 2'],[-62.5,131.9,'blend, front'],[-45.6,126,'blend, back']])},
  {name:'adrenal',about:'capsule, the three zones and their borders, medulla, vein, the tips of both glands',px:FINE,tiles:2,
    points:both(0,[[78,683.5,'left gland'],[-57,686,'right gland'],[75.2,678.7,'capsule'],[75.3,679.3,'fasciculata'],[75.45,680.15,'reticularis'],[75.6,680.75,'medulla'],[82.2,679.2,'vein'],[89.6,682.6,'left tip'],
      [67.8,690.5,'left tip 2'],[-63.8,693.6,'right tip'],[-51.5,688.8,'right medial tip'],[-56.8,682.6,'right apex'],[-56.6,685.4,'right crotch'],[75.3,678.86,'glomerulosa to fasciculata'],[75.4,679.95,'fasciculata to reticularis'],[75.5,680.4,'reticularis to medulla']])},
  {name:'parathyroid-nodes',about:'parathyroid glands; axillary, inguinal and hilar lymph nodes',px:FINE,tiles:2,
    points:both(0,[[-13,262.5,'superior parathyroid'],[22.3,298.4,'inferior parathyroid'],[-11.7,262.5,'parathyroid capsule'],[-13.02,262.44,'oxyphil'],[152,399,'axillary node'],[153.85,402.3,'hilum'],[152,399.5,'medulla'],
      [152.642,395.29,'high endothelial venule'],[155.09,394.9,'follicle'],[152.04,394.55,'subcapsular sinus'],[148,400.2,'paramedullary'],[-152,399,'axillary node, right'],[38,918,'inguinal node'],[38,921.6,'inguinal hilum'],[55.5,392.5,'hilar node, left'],[-46.5,393,'hilar node, right']])},
  {name:'gallbladder-tubes-ureters',about:'gallbladder folds, fallopian tube, ureters',px:FINE,tiles:2,
    points:both(0,[[-72,660,'gallbladder'],[-64,657.7,'folds'],[-63.62,657.07,'fold'],[-63.745,657.194,'notch'],[-56.404,633.068,'neck'],[-63.4,658.07,'wall'],[-80.6,651.4,'bed'],[38,823.6,'tube'],[37.655,824.1,'tube folds'],[38.158,823.68,'tube islands'],
      [37.74,824.131,'tube join'],[25,819.6,'isthmus'],[42,836,'tube end'],[41,830,'ampulla'],[-38,823.6,'tube, right'],[-49.6,805,'ureter'],[-50.99,805,'urothelium'],[49.6,805,'ureter, left']])},
  {name:'biliary',about:'hepatic ducts in their sheath, cystic duct, common bile duct closed against the duodenum, pancreatic duct, ampulla and papilla',px:FINE,tiles:2,
    points:both(0,[[-39.4,622.888,'right hepatic duct'],[-38.786,622.272,'portal sheath'],[-27.026,622.457,'left hepatic duct'],[-33.3,626.6,'hepatic duct junction'],[-35.45,650,'common hepatic duct'],
      [-31.28,658.74,'peribiliary gland'],[-43.269,646.749,'spiral fold'],[-54.6,635,'cystic duct from gallbladder'],[-35.938,662.924,'cystic duct into common hepatic duct'],[-31.1,670.7,'duct closed above duodenum'],
      [-32,685.5,'duct closed below duodenum'],[-32.887,695.451,'duct in pancreas'],[0.298,701.936,'pancreatic duct'],[-38.4,705.6,'pancreatic duct into ampulla'],[-39.589,707.446,'ampulla'],
      [-41.648,707.414,'sphincter of Oddi'],[-43.198,709.812,'papilla tip'],[-42.614,711.544,'papilla villi']])},
  {name:'vessels',about:'aorta, vena cava, femoral, carotid, jugular, vertebral, renal and pulmonary vessels; venous valves',px:FINE,tiles:2,
    points:both(0,[[18.25,650,'aortic wall'],[17.6,650,'aortic intima'],[18.76,650.09,'vasa vasorum'],[-23.9,650,'vena cava'],[61.25,960,'femoral artery'],[61.034,960,'internal elastic lamina'],[61.47,960,'external elastic lamina'],
      [44,985,'femoral vein'],[46.748,1004.5,'valve'],[44.2,1009.95,'cusp base'],[47.14,1003.5,'cusp tip'],[-46.748,1004.5,'valve, right'],[50.3,1077,'valve, lower'],[46.55,840,'iliac turn'],[52.4,985,'paired walls'],
      [43.75,262,'carotid'],[57.45,262,'jugular'],[11.9,162.8,'vertebral'],[12.1,162.8,'vertebral seam'],[36,741,'renal'],[-26.5,360,'superior vena cava'],[10,420,'pulmonary trunk'],[19,436,'thoracic aorta']])
      .concat(both(1,[[7.5,470,'descending aorta'],[-49,400,'ascending aorta'],[-20,347,'arch']]))},
  {name:'thymus',about:'involuted thymus: islands, Hassall corpuscles, capsule, fat, the aorta behind',px:FINE,tiles:2,
    points:both(1,[[-46.07,366.13,'thymus'],[-40.3,345.84,'island'],[-39.85,342.13,'Hassall'],[-36.5,328.5,'upper tip'],[-53.5,388,'lower tip'],[-49.8,363.6,'notch'],[-44.6,367,'capsule'],[-41.1,363.1,'aorta behind'],[-39.5,345,'arch'],[-47.5,372,'fat'],[-52.3,387.5,'tip fat']])},
  {name:'heart',about:'Purkinje fibres, endocardium, both ventricles, the coronary grooves and their vessels',px:FINE,tiles:2,
    points:both(0,[[69.07,486,'Purkinje, left ventricle'],[27.45,486,'septal side'],[68.93,486,'endocardium'],[-28,470,'right ventricle'],[1.5,490,'septum, right side'],[-35.25,448.14,'right groove'],[-33,446.3,'right coronary'],
      [-36.75,450.3,'vein wall'],[70,443,'left groove'],[67.9,441,'circumflex'],[72.5,446,'great cardiac vein'],[46,478,'left ventricle'],[60,512,'apex']])
      .concat(both(1,[[-54.02,434.95,'Purkinje, right ventricle'],[-56.11,438.63,'Purkinje 2'],[-43.6,458,'right ventricle'],[-30,474,'left ventricle'],[-21.2,474,'left ventricular wall']]))},
  {name:'teeth',about:'incisors in their sockets: pulp, odontoblasts, dentin, cementum, ligament, bone, gum',px:FINE,tiles:2,
    points:both(1,[[-88,173,'incisors'],[-88.1,157.6,'upper root'],[-88.4,159.87,'odontoblasts'],[-86.45,158.9,'ligament'],[-86.05,152.25,'upper apex'],[-87.55,162.75,'neck, palatal'],[-92.1,161.1,'crest, upper labial'],[-91.56,168.85,'pulp horn'],
      [-93.1,167.32,'dentin-enamel junction'],[-92.0,172.6,'upper edge'],[-91.2,174.1,'lower edge'],[-85.55,154.99,'cellular cementum'],[-86.2,158.97,'alveolar bone'],[-87.5,197.5,'lower apex'],[-92.6,185.2,'crest, lower labial'],
      [-87.8,184.2,'crest, lower lingual'],[-91.8,188.5,'labial plate'],[-89,192,'lower root'],[-90.8,186.09,'odontoblasts, lower'],[-84,188,'mandible, lingual'],[-88.3,151,'maxilla'],[-89,159.7,'pulp core']])},
  {name:'vestibule',about:'utricle, saccule, ampulla and crista, vestibular ganglion and its twigs; both ears',px:FINE,tiles:2,
    points:[[46.1,143.7,'vestibule'],[46.3,143.67,'utricular macula'],[43.97,144.62,'saccular macula'],[44.72,144.62,'saccule'],[45.75,140.75,'ampulla'],[45.65,140.9,'crista'],[45.57,141.3,'crista base'],[45.9,140.2,'cupula'],
      [40.55,147.8,'ganglion'],[42.9,145.6,'twig'],[43.5,142.5,'ampullary twig'],[44.4,143.62,'utricular twig'],[47.75,139.75,'lateral canal'],[48.7,143.5,'oval window'],[41.5,147.3,'fundus'],[45.3,143.75,'twig end']]
      .flatMap(([x,y,n])=>[[0,0,x,y,n],[0,1,x,y,n+' (m)'],[0,0,-x,y,n+', other ear'],[0,1,-x,y,n+', other ear (m)']])},
];
