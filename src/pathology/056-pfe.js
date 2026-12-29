register([
  {id:'pfe',name:'Papillary fibroelastoma',short:'Fibroelastoma',type:'Tumors',system:'Cardiovascular',detail:'Mitral valve',
    compareGroup:'mitral',compareLabel:'PFE',
    aliases:'PFE cardiac papillary fibroelastoma heart valve papillae fronds endocardium mitral mass',
    summary:'A small benign tumor branches into delicate fronds on the atrial surface of the anterior mitral leaflet. Compare the attachment with infective endocarditis (IE) at the same site.',
    quiz:{ask:['fronds','cross-section'],wrong:['myxoma','Libman–Sacks endocarditis','Rheumatic heart disease'],
      history:'A 60-year-old woman has a stroke. Echocardiography shows a small, mobile mass on the mitral valve.'},
    stops:[
      {id:'mitral-valve',t:"Mitral valve mass",site:"Fibroelastoma",x:43.3,y:454.25,w:14800,pl:0,
        s:"The open mitral leaflets hang into the left ventricle. Look between them for a spray of fine pink fronds. Follow the fronds back to a narrow stalk."},
      {id:'attachment',t:"Fibrous stalk",x:42.11,y:455.72,w:2350,pl:0,
        s:"The stalk blends into the surface of the leaflet. Follow the intact layers beneath it, then switch to IE to see how the vegetation injures the valve."},
      {id:'fronds',t:"Branching fronds",x:44.3,y:454.5,w:2600,pl:0,
        s:"Some branches run along the plane of the section and divide again. Those cut across look like separate round or oval islands."},
      {id:'cross-section',t:"Cross section of a frond",x:45.02,y:453.39,w:464,pl:0,
        s:"A pale myxoid layer separates the pink center from the thin surface lining. The layer varies in thickness around the frond."},
      {id:'endothelium',t:"Endothelial lining",x:44.533,y:452.96,w:156,pl:0,
        s:"Trace the single layer of flattened endothelial cells. Dark nuclei bulge slightly into the blood. A few slender spindle cells lie deeper in the pale matrix."},
      {id:'mass-detail',t:"Avascular core",x:44.36,y:455.015,w:260,pl:0,
        s:"This frond runs diagonally across the field. Its wavy pink core contains collagen and elastic fibers. Red cells lie outside the papilla. Switch to IE to compare the bacterial colonies and neutrophils at the same spot."}
    ]}
]);
