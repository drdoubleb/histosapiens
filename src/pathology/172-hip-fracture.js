register([
  {id:'hip-fracture',name:'Femoral neck fracture',short:'Hip fracture',type:'Conditions',system:'Musculoskeletal',detail:'Left hip · acute intracapsular fracture',
    aliases:'hip fracture fractured hip fractured neck of femur proximal femur intracapsular fracture transcervical femoral neck hematoma haemorrhage haemarthrosis',
    summary:'A fresh break crosses the left femoral neck inside the joint capsule. The fragments have shifted slightly. The head remains seated in the acetabulum.',
    quiz:{answer:'Acute fracture',clue:'Two bony struts end abruptly. Fresh blood lies between the marrow fat cells, without any new bone.',
      ask:['trabecula','femoral-neck','fracture-hematoma'],wrong:['Osteonecrosis','Osteomyelitis','Fibrous dysplasia','Paget disease of bone'],core:true,
      history:'An 82-year-old woman has severe pain in her left hip and cannot stand.',
      click:[
        {at:'bone-fragment',find:'a splinter of bone',clue:'Look for a loose, angular pink piece within the blood.'}]},
    stops:[
      {id:'femoral-neck',t:"Intracapsular fracture",site:"Fracture",x:114,y:926,w:106000,h:82500,pl:0,
        s:"Follow the red line across the neck, between the round head and the trochanters. Both ends of the break lie inside the fibrous capsule."},
      {id:'superior-cortex',t:"Superior cortical gap",x:127.87,y:915.69,w:13400,h:8900,pl:0,
        s:"A clot separates the jagged ends of the thin upper cortex. Switch to Normal to trace the continuous pink shell. Displacement here can damage the vessels supplying the femoral head."},
      {id:'inferior-cortex',t:"Inferior cortical step",x:99.9,y:936.43,w:6500,h:4550,pl:0,
        s:"The break also crosses the thicker cortex below. Note the small step between the two outer surfaces and the splinters between the ends."},
      {id:'hemarthrosis',t:"Blood in the hip joint",x:128.46,y:915.18,w:4500,h:3560,pl:0,
        s:"Back at the upper break, follow blood from the fracture into the joint space. The narrow synovial lining on the opposite side remains in place. In Normal the cleft is almost white."},
      {id:'trabecula',t:"Broken trabeculae",x:113.88,y:925.44,w:2670,h:1830,pl:0,
        s:"Two pink struts end abruptly at the fracture. Blood extends back between the clear marrow fat cells. Switch to Normal to follow the trabeculae across the field."},
      {id:'bone-fragment',t:"Bone splinters",x:113.865,y:926.17,w:990,h:739,pl:0,
        s:"Angular fragments lie free in the clot. Look for osteocytes in narrow lacunae and for the different directions of the lamellae in adjacent fragments."},
      {id:'fracture-hematoma',t:"Fracture hematoma",x:113.92,y:926.005,w:312,h:262,pl:0,
        s:"Strands of pink fibrin trap red cells between the two bone fragments. Scattered neutrophils have dark, lobulated nuclei. No repair tissue bridges this fresh break."}
    ]}
]);
