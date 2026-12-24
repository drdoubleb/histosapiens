register([
  {id:'angiofibroma',name:'Facial angiofibromas',short:'Angiofibromas',type:'Individual lesions',system:'Skin',
    aliases:'facial angiofibroma fibrous papules adenoma sebaceum tuberous sclerosis complex',
    summary:'These small papules contain dilated vessels and stellate fibroblasts in thick collagen. Multiple facial angiofibromas can be a clue to tuberous sclerosis complex.',
    stops:[
      {id:'facial-angiofibromas',t:"Facial angiofibromas",site:"Nose",x:-108.72,y:135,w:9860,pl:1,
        s:"Count three smooth papules on the nose. Switch to Normal to see how the expanded dermis raises the epidermis."},
      {id:'ectatic-vessels',t:"Dilated vessels in dense collagen",x:-109.028,y:134.802,w:840,pl:1,
        s:"Thin-walled vessels filled with red cells lie between thick pink collagen bundles. Many bundles run nearly perpendicular to the skin surface. The nearby hair follicles rise with the papule."},
      {id:'stellate-fibroblasts',t:"Stellate fibroblasts",x:-108.93,y:134.756,w:230,pl:1,
        s:"Compare the plump fibroblasts and their tapering cytoplasmic processes with the thin spindle nuclei among the collagen bundles."}
    ]}
]);
