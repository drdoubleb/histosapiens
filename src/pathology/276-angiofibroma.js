register([
  {id:'angiofibroma',name:'Facial angiofibromas',short:'Angiofibromas',type:'Tumors',system:'Skin',
    aliases:'facial angiofibroma fibrous papules adenoma sebaceum tuberous sclerosis complex perifollicular fibrosis',
    summary:'These small papules contain dilated vessels and stellate fibroblasts in thick collagen. Multiple facial angiofibromas can be a clue to tuberous sclerosis complex.',
    quiz:{answer:'Angiofibroma',ask:['ectatic-vessels','facial-angiofibromas'],wrong:['bcc','cutaneous-neurofibroma','Intradermal nevus','Dermatofibroma'],
      history:'A 15-year-old boy has several small, pink bumps on his nose.',
      click:[
        {at:'ectatic-vessels',xy:[-109.0476,134.8201],find:'a dilated vessel',clue:'Look for a thin-walled space with red cells inside.'}]},
    stops:[
      {id:'facial-angiofibromas',t:"Facial angiofibromas",site:"Nose",x:-108.72,y:135,w:9860,pl:1,
        s:"Count three smooth papules on the nose. Switch to Normal to see how the expanded dermis raises the epidermis."},
      {id:'ectatic-vessels',t:"Dilated vessels in dense collagen",x:-109.028,y:134.802,w:840,pl:1,
        s:"Thin-walled vessels filled with red cells lie between thick pink collagen bundles. Some superficial bundles run nearly perpendicular to the epidermis. Deeper bundles interweave."},
      {id:'stellate-fibroblasts',t:"Stellate fibroblasts",x:-108.93,y:134.756,w:230,pl:1,
        s:"Look for plump fibroblasts with tapering processes among oval and spindle-shaped cells. Their nuclei point in different directions."},
      {id:'perifollicular-fibrosis',t:"Perifollicular fibrosis",x:-109.517,y:134.37,w:798,h:734,pl:1,
        s:"Follow the hair down to the bulb. Dense collagen bends and narrows the follicle. The sebaceous duct still opens into the canal. On Normal, zoom out to find the original skin surface."}
    ]}
]);
