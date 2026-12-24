register([
  {id:'aml-renal',name:'Renal angiomyolipomas',short:'Angiomyolipomas',detail:'Classic angiomyolipoma',type:'Individual lesions',system:'Urinary',
    aliases:'angiomyolipoma renal AML kidney PEComa tuberous sclerosis TSC vessels smooth muscle mature fat',
    summary:'Classic renal angiomyolipomas are benign tumors with variable amounts of thick-walled vessels, smooth muscle and fat. Multiple bilateral tumors suggest tuberous sclerosis complex.',
    stops:[
      {id:'right-angiomyolipomas',t:"Right renal angiomyolipomas",site:"Right angiomyolipomas",x:-78.4,y:710.7,w:49000,h:47500,pl:0,
        s:"The pale, mottled nodule in the upper pole extends from the cortex into the medulla. Zoom out to find two smaller nodules farther down the kidney."},
      {id:'compressed-tubules',t:"Displaced renal cortex",x:-78.4,y:703.065,w:1480,pl:0,
        s:"Compare with Normal. The expanding mass flattens the tubules and glomeruli just above it. Follow the rim to see how it curves around them."},
      {id:'triphasic-tumor',t:"Three components",x:-78,y:711,w:1760,pl:0,
        s:"Look for irregular thick-walled vessels among bundles of pink smooth muscle and islands of mature fat. Processing removes the lipid, leaving large clear spaces."},
      {id:'dysmorphic-vessel',t:"Thick-walled vessel",x:-77.74,y:710.78,w:328,pl:0,
        s:"Follow the uneven wall around the red cells. Note the blunt-ended nuclei of the smooth muscle cells around the vessel and between fat cells. Abnormal vessels in these tumors can bleed."},
      {id:'left-angiomyolipomas',t:"Bilateral angiomyolipomas",site:"Left angiomyolipomas",x:101.4,y:738.6,w:111000,h:133000,pl:0,
        s:"Three more nodules lie in the left kidney. Compare the proportions of fat and muscle in the different tumors. Multiple bilateral angiomyolipomas are characteristic of tuberous sclerosis complex."}
    ]}
]);
