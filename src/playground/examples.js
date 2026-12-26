// A control gives the key, label, unit, default, limits, increment and
// the first step that uses it. Editing can advance to that step.
const examples=[
  {
    name:'Thyroid follicles',field:thyroidField,width:980,link:'tour=extended&stop=thyroid',
    steps:[
      ['Seeds','Start with a square grid. Move each point off centre by a repeatable amount. Turn the jitter down to zero to see the grid.'],
      ['Borders','Give each point all the pixels closer to it than to any other point. These polygons form a Voronoi diagram.'],
      ['Lining','Round off the corners and divide each rim into tiny slots. Place one purple nucleus in each slot to make a single layer of follicular cells.'],
      ['H&E','Fill the follicles with pink colloid and run capillaries between them. Haematoxylin darkens nuclei and eosin colours the surrounding tissue.']
    ],
    controls:[
      ['spacing','Follicle spacing','µm',235,120,340,5,1],
      ['jitter','Position jitter','%',85,0,95,1,1],
      ['height','Base cell height','µm',6,4,20,0.5,3]
    ],
    variables:['height','r'],formula:'height + 4.6 * r',from:3,target:'Lining height (µm)',
    hint:'Start with height and add a term that varies by follicle. Each keeps its own r from 0 to 1. The result stays within 3–30 µm.',
    try:'height + 15 * r^2'
  },
  {
    name:'Adipose tissue',field:adiposeField,width:490,link:'plane=coronal&x=-63.7&y=692.5&zoom=20',
    steps:[
      ['Seeds','Scatter one point in each square. These become the centres of fat cells. The spacing sets how many fit in the field.'],
      ['Borders','Assign each pixel to its nearest centre. The resulting Voronoi polygons pack together without gaps.'],
      ['Rims','Soften the corners where cells meet. Outline each cell with a thin rim of cytoplasm around the space left when processing removes the lipid.'],
      ['H&E','Flatten a purple nucleus against each rim. Its angle varies from cell to cell. Try a constant angle to see every nucleus line up.']
    ],
    controls:[
      ['spacing','Cell spacing','µm',84,45,135,1,1],
      ['rounding','Corner rounding','µm',5,0,13,0.5,3],
      ['rim','Rim thickness','µm',0.85,0.35,3,0.05,3]
    ],
    variables:['r','pi'],formula:'2 * pi * r',from:4,target:'Nucleus angle (radians)',
    hint:'Each fat cell keeps a fixed number r from 0 to 1. Multiplying by 2 × pi spreads the nuclei around one full turn.',
    try:'pi / 2'
  },
  {
    name:'Sickle cell disease',field:bloodField,width:68,link:'case=scd&finding=sickled-cells',
    steps:[
      ['Seeds','Tilt a grid and shift one point within each occupied square. Empty squares leave space between red cells.'],
      ['Discs','Cut the red cells at different angles. A section through the face of a disc looks rounder than one that cuts across its edge.'],
      ['Bending','Stretch some cells along a curved axis and taper both ends. The percentage sets the chance of drawing a sickled cell at each site.'],
      ['H&E','Vary the shading of haemoglobin to reveal pale centres and darker rims. This example isolates red cells in the vena cava.']
    ],
    controls:[
      ['spacing','Cell spacing','µm',7.37,6,12,0.01,1],
      ['sickled','Sickling probability','%',18,0,100,1,3],
      ['bend','Bend factor','×',1,0,1.5,0.05,3]
    ],
    variables:['bend','r'],formula:'bend * (0.95 + 3.18 * r)',from:3,target:'Bend amplitude (µm)',
    hint:'The factor bend scales the curve. Each cell has a fixed number r from 0 to 1, so some bend more than others. The result stays within 0–6 µm.',
    try:'bend * 5'
  },
  {
    name:'Keratin pearl',field:pearlField,width:280,link:'case=tonguescc&finding=keratin-pearl',
    steps:[
      ['Outline','Start with a circle. Shift its coordinates with two gentle waves to make an irregular outline for a keratin pearl.'],
      ['Keratin','Use distance from the centre to stack thin, wavy sheets of keratin. The compact pink whorl contains no nuclei.'],
      ['Rings','Wrap two rows of flattened squamous cells around the keratin. Turn their long nuclei so they follow the edge of the pearl.'],
      ['H&E','Fill the surrounding nest with squamous carcinoma cells. Their nuclei vary in size and shape, in contrast to the flat cells against the pearl.']
    ],
    controls:[
      ['radius','Pearl radius','µm',42,18,65,1,1],
      ['stretch','Horizontal stretch','×',1,0.6,1.5,0.05,1],
      ['maturity','Cell maturation','%',0,0,100,1,4]
    ],
    variables:['radius','stretch'],formula:'radius * stretch',from:1,target:'Horizontal radius (µm)',
    hint:'Use radius to set the size and stretch to change the width of the whorl and its neighbours. The width stays between 0.55 and 1.6 times the original.',
    try:'radius / stretch + 12'
  }
];
