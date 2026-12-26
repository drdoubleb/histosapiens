// ===== the recipes on the page =====
// Each one is a shortened version of what the slide does, step by step, with its measurements. Lengths are in µm. x runs to the
// right, y runs down, and both are 0 at the center of the field. H, E and R are the hematoxylin, eosin and red cells so far.
//   field   the place on the slide that x = 0, y = 0 stands for, and how wide a view to open with
//   sites   where a pattern is laid out from, if not from its own size (language.js, `anchor`)
//   sliders name: [normal value, least, most, step, what it is called, unit]
//   presets the sliders a condition moves, and `link`, where to find it on the slide
//   show    how to picture a step that has not stained anything yet (kit.js, tintCells and tintMap)
//   tries   ready-made changes to the equations: [what it is called, text to find, text to put there, and so on in pairs]

// The last step of every recipe: two dyes and blood taking light away (Beer-Lambert law), measured in three colors.
const LIGHTS={name:'Stain and light',
  text:'Each dye absorbs its own share of red, green and blue. More dye lets less light through, so the color deepens instead of covering what is there. Thickness and staining also drift slightly across the section.',
  code:`t = uneven(x, y)
H *= hematoxylin*(1 + 1.2*t)
E *= eosin*(1 + t)
red = 250*exp(-(0.65*H + 0.045*E + 0.06*R))
green = 248*exp(-(0.70*H + 0.85*E + 0.82*R))
blue = 250*exp(-(0.29*H + 0.47*E + 0.70*R))`,
  sliders:{hematoxylin:[1,0,2.5,0.05,'Hematoxylin'],eosin:[1,0,2.5,0.05,'Eosin']},
  tries:[['Swap the two dyes','0.65*H + 0.045*E','0.045*H + 0.65*E','0.70*H + 0.85*E','0.85*H + 0.70*E','0.29*H + 0.47*E','0.47*H + 0.29*E'],
    ['Photographic negative','red = 250*exp(-(0.65*H + 0.045*E + 0.06*R))','red = 255 - 250*exp(-(0.65*H + 0.045*E + 0.06*R))',
      'green = 248*exp(-(0.70*H + 0.85*E + 0.82*R))','green = 255 - 248*exp(-(0.70*H + 0.85*E + 0.82*R))',
      'blue = 250*exp(-(0.29*H + 0.47*E + 0.70*R))','blue = 255 - 250*exp(-(0.29*H + 0.47*E + 0.70*R))']]};

const RECIPES=[
{id:'thyroid',name:'Thyroid',idea:'scattered seeds',
  field:{x:-22000,y:270000,w:900},
  presets:[
  {id:'normal',name:'Normal',link:'tour=extended&stop=thyroid',exact:true,
    text:'Follicles of many sizes, low cuboidal epithelium and dense colloid.'},
  {id:'graves',name:'Graves disease',link:'case=graves&finding=papillary-infoldings',
    text:'Tall cells, pale colloid with scalloped edges, and more blood. Every follicle is still in its place.',
    set:{size:215,height:16,width:6.4,nuclei:3.1,colloid:0.5,scallop:1.7,gap:5,blood:0.8}},
  {id:'nodule',name:'Colloid nodule',link:'case=nodules&finding=thyroid-nodules',
    text:'Distended follicles, flattened epithelium and abundant colloid.',
    set:{size:420,height:4.2,corner:90,colloid:1.15,scallop:0,nuclei:2.6}},
  {id:'micro',name:'Follicular neoplasm',link:'case=ftc&finding=microfollicles',
    text:'Small crowded follicles with little colloid. This field cannot tell adenoma from carcinoma. That takes the capsule and its vessels.',
    set:{size:56,height:8.5,nuclei:3.5,dark:2.1,corner:16,gap:2.2,width:7,scallop:0}},
  {id:'papillary',name:'Papillary carcinoma, follicular variant',link:'case=fvptc&finding=cleared-nuclei',
    text:'Follicles with the nuclei of papillary carcinoma: large, crowded, cleared and grooved. Without invasion, consider NIFTP. The tumor on the slide crosses its capsule.',
    set:{size:190,height:12.5,width:6.8,nuclei:4.7,dark:0.6,open:1,groove:0.45,colloid:1.35,scallop:0.6}}],
  steps:[
  {name:'Scatter seeds',
    text:'Put one seed in each square of a grid, a little off center. Every point belongs to its nearest seed, and each territory will become one follicle.',
    show:{cells:'f'},
    code:`f = cells(x, y, size, irregular, deal)`,
    sliders:{size:[235,40,460,1,'Follicle size','µm'],irregular:[0.85,0,1,0.01,'Irregularity'],deal:[105,1,200,1,'Shuffle']}},
  {name:'Round the corners',
    text:'Measure how far each point lies inside its territory. Contours are 10 µm apart and the heavy line is the basement membrane. Trimming the corners turns polygons into follicles.',
    show:{map:'edge',low:-30,high:110,every:10,zero:true},
    code:`bulge = max(0, f.dist - f.inner)
edge = rounded(f, corner)
  - 0.6*bulge^2/f.inner`,
    sliders:{corner:[51,0,120,1,'Rounding','µm']},
    tries:[['Fold the walls inward','0.6*bulge^2/f.inner','0.6*bulge^2/f.inner\n  - 0.3*f.inner*max(0, sin(7*f.angle))^4']]},
  {name:'Line it with epithelium',
    text:'The first few microns inside the basement membrane become cytoplasm: mostly eosin, with a little hematoxylin. Each follicle has its own cell height.',
    code:`tall = height*(0.72 + 0.55*chance(f, 106))
up = edge - gap
wall = band(up, 0, tall)
E += 0.58*wall
H += 0.14*wall`,
    sliders:{height:[8.3,2,26,0.1,'Cell height','µm'],gap:[3.7,0,20,0.1,'Space between follicles','µm']}},
  {name:'Give each cell a nucleus',
    text:'Divide the ring into whole cells and put one nucleus in each. Neighbors may overlap. Size, darkness and clearing are separate numbers.',
    code:`n = max(4, round(
  tau*(1.12*f.inner - gap - tall/2)/width))
c = around(f, n)
v = up - tall*(0.42 + 0.08*chance(c, 92))
u = c.off + 1.4*(chance(c, 91) - 0.5)
a = min(nuclei, 0.37*tall)
rim = nuclei - length(v*nuclei/a, u)
E -= 0.4*wall*open^4*inside(rim)
H += wall*overlap(c,
  nucleus(v, u, a, nuclei, dark, open)
  + 0.9*open^4*line(rim, 0.3))
crease = line(u + 0.25*v, 0.25)
  *inside(rim - 1)
H += 0.8*wall*crease*(chance(c, 93) < groove)
E -= 0.2*wall*line(c.edge, 0.32)`,
    sliders:{width:[7.4,4,16,0.1,'Cell width','µm'],nuclei:[2.9,1.5,6.5,0.1,'Nuclear radius','µm'],dark:[1.79,0.4,3.5,0.01,'Darkness'],
      open:[0.45,0,1,0.01,'Clearing of chromatin'],groove:[0,0,1,0.01,'Share with a groove']}},
  {name:'Fill with colloid',
    text:'Whatever lies deeper than the epithelium takes up eosin, more in some follicles than in others. Scallops are bites taken out beside active cells.',
    code:`deep = up - tall
thick = 0.34 + 0.66*chance(f, 107)
  - 0.34*chance(f, 106)
s = around(f, n/2)
bite = 8*scallop*chance(s, 112)
  *smooth(0.3, 0.6, chance(f, 106))
fill = inside(deep)*(1 - inside(
  bite - length(s.off, deep - 0.6*bite)))
E += colloid*fill*(0.42 + 0.5*thick)
H += 0.05*fill`,
    sliders:{colloid:[1,0,1.8,0.01,'Colloid density'],scallop:[0.5,0,2.5,0.01,'Scalloping']}},
  {name:'Stroma and capillaries',
    text:'Collagen, stromal nuclei and capillaries share the space between follicles. Red cells follow the borders in single file.',
    code:`between = 1 - inside(up)
E += between*collagen*(1 + 0.6
  *grain(0.05*x + 0.07*y, 0.26*y - 0.19*x))
H += 0.05*between
k = cells(x, y, 13, 0.8, 108)
H += between*(chance(k, 109) < 0.35)
  *nucleus(k.dx, k.dy, 2.3, 1.3, 1.9, 0.2,
    tau*chance(k, 119))
E = mix(E, 0.12, line(f.edge, 2.9))
R += 1.4*capillary(f, 2.9, blood)`,
    sliders:{collagen:[0.27,0,1,0.01,'Collagen'],blood:[0.45,0,1,0.01,'Blood in the capillaries']},
    tries:[['Add psammoma bodies','R += 1.4*capillary(f, 2.9, blood)','R += 1.4*capillary(f, 2.9, blood)\nb = cells(x, y, 330, 0.9, 7)\nstone = inside(13 + 14*chance(b, 1) - b.dist)\nE = mix(E, 0.35, stone)\nH = mix(H, 0.95 + 0.45*wave(b.dist, 4.6), stone)']]},
  LIGHTS]},

{id:'bone',name:'Spongy bone',idea:'a random landscape',
  field:{x:21000,y:683000,w:1900},sites:{'0n2':330,'5n1':{x:426600,y:533800,size:122}},
  presets:[
  {id:'normal',name:'Normal',link:'plane=sagittal&x=21&y=683&zoom=5&normal=1',exact:true,
    text:'Trabeculae that branch and join, and marrow that is part fat and part blood-forming cells.'},
  {id:'osteoporosis',name:'Osteoporosis',link:'case=osteoporosis&finding=vertebral-marrow',
    text:'Thin trabeculae that no longer join. The landscape is the same one, with less of its shoreline kept.',
    set:{thickness:0.028,loss:0.5,cellularity:0.55}},
  {id:'osteopetrosis',name:'Osteopetrosis',link:'case=osteopetrosis&finding=vertebral-marrow',
    text:'Bone that is not resorbed. Thick trabeculae merge and leave little room for marrow.',
    set:{thickness:0.2}},
  {id:'aplastic',name:'Aplastic marrow',link:'case=aplastic&finding=lumbar-marrow',
    text:'Fat takes the place of nearly all blood-forming cells. Cellularity is below 10%.',
    set:{cellularity:0.05,megas:0.1}},
  {id:'leukemia',name:'Acute leukemia',link:'case=aml&finding=vertebral-marrow',
    text:'Large blasts with open chromatin crowd out the fat, the maturing cells and the megakaryocytes.',
    set:{cellularity:0.95,blasts:0.9,megas:0.1}}],
  steps:[
  {name:'Draw a random landscape',
    text:'Smooth noise gives every point a height. Violet is above zero and pink is below. The heavy line between them is the shoreline.',
    show:{map:'height',low:-0.55,high:0.55,every:0.1,zero:true},
    code:`land(u, v) = noise(u, v, coarse, 30) - 0.5
  + 0.3*(noise(u, v, 0.4*coarse, 30) - 0.5)
height = land(x, y)`,
    sliders:{coarse:[820,250,1800,10,'Size of the hills','µm']}},
  {name:'Keep the shoreline',
    text:'Bone is whatever lies near the shoreline. That one rule gives trabeculae that curve, branch and join, with none of them drawn by hand. Dividing by the slope turns heights into microns.',
    show:{map:'depth',low:-140,high:70,every:20,zero:true},
    code:`solid(u, v) = thickness*smooth(loss - 0.3,
    loss, noise(u, v, 600, 31))
  - abs(land(u, v))
gx = (land(x + 3, y) - land(x - 3, y))/6
gy = (land(x, y + 3) - land(x, y - 3))/6
slope = max(0.0004, length(gx, gy))
depth = solid(x, y)/slope`,
    sliders:{thickness:[0.07,0.01,0.35,0.001,'Thickness of the bone'],loss:[0,0,1,0.01,'Lost connections']},
    tries:[['Fill the hills instead','solid(u, v) = thickness','solid(u, v) = land(u, v)\n  - thickness','\n  - abs(land(u, v))','']]},
  {name:'Lamellae and osteocytes',
    text:'Lamellae are contours of the same depth, so they always follow the surface. Each osteocyte turns to lie along them.',
    code:`bone = inside(depth)
E += bone*(1.1 + 0.07*wave(depth, lamella))
H += 0.1*bone
o = cells(x, y, 24, 0.76, 1113)
there = bone*(solid(o.x, o.y) > 4*slope
  and chance(o, 1114) < osteocytes)
turn = angle(-gy, gx)
p = o.dx*cos(turn) + o.dy*sin(turn)
q = o.dy*cos(turn) - o.dx*sin(turn)
E -= there*inside(1.9
  - 1.9*length(p/5.4, q/1.9))
H += there*nucleus(p, q, 3.6, 1.1, 2, 0.1)`,
    sliders:{lamella:[5,2.5,16,0.1,'Width of a lamella','µm'],osteocytes:[0.85,0,1,0.01,'Lacunae with a cell']},
    tries:[['Make woven bone','0.07*wave(depth, lamella)','0.09*grain(0.1*x, 0.1*y)','angle(-gy, gx)','tau*chance(o, 5)']]},
  {name:'Fat cells',
    text:'Scatter seeds again. Some of them grow into fat cells that flatten against their neighbors. How many depends on the cellularity.',
    code:`fatty = 1.72*(1 - cellularity)
plump = 1.34
  + 3.6*max(0, 0.42 - cellularity)^1.3
a = cells(x, y, 78, 0.9, 36)
isfat = (chance(a, 37) < fatty)
rim = min(a.edge, plump*a.inner - a.dist)
E += (1 - bone)*isfat*0.67
  *line(rim - 0.5, 0.5)`,
    sliders:{cellularity:[0.6,0,1,0.01,'Cellularity']}},
  {name:'Blood-forming cells',
    text:'Small cells fill the rest, wherever a whole cell fits between fat and bone. Red cell precursors are the small, dark, round ones. Blasts are larger, with open chromatin.',
    code:`marrow = (1 - bone)*(1 - isfat*inside(rim))
E += 0.42*marrow
H += 0.11*marrow
g = cells(x, y, 7.6, 0.75, 46)
b = cells(g.x, g.y, 78, 0.9, 36)
room = if(chance(b, 37) < fatty,
  b.dist - plump*b.inner, 9)
clear = -solid(g.x, g.y)/slope
erythroid = (chance(g, 47)
  < 0.4*(1 - blasts))
r = (0.8 + 0.3*chance(g, 48))
  *if(erythroid, 2.4, 2.9 + 1.2*blasts)
ok = marrow*(room > r and clear > r + 1
  and chance(g, 50) < 0.8 + 0.2*blasts)
H += ok*nucleus(g.dx, g.dy, r, 0.9*r,
  if(erythroid, 2.5, 1.5),
  if(erythroid, 0, 0.5 + 0.3*blasts),
  9*chance(g, 49))`,
    sliders:{blasts:[0,0,1,0.01,'Blasts']}},
  {name:'Sinusoids and megakaryocytes',
    text:'Sinusoids follow one more landscape, along the contour where it passes halfway. Megakaryocytes are scattered wherever there is no fat.',
    code:`way = noise(0.8*x + 0.6*y, 0.8*y - 0.6*x,
  122, 1111)
sinus = marrow*smooth(0.05, 0.03,
  abs(way - 0.51))
H *= 1 - sinus
E *= 1 - 0.8*sinus
R += 1.4*sinus*redcells(x, y, blood)
m = cells(x, y, 120, 0.9, 38)
w = cells(m.x, m.y, 78, 0.9, 36)
big = marrow*(chance(w, 37) > fatty
  and chance(m, 39) < megas)
E += 0.4*big*inside(16 - m.dist)
H += 2*big*inside(8
  + 5*grain(0.12*m.dx, 0.12*m.dy) - m.dist)`,
    sliders:{blood:[0.55,0,1,0.01,'Blood in the sinusoids'],megas:[1,0,1,0.01,'Megakaryocytes']}},
  LIGHTS]},

{id:'skin',name:'Skin',idea:'a wave and a clock',
  field:{x:170910,y:1060200,w:640},view:{y:105},
  presets:[
  {id:'normal',name:'Normal',link:'tour=extended&stop=skin',
    text:'Uneven rete ridges, cells that flatten as they rise, a granular layer and basket-weave keratin.'},
  {id:'psoriasis',name:'Psoriasis',link:'case=psoriasis&finding=rete',
    text:'Long, blunt ridges of even length and thin epidermis over wide papillary vessels. Cells rise too fast to mature: no granular layer, and nuclei kept in the scale.',
    set:{pitch:150,ridges:260,blunt:1,vary:0.25,plate:26,width:5.8,dark:1.9,mature:0.35,granular:0,keratin:58,retained:1,loops:9,lymphs:0.45}},
  {id:'insitu',name:'Squamous cell carcinoma in situ',link:'case=skinscc&finding=scc-in-situ',
    text:'No maturation from the base to the surface, with large, dark, variable nuclei at every level. The junction is intact.',
    set:{ridges:60,plate:95,dark:2,nuclei:3.3,mature:0,disorder:1,granular:0,keratin:36,retained:0.9,lymphs:0.45}}],
  steps:[
  {name:'Start with a wave',
    text:'The junction between epidermis and dermis is a cosine. Noise makes the ridges uneven in spacing and in length. Contours show the height above the junction, 10 µm apart.',
    show:{map:'h',low:-30,high:60,every:10,zero:true},
    code:`shift(u) = u
  + 110*(noise(u, 0, 300, 211) - 0.5)
ridge(c) = mix(c^1.3, 1 - (1 - c)^2.4, blunt)
low(u) = plate
  + ridges*(1 - vary*noise(u, 0, 190, 212))
  *ridge(0.5 - 0.5*cos(tau*shift(u)/pitch))
steep = (low(x + 2) - low(x - 2))/4
h = (low(x) - y)/length(1, steep)`,
    sliders:{pitch:[142,60,280,1,'Distance between ridges','µm'],ridges:[92,0,400,1,'Length of the ridges','µm'],vary:[0.7,0,1,0.01,'Variation in length'],
      blunt:[0,0,1,0.01,'Bluntness'],plate:[30,8,160,1,'Epidermis over the papillae','µm']}},
  {name:'Plant the basal row',
    text:'One dark, upright nucleus for each cell along the junction.',
    code:`epi = inside(h)*inside(y)
E += 0.5*epi
H += 0.12*epi
side = (abs(steep) > 1)
b = along(if(side, y, x), 0.84*width,
  side*floor(2*shift(x)/pitch))
tilt = if(side, length(1, 1/steep),
  length(1, steep))
H += epi*overlap(b, nucleus(
  h - 6 - 2*chance(b, 1), b.off*tilt,
  1.35*nuclei, 0.75*nuclei, 1.3*dark, 0.15))`,
    sliders:{width:[6.5,4,14,0.1,'Width of a basal cell','µm'],nuclei:[2.7,1.5,5,0.1,'Nuclear radius','µm'],dark:[1.7,0.4,3.5,0.01,'Darkness']}},
  {name:'Mature toward the surface',
    text:'The height of a cell sets its age. Older cells are flatter and pinker, with smaller, paler nuclei. Turn maturation down and the surface looks like the base.',
    code:`press = exp(-max(0, y)/16)
flat = 1 + 2.1*press*mature
k = cells(x, y - 34*press, 11.5, 0.75, 213)
above = (low(k.x) - y + k.dy/flat)
  /length(1, steep)
old = mature*clamp(1 - y/low(x))
wild = 1 + disorder*(1.7*chance(k, 3) - 0.6)
r = min(nuclei*(1.15 - 0.35*old)*wild,
  0.9*k.inner)
H += epi*(above > 12)*nucleus(
  k.dx, k.dy/flat, r*(1 + 0.4*press), r/flat,
  dark*(1 - 0.3*old)*(0.6 + 0.4*wild),
  0.2 + 0.5*old)
E += epi*(0.25*old
  + (h > 10)*0.22*line(k.edge, 0.5))`,
    sliders:{mature:[1,0,1,0.01,'Maturation'],disorder:[0,0,1.4,0.01,'Nuclear pleomorphism']},
    tries:[['Add koilocytes','E += epi*(0.25*old','halo = epi\n  *(above > 24 and chance(k, 6) < 0.6)\n  *inside(4.8 - length(k.dx, k.dy))\nE -= 0.42*halo\nE += epi*(0.25*old']]},
  {name:'Granular and cornified layers',
    text:'Keratohyalin granules gather just under the surface, and cornified cells pile up above it. Nuclei kept in the scale are parakeratosis.',
    code:`H += epi*granular*0.75*smooth(11, 5, y)
  *max(0, grain(0.9*x, 0.9*y))
horn = inside(-y)*inside(y + keratin
  + 5*noise(x, 0, 60, 214))
s = cells(0.22*x, y, 4.4, 0.8, 215)
E += horn*mix(0.75*line(s.edge, 0.55),
  0.62 + 0.12*grain(0.1*x, 0.9*y), retained)
H += horn*retained*(chance(s, 2) < 0.4)
  *nucleus(s.dx/0.22, s.dy, 4.5, 0.8, 1.9, 0)`,
    sliders:{granular:[1,0,2,0.01,'Granular layer'],keratin:[22,0,300,1,'Thickness of the keratin','µm'],retained:[0,0,1,0.01,'Parakeratosis']}},
  {name:'Dermis',
    text:'Collagen, fibroblasts and lymphocytes, with one capillary loop in each papilla. The loops use the same wave as the ridges, half a turn away.',
    code:`dermis = inside(-h)*inside(y)
E += dermis*(0.42
  + 0.7*fibers(x, y)*smooth(0, 160, -h))
d = cells(x, y, 26, 0.9, 216)
H += dermis*(chance(d, 1) < 0.5)
  *nucleus(d.dx, d.dy, 5, 1.2, 1.9, 0.15,
    fiberturn(d.x, d.y))
l = cells(x, y, 10, 0.8, 217)
crowd = 1.6*lymphs*noise(l.x, l.y, 60, 218)
  *smooth(ridges + 160, 60, l.y - plate)
H += dermis*(l.y - low(l.x) > 4
  and chance(l, 1) < crowd)
  *nucleus(l.dx, l.dy, 2.7, 2.6, 2.4, 0.1)
reach = 12 + 0.35*ridges
aside = fold(shift(x)
  + 22*(noise(x, y, 45, 9) - 0.5), pitch)
tube = loops - length(aside, max(0,
  abs(y - plate - 16 - reach) - reach))
lumen = dermis*inside(tube)
E = mix(E, 0.05, lumen)
  + 0.4*dermis*line(tube + 0.7, 0.7)
H *= 1 - lumen
R += 1.6*lumen*redcells(x, y, 0.75)`,
    sliders:{loops:[3.2,1,16,0.1,'Radius of the capillaries','µm'],lymphs:[0.14,0,1,0.01,'Lymphocytes']}},
  LIGHTS]},

{id:'colon',name:'Colon',idea:'one crypt, repeated',
  field:{x:-114800,y:760000,w:720},view:{y:215},
  presets:[
  {id:'normal',name:'Normal',link:'tour=extended&stop=colon',
    text:'Straight, evenly spaced crypts that reach the muscularis mucosae, with plenty of goblet cells.'},
  {id:'adenoma',name:'Tubular adenoma',link:'case=adenoma&finding=low-grade-dysplasia',
    text:'Crowded tubules lined by long, dark, stratified nuclei, with few goblet cells. This is low-grade dysplasia: the nuclei stay in the lower part of the epithelium.',
    set:{pitch:66,lumen:5,sway:60,vary:0.25,tall:26,width:3.93,goblets:0.09,nuclei:5.8,stratify:0.85,dark:2.9,immune:0.5}},
  {id:'uc',name:'Ulcerative colitis',link:'case=uc&finding=crypt-distortion',
    text:'Chronic damage: crypts that are bent, unevenly spaced and too short, over a layer of plasma cells.',
    set:{pitch:112,reach:0.84,sway:90,vary:0.4,goblets:0.25,immune:1,dark:2.1}}],
  steps:[
  {name:'Repeat a crypt',
    text:'One test tube, repeated at a fixed distance. The contours show how far each point lies from the lumen, 10 µm apart, and the heavy line is the surface of the epithelium.',
    show:{map:'wall',low:-20,high:60,every:10,zero:true},
    code:`crypt = along(x
  + sway*(noise(x, y, 170, 5) - 0.5), pitch)
off = abs(crypt.off)
deep = y - (mucosa - tall - lumen - 14)*reach
  *(1 - vary*chance(crypt, 2))
r = tall + 4
p = lumen + r - off
q = r - y
wall = if(deep > 0,
  length(off, deep) - lumen,
  r - length(max(0, p), max(0, q))
    - min(0, max(p, q)))`,
    sliders:{pitch:[78,50,180,1,'Distance between crypts','µm'],lumen:[5.5,1,30,0.1,'Radius of the lumen','µm'],reach:[1,0.2,1,0.01,'How deep the crypts reach'],
      vary:[0.07,0,0.8,0.01,'Variation in depth'],sway:[14,0,160,1,'Bending','µm']},
    tries:[['Serrate the crypts','- min(0, max(p, q)))','- min(0, max(p, q)))\n  + 4*wave(y, 26)*inside(y - 20)']]},
  {name:'Line it with epithelium',
    text:'The first 21 µm around the lumen become columnar epithelium, with a slightly denser brush border.',
    code:`epi = band(wall, 0, tall)
E += epi*(0.5 + 0.25*line(wall - 0.8, 0.8))
H += 0.1*epi`,
    sliders:{tall:[21,6,40,0.1,'Height of the epithelium','µm']}},
  {name:'Goblet cells',
    text:'Measure along the wall of the crypt and around its base, and cut that length into cells. A random number decides which of them hold mucin.',
    code:`s = if(deep > 0,
  y - deep
    + (lumen + 0.7*tall)*angle(off, deep),
  max(y, r) - r*angle(max(0, p), max(0, q))
    - max(0, -p))
c = along(s, width,
  999*chance(crypt, 4) + 500*(crypt.off > 0))
cup = epi*overlap(c, (chance(c, 5) < goblets)
  *inside(3 - 3*length(
    (wall - 0.42*tall)/(0.34*tall),
    c.off/(0.48*c.wide + 0.7))))
E = mix(E, 0.08, cup)
  + epi*0.16*line(c.edge, 0.4)
H = mix(H,
  0.15 + 0.08*grain(0.7*x, 0.7*y), cup)`,
    sliders:{goblets:[0.55,0,1,0.01,'Goblet cells'],width:[6.6,3,14,0.1,'Width of a cell','µm']}},
  {name:'Give each cell a nucleus',
    text:'Normal nuclei line up at the base. Stratification lifts each one by a random amount, and narrow cells crowd them together.',
    code:`up = tall - wall
home = nuclei + 0.8 + 1.6*chance(c, 1)
  + stratify*(tall - 2.4*nuclei)*chance(c, 3)
H += epi*overlap(c, nucleus(
  up - home, c.off,
  nuclei*(0.85 + 0.3*chance(c, 6)),
  1.4 + 0.1*c.wide,
  dark*(0.85 + 0.3*chance(c, 7)), 0.3))`,
    sliders:{nuclei:[3.65,1.5,9,0.05,'Nuclear half-length','µm'],stratify:[0,0,1.6,0.01,'Stratification'],dark:[1.95,0.4,3.5,0.01,'Darkness']}},
  {name:'Lamina propria',
    text:'Lymphocytes and plasma cells fill the space between crypts, wherever a whole cell fits.',
    code:`base = mucosa + 10*noise(x, 0, 200, 9)
lamina = inside(wall - tall)*inside(base - y)
E += lamina*(0.3 + 0.17*grain(
  0.05*x - 0.06*y, 0.27*y + 0.21*x))
l = cells(x, y, 10.6, 0.6, 132)
room = wall - tall - if(deep > 0, l.dy,
  if(crypt.off > 0, l.dx, -l.dx))
plasma = (chance(l, 2) < 0.45)
H += lamina*(room > 2.6
  and chance(l, 1) < immune)
  *nucleus(l.dx - 1.6*plasma, l.dy,
    2.4, 2.3, 2, 0.25)
E += lamina*(room > 4.4
  and chance(l, 1) < immune)*plasma*0.24
  *inside(4.4 - length(l.dx, 1.2*l.dy))`,
    sliders:{immune:[0.6,0,1,0.01,'Lymphocytes and plasma cells'],mucosa:[440,200,640,1,'Thickness of the mucosa','µm']},
    tries:[['Add a collagen table','E += lamina*(0.3','E += 0.65*lamina*band(wall - tall, 0, 15)\n  *(y < tall + 18)\nE += lamina*(0.3',
      'chance(l, 1) < immune)\n  *nucleus','chance(l, 1) < immune and y > tall + 18)\n  *nucleus',
      'chance(l, 1) < immune)*plasma','chance(l, 1) < immune and y > tall + 18)\n  *plasma']]},
  {name:'Muscularis mucosae',
    text:'A thin band of smooth muscle under the crypts, and loose collagen of the submucosa below it.',
    code:`mm = band(y - base, 0, 34)
E += mm*(0.85 + 0.2*grain(0.03*x, 0.4*y))
m = cells(0.25*x, y, 8, 0.8, 11)
H += mm*(0.05
  + nucleus(4*m.dx, m.dy, 8, 1.1, 1.9, 0.2))
under = inside(y - base - 34)
E += under*0.8*fibers(x, y)
  *smooth(0.25, 0.6, fibers(x, y))
f = cells(x, y, 30, 0.9, 12)
H += under*(chance(f, 1) < 0.5)
  *nucleus(f.dx, f.dy, 6, 1.1, 1.9, 0.2,
    fiberturn(f.x, f.y))`,
    sliders:{}},
  LIGHTS]},

{id:'kidney',name:'Kidney tumors',idea:'cells inside nests',
  field:{x:70000,y:713000,w:420},
  presets:[
  {id:'clear',name:'Clear cell carcinoma',link:'case=rcc&finding=nests-and-capillaries',
    text:'Small nests in a fine network of capillaries. Glycogen and lipid have washed out and left the cytoplasm clear.'},
  {id:'chromophobe',name:'Chromophobe carcinoma',link:'case=chromophobe&finding=renal-architecture',
    text:'Broad sheets, distinct cell borders, wrinkled nuclei in pale halos, and some cells with two nuclei.',
    set:{nest:231,gap:1.4,blood:0.35,size:20.8,membrane:0.45,granules:0.42,vary:1.3,halo:0.9,nuclei:4.1,wrinkle:0.7,dark:2.5,double:0.17}},
  {id:'oncocytoma',name:'Oncocytoma',link:'case=oncocytoma&finding=renal-architecture',
    text:'Rounded nests, set apart by pale stroma. Cytoplasm packed with mitochondria is granular and bright pink, and the nuclei are round and alike.',
    set:{nest:122,bend:6,gap:4,blood:0.35,size:16.7,membrane:0.1,granules:0.78,nuclei:3.9,dark:1.9}}],
  steps:[
  {name:'Scatter the nests',
    text:'The same seeds as in the thyroid, on coordinates that are bent first. Three sine waves are enough to hide the grid.',
    show:{cells:'n'},
    code:`u = 0.85*x + bend*(sin(y/46)
  + 0.5*sin((x + y)/26) + sin((x - y)/95))
v = y + bend*(1.3*sin(x/54)
  + 0.6*sin((y - x)/41))
n = cells(u, v, nest, 0.91, 2641)`,
    sliders:{nest:[91,40,320,1,'Size of a nest','µm'],bend:[11,0,30,0.5,'Bending','µm']}},
  {name:'Leave room for vessels',
    text:'Measure inward from each border. The heavy line is the edge of the nest, and the pink left between nests becomes capillaries.',
    show:{map:'bed',low:-10,high:45,every:5,zero:true},
    code:`bed = rounded(n, 14) - gap
  - 1.8*gap*noise(x, y, 125, 2642)`,
    sliders:{gap:[2.4,0.5,14,0.1,'Room between nests','µm']}},
  {name:'Capillaries',
    text:'Red cells float in the gaps. Flat endothelial nuclei lie along the walls.',
    code:`vessel = inside(-bed)
E += 0.1*vessel
R += 1.8*vessel*redcells(x, y, blood)
  *inside(-bed - 0.6)
lining = band(bed, 0, 1.6)
a = around(n, 12)
E += 0.5*lining
H += lining*(chance(a, 5) < 0.6)
  *nucleus(a.off, bed - 0.8,
    4.6, 0.9, 2, 0.3)`,
    sliders:{blood:[0.65,0,1,0.01,'Blood']}},
  {name:'Pack in the cells',
    text:'Scatter a second, finer set of seeds inside each nest. Their borders are the cell membranes.',
    code:`c = cells(0.8*x + 0.6*y, 0.8*y - 0.6*x,
  size, 0.77, 2646)
cell = inside(bed - 1.6)
E += cell*membrane*line(c.edge, 0.6)
H += 0.03*cell`,
    sliders:{size:[20,9,40,0.1,'Size of a cell','µm'],membrane:[0.3,0,1,0.01,'Cell membranes']}},
  {name:'Fill the cytoplasm',
    text:'Left almost empty, the cells are clear. Fine eosinophilic granules stand for the mitochondria of an oncocytoma, and a pale ring around the nucleus for the halo of chromophobe carcinoma.',
    code:`pink = granules
  *(1 + vary*(chance(c, 2) - 0.5))
E += cell*(0.03
  + pink*(0.75 + 0.35*grain(0.8*x, 0.75*y)))
ring = halo
  *smooth(nuclei + 3.4, nuclei + 1.2, c.dist)
E = mix(E, 0.1, cell*ring)`,
    sliders:{granules:[0.03,0,1.3,0.01,'Eosinophilic granules'],vary:[0.4,0,2,0.01,'Variation between cells'],halo:[0,0,1,0.01,'Halo around the nucleus']}},
  {name:'Nuclei',
    text:'One nucleus at each seed, never larger than its cell. Wrinkling bends the outline with fine noise.',
    code:`r = min(c.inner - 0.4,
  nuclei*(0.82 + 0.34*chance(c, 3)))
two = 0.62*r*(chance(c, 9) < double)
long = if(two > 0, 0.62*r, r)
wide = if(two > 0, 0.72*r, 0.9*r)
i = 3*wrinkle*(noise(x, y, 3.4, 4) - 0.5)
j = 3*wrinkle*(noise(x, y, 2.6, 6) - 0.5)
H += cell*inside(bed - 2)*nucleus(
  abs(c.dx) - two + i, c.dy + j, long, wide,
  dark*(0.9 + 0.2*chance(c, 8)),
  0.75 - 0.5*wrinkle)`,
    sliders:{nuclei:[5,2,10,0.1,'Nuclear radius','µm'],dark:[2,0.4,3.5,0.01,'Darkness'],wrinkle:[0,0,1.5,0.01,'Wrinkling'],double:[0,0,1,0.01,'Share with two nuclei']},
    tries:[['Add nucleoli','H += cell*inside(bed - 2)*nucleus','H += 1.5*cell\n  *inside(1.4 - length(c.dx - 0.5, c.dy + 0.4))\nH += cell*inside(bed - 2)*nucleus']]},
  LIGHTS]},

{id:'glioma',name:'Glioblastoma',idea:'a map of distance',
  field:{x:-26840,y:46550,w:900},
  presets:[
  {id:'white',name:'White matter',link:'case=gbm&finding=pseudopalisading&normal=1',
    text:'Small, round, regular glial nuclei, far apart in a fibrillary background.',
    set:{necrosis:-0.6,density:0.15,atypia:0,vessels:0.5,tufts:0,dark:2.2}},
  {id:'edge',name:'Infiltrating edge',link:'case=gbm&finding=infiltrating-cortex',
    text:'More nuclei, less alike, with the background still in place. A diffuse glioma of lower grade can look much like this.',
    set:{necrosis:-0.6,density:0.36,atypia:0.55,vessels:0.6,tufts:0.1,dark:2}},
  {id:'gbm',name:'Glioblastoma',link:'case=gbm&finding=geographic-necrosis',normal:true,
    text:'Necrosis with a palisade of crowded nuclei pointing at it, and vessels grown into tufts.'}],
  steps:[
  {name:'Draw a landscape',
    text:'Smooth noise again, now read as distance from necrosis. Pink is dead, violet is viable, and the heavy line runs between them. Contours are 50 µm apart.',
    show:{map:'gap',low:-250,high:450,every:50,zero:true},
    code:`land(u, v) = noise(u, v, 620, 21)
  + 0.4*(noise(u, v, 230, 22) - 0.5)
  + 0.1*(noise(u, v, 70, 23) - 0.5)
gap = 900*(land(x, y) - necrosis)`,
    sliders:{necrosis:[0.42,-0.6,1,0.01,'Extent of necrosis']}},
  {name:'Decide where cells crowd',
    text:'The share of places that hold a cell rises toward the necrosis. This one rule makes the pseudopalisade.',
    show:{map:'crowd(gap)',low:0,high:1,every:0.1},
    code:`near(g) = palisade*smooth(zone, 0.4*zone, g)
crowd(g) = mix(density, 1, near(g))`,
    sliders:{density:[0.5,0.02,1,0.01,'Cell density'],palisade:[1,0,1,0.01,'Crowding at the edge'],zone:[75,20,260,1,'Width of the palisade','µm']}},
  {name:'Nuclei',
    text:'Each nucleus looks up the distance at its own center. Near necrosis it grows long and turns to point uphill, away from it. Elsewhere it lies any way it likes.',
    code:`c = cells(x, y, 10.6, 0.81, 2918)
g = 900*(land(c.x, c.y) - necrosis)
here = (g > 8 and chance(c, 1) < crowd(g))
pal = (chance(c, 2) < near(g))
uphill = angle(
  land(c.x + 9, c.y) - land(c.x, c.y),
  land(c.x, c.y + 9) - land(c.x, c.y))
turn = if(pal,
  uphill + 0.9*(chance(c, 3) - 0.5),
  pi*chance(c, 3))
long = if(pal, 6.1,
  3.2 + 3.6*atypia*chance(c, 4))
wide = if(pal, 2.9,
  long*(0.88 - 0.42*atypia*chance(c, 5)))
i = 2.6*atypia*(noise(x, y, 4.4, 8) - 0.5)
H += overlap(c, here*nucleus(
  c.dx + i, c.dy - i, long, wide,
  dark*(0.75 + 0.5*chance(c, 6)),
  0.6*chance(c, 7), turn))`,
    sliders:{atypia:[0.7,0,1.6,0.01,'Nuclear atypia'],dark:[1.9,0.4,3.5,0.01,'Darkness']},
    tries:[['Lay the palisade flat','uphill + 0.9*','uphill + pi/2 + 0.9*']]},
  {name:'Fibrillary background',
    text:'Fine processes, drawn as noise stretched in one direction and bent by a slower noise.',
    code:`viable = inside(gap)
fine = smooth(3.4, 0.7, px)
way = 44*noise(x, y, 100, 2917)
E += viable*(0.38 + fine*(
  0.14*grain(0.05*x, 0.6*y + way)
  + 0.13*grain(0.33*x, 0.33*y)))
H += 0.05*viable`,
    sliders:{}},
  {name:'Necrosis',
    text:'Past the line there are no whole nuclei, only pink debris and fragments that thin out farther in.',
    code:`dead = 1 - viable
E += dead*(0.6 + 0.24*grain(0.42*x, 0.42*y)
  + 0.3*(noise(x, y, 11, 2913) - 0.5))
d = cells(x, y, 7.7, 0.97, 2914)
H += dead*(0.05 + 1.4*(chance(d, 1)
    < 0.12 + 0.5*smooth(-180, 0, gap))
  *inside(0.8 + 1.2*chance(d, 2) - d.dist))`,
    sliders:{}},
  {name:'Vessels',
    text:'Scatter a few capillaries. Where proliferation is high, one lumen becomes a tuft of several, crowded with nuclei.',
    code:`v = cells(x, y, 190, 0.7, 2924)
knot = 6 + 30*tufts*chance(v, 2)
at = inside(knot - v.dist)
  *(chance(v, 1) < vessels
  and 900*(land(v.x, v.y) - necrosis) > 60)
H *= 1 - at
E = mix(E, 0.45, at)
l = cells(x, y, 19, 0.6, 77)
one = (knot < 13)
ring = if(one, knot - v.dist,
  l.inner - l.dist)
bore = at*inside(ring - 3.4)
E = mix(E, 0.05, bore)
R += 1.6*bore*redcells(x, y, 0.7)
a = around(l, 8)
b = around(v, 6)
H += at*if(one,
  (chance(b, 1) < 0.6)*nucleus(ring - 1.6,
    b.off, 1.3, 2.7, dark, 0.3),
  overlap(a, nucleus(ring - 1.4,
    a.off, 1.9, 3, dark, 0.35)))`,
    sliders:{vessels:[0.7,0,1,0.01,'Vessels'],tufts:[1,0,1.6,0.01,'Microvascular proliferation']}},
  LIGHTS]}
];
