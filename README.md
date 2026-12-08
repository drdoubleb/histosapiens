# Histo sapiens

A whole-mount H&E human that was never cut, stained or scanned.

`index.html` is a virtual slide of a 1.75 m coronal section of a human body. You can zoom from the whole body down to organs, glands, cells and chromatin. There are no image files: every pixel is computed in the browser at the moment you look at it. At 40× the full slide would be about 22 terapixels; the page is about 100 KB.

It is a stylised teaching model, not a diagnostic reference.

## Using it

Open `index.html` in a current browser. It is one self-contained file and works offline (only the web fonts need a connection). With GitHub Pages enabled for this repository it is served at `https://drdoubleb.github.io/histosapiens/`.

| Action | Control |
| --- | --- |
| Pan, zoom | Drag, scroll or pinch; double-click to zoom in |
| Next / previous tour stop | Right arrow, Page Down or space / Left arrow, Page Up |
| Whole slide | `0` or Home |
| Zoom in / out | `+` / `-` |
| Female / male pelvic anatomy | `S`, or the switch in the panel |
| Auto-play the tour | `P` |
| Hide the panel | `H` |
| Fullscreen | `F` |

The bar at the bottom names the tissue under the cursor, for example "Kidney › Proximal tubule". The tour has 38 stops; stops that need one sex switch the anatomy for you.

## What is in it

- **Head and neck:** cerebral cortex and white matter, cerebellum, skull, parotid glands, thyroid, parathyroids, trachea, carotid arteries and jugular veins.
- **Chest:** lungs, heart with blood-filled chambers, aorta, ribs, clavicles, diaphragm, axillary lymph nodes.
- **Abdomen:** esophagus and gastroesophageal junction, stomach, liver, gallbladder, spleen, pancreas, adrenals, kidneys, small intestine, colon, bladder, aorta and vena cava.
- **Pelvis (female):** uterus, fallopian tubes, ovaries.
- **Pelvis (male):** prostate, testes, epididymis, scrotum.
- **Body wall and limbs:** skin, subcutaneous fat, skeletal muscle, bone and marrow, knee cartilage, sciatic nerves, inguinal lymph nodes.

Not yet built: eyes, tongue and teeth, spine and spinal cord, breast, cervix and vagina, seminal vesicles, ureters.

## How it works

- **Anatomy** is a set of closed spline shapes in millimetres. Each becomes a signed-distance grid that also stores arc length along the boundary, so layered organs (skin, gut, airway, vessels, brain cortex) can be drawn in "along the surface / depth below it" coordinates.
- **Tissues** are functions of position and pixel size. Most are nested Voronoi tessellations (lobules, follicles, tubules, cells) plus noise. Each one fades its detail to a mean value as the pixel grows, which is what lets one function serve every magnification.
- **Colour** is Beer–Lambert absorbance. Tissue functions deposit haematoxylin and eosin (plus red cells, carbon and brown pigment), and the stain amounts are converted to RGB at the end.
- **The viewer** asks web workers for 256-pixel tiles at power-of-two levels, caches them, and draws coarser tiles underneath while finer ones are computed. Tour stops that name a structure (a glomerulus, a megakaryocyte) search for its label near a starting point.

## Repository layout

| Path | What it is |
| --- | --- |
| `index.html` | The built page. This is what GitHub Pages serves. |
| `viewer.html` | The page template: interface, tile cache, workers, tour. |
| `src/01_core.js` | Hashing, noise, Voronoi, nuclei, stain accumulators. |
| `src/02_shapes.js` | Splines, polygons, signed-distance grids. |
| `src/03_tissues_basic.js` | Stroma, fat, muscle, blood, bone, marrow, cartilage, vessels, skin. |
| `src/04_tissues_organs.js` | Liver, kidney, thyroid, parathyroid, lung, heart, brain, lymphoid tissue, pancreas, adrenal. |
| `src/05_tissues_tubes.js` | Hollow organs: layered walls and the mucosae of stomach, bowel, bladder and airway. |
| `src/05b_tissues_more.js` | Reproductive organs, esophagus, gallbladder, parotid, nerve. |
| `src/06_world.js` | The body plan, organ registry, sampling and tile renderer. |
| `build.js` | Concatenates `src/` into `viewer.html` and writes `index.html`. |
| `tools/` | Node scripts for rendering and probing without a browser. |

## Changing it

`index.html` is generated. Edit `src/` or `viewer.html`, then rebuild (plain Node, no packages to install; tested with Node 22):

```
node build.js
```

To add a tissue: write a function `(x, y, px, d, organ)` that adds to the stain accumulators and sets a label, give it a shape in `src/06_world.js` with `add(...)` or `tubeOrg(...)`, and optionally add a tour stop to `STOPS` in `viewer.html`.

The tools render views straight to PNG, which is the quickest way to check a tissue at several magnifications:

```
node tools/render.js out/thyroid.png -22 270 2200          # centre x, y in mm; field width in µm
SEX=1 node tools/render.js out/testis.png 11.5 958 1800     # male anatomy
node tools/probe.js 0 840 25 840 500 20                     # labels along a line
node tools/find.js "Glomerular tuft" -100 730 1.5 35 4      # locate a structure
node tools/sheet.js kidney "-79,730,120000;-100,730,600"    # contact sheet (needs Python with Pillow)
```

Coordinates: x is 0 at the midline with the viewer's left negative; y runs from 0 at the vertex to 1753 at the soles.

## Credits

Concept and direction by the repository owner. The engine and viewer were written by Claude (Anthropic).
