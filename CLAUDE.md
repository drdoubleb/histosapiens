# Working on Histo sapiens

Histo sapiens is a procedural H&E virtual slide of a whole human: one self-contained page (`index.html`, about 473 KB), no images, every pixel computed from position and magnification. The README says what is in it, how it works and how the repository is laid out. This file says how to work on it: the rules, the checks, and the lessons that are not obvious from the code. `tools/README.md` lists every tool.

The owner is a pathologist. He reads the slide, not the code, and the audience is other pathologists. What matters is that the histology is right at every magnification and that zooming is smooth.

## Rules

- **The owner merges.** Never push to `main`. Work on a branch, open a pull request, and leave merging to him. Do not force-push.
- **Fewer, fuller pull requests.** Fold small fixes into the piece of work in hand. Give a pull request to itself only when it is a project of its own.
- **Show before changing a look he did not ask about.** If a fix would visibly change something outside the request, make a before-and-after picture and ask first.
- **Say what is seen, then how it was checked.** Write the pull request for a pathologist: what changed on the slide, in his terms; then the check results; then what is still not right. Attach a before-and-after sheet (`tools/ba.js`) for anything visible, and offer the built `index.html` as a preview: it is one file and opens anywhere.
- **Keep the README true.** It describes every tissue and technique in plain language. Update it in the same pull request, including the page size line and the number of tour stops (`tools/check.js` tests both).
- **`index.html` is generated.** Edit `src/` or `viewer.html`, run `node build.js`, and commit the rebuilt `index.html` with the change.

## The loop

```
git fetch origin main && node tools/ref.js FETCH_HEAD   # a reference build of main, to compare with
node build.js                                           # after every edit
node tools/render.js out/x.png cx_mm cy_mm width_um     # look at it (PLANE=1 sagittal, 2 transverse; SEX=1 male)
node tools/check.js --quick                             # while working: half a minute
node tools/check.js                                     # before a pull request: about four minutes
node tools/check.js --full                              # when tones or level of detail changed: about six
```

`check.js` must end with `check: passed`. Put its summary in the pull request. Read the `diff` list every time: a change meant for one organ should list that organ and its neighbours and nothing else, and `organ changed` should be 0 unless anatomy was moved on purpose.

Do not run `node build.js` while a check is running: the tools read `build/`. Run long checks in the foreground.

## Before opening the pull request

The checks prove that every pixel has a colour and a name. They do not look at the picture. Reviews of the first two large pull requests by other sessions found their defects, and their unreported costs, where the checks cannot see:

- **Look at every join you made.** Wherever two structures meet (a tube opening into a tube, a gland against a wall, a new organ against an old one, a lining changing kind), render the join at 1, 4 and 16 µm per pixel and look for sliced cells, kinks, steps, gaps and hairline cracks. Look inside lumens too. Say in the pull request which joins you looked at and what you saw.
- **Time what you changed, three times.** Run `tools/time.js` at each place you changed, and at one you did not, three times, and give the numbers. "No difference" is a measurement, not an impression. Both reviews found slow-downs of 10 to 40% that the descriptions had not mentioned.
- **Say what it cost, at the top.** Page bytes, set-up time and memory, before and after. If a component adds more than about 10 KB to the page or 5% to set-up, ask whether it is worth it before polishing it.
- **One component to a pull request** when the work is new anatomy. Four rounds in one pull request cannot be reviewed well.

## How the engine thinks

- A tissue is a function `(x, y, px, d, organ)`: position in micrometres, pixel size in micrometres, signed distance from the edge of its shape in millimetres (negative inside). It adds stain to `oH` (haematoxylin), `oE` (eosin), `oR` (red cells), `oK` (carbon), `oY` (brown pigment) and sets the part name `gLab`. The organ name `gOrg` comes from the registry. Colour is computed once at the end (`sample()` in `src/09_api.js`).
- Shapes are in millimetres, y from the vertex down. Each section plane has its own body plan: coronal in `src/06_world.js`, sagittal in `src/07_sagittal.js`, transverse in `src/07b_transverse.js`. An organ that appears in two planes is registered in both.
- The first organ in a plane's list whose shape contains the point, and whose function does not return `false`, draws it. Otherwise the body wall does.
- Everything is a pure function of position and pixel size. No random numbers, only hashes of position. The same code runs in web workers and, when they are unavailable, on the main thread; a tile must not depend on where its origin is.
- One function serves every magnification by fading detail as `px` grows (`det`, `detL` in `src/01_core.js`). Above 250 µm per pixel the tile renderer takes four samples per pixel; `identify()` takes one.
- Module-level `let` numbers are moved into a typed array by the build. After adding, renaming or removing one, run `node build.js --check`.
- The build leaves comments out of the page, so they cost the reader nothing: write as many as the code needs.
- An organ draws as far as `ext` from its outline, and a shape measures distance only as far as its band (the second argument of `mkShape`); beyond it `sdf()` answers "band". The build stops if an organ's reach is not less than its band. A tube that shares a wall with another (`mrg`) also uses the other's band as the range of the join, so widening a band can change the neighbour's wall: look at both.
- The engine keeps working state in shared variables (`vDx`, `vI`, `cvS` and the like). Read one only straight after the call that sets it, and make sure that call sets it at every magnification: several helpers return early from far off. Otherwise a pixel depends on what was sampled before it. `tools/tiles.js` tests for this and for pixels that depend on their tile.
- Every sample that is not bare glass must have a part name. `tools/scan.js` fails if one does not.

## Tone across magnifications

This is where most of the work has gone, and the rules are the owner's.

- **High power is the truth.** When the far view and the near view of a tissue disagree, change the far view.
- **The far tone is measured, not chosen.** It is the stain that gives the mean *light* of the fine detail. Dark nuclei on a pale ground pass more light than the same stain spread evenly, so averaging stain amounts comes out too dark. Measure with `tools/farfine.js`, which prints the flat `H` and `E` that reproduce the true mean.
- **Use area means.** Every point of a grid counts. Sampling the "typical" place of a tissue (the middle of an acinus) reads too light, because nuclei sit at the edges.
- **Dense nuclei need a little brown.** If `farfine.js` shows blue missing by more than about 2 with haematoxylin and eosin alone, use its three-stain fit (`HEY`) and add the small `oY`.
- **Bring an even tint in late.** Where sparse dark objects (neurons, pigment) fade into a flat tone, weight the incoming tone by the square of the cross-fade, or the tissue dips darker halfway.
- **Aim for a step of 1 or 2** in any colour channel between neighbouring levels (`tools/levels.js`, `tools/lod.js`). The jumps the owner has pointed out were 10 or more; anything above about 4 deserves a look.
- **The audit is noisy for coarse textures.** `lod.js` uses patches of about a millimetre; large follicles, big vessels and thin plates of bone or fascia wander by a few units from sampling alone. Confirm with `levels.js` or `farfine.js` on a box you chose before acting.

## Drawing rules

- **Cells are drawn whole.** Where two tissues meet, each cell, acinus, tubule or fat cell asks which side its own centre is on. Nothing is sliced by a layer line.
- **Glands stand square to a folded surface**; a tube that opens into another shares one wall with it. See "How it works" in the README before changing a lining.
- **Check both sexes and every plane** an organ appears in. Check on both sides of each pixel size where a tissue changes its level of detail: that is where seams and missing names turn up. Add those points to `tools/regions.js` when adding a tissue.
- **Size and speed are features.** The page is one file that works offline on a phone. Watch the page size, tile time and set-up time (`tools/time.js`), and say so in the pull request when they move. Timings of identical builds can differ by a tenth on a shared machine: repeat, and trust only a difference that keeps its direction.

## Open items

Remove an item in the pull request that does it.

- **Pathology that can be switched on and off** is the owner's next big step. The one lesion so far, a papillary microcarcinoma in the thyroid (`ptc()` in `src/04_tissues_organs.js`), is always on. Suggested pilot: a switch in the panel, off by default, and one lesion of each kind before building many: a mass that replaces tissue (the existing one), a diffuse change, a surface lesion along a tube, something that invades across layers.
- **Defects found in review of pull requests #71 and #72**, each with a place (mm) and a width to view it at. Coronal unless marked.
  - Splenic flexure where it joins the descending colon: inner wall kinked, mucosa torn (116.5, 685.5; 9 mm); gaps in the mucosa of the outer wall (131, 677; 9 mm). Hepatic flexure join: layer boundaries angular (-112, 707.5; 9 mm).
  - Major duodenal papilla: villi sliced along a straight line on both lips (-43.1, 711.25 and -43.2, 708.3; 1.4 mm). Beside the ampulla, a row of empty spaces between its adventitia and the Brunner glands (-40.2, 709.75; 0.9 mm).
  - Bile lies in the pancreatic duct (22, 699.5; 7 mm), which should hold none, and its clumps are blocky between about 5 and 50 µm per pixel in every duct.
  - Renal vessels behind the bowel: stubs of wall that end square inside the vessel (-1.9, 750.9 and 12.9, 738.4; 9 mm). Common bile duct behind the first part of the duodenum: square blind ends (-33, 679; 28 mm).
  - Apocrine coils: tubules sliced at the coil's edge (172.05, 398.3; 0.8 mm).
  - Sagittal, female: hairline cracks of vaginal lumen through the cervix beside the posterior fornix (2.9, 871.7; 1.5 mm).
  - Sagittal: where the nasal vestibule meets the nasal cavity, the epithelium and lamina propria are cut along a vertical line at x = -86.5, with a step (roof -86.5, 132.0; floor -86.5, 149.9; 1.6 mm).
  - Slower at 1 to 4 µm per pixel than before those pull requests: hairline (76.3, 98) about 30%, axilla (172.2, 398.3) 25 to 40%, breast (sagittal female -105, 428) 11 to 17%, duodenum (-48, 693) 12 to 25%.
- The "Still not right" lists of pull requests #71 and #72 (nipple duct openings, hair shafts that end at the surface, slit lines at low power, and others).
- The epidermis from far off is 10 to 24 units darker, in red and green, than the mean of its fine view (`farfine.js`, far label "Epidermis"), on all skin. It is a thin band, so part of that is the edge of the label; not yet looked into.
- Known audit noise, not defects: deep fascia (a one-pixel edge), thin bone patches at 128 to 64 µm per pixel, pituitary pars intermedia.
