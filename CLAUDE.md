# Working on Histo sapiens

Histo sapiens is a procedural H&E virtual slide of a whole human: one self-contained page (`index.html`, about 498 KB), no images, every pixel computed from position and magnification. The README says what is in it, how it works and how the repository is laid out. This file says how to work on it: the rules, the checks, and the lessons that are not obvious from the code. `tools/README.md` lists every tool.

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
- A vessel that passes behind other things can be drawn from the lumen that shows (`lum` in `src/06_world.js`, `shown` above it, `lumen` and `vsCleft` in `src/03b_tissues_vessels.js`): the hepatic artery, the portal vein, and the aorta and vena cava above the third part of the duodenum are. The outlines given in the body plan are then only the course; the lumen is that course less each thing in front (with room for both walls), opened by a rounding radius, and each closed piece of it becomes an ordinary vessel with true distance and distance along its own outline. Nothing is looked up per sample but the piece's shape. Three things to know. It is worked out the first time a sample falls near the vessel, not at set-up (45 to 65 ms for the four, once in each worker), so the first tile there is slow and `tools/time.js` set-up does not show it. A thing in front must be measured (its shape's band) as far as both walls and the fillet of its branches reach: `lum` stops the build if not. And a vessel behind another one measures the fat between them from the surface the one in front is drawn with (`cvG`), so the two bakes need not agree to the micrometre.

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
- **Left after the fix-up of pull requests #71 and #72**, each with a place (mm) and a width to view it at. Coronal unless marked.
  - Major duodenal papilla: the ampulla's wall meets the duodenal submucosa along a ruler-straight line, and the bands of connective tissue in its sphincter have straight edges at 1 µm per pixel (-43.2, 708.3; 1.4 mm). A pale gap of 60 to 120 µm lies between the outline of the common bile duct and its epithelium.
  - Renal vessels in front of the spine, after the follow-up to #76 (coronal):
    - Speed against the build before #76, six runs with the builds taking turns (they swing by several % from run to run): the middle of the crossing (-26 to 22 by 735 to 765) is 4 to 12% slower at 1 µm per pixel, 7 to 10% at 4 and 9 to 19% at 20 (main in the same runs: 7 to 14%, 10 to 14%, 13 to 21%); the vena cava's lumen between the two vein mouths (-21 to -8 by 741 to 762), blood in both builds, 4 to 10%, 5 to 10% and 7 to 17% (main: 9 to 11%, 9 to 12%, 19 to 25%). The first view of a part of the crossing costs a few % more at 20 µm while the grid of deep-lumen depths fills. Some places cost more than on #76 because of what is drawn there now: walls next to a change of pattern draw both patterns in a narrow band (the right renal artery's wall under the vena cava, -4.33, 753.6, 11 to 15% slower at 1 and 4 µm); the blunt end of the cleft between the duodenum and the left renal vein (3.1, 737.7) is about 20% slower at 1 µm than the aortic adventitia that was there; and fat now lies where the vein's blood was before it moved up (x 20 to 28, y 744 to 748), so a 25 mm view round the left renal artery's mouth (17.5, 754.3) is 6 to 12% slower at 65 µm.
    - The aorta turns a corner under the left renal vein (16.5, 741.5; 5 mm) where the media is up to a quarter thicker on each side of the corner than in the straight wall, its outer edge dipping at the corner itself. The layers round any rounded corner are laid out by the smooth maximum over its slope, which is exact along the corner's bisector and short of the true distance to either side; this corner is acute (about 65°), because the vein climbs steeply there with the duodenum. At the vena cava's square corners the same error is about a tenth and hard to see. Laying the layers out by the true distance to the rounded lumen would mend every corner. A flatter vein (78°) or a rounder corner did not help enough.
    - The left renal vein bows up about 10 mm over the aorta's right edge (its centre at 735 mm at x 21, against 745.8 before), to keep under the duodenum, whose lower edge climbs from 737.6 to 731.3 mm across the aorta.
    - The aorta still meets the next small-bowel loop down at a sharp mitre (17.3, 762.8; 2.5 mm), as before #76.
    - At the aorta's corner under the vein the elastic lamellae are also kinked along a line, with the cells on one side about twice the size of those on the other (16.2, 741.3; 0.6 mm).
    - One longitudinal bundle of the vena cava still ends square at the right renal vein's mouth (-24.9, 753.2; 1.2 mm).
    - The fat clefts between the duodenum and the left renal vein are ruler-straight slots with a round end (3.1, 737.7 and 17.3, 732.3; 1.2 mm).
  - Sagittal: in the nasal vestibule the squamous lining gives way to the respiratory along a straight line through the cells at 1 µm per pixel (-86.5, 132; 0.4 mm), as at the nasopharynx.
  - Still slower at 1 to 4 µm per pixel than before #71 and #72, mostly from tissue they added: hairline (76.3, 98) 15 to 20% at 1 µm (plain dermis where a follicle was), axilla (172.2, 398.3) 20 to 35% (the apocrine glands), breast (sagittal female -105, 428) and duodenum (-48, 693) 3 to 9% with the same work per sample. The wall joins of the fix-up cost about 25% at 1 µm at the papilla and 20% at the bladder fold by the neck (sagittal -51.4, 887.9).
- **Left after drawing the vessels of the upper abdomen from the lumens that show** (coronal unless marked):
  - Below the third part of the duodenum the aorta, the vena cava and the iliac vessels are as they were: flat walls with mitred corners against the small-bowel loops by the bifurcation (5, 790; 30 mm) and against the sigmoid colon, and the renal crossing keeps its own rounding and the items above. `lum` could draw all of them, and would mend those corners, since it lays the wall out by true distance; the renal mouths would then need the easing from trunk to branch at more than one fork (`o.tr` takes one).
  - The vessels of the sagittal abdomen (coeliac trunk, superior mesenteric artery, splenic vein, left renal vein) still close against what lies in front of them with flat walls and pointed corners (sagittal -30, 625; 6 mm). The same change would suit them.
  - Between the first part of the duodenum and the pancreas the fat now shows where blood did, and fat costs more to draw: a view there (-14, 686) is about 60% slower at 20 µm per pixel and 10 to 15% at 4 and 65; the porta (-22, 628) 10 to 20% at 20 µm. The lumens and walls themselves are as fast as before or up to 20% faster.
  - Where an outline's pattern starts again (one place on each closed lumen, for instance 17.49, 659.9 on the aorta; 0.5 mm) the two ends are blended over 28 µm, as round a vessel cut across: nuclei fade there instead of being whole.
  - Four of the five lactiferous ducts end blind in the stroma behind the nipple (sagittal, female: -109.3, 439.3; 0.7 mm) because no duct of the breast lies near enough to end in. The lining now turns the closed end, but a duct that ran on into a lobule would be truer.
  - The diaphragm ends square between the vena cava and the aorta (-4, 546; 4 mm). It did before.
- The "Still not right" lists of pull requests #71 and #72 (nipple duct openings, hair shafts that end at the surface, slit lines at low power, and others).
- The epidermis from far off is 10 to 24 units darker, in red and green, than the mean of its fine view (`farfine.js`, far label "Epidermis"), on all skin. It is a thin band, so part of that is the edge of the label; not yet looked into.
- Known audit noise, not defects: deep fascia (a one-pixel edge), thin bone patches at 128 to 64 µm per pixel, pituitary pars intermedia.
