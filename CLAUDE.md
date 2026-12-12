# Working on Histo sapiens

Histo sapiens is a procedural H&E virtual slide of a whole human: one self-contained page (`index.html`, about 588 KB), no images, every pixel computed from position and magnification. The README says what is in it, how it works and how the repository is laid out. This file says how to work on it: the rules, the checks, and the lessons that are not obvious from the code. `tools/README.md` lists every tool.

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

## How the engine thinks

- A tissue is a function `(x, y, px, d, organ)`: position in micrometres, pixel size in micrometres, signed distance from the edge of its shape in millimetres (negative inside). It adds stain to `oH` (haematoxylin), `oE` (eosin), `oR` (red cells), `oK` (carbon), `oY` (brown pigment) and sets the part name `gLab`. The organ name `gOrg` comes from the registry. Colour is computed once at the end (`sample()` in `src/09_api.js`).
- Shapes are in millimetres, y from the vertex down. Each section plane has its own body plan: coronal in `src/06_world.js`, sagittal in `src/07_sagittal.js`, transverse in `src/07b_transverse.js`. An organ that appears in two planes is registered in both.
- The first organ in a plane's list whose shape contains the point, and whose function does not return `false`, draws it. Otherwise the body wall does.
- Everything is a pure function of position and pixel size. No random numbers, only hashes of position. The same code runs in web workers and, when they are unavailable, on the main thread; a tile must not depend on where its origin is.
- One function serves every magnification by fading detail as `px` grows (`det`, `detL` in `src/01_core.js`). Above 250 µm per pixel the tile renderer takes four samples per pixel; `identify()` takes one.
- Module-level `let` numbers are moved into a typed array by the build. After adding, renaming or removing one, run `node build.js --check`.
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
- The outline of the vaginal vault has angular corners.
- The lungs are pinker from far off than at high power (green falls from 243 to 217 between 8 and 128 µm per pixel). That was an early choice, made so the lungs would not wash out to white; the "high power is the truth" rule now speaks against it. Ask the owner how he wants the whole-body view to read before changing it.
- The breast has no nipple or areola.
- No apocrine glands in the axilla, no eyebrows, no hairs in the nostril. Hair thins abruptly at the edge of a hairy region.
- Known audit noise, not defects: deep fascia (a one-pixel edge), thin bone patches at 128 to 64 µm per pixel, pituitary pars intermedia.
