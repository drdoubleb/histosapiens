# Rendering Histo sapiens

Use these notes when changing the engine. See the [contributor guide](../CLAUDE.md) for the review workflow and the [section notes](section-notes.md) for local anatomy, measurements and limitations. All paths and commands below start at the repository root.

## Coordinates and drawing

The plans use millimetres. The coronal plan starts in `src/06_world.js`, the sagittal in `src/07_sagittal.js` and the transverse in `src/07b_transverse.js`. Register an organ in each plane that shows it. A tissue function receives `(x, y, px, d, organ)`. Position and pixel size are in **micrometres**. Signed distance `d` is in **millimetres**, negative inside. Convert finding coordinates from mm to µm before calling `identify()` or `renderTile()`.

- `tissueAt()` in `src/09_api.js` examines eligible organs in drawing order. The first within reach that accepts the point draws it. Return `false` to let the next candidate try. The body or appendage wall fills what remains.
- Each non-glass sample needs an organ (`gOrg`) and a part (`gLab`). A tissue adds to `oH` (haematoxylin), `oE` (eosin), `oR` (red cells), `oK` (carbon) and `oY` (brown pigment). Special stains can use `oMarker` and `oAmy`. Keep resets, section texture and final colour conversion consistent in both `sample()` and `sampleS()`.
- A given position, scale, plane, anatomy, case and stain must produce the same result regardless of tile boundaries, drawing order of tiles, worker or viewing history. Anchor variation to tissue coordinates with stable hashes. Read shared results such as `vDx`, `vI` and `cvS` immediately after the call that sets them. Check early returns at coarse levels. For example, `fatLob()` looks up no fat cell from 30 µm per pixel, so `fcI`, `fcX` and `fcD` still describe an earlier point. A test notices this only if it samples all its points at one power before the next, as a tile does. Test with `node tools/tiles.js`.
- Keep cells [whole at borders](#whole-cells-at-borders). Decide which side owns each cell, acinus, tubule or fat cell from its centre. Align glands perpendicular to a folded surface and share the wall where one tube opens into another. Inspect lumens, wall junctions and the neighbouring tissue at multiple powers. Long nuclei reach past the cells beside them, so drawing only the nearest one leaves notches. The glands of colorectal carcinoma fit each nucleus once at its own centre, ask there what the case draws around its outline (`crcAt` in `src/08c_colon.js`) and then draw every nucleus within reach (`crcCells`). Use `tools/flag.js` to highlight unintended slivers of body wall between named muscles, tendons and ligaments.
- Add normal tissue parts and borders to `tools/regions.js`. Include both anatomies and levels just above and below detail transitions. Run `node tools/scan.js --list` to find groups for a targeted scan. Sampling can catch invalid colours and missing names. It cannot establish that an interface looks right.

## Outlines and joins

- Use `mkShape` or `mirS` in `src/02_shapes.js` so distance grids have a consistent object layout. For symmetric pairs, `mirS` shares the original grid. See `mirH` in `src/06b_hand.js`. Check for true asymmetry and compare existing anatomy before changing the construction of a pair.
- Keep the reach `ext` strictly below the shape’s distance band, the second argument to `mkShape`. Outside the grid, `sdf()` gives the band value. `finishPlane()` checks this when the plane is first built. A shared tube wall (`mrg`) uses its neighbour’s band for the join, so inspect both walls after a change. Grid construction cost grows with outline segments and roughly with the square of the ratio of band to step `h`. Choose the smallest adequate band and a step that resolves the curves.
- **Preserve overlap at crossings.** The owner prefers the wall and lumen to pass behind the foreground structure according to list order. Keep the exceptions for true junctions and structures side by side. Examples include the iliac and femoral vein beside the artery (`o.over`), rounded renal vessel mouths (`o.vj`, `jn`) and the hepatic artery and portal vein with branches (`tree`, `unite`, `o.tr`). Ask before reintroducing closures against foreground structures, including a cap on the common bile duct beside the duodenum.
- **Move related points together.** For a change in pose, use one displacement that is exactly zero outside the affected interval. Preserve the original grid lattice (`lat`), sample underlying wall features in their original coordinates and recompute outline distances only along the changed stretch. Check unaffected regions pixel for pixel with `tools/same.js`. A traced outline can move by a few micrometres far from the edit.
- The carrying angle is a working example. Follow `armLean`, `leanSt`, `eW`, `widenArms` and `armWall` in `src/06_world.js` and `src/06c_elbow.js`. A separate wall organ confines the correction to the arm. Adding coordinate checks in `regionFat` previously slowed unrelated fields. The distal radius and ulna read their shafts in the hand’s frame starting 33 and 24 mm proximal to the wrist, respectively.

## Whole cells at borders

A tissue drawn over another used to slice the cells lying across the border, and a tissue that faded out left pale halves of nuclei behind. The rule since is that a cell is whole or absent. It starts at `// ----- whole or absent -----` in `src/01_core.js`.

![Four borders of the normal slide, with the earlier drawing above and the present one below: ependyma, endometrial glands, circular muscle and fat in the hard palate](whole-cells.webp)

### Where a tissue ends

- **Switch the rule on near the end.** Set `cellEdge=true` within a few cells of the end, and only for `px<CELL_PX` (1.6 µm per pixel). Every point of a cell has to ask, so start at least as far from the end as the cells are wide. If the depth is only approximate, as around the ovary beneath a serous carcinoma, allow more. A band that is too narrow leaves slivers. In narrow stroma, where each point measures to its own nearest gland, switch it on throughout, as in the Sertoli–Leydig tumor.
- **Let each cell ask once.** The fibroblasts of `fibro` ask everywhere, without `cellEdge`. `cellsN` and most other scatters already call `cellAsk` with the place of the cell in its lattice, the offset from its middle and its half axes. `settleCell` then draws 8 or 12 places just inside the outline. If one of them shows something else, the cell is left out everywhere. The answer is kept until the case, stain, sex or plane changes. Where a rule on the middle of the cell settles the matter, `cellOnce` and `cellsBy` keep that answer instead. `unitOnce` keeps a number for a cell or a larger unit, such as the room inside a follicle.
- **Cancel a cell that is covered.** Whatever is drawn later in the same tissue, such as a capillary or a neutrophil in the herpetic ulcer, sets `cellSeen=false` where it hides the cell.
- **Decide from the cell, never from the point asking.** The first tile to reach a cell must find the same answer as any other. Undo a turned lattice with its exact inverse. Follow a curve from the seed in fixed steps. Read a stored 32-bit value back before its first use. Keep limits away from values that the usual steps meet exactly. Use registers such as `vDx` before the next lookup overwrites them.
- **Pass `bent` along a curved wall.** Beside a bend, or in tissue that a mass has pushed together, the middle of a cell seems to lie elsewhere from each of its points. With `bent=true`, `settleCell` first finds the true middle and judges the cell there. It always works at one fine scale, as `askFinest` does for the answers kept by `cellOnce` and `unitOnce`, so the magnification makes no difference.
- **Say which way layered collagen runs.** `fibroL` knows only the depth of a point and its place along the surface, so its fibroblasts do not ask by themselves. Call `fibAlong` with the direction on the slide first, and each of them asks, as in the rectus sheath. The nuclei of skeletal muscle ask where `musAsk` is set. In a layer hardly wider than a nucleus, such as the one under the peritoneum, set `cgUp`, `cgLow` and `fibFit` instead. A nucleus across the border then moves in by a few µm, and none is lost. [Compare before and after](peritoneum-nuclei.webp).
- **Clear a deposit in a lymph node through `o.guest`.** Its `room` gives the distance to the deposit, and the node keeps whole follicles and venules out of the way. Its `share` is the part of the lymphocytes that remains near the front. The colonic deposits in `src/08c_colon.js` supply both. Their front passes around each gland (`crcFrontier`), and the lymphocytes thin out in the stroma beside it (`crcThin`).
- **Let bone and marrow follow the same rule.** A megakaryocyte asks beside every shell of bone. So do the small cells of marrow (`mwWhole`) and the plasma cells of myeloma (`mwRoom`), where the outline of the bone is not at hand. They only ask whether marrow lies all the way round them, which costs little. Beside a lesion that takes the marrow by the patches of its fat cells, `mkSide` keeps or drops it with the patch that holds its middle. A lesion that hands a point near its front back to the bone calls `obLeave`, so that osteoblasts and osteocytes ask there too. Call `mwClose(front,o,lead)` first in any infiltrate of the marrow. The native sinusoids then narrow and close before they reach it, and none stands open against tumor.

### Linings and their openings

- **Move or shrink a cell that must not be missing.** Leaving cells out would open gaps in a lining. `fitInside` moves a nucleus off the edge, then draws it in. The urothelial carcinomas, choriocarcinoma, borderline tumor and lung adenocarcinoma use it. In squamous linings `sqNucleus` fits each nucleus between the walls of its own cell. Ependyma and the cells of the epidermis take the place that `ependyma`, `basalMiddle` or `spinousMiddle` finds for them, and the basal row of the tongue follows `tgRow`.
- **Turn a lining around a shoulder.** Where a gland opens, `shoulder` stands the cells like the ribs of a fan, and `levelCell` puts a whole number of them between two openings. Crypts, endometrial glands and endocervical clefts share it. The villi of the small bowel run from the tip to the crypt in one numbered row (`villusRow`), and the lips of adenomatous tubules turn in `adenomaLip`.
- **Give a round profile a whole number of cells.** `cryptRing` does so for crypts cut across or obliquely, `acinusRim` for mucous and serous glands.
- **Keep the copies in step.** The trophoblastic lesions redraw the endometrium around them. `siteSlot` and `siteGland` in `src/08trophoblast.js` therefore have to follow every change to `endoGland`.

### Where one tissue turns into another

- **Blend the fibers, not the nuclei.** Two textures that both hold cells must not be mixed by a factor. Pass each its share instead, so that whole cells drop out one by one: `few` in `lamina`, `fibroL` and `whiteM`, or `fibFew` around `fibro`. `laminaTo`, `uterineStroma` and the border of cortex and white matter in `cerebrum` are examples.
- **Let a lesion thin out the same way.** `sccStands`, `chlStands` and `meningiomaLoad` give the share of its cells at the middle of each. The reaction around a tumor, an inflamed synovium and the edge of a marrow infiltrate do likewise.
- **Leave the tone alone from afar.** From `CELL_PX` upward keep the plain factor. Compare the mean color with the reference at 0.5 to 16 µm per pixel.

### Red cells in narrow channels

`redRow` puts whole red cells into the capillaries between nests of tumor cells or cords. A function of the caller judges each site once at its own middle, and `redMid` moves the site to the middle of the channel. Endothelial nuclei and the wall come from the same function, as in `capBlood`. In a wider lumen filled by `blood`, pass a rule `fits(X, Y, r)` for the points near the wall. It says whether a cell with that middle and radius lies whole in the lumen, and the others are left out (`channelFits`).

`node tools/tests/whole-cells.js` looks for nuclei with a straight, sharp end and draws several borders in two different orders. Add a field there for a new border. Far from a border the rule costs one comparison per scatter. A cell that asks costs 8 or 12 extra points, once.

## Walls of small vessels

`vesselRing` draws most small arteries and veins cut across. Place the nuclei of any vessel wall with `wallRow`, round a circle, or `wallShare`, along any closed wall. Each nucleus keeps to the wall, within a few degrees, and to its own share of a row. Its length, its place there and its depth vary. Some shares are empty and every row begins somewhere else, so the nuclei neither march in step nor stack. The rows of a thick coat wander as well. `ringN` spaces nuclei evenly, which suits glands and ducts and not vessels. `tests/vessel-nuclei.js` measures all this.

The small vessels in the submucosa of the digestive tract, pharynx and bladder stand by one rule, `subStands`. It keeps them clear of lymphoid tissue and inside the folds. `tubeDepth` tells it how deep a place lies. That routine uses the same height, slope and fading of the folds as the wall itself (`foldRoom`, `foldRel`), so keep the two in step. The glands leave out each acinus that would cover a vessel (`acinusClear`). Anything else placed there can ask `subClear` at its middle.

## Interlacing smooth muscle

`src/05y_muscle_bundles.js` draws the smooth muscle of the bladder, urethra, uterus, vagina, gallbladder, internal anal sphincter and dartos. The top of the file explains the parameters of a `weave`, which holds how the bundles of one organ lie.

- **The connective tissue is what the bundles leave free.** Each bundle has a middle and a fiber direction. A point belongs to the nearest one, by a distance that is shorter along the fibers. Never draw a septum by itself, because it needs a bundle on either side.
- **Let organs that run into each other share one weave,** as the bladder and urethra do. For a tube, set `mbSh` to its outline just before each call to `detrusor`.
- **End the muscle in whole bundles.** `keep` decides by the middle of a bundle whether it stays. Where the nearest bundle is lost, `detrusor` returns `false` and draws nothing, so draw the neighboring tissue there. `fill` names a tissue that also takes the place of the connective tissue between the last bundles. The bladder neck and the isthmus of the uterus use both. The muscle around an epithelioid trophoblastic tumor uses `keep` alone (`ettBundles`).
- **Measure the tone again after changing `size` or `wide`.** `part` is the share of the coat that is connective tissue. `more` corrects for the bands that a pixel 300 µm wide misses. The share is about 17% in the detrusor, 9% in the myometrium, 38% in the gallbladder and 43% in the dartos.
- **Cost.** A 64 × 64 tile of detrusor takes 2.8 ms at 1 µm per pixel and 2.7 ms at 20 µm. The bands drawn over a continuous sheet took 2.5 and 1.4 ms. The other organs take 1.5 to 5.6 ms, up to 1.7 ms more than before. Beyond 300 µm per pixel the muscle is one flat tone.

White clefts in loose collagen come from `fibTex` in `src/03_tissues_basic.js`. A cleft belongs to one of four textures with one direction each (`streaks`), so it keeps its course and narrows to a point at both ends. `ftLow` sets how much of the tissue they take, about 5%.

## Glomerular tufts

`src/04b_tissues_tuft.js` lays out each tuft once, from the lattice coordinates of its corpuscle, and every stain reads that layout. Capillaries and mesangial stalks are sites with a radius. `tuftSettle` pushes them apart until neighbors touch. `tuftField` then gives, at any point, the distance from the basement membrane (`tfF`) and from the nearest capillary (`tfC`), so walls, lumen, stalk and urinary space all follow from two numbers.

- **Change the layout, never the pixels.** A disease has one entry in `TUFT_RULES` (`src/08gn.js`). `lay` moves, fills or swells sites, `stalk` and `loop` place cells, `far` and `mark` give the tone from far off, and `em` names lesions for the electron microscope. A finding seen on one stain then appears on all of them.
- **Keep the random rows apart.** `tuftDice` gives a tuft one row of numbers for its normal layout and another for its disease. As long as `lay` leaves a site alone, that loop is in the same place in every case, and the comparison buttons mean something.
- **Something beside the tuft.** `room` in `tuftSettle` limits how far a tuft reaches in each direction, so a crescent pushes the loops together and cuts none. `wave` wrinkles every wall without moving the sites, as in an ischemic glomerulus.
- **Lists must reach far enough.** `packTuft` lists for each 5 µm square the sites that can matter in it. Deposits under the endothelium ask for the distance deep inside the lumen and need a longer reach. Too short a list shows as a notch along the edge of a square.
- **Thin stained lines.** On PAS and silver a membrane narrower than a pixel lets light through beside it. `inkShare` turns its share of the pixel into an absorbance, so the tuft keeps its tone while the lines blur. Apply it to lines and not to the matrix.
- **Far tone.** At 9 µm per pixel and beyond no layout is made. After any change to walls, cells or matrix, measure `TFE`, `TFH`, `TFM0`, and `far` and `mark` of each rule again over whole tufts.
- **Cost.** A layout takes 5 to 9 ms, once. An engine keeps 32 of them.

## Electron microscopy

The stain `em` draws the tuft as density, in `src/04c_tissues_tuft_em.js` and `src/08gn_em.js`. `oMarker` carries the density plus one. Tissue that leaves it at zero has no drawing of its own for the electron microscope and gets a gray from its hematoxylin and eosin (`emColor`).

- **Two curves.** `emSet` traces the outer face of the basement membrane and the face on which the endothelium rests. `emLook` finds the nearest place on a curve and leaves the length along it in `emS` and the distance from it in `emQ`. It reaches 2 µm. Anything periodic along a wall, such as feet, slits, pores and spikes, is counted by length, so it neither slides nor changes with magnification.
- **Decide once per thing.** Whether a foot, an arch, a villus or a pore has room is asked at its middle. A test at each pixel cuts it in half where the answer changes.
- **Registers.** `emLook` and `tuftField` overwrite theirs. Anything that asks about another place while a point is being drawn puts them back, as `emVillus` does.
- **Memory.** The curves of a tuft take about 0.1 s and 1.8 MB. `emKept` holds those of the last eight tufts. Silver in membranous nephropathy uses the same curves below 0.6 µm per pixel, so that its spikes are the ones on EM.
- **Zoom.** `finest()` and `deepest()` in `viewer.html` set the closest view and the deepest tile level for a stain. EM goes to 1.3 nm per CSS pixel and level 22, light microscopy to 0.11 µm and level 15. Leaving EM flies back to the scale of light. The bottom bar gives the magnification of a print on the screen, 264.6 µm for each CSS pixel.
- **Muscle.** `src/08myo_em.js` follows the same rules without traced curves, because everything in a cross-cut fiber is a lattice. Distances come from the fiber’s own outline and from the borders between myofibrils.
- **Another tissue.** Draw it as density behind `stainMode==='em'`, match its mean to `emColor` from far off, and add `em` to the stains of a case only when its findings hold up at 10,000×. `tools/tests/glomerular.js` and `tools/tests/muscle-em.js` show what to compare.

## Case selection and memory

The [case modules](../src/pathology/) supply the teaching material. [Assembly](../src/assemble.cjs) inserts them in filename order into `pathologyLibrary()`. A module’s block keeps its helpers local. The other top-level `src/*.js` files share one engine scope. Avoid name collisions. The build stops when two functions have the same name. In particular, avoid shadowing numeric module-level variables such as `oH` in parameters or locals. An unexpected drop in the typed slot count from `node build.js` deserves investigation.

The builder’s lightweight source processing expects line comments and single- or double-quoted strings in engine and catalogue code. Take care with block comments, template literals and regular expression literals. The viewer is inserted separately. After changing module-level state, check plain versus built output with `node build.js --check` or the comparison included in the general and comprehensive checks.

- `E.setPathology(id)` selects a case. `E.setPathology('')` returns to ordinary anatomy. For a matched normal specimen select its `normalCase` ID. `E.setStain('')` restores H&E separately. Test both directions of switches on the same engine.
- `plane()` builds normal anatomy on demand. It records the insertion position of each registered `path` outline. `caseIndex()` adds just the active case and its direct `members`, preserving `P.ORG` order. Use `pathOn(id)` for local changes inside an existing renderer, and test `gPl` with it when the change belongs to one section. The anatomy of another section may not have been built (`tools/tests/sections.js` checks this). Reusing a guided finding via `from` does not activate a lesion. See [combined cases](../README.md#comparisons-and-combined-cases).
- A mass can also push normal organs aside. `P.moved[id]` is a function that returns pairs of an organ and the copy, or copies, that take its place while the case is open. Shift the box of a copy (`x0` to `y1`) with its shape (`shiftS`). Give copies a `sex` where only one anatomy changes. `src/08desmoid_mesentery.js` moves two loops of ileum in this way.
- Keep normal anatomy and small outlines available. Create heavy contours on the first tile that needs them. At creation register `retainFields(o, 'contours')` when `o.path` holds the owning ID. For external storage use `retainGeometry(id, release)`. Release dependent grids, indexes and references together. Rebuild from stable coordinates and seeds.
- Each engine keeps registered geometry for the two most recently selected families, including the members they need. Memory varies with their contents and worker count. Ordinary Normal and stain switches take no slot. The two glottic examples share a key in `geometryFamily()`. Gravid sections share their `normalCase` key. A `compareGroup` alone does not share a cache key. Check ownership carefully before sharing or releasing data.
- Extend `tools/pathology-memory.js` with the new case if it adds heavy geometry. Exercise eviction after two unrelated families and compare pixels on return. Include shared cases, matched normals or syndromes where applicable. `tools/library-scale.js` probes inactive outline and stain lookups with synthetic cases.
- The page holds the full catalogue. `configureWorkers()` in `viewer.html` sends only case IDs, members, matched normal IDs and the stain IDs and `ihc` flags. Keep worker rendering independent of captions, search data and quiz entries. If changing that contract, test worker and main-thread rendering.

## Tile selection

- Cull region-specific work once per tile where feasible. `cull()` uses ordered lists for each 32 mm strip and its neighbour. Taller tiles use the entire selected index. Include both sexes in the index and filter by the active anatomy when selecting candidates.
- The hand and some lesions can change the outer contour (`P.sub`). Only tiles reaching those regions use `sampleS()` through `P.tsub`. Keep that path fast even when it is rarely used. Restore normal outlines on a direct case switch, as in `coronalOutlines()`.
- An organ can prepare tile data with `o.tcl(o, cx, cy, R, px)`. See `limbShaft` in `src/05s_tissues_hand.js`. It avoids asking every point in a shaft how near it is to the end. Both paths must give the same pixels.
- At low power a tile can exceed an organ’s distance band. `near()` subdivides it so that the centre alone does not decide whether the tile reaches the organ. For a large bounding box or a long reach, use `tools/cands.js` to count candidates that never draw. Each one costs a grid lookup per sample.

## Tone across magnifications

High power sets the reference. When views disagree, correct the far view. Fade detail as pixel size grows with `det` and `detL` in `src/01_core.js`. Above 250 µm per pixel, `renderTile()` takes four samples per pixel at half the pixel size. `identify()` takes one.

- Match mean transmitted **light** over the full area. Averaging stain quantities darkens the result. Sampling the centre of each acinus misses darker nuclei at the edges. Use [farfine.js](../tools/README.md#calibrating-a-far-tone-an-example) to fit H and E. If the residual in blue for dense nuclei exceeds about two units, try the HEY fit with a small amount of `oY`.
- When sparse dark objects such as neurons or pigment fade into a flat tint, weight the incoming tone by the square of the fade to avoid a dark dip halfway through.
- Aim for a step of one or two units per colour channel between neighbouring levels. Inspect steps above about four with `tools/levels.js` on a chosen field. `tools/lod.js` ranks patches by combined RGB distance. Large follicles, vessels, thin bone and fascia can shift the mean in a small patch. Confirm the finding in a render before correcting it. Use `PATHOLOGY` and `STAIN` for the affected view when measuring a case directly.

## Performance priorities

The owner prioritises drawing speed, then memory, then setup time and file size. Use the [measurement commands](../tools/README.md#measuring-tone-and-speed). Run timings away from a busy test suite. Historical values are comparisons from earlier development machines. Measure both builds on the same machine.

1. **Unrelated fields should stay as fast.** Run `node tools/time.js tour 0 0` with the appropriate plane and anatomy and no case selected. The tool warms up on up to sixty stops, times the builds in separate processes and alternates their order across three rounds. Investigate a change that keeps its sign beyond the spread. JavaScript inlining can change after visiting many tissues. If uncertain, compare identical builds to estimate noise.
2. **Measure the heaviest changed fields.** Compare 64 × 64 test tiles with the thyroid at `"thyroid 20 270"` on the coronal slide. Explain higher costs. For new cases, use `REF_PATHOLOGY='' PATHOLOGY=skinscc` with the appropriate ID to compare with normal anatomy in the reference. For existing cases compare the same case on both builds. Report which comparison you used.
3. **Measure memory.** Each worker keeps its own anatomy. The default cap is three workers and desktop High performance can use six, subject to hardware hints. `node tools/time.js setup` reports setup time and retained array buffers per plane. Use `node tools/memory.js` on Linux for whole-browser memory on the default coronal view, including worker and tile costs. Measure case-specific allocations separately when relevant.
4. **Report setup and page size.** The hand and wrist added about 22 KB, 0.2 seconds of setup and 6.6 MB for the pair when introduced. Discuss a major new anatomy component with the owner before polishing it if it costs substantially more, slows unrelated fields or exceeds the thyroid benchmark.
