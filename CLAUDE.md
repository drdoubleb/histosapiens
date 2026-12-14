# Working on Histo sapiens

Histo sapiens is a procedural H&E virtual slide of a whole human: one self-contained page (`index.html`, about 522 KB), no images, every pixel computed from position and magnification. The README says what is in it, how it works and how the repository is laid out. This file says how to work on it: the rules, the checks, and the lessons that are not obvious from the code. `tools/README.md` lists every tool.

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

- **Look at every join you made.** Wherever two structures meet (a tube opening into a tube, a gland against a wall, a new organ against an old one, a lining changing kind), render the join at 1, 4 and 16 µm per pixel and look for sliced cells, kinks, steps, gaps and hairline cracks. Look inside lumens too. Where named muscles, tendons or ligaments are laid into the body wall, paint the wall's own tissue with `tools/flag.js` and look for strips of it left between them: the elbow went in with plain muscle between a collateral ligament and the capsule it lies on, and neither the checks nor two reviews by eye saw all of it. Say in the pull request which joins you looked at and what you saw.
- **Time what you changed, and the rest of the slide.** Run `tools/time.js` at each place you changed, and `tools/time.js tour` in each plane you touched for everywhere else, and give the numbers. The tool makes three rounds by itself, each build in a process of its own after a tour of the plane. "No difference" is a measurement, not an impression. Reviews found slow-downs of 10 to 40% that the descriptions had not mentioned.
- **Say what it cost, at the top**, in the order the owner cares about it:
  1. **Drawing, everywhere else: nothing.** A new piece must cost no time outside its own box. `time.js tour` has to come out level; a few per cent that keeps its sign over the rounds is a cost, and it compounds over every piece to come. The hand, as first built, asked every sample on the slide whether it lay in the hand, and made the whole body 2% slower.
  2. **Drawing, in the piece itself: no heavier than the thyroid.** Time its heaviest tiles beside `"thyroid 20 270"`, the heaviest ordinary tile of the coronal slide (about 4 ms a 64-pixel tile here). A tile that takes longer wants a reason.
  3. **Memory: say it.** Every worker keeps its own copy of each plane it has drawn (three workers on a phone, up to twelve on a desktop), so a megabyte in `time.js setup` is three megabytes on a phone. This is what will limit the slide on a phone, not the size of the page.
  4. **Set-up time and page bytes: say them.** The owner would rather have the anatomy than a small page, and set-up counts once.
  The hand and wrist is the yardstick for a new piece of anatomy: 22 KB of page, about 0.2 s of set-up and 6.6 MB of memory for the pair. Ask before polishing a piece that will cost much more than that in any of the three, or that breaks 1 or 2.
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
- **A question that only one region asks is asked once for a tile, in `cull()`, not once for a sample.** A part of the body redrawn with an outline of its own (`P.sub`: the hand) is found there (`P.tsub`), and a tile that reaches one is drawn by `sampleS()`; every other tile by `sample()`, which does not know of it. Use the same pattern for the next such thing. They are two functions on purpose: the JavaScript engine compiles a call into the code round it only if the call is made often, so a test that is true in a few tiles, left in `sample()`, was no longer compiled in, and the hand drew 2 to 4% more slowly. When a path becomes rare, time the place that still takes it.
- **The same goes for an organ's own question.** An organ can be told about each tile before it is drawn (`o.tcl(o, cx, cy, R)`, called by `cull()` for the organs that may draw in it). The shafts of the long bones of the arm use it (`limbShaft` in `src/05s_tissues_hand.js`): a tile more than 12.5 mm from either end of a shaft draws the shaft as it always did, without asking for each point how near an end it is. Asking for each point cost the upper arm and forearm 1 to 5%. Whatever an organ decides for a tile must not change a pixel: both ways must draw the same.
- **Never give a local or a parameter the name of a module-level number** (`oH`, `hV`, `gDb` and the like). The build moves those numbers into a typed array only where the name is used for nothing else; one parameter named `oH` left the haematoxylin total out of it, and every tile of the slide drew 2 to 5% more slowly. `node build.js` prints how many numbers are in typed slots (314 now): if a change lowers that count, find out why.
- **The left one of a pair is the right one read from the other side.** `mirS(sh)` in `src/02_shapes.js` gives the mirror image of a shape in the midline without a second grid, and `sdf()` does the same work for it. Build one side, mirror the other (`mirH` in `src/06b_hand.js` is the pattern): it halves a pair's memory and set-up. Every shape must be made by `mkShape` or `mirS`, with the same keys in the same order; an object of another kind passed to `sdf()` slows it down everywhere.
- **Set-up is mostly `mkShape`**, about two thirds of it: turning each outline into its grid of distances. Each segment of an outline is measured against every grid point within the band of it, so a shape costs the number of points on its outline times the square of its band over its step `h`: keep the band no wider than the shape is asked about, `h` no finer than its curves need, and an outline no more finely divided than its grid can show. Tracing an outline from a field (`traceF`) costs less than the grid it is then made into.
- **Things pass behind one another by their order in the plane's list, and by nothing else.** A vessel or a duct is not closed against what lies in front of it: its wall and its lumen run straight under the edge of the organ or vessel that covers it and come out on the far side. This holds in every plane. This is the owner's choice. Walls that close against whatever lies in front were tried three ways (flat, with rounded corners, and worked out as "the lumen that shows"), and he found each harder to read than plain overlap. Do not bring them back without asking him. What stays: the iliac and femoral vein keeps a wall along the artery it lies beside (`o.over`); the renal vessels open into the aorta and the vena cava through rounded mouths (`o.vj`, `jn`); the hepatic artery and the portal vein are each one outline with their branches (`tree` and `unite` in `src/06_world.js`, `o.tr` in the vessel). The common bile duct's rounded end against the duodenum (`cap`) went the same way: once the vessels passed behind, he found it a mismatch.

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
- **Speed in use comes first; then memory; then set-up and size.** The page is one file that works offline on a phone. What the reader feels is how fast tiles appear, so that is what a change may not spend (see "Say what it cost"). `tools/time.js` gives tile time, set-up time and memory. Identical builds differ by a few per cent on a shared machine: trust only a difference that keeps its sign over the rounds, and when in doubt time a build against a copy of itself to see what the machine is doing.

## Open items

Remove an item in the pull request that does it.

- **Pathology that can be switched on and off** is the owner's next big step. The one lesion so far, a papillary microcarcinoma in the thyroid (`ptc()` in `src/04_tissues_organs.js`), is always on. Suggested pilot: a switch in the panel, off by default, and one lesion of each kind before building many: a mass that replaces tissue (the existing one), a diffuse change, a surface lesion along a tube, something that invades across layers.
- **Left after the fix-up of pull requests #71 and #72**, each with a place (mm) and a width to view it at. Coronal unless marked.
  - Major duodenal papilla: the ampulla's wall meets the duodenal submucosa along a ruler-straight line, and the bands of connective tissue in its sphincter have straight edges at 1 µm per pixel (-43.2, 708.3; 1.4 mm). A pale gap of 60 to 120 µm lies between the outline of the common bile duct and its epithelium.
  - Renal vessels in front of the spine (coronal): one longitudinal bundle of the vena cava still ends square at the right renal vein's mouth (-24.9, 753.2; 1.2 mm).
  - Sagittal: in the nasal vestibule the squamous lining gives way to the respiratory along a straight line through the cells at 1 µm per pixel (-86.5, 132; 0.4 mm), as at the nasopharynx.
  - Still slower at 1 to 4 µm per pixel than before #71 and #72, mostly from tissue they added: hairline (76.3, 98) 15 to 20% at 1 µm (plain dermis where a follicle was), axilla (172.2, 398.3) 20 to 35% (the apocrine glands), breast (sagittal female -105, 428) and duodenum (-48, 693) 3 to 9% with the same work per sample. The wall joins of the fix-up cost about 25% at 1 µm at the papilla and 20% at the bladder fold by the neck (sagittal -51.4, 887.9).
- **Left after the abdominal vessels went back to passing behind one another:**
  - Where the left renal vein's mouth on the vena cava lies in front of the right renal artery's mouth on the aorta, a tab of aortic wall shows below the vein (-1.5, 749.5; 5 mm). It is what the overlap gives.
  - Four of the five lactiferous ducts end blind in the stroma behind the nipple (sagittal, female: -109.3, 439.3; 0.7 mm) because no duct of the breast lies near enough to end in. The lining turns the closed end, but a duct that ran on into a lobule would be truer.
  - The diaphragm ends square between the vena cava and the aorta (-4, 546; 4 mm).
- The "Still not right" lists of pull requests #71 and #72 (nipple duct openings, hair shafts that end at the surface, slit lines at low power, and others).
- **Left after the hand and wrist** (coronal; the left hand mirrors the right, so each place has its twin at -x):
  - The lunate, trapezoid and capitate meet another bone within 3 mm all the way round, so the seam of the coordinate along their surface (`hEnds` in `src/06b_hand.js`) falls in cartilage: at (250.9, 802.3), (262.9, 833.4) and (253.4, 832.1). Not seen at 1 µm per pixel at the lunate; the trapezoid may show cells changing direction along a line there.
  - The digits have no flexor or extensor tendons, digital nerves or vessels, and no nail; of the tendons at the wrist only extensor carpi ulnaris is drawn.
  - Slower than the plain muscle the hand replaced: the wrist by 60 to 90% at 1 to 20 µm per pixel (about 3.7 ms a tile, which is what the thyroid takes), the palm by about 65% at 1 µm. Setting up the hands takes about 0.2 s and 6.6 MB.
  - The hand's joint capsules take the pattern of their fibres from the pair of bones nearest, with an offset for each pair, so where that pair changes the pattern may step along a straight line. At the elbow, where the capsule runs every way round the joint, this showed as a seam, and the elbow's capsule is now drawn as one layer of dense collagen (`o.uni` in `hJoint`); the hand's has not been looked at for it.
  - Every skeletal muscle steps by about 4 between 8 and 4 µm per pixel (`lod.js`); the hand's muscles show it as the forearm's did.
  - The interossei and the muscles of the thumb and little finger end bluntly in fat above the knuckles (262, 880; 80 mm), where they should taper into tendons; the hand has no tendons yet.
  - Within the carpus the capsule under a bone's outer face is named interosseous ligament and given an enthesis wherever the wrist's `fill` says so, which is by level in the hand's frame and not by anatomy. Its fibrocartilage used to begin along that level as a ruler-straight edge beside the head of the ulna (237.68, 798.24; 0.8 mm); it now comes in by degrees, but the naming is still by level.
- **Left after the elbow** (coronal; the left elbow mirrors the right):
  - The arms were made wider for the elbow (`widenArms` in `src/06c_elbow.js`): about 70 mm across the upper arm, 66 just above the elbow, 71 at the epicondyles and 73 over the forearm's muscle bellies, where they were about 57, easing back to the old outline at the shoulder (y 440) and the wrist (740). The skin's pattern elsewhere is exactly as it was, but the arm's own skin, fat and muscle are wider, and nothing else in the arm (no brachial vessels or nerves, no named muscles above the elbow but brachioradialis) has been fitted to the new width.
  - No carrying angle: the forearm lies in line with the humerus, both turned 9° in the elbow's frame, where in the anatomical position it angles 10 to 15° away from the body. It follows from the arm's outline, which is straight from shoulder to wrist. It is a change of the figure's pose, so ask the owner which he wants before making it: the elbow moved about 15 mm towards the trunk with the hand where it is (the wrist then bends about 5° more towards the little finger), or the forearm and hand swung about 26 mm outwards (the coronal slide then has to be made wider than its 600 mm). Either way the elbow's frame has to bend at the joint (`eW`), the shafts of radius and ulna have to be re-laid, and `widenArms` has to shift the arm as well as widen it.
  - Of the fossae only the coronoid is drawn (`EFO`, `eFossa` in `src/06c_elbow.js`), as a hollow closed all round with the anterior fat pad in it, on the reading that a plane through the middle of the trochlea passes in front of the thin plate between it and the olecranon fossa. The radial fossa is left out as too shallow for this plane, and the olecranon fossa and process lie behind it. If the owner reads the plane otherwise, the hollow is one entry in `EFO`.
  - Under each collateral ligament the capsule fills what is left of the hollow that the ligament bridges (`ECP` in `src/06c_elbow.js`); capsule and ligament together are 2.7 to 3.7 mm laterally and 2.2 to 3.8 mm medially.
  - The capsule is drawn where the two nearest bones part (`hJoint`), not from its attachments: on the humerus it runs a little above the joint line at each side rather than up to the fossae.
  - The joint code (`hJoint`) works from the two nearest bones. Where three are about as near (the lateral recess, between capitulum, radial head and annular ligament) it needed help: a thin member (`thin`: the annular ligament) counts only for points on its near side, the capsule recedes near a third bone only within 2 mm of it there (`rc1`, `rc0`), and the elbow's capsule has one thickness and a rounded outer edge (`uni`). The hand's joints still use the older rules: their capsules' thickness, and the edge where the nearest pair of bones changes, have not been looked at in the same way.
- **Where the cost of the slide could still come down** (estimates, none tried; memory first, since it is what a phone runs out of):
  - Every paired organ of the coronal plan (`both(...)` in `src/06_world.js`) builds a grid for each side. Reading the left through the right (`mirS`) would save roughly 100 ms of set-up and 8 MB or more a worker. It is not free of risk as it was for the hand: the two sides' grids are not exact mirror images of each other today, so the left side's outlines would move by a fraction of a grid step. It needs the owner's eye on a before-and-after sheet.
  - The outlines the hand traces at set-up (`traceF`: about 70 ms) could be worked out by `build.js` and stored in the page, for about 26 KB. Half of what `traceF` costs for the hand's outline and the wrist is the search for a place to start, which a starting point given by the caller would save without storing anything.
  - Nobody has yet tried the page on a phone since the hand went in. A ceiling for memory should come from that.
- The epidermis from far off is 10 to 24 units darker, in red and green, than the mean of its fine view (`farfine.js`, far label "Epidermis"), on all skin. It is a thin band, so part of that is the edge of the label; not yet looked into.
- Known audit noise, not defects: deep fascia (a one-pixel edge), thin bone patches at 128 to 64 µm per pixel, pituitary pars intermedia.
