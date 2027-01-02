# Tools

Run commands from the repository root. Node 22 is sufficient to build the slide and run the engine tests. `node build.js` writes the offline page `index.html`, the page `how-it-works.html` that shows how the tissue is drawn, and the Node engine `build/engine.js`. Build before using a standalone renderer or browser test. The check runners build automatically.

## Browser and image tools

Browser checks use the `playwright` package and Chrome or Chromium. These commands install Playwright locally and download Chromium.

```sh
npm install --no-save --package-lock=false playwright
npx playwright install chromium
```

If Playwright is already installed elsewhere, set `NODE_PATH` to the containing `node_modules` directory. To use an installed browser, set `CHROME` to its executable path, for example `CHROME=/usr/bin/chromium`. Without that setting the tools try `/usr/bin/google-chrome` and then Playwright’s Chromium. The contact sheets in `sheet.js` and `ba.js` need Python 3 with Pillow.

## While editing

```sh
node tools/check.js --cases skinscc ka
node tools/check.js --cases larynxscc --related
node tools/check.js --quick
```

- **Pathology edits.** Give `--cases` one or more IDs separated by spaces or commas. `--related` also includes direct comparison partners, members of the same comparison group, components of selected syndromes and syndromes that include a selected case. It expands the list once. Name other cases explicitly when they share drawing code or reuse findings through `from`. The runner prints the IDs and rejects unknown ones.
- **General edits.** `--quick` checks the README figures, random samples and tour stops. It also compares plain and built engine output across the tour and the entire pathology catalogue, including stains. For a single case, `--cases` is usually faster.

The focused check validates IDs and stain assignments across the catalogue. For the selected cases it checks every guided finding at 11 H&E scales in each applicable anatomy, labels, normal comparisons, repeat visits and shifted crops for each listed stain. It always runs fresh. To repeat it on an existing build, run `node tools/pathology.js --cases skinscc ka`.

Check the tissue itself at several powers. For example, after the skin cases pass, `node tools/scc.js` checks their architecture. For a visual comparison, `node tools/ba.js out/skin.webp --case skinscc 2 4 6` pairs actinic keratosis, SCC in situ and dermal invasion with normal skin at the same coordinates.

## Before a pull request

Prepare a reference build from the latest main branch. This uses Git and `tar`. Rebuild the working page after your final edits so the committed `index.html` matches the source.

```sh
git fetch origin main && node tools/ref.js FETCH_HEAD
node build.js
```

Choose one run for the batch. Use a snapshot by default so case work can continue. The direct command runs in the working directory, so keep its inputs and `build/` stable until it finishes.

| Change | Isolated run | Direct run |
| --- | --- | --- |
| Anatomy or pathology | `node tools/snapshot.js` | `node tools/check.js` |
| Viewer, navigation, comparisons or link behaviour | `node tools/snapshot.js --viewer` | `node tools/check.js --viewer` |
| Tone or level of detail | `node tools/snapshot.js --full` | `node tools/check.js --full` |

The default suite includes the quick checks, all guided fields, organ and disease tests, search destinations, tile consistency, regional scans, reference comparison and browser fallback when worker creation fails. `--viewer` adds browser tests for navigation, labels, search, the case library, comparisons, stains, links, the quiz, biopsies, the page on how the tissue is drawn, and light and dark mode. `--full` includes the viewer tests, adds zoom audits and times plane setup after the other checks finish. [Performance and memory checks](#measuring-tone-and-speed) have separate commands.

**Read the summary even when it ends with `check: passed`.** A missing Playwright package causes browser tests to be marked as skipped. A missing reference skips the comparison. Identical engines normally skip duplicate reference work. Read the `diff` list for unexpected changes in organs, labels or colour. These differences need human review.

For the README, use the runner’s page figures in decimal KB and its tour length. The build’s size estimate uses different units. The compressed figure uses `gzip -9` when available. Node’s fallback compression can give a different result.

## Testing while editing

Start the [appropriate run](#before-a-pull-request), for example `node tools/snapshot.js --viewer`. Wait for **Snapshot … ready** before changing files in another terminal. You can then edit the slide, rebuild previews and run focused checks.

The snapshot includes uncommitted changes in `src/`, `tools/`, `build.js`, `viewer.html`, the root README and the reference engine and ID if present. It builds in a temporary directory under `out/` and leaves the working page and build cache untouched. Leave `BUILD` and `REF` unset.

| Snapshot exit | Meaning |
| --- | --- |
| 0 | The checks passed and the captured inputs still match. |
| 1 | The run failed or stopped. Read the failure output. |
| 2 | The captured version passed and inputs changed during testing. Check the final version again. |

The snapshot compares source inputs. It does not verify the working `index.html`. Save the summary from the run that reports **Working inputs still match**.

### Reusing results

- Direct checks save successful, deterministic engine checks in `build/checks.json`, including successes from a partially failed run. Snapshots start from the newer of this cache and `out/snapshot-checks.json`, then save to the latter. Focused runs leave both caches untouched.
- Reuse depends on the built engine, the test and its dependencies, tour stops, Node runtime and options, and the reference engine where applicable. Changing the built engine invalidates all engine results. Changing a test or shared helper invalidates affected checks. The build, page figures, tour stop probes, selected browser checks and setup timing run afresh whenever requested.
- `--fresh` clears the direct runner’s saved results or starts a snapshot without a cache. It works with the default, quick, viewer and full runs. Keep `--cases` separate from those options and `--fresh`. Build, reference, plane, anatomy, case and stain environment overrides disable reuse.
- The runner chooses up to eight concurrent jobs, limited by available processor parallelism and one job per 2 GiB of system RAM. Use `CHECK_JOBS=2` on a busy machine. A cold browser run can take half an hour on four shared cores.

## Coordinates and settings

Positions are in millimetres. In the coronal section, x is zero at the midline and negative on the viewer’s left. In the sagittal section, anterior is negative. In both, y starts at the vertex. Widths and pixel sizes are in micrometres.

Use environment overrides on individual probes, renders or timings. Leave them unset for regression runs. To see the case IDs and the stains each one supports, run this after building.

```sh
node -e "for (const c of require('./build/engine.js')().pathologies) console.log(c.id, (c.stains || []).join(' '))"
```

| Variable | Meaning |
| --- | --- |
| `PLANE` | 0 coronal (default), 1 sagittal or 2 transverse. For tools that take the plane from the environment. |
| `SEX` | 0 female (default) or 1 male. Use `SEX=1` for prostate fields. |
| `PATHOLOGY` | Case ID from [the catalogue](../src/pathology/). For example, `PLANE=1 PATHOLOGY=tonguescc node tools/render.js out/pearl.png -60.9521 161.7317 328`. Use `PLANE=1 PATHOLOGY=placenta` for the normal gravid section. |
| `STAIN` | H&E by default. For example, `PATHOLOGY=amyloid STAIN=polarized node tools/render.js out/heart.png 73.2015 485.9685 290`. |
| `REF_PATHOLOGY`, `REF_STAIN` | The reference inherits the case and stain unless overridden. Use `REF_PATHOLOGY=''` for normal tissue or `REF_STAIN=''` for H&E when comparing with an older engine. |
| `BUILD`, `REF` | Engine directories used by tools that read compiled builds. Defaults are `build/` and `build/ref/build/`. Browser tests open the generated page. |

## Check reference

Run individual scripts from the root with `node tools/<script>`. In [check.js](check.js), register deterministic engine tests in `TESTS` for the default suite and browser tests in `BROWSER` for `--viewer` and `--full`. Both lists can include scripts under `tools/tests/`. Document each test’s scope below. Run unlisted tests separately when changing the corresponding tools or controls. Keep measurements that need an idle machine separate.

| Tool | What it does |
| --- | --- |
| `check.js` | Runs the requested checks and prints a summary. Ends `check: passed` or `check: FAILED`. |
| `tests/performance.js` | Run separately with `CHROME=/usr/bin/chromium node tools/tests/performance.js` after building the page. Uses controlled worker replies to check the High performance switch during a stain change, tile retries and eviction, field preservation, processor and memory limits, reload and narrow screens. |
| `snapshot.js [check flags]` | Runs the same checks in an isolated copy while you continue editing the slide. See [Testing while editing](#testing-while-editing). |
| `tests/snapshot.js` | Checks isolation, stale inputs, failure reporting, cache handling and cleanup. |
| `tests/catalogue.js` | Builds a small catalogue with local helpers, a forward reference and a shared finding. Checks that invalid registrations fail before any output is replaced. |
| `images.js [--json]` | Reports image sizes, unlinked files and broken local links without changing any files. |
| `tests/images.js` | Tests the image audit in a temporary Git checkout. |
| `tests/check-cache.js` | Tests the check runner on a temporary miniature build. Checks focused case selection, related cases, failure handling, early stops, damaged results and reuse after edits to the page, slide, catalogue modules or test dependencies. Run it after changing `check.js` or `check-cache.js`. |
| `tests/how.js` | Tests the equations of `how-it-works.html`: arithmetic, error messages, the limits on their length and work, and thousands of random edits that must draw or be refused with a message. Draws every step, condition, slider and ready-made edit in its six recipes and checks their links to the slide. Compares normal thyroid and spongy bone with the same fields on the slide and measures marrow cellularity. |
| `tests/how-page.js` | Opens `how-it-works.html` from the question mark on the slide, on a desktop and a phone, and returns to the same view. Tests the steps, sliders, conditions, equation editor, shared links, divider, touch gestures, playback and drawing without workers. Runs with `--viewer`. |
| `tests/theme.js` | Checks that both pages open in light mode, that the moon and `D` switch to dark, and that the choice is remembered and shared. Finds the switch clear of the other controls on five screens. Measures the contrast of the text in both modes, on the slide with a case, the library, a search, a menu, the steps of the quiz and a list of the reader’s own open, and in the equation editor. Runs with `--viewer`. |
| `tests/codes.js` | Checks the short codes in shared links and a QR code of each of the 40 sizes. Two unrelated readers had read those codes when their marks were recorded. |
| `tests/quiz.js` | Checks every quiz question against the engine. Each case has an entry or `quiz:false`, and its findings exist. Each history fits the sex of the case. No history, stated site, stain on offer or hint names the answer, and no history or hint names a choice. Each question to answer by name has four distinct choices, and every name can be found by typing it. On a biopsy, one of the choices is that it holds no lesion. Every ring lies on the structure in question. Whatever the reader has to click on lies on an accepted label, has a clue and fills less than half of the field, and no other label in the field has its name. Draws 20 rounds to check their mix, that no question gives away another and that none returns too soon. No two questions share a code in links. |
| `tests/quiz-page.js` | Plays 60 questions in Chromium and searches the page, its tooltips and its address for the answer before each reply. Tests the settings and their link, typed and chosen answers, hints, the ring, limits on zooming out, comparison after an answer, the score, retrying, keys, links followed during a question, and a phone. Clicks on a structure, beside it, on bare glass and twice in a row, looks at stains before answering and moves between the lesions of a syndrome. Shares a round of 20, compares the picture with its link, and opens the link on a phone to find the same questions, fields and choices. Uses controlled workers and runs with `--viewer`. |
| `tests/lists.js` | Checks what a reader can put in a list of their own: every finding, tour stop, biopsy of the tour and syndrome as a stop, every question about it, all 944 names as an answer to a chosen field, 4,000 random views and random biopsies. Every code brings back the same place, question and answer, and no two share one. No history, site or hint names the answer. |
| `tests/own-page.js` | Collects stops, findings, a syndrome and views in Chromium, arranges the list by pointer, touch and keyboard, chooses questions and answers, and finds the list again after a reload. Opens the links of its tour and quiz on a phone to compare the stops, stains, questions and choices. A link cannot add anything to the page but text. Name one or more parts to run them alone, such as `quiet collect edit tour intro quiz phone`. Runs with `--viewer`. |
| `tests/biopsy.js` | Checks biopsies on the engine: samples of every instrument fit the glass without overlap, show the tissue of the section whichever tile it lies in, and go from glass to section and back. Instruments find the skin or a lining and refuse solid tissue. Counts what the captions of the Biopsies tour claim, such as portal tracts, glomeruli and tumor at a cut edge. Each sample in the quiz holds some of its disease, and one that missed it is normal throughout. |
| `tests/biopsy-page.js` | Takes biopsies in Chromium with each instrument and looks at the strip of controls, the slide, the way to the site and back, comparisons and stains. Opens shared links, including damaged ones, and the address in the code on the label. Plays the tour, collects biopsies in a list and asks about them. On a phone, draws with one finger and zooms with two. Runs with `--viewer`. |
| `tests/electron-page.js` | Opens the filtration barrier in Chromium and checks what the electron microscope changes on the page: the scale bar, the magnification buttons, the closest view and the way back to light. Switches among seven diagnoses at one wall, carries a view to a phone by link, answers a question that only EM shows, and keeps such a view in a list. Runs with `--viewer`. |
| `ref.js [git-ref]` | Builds a reference engine from a commit (default `main`) into `build/ref/`. |
| `node build.js --check` | Rebuilds from the repository root and compares tile pixels and labels with the plain source at tour stops and case findings. `check.js` uses `node build.js --compare` after the build to compare without replacing either output file. |
| `fuzz.js [n]` | Samples random magnifications near tour stops and additional fields. Checks for exceptions and invalid colours. The default is 6,000 samples per location. Also draws the overview of two cases as the first task of a new engine, as a worker may when a link opens. |
| `tiles.js` | Renders random tiles and compares their pixels with single samples at the same points; then samples points twice with another in between. A pixel must not depend on the tile it is drawn in, or on what was sampled before it. |
| `lookup.js [--time]` | Compares the built organ index against a full search of the source organ list in both anatomies, including strip boundaries. With `--time` it also compares point lookup with the reference in four alternating rounds. |
| `scan.js [pattern] [--part 1/8]` | Small tiles over the places in `regions.js` at many pixel sizes, chosen on both sides of the sizes where tissues change detail. Every tile must be whole; every sample must have a colour, an organ and a part name. `--list` shows the groups. |
| `regions.js` | The places `scan.js` visits. Add a group when you add a tissue: a point on each part and each border. |
| `profiles.js` | Measures how far lumens and nuclear rows drift from the centres of four crowded kidney profiles. Redraws eight fields across planes and zoom levels, including both sides of the 16 µm per pixel threshold, to check the profile cache. |
| `sinusoids.js` | Checks that hepatocyte nuclei stay inside the plates, channels remain open across amyloid stains, elongated nuclei follow the sinusoid wall and red cells stay in the lumen in four liver fields, including two beside duct tips. Checks red cell shape variation, repeatability across zooms, planes and tile boundaries, and blood colour at low power. |
| `myology.js` | Checks both poles and the equator of the muscle spindle, endomysial detail, synovial folds, cartilage, meniscal tie fibres and the caval opening. |
| `bone.js` | Measures the course and aspect ratio of canals in both limbs and a rib. Checks vascular containment, surface layers and tone through zoom changes. |
| `spine.js` | Traces each of the 23 mobile discs into both endplates. Follows the clivus, dura and ligaments across the craniocervical junction. Checks spinal ligaments, attachments, the fused sacrum and the sacrococcygeal and interpubic discs. |
| `hand.js` | Follows seven intrinsic tendons through their entheses. Checks both digital bundles, the three finger clefts and the capsule beside the ulna. |
| `knee.js` | Checks the thigh, ligament insertions, both meniscal tips and attachments, and fat in the synovial folds across magnifications. Traces fluid around the villi and both tibiofemoral compartments, measures the intima at the rounded ends of the fat pad and checks the proximal tibiofibular joint. |
| `ball.js` | Checks the shoulder and hip landmarks on both sides and in both sexes. Checks the muscle layers between the scapula and the first two ribs, and the clearance from the first three ribs to the lung, including the cortex, periosteum and visceral pleura. Measures femoral offset and neck–shaft angle. Traces the layers from head to socket and measures the fluid cleft every two degrees along the bearing surfaces. |
| `forearm.js` | Checks both arms in both sexes, including the radial nerve, septum and central band of the interosseous membrane. Measures the elbow carrying angle, the forearm axis above and below midshaft, the direction of the third metacarpal and the taper of the outline. Checks the hand tour targets, the thumb and the gaps between fingers. |
| `renal.js` | Checks the tilt and relative heights of the kidneys, both capsules and the fat between them at each upper pole, the renal hila and the kidney and adrenal tour views in both sexes. Also checks both lips of each ureteropelvic junction and the taper of the caval muscle at the right renal vein. Crosses the border between kidney and sinus fat in random directions to find open tubules and fat cells, and compares its tone from 4 to 64 µm per pixel. |
| `alveoli.js` | Checks pneumocyte and capillary profiles, air fraction, colour and both nasal vestibule transitions. |
| `bowel.js` | Checks villus capillaries, lacteals, ileal domes, appendiceal follicles, regional goblet density, submucosal ganglia, vessels passing between Brunner’s glands and an anal duct opening into a crypt. |
| `tests/gut-lining.js` | Checks that the throat stays the same once the esophagus has been drawn. Measures how much villi differ in length and width, how many times as long as the crypts they are in duodenum, jejunum and ileum, and how far the glands of Brunner stand from the muscle. Looks for villi cut across where the wall tilts, bends or ends, and for bare stroma where two linings meet. Checks that villi stand all the way round the duodenojejunal flexure and that those of the turning jejunum stay distinct at 18 µm per pixel. Checks that the lymphocytes of each dome lie within its lymphoid tissue, and that the stalk of the adenoma joins the submucosa. Draws twenty fields of the gut in two orders to check that no pixel depends on what was drawn before it. |
| `tests/bowel-catenin.js` | Counts nuclei with β-catenin in normal epithelium, adenomas and four growth patterns of the colon cancer in FAP, in both anatomies. Checks the cytoplasm, the stroma, and tone from near to far. |
| `glands.js` | Tests centroacinar and myoepithelial nuclei, eccrine duct rows and ceruminous glands. |
| `glomeruli.js` | Checks loop lumens, mesangium, vascular pole, macula densa, papillary drainage and medullary colour. |
| `tests/hypertension.js` | Compares six renal arteries with Normal, layer by layer. Counts small tubules and solid glomeruli in a scar and between scars, and checks that every solid glomerulus is whole. Looks for hyaline in the afferent arteriole alone. In malignant hypertension, counts the layers of the intima on silver and looks for fibrin, thrombi, scattered hemorrhages and the gap beneath the endothelium. Measures the wall of the left ventricle, its fibers and nuclei, the hemorrhage, the lacune and the lumens of the perforating arterioles. Checks that each case leaves the organs of the others alone. |
| `tests/glomerular.js` | Compares the same points of one glomerulus on H&E, the renal stains and under the electron microscope. Measures the basement membrane, slits and pores, then looks for effacement, deposits, spikes, humps, nodules, scars, double contours, crescents, breaks and fibrils where each disease has them. Checks that minimal change disease is normal on every light microscopic stain, that immunofluorescence glows in the right place, and that acute tubular injury and interstitial nephritis are patchy and spare the glomeruli. Compares tiles with single samples, a view drawn after finer ones with the same view drawn after coarser ones, and the tone across magnifications. |
| `mammary.js` | Traces the five ducts to separate lobules, tests three acinar branches on each and checks the two epithelial layers. |
| `pathology.js [--cases ID ...] [--related]` | Checks catalogue IDs, field labels, stain alignment, case switching, tile agreement and syndrome composition. The [focused mode](#while-editing) selects guided fields. The full run also tests structures beyond those fields, including stain controls, shared lesions, metastatic spread, and preservation of nearby normal anatomy. |
| `reactive.js` | Checks B and T cell distributions, germinal center polarity, immunoblasts and granulocytes in reactive and normal nodes. |
| `fl-stains.js` | Checks the follicular lymphoma panel in nodes and paratrabecular aggregates for both anatomies. |
| `tests/centrocytes.js` | Follows the outlines of the centrocytes in one follicle. Each is whole, and they differ in length, direction and the depth of their clefts. Checks that infiltrates of FL, CLL/SLL and LPL close the marrow sinusoids that they reach. |
| `small-b.js` | Checks the shared node and its surroundings, H&E contrast at three scales, overlapping stains, CLL in blood and marrow, and light chain restriction in both anatomies. |
| `chl-stains.js` | Checks Reed–Sternberg, mononuclear and lacunar cells against background controls and shifted tile crops. |
| `tests/endocarditis.js` | Checks matched H&E and Gram fields at the free edge, negative controls, acute inflammation, damage to the anterior mitral leaflet and spared valve tissue. |
| `tests/pfe.js` | Follows a stalk and a cross section of a papilla, then compares the same leaflet with infective endocarditis and Normal. |
| `tests/myxoma.js` | Checks the atrial attachment, vascular stalk, perivascular cuffs, hemorrhage and adjacent cardiac tissue. |
| `tests/nlphl.js` | Compares LP and Reed–Sternberg cells, T-cell rosettes, B-cell nodules and the pressure on adjacent tissue. |
| `tests/mastocytosis.js` | Checks marrow aggregates, skin involvement, tryptase and CD25 against nearby controls. |
| `tests/mastocytoma.js` | Checks the raised dermal plaque, mast cells, tryptase and adjacent skin. |
| `tests/plasmablastic.js` | Checks the displaced palatal lining, infiltration of fat, preserved bone and tumor and background staining. |
| `histio.js` | Checks which cells take up S100, CD1a, langerin and CD163 in Langerhans cell histiocytosis, Erdheim–Chester disease and Rosai–Dorfman disease, the nuclear share of the cells, matched fields, the bevel of the skull lesion, sclerosis at both knees with normal epiphyses, preserved kidney, aorta and dura, inward displacement of the cortex, normal epidermal controls and switching between the cases, in both sexes. |
| `syndromes.js` | Checks adrenal capsular invasion in Li-Fraumeni syndrome, internodular reticulin and jaw cyst layers in Gorlin syndrome, and all six epidermal attachments in both the BCC case and Gorlin syndrome. Checks that tumor replaces the basal row at each attachment, basal cells remain intact between attachments and clefts lie outside the palisade. Checks Sertoli tubules, Leydig cells, heterologous mucinous glands and preservation of the adjacent ovary in DICER1. Checks basal pigment, expanded fascicles and iris architecture in NF1. In NF2, follows CN VII, the arachnoid at the dural attachment, tapering thickness and vascular congestion in the dural tail, whorls, the displaced dorsal horn, gliosis and both types of rosette. |
| `tests/men.js` | Checks the shared MEN fields, involved and spared organs, open pancreatic duct, duodenal wall and stain controls including gastrin in G cells and prolactin in tumor and residual pituitary. |
| `tb.js` | Checks pulmonary granulomas, specific cell profiles, residual lung and localized AFB signal. |
| `placenta.js` | Checks the gravid cavity, cord vessels, villi and both circulations. Compares normal implantation, accreta, increta and percreta at matched fields. Checks the span of attachment, villi between residual muscle bundles, the width of the serosal break and vascularity on both sides. Tests repeatable tiles after switching and restoration of ordinary anatomy. |
| `gestational.js` | Checks the distribution of neutrophils in the membranes and cord, gland preservation, PSN confinement, muscle and vessel invasion, hemorrhage and necrosis in five matched uterine cases, localization of hPL, p63, Ki-67 and β-hCG, and restoration of normal tissue. |
| `moles.js` | Checks villous populations, the uterine cavity, myometrial invasion and outer wall preservation, p57 and restoration of normal tissue in all three mole comparisons. |
| `hgsc.js` | Checks ovarian and peritoneal disease, preservation of the hepatic capsule and liver, architecture and nuclear p53 at each site. |
| `stic.js` | Checks the right fimbrial lesion, intact stroma, mitotic figure and p53 contrast with adjacent epithelium. |
| `tests/cervix.js` | Compares epithelial maturation, stromal invasion, p16 and high-risk HPV RNA signals on one cervical lip. Checks both margins, the opposite lip and adjacent glands. |
| `mfs.js` | Checks superficial extension, cellularity, vessels, atypical cells and absence of MUC4 staining in myxofibrosarcoma. |
| `lgfms.js` | Checks the intramuscular tumor, whorls, capillary arcades, collagen rosettes and the distribution of MUC4. |
| `wdlps.js` | Checks the shared deep thigh site, compressed muscle, atypical stromal cells, nuclear MDM2 and CDK4, MUC4 and dual-color FISH signals in matched nuclei. |
| `tests/desmoid.js` | Checks the layers of the normal abdominal wall, trapped muscle fibers, displaced bowel, the depth of invasion in the muscle coat, the size, density and direction of the tumor nuclei, neighbors that cross where fascicles meet, nuclear β-catenin with its internal controls, tone across magnifications and the spared male section. |
| `mpn.js` | Checks shared positions in PV, ET, pre-PMF, overt PMF and CML, the distribution of precursors, bone and fat, megakaryocyte size and clustering, CD61, silver-positive fibers and return to earlier cases. |
| `mpn-blood.js` | Samples circulating red cells, platelets and leukocytes in the five MPN cases, tests CD61 and compares adjacent zoom levels. |
| `mpn-fibrosis.js` | Measures the angle between spindle nuclei and adjacent collagen in rendered overt PMF marrow and checks that shifted tiles agree. |
| `mpn-spleen.js` | Checks the enlarged splenic outline and adjacent organs, lineage mix in the red pulp and the size of CD61-positive cells in PMF and CML. |
| `scc.js` | Checks the common forearm field and the change in epidermal maturation, structures involved in early and advanced glottic SCC, cells surrounding keratin pearls and the difference between the two keratoacanthoma craters. |
| `derm.js` | Checks the number and staining of retained nuclei in both cornoid lamellae, scalp follicle changes, the thickness and order of layers at both sites of lichen sclerosus, spared tissue and restoration of normal skin. |
| `ibd.js` | Compares the depth and distribution of bowel injury, crypt activity, granulomas and spared fields in UC and Crohn’s disease. Checks continuity across the upper rectal fold and where the ascending colon meets the ileocecal valve. |
| `celiac.js` | Compares villi, crypts and intraepithelial lymphocytes with normal duodenum and checks CD3 localization. |
| `alzheimers.js` | Checks temporal horns, CA1 and CA3 survival, dentate preservation and complementary plaque and tangle staining. |
| `tests/lewy.js` | Checks the loss of pigmented neurons in the nigra and locus coeruleus, more in Parkinson’s disease than in dementia with Lewy bodies, cortical inclusions and CA2 neurites on α-synuclein, and a spared cortex in Parkinson’s disease. |
| `tests/caa.js` | Checks the layers of one artery with and without amyloid, Congo red, its birefringence around the ring and amyloid-β, the lobar hemorrhage and the spared deep nuclei. |
| `tests/stroke.js` | Counts dead neurons in CA1, CA2, the cortex, the arterial border zone and the Purkinje cells in global ischemia, and inside and outside an infarct. Checks the surviving molecular layer, the width of three sulci while the infarct is swollen and later, three stages of the embolus, the uneven walls of its new channels, CD163 and the ruptured carotid plaque. |
| `tests/glioma.js` | Compares the four diffuse gliomas in the fields they share: the number, size and shape of the nuclei, the share that stains for ATRX, p53, Ki-67 and mutant IDH1, and the signals for 1p and 19q. Checks the controls in normal cells, the narrow sulci, the raised corpus callosum, the edge of the xanthoastrocytoma, and the tone of every stain across magnifications. |
| `tests/meningitis.js` | Compares the exudate of bacterial meningitis and *Naegleria* point by point. Checks the size and Gram reaction of the diplococci, the pia as a barrier and spread along vessels. |
| `tests/mitosis.js` | Checks the mitotic figure that the tumors share: its phases, the projections along its edge, and that each figure is whole and stays inside its cell at borders, lumens and the infiltrating edge. Checks the phase in 14 findings against their captions and counts mitoses in ETT, PSTT and choriocarcinoma. |
| `tests/colon-nuclei.js` | Follows the outlines of nuclei in colorectal carcinoma at twelve sites, from the bowel to its nodal, liver and brain metastases. Checks that nuclei of glands, nests and adjacent lymphocytes are whole, that none is cut off at a border, and that nuclei of glands vary in shape and direction and overlap. |
| `tests/sections.js` | Opens every case in all three sections, each in an engine that has not built the other two, and samples the head and the rest of the body. A case must never look up the anatomy of a section it is not drawn in. |
| `tests/vessel-nuclei.js` | Finds every nucleus in the walls of seven small arteries and measures how far it leans from the circle, how uneven the gaps are and how many stand one behind another. Checks that vessels beside glands, lymphoid tissue and folds are whole and that the muscularis mucosae of the lower esophagus is continuous. |
| `tests/breast.js` | Walks back from the breast to the chest wall in search of anything cut off. In the four carcinomas, measures the share of brown nuclei in ER, PR and Ki-67, the four HER2 scores, E-cadherin in tumor, duct and in situ disease, and the ratio of red to green light in FISH. Checks that the files of lobular carcinoma follow the collagen in many directions and vary in density, what each tumor spares, displaces or replaces, that acini at an invasive front are whole or gone, that acini filled by LCIS are closed, the tone from nuclei to the whole mass, and that tiles agree with single samples. |
| `tests/whole-cells.js` | Looks along the borders between tissues, linings and their openings, in 138 fields of Normal and of 47 cases, for nuclei with a sharp, straight end. Looks for half faded nuclei in 14 fields where one tissue turns into another or an infiltrate thins out. Checks that megakaryocytes beside bone and tumor and lymphocytes at the front of a nodal deposit are whole, and that a tile looks the same whichever tile was drawn before it. |
| `tests/graves.js` | Measures both lobes of the goiter, the displaced neck, the thickened isthmus and the unchanged airway. Checks spindle orientations in the stroma, basal nuclei, pale colloid, B and T cells, swollen eye muscles with spared tendons, tone, and agreement between tiles and single samples. |
| `tests/muscle.js` | Reads the list of fibers that the cross-cut vastus lateralis is drawn from. Checks that every nucleus, capillary and infiltrating cell is whole, then the pattern of each of the six muscle disorders and its stains against Normal: invaded fibers, perifascicular atrophy, vacuoles, ragged red fibers, loss of dystrophin, and grouping with the loss of motor neurons and tracts in ALS. Also follows the septa of lengthwise muscle for steps, straight runs and cut fibers. |
| `tests/muscle-em.js` | Compares the cross-cut muscle on H&E with the electron microscope: nuclei, capillaries, lymphocytes and the red crescents of ragged fibers. Measures the sarcomere bands, the spacing and width of the thick filaments and the width of the tubulofilaments. Follows the outline of every mitochondrion and tubule in six fields and expects its membranes all the way round, checks that granules of glycogen are round, and compares the width of the mitochondria between myofibrils with a published section. Looks for crystals, filaments and tubuloreticular inclusions where a disorder has them and nowhere else, then compares tiles with single samples and the tone across magnifications. |
| `tests/fvptc.js` | Compares the encapsulated follicular variant with follicular carcinoma along 72 rays. Checks the shared capsule and invasion, the vein without tumor, pale crowded nuclei, dense colloid and switching between the two. |
| `tests/urothelial.js` | Checks which layers urothelial carcinoma reaches in the renal pelvis, ureter, bladder and male urethra, and what it spares. Looks for fronts cut off along a line and for strands of muscularis mucosae at the edge of the bladder tumor. Counts single tumor cells on the denuded surface. Checks that thin cords, papillae and flat carcinoma keep their nuclei. Compares nuclear size in benign, involved and invasive nests, four stains in tumor, normal lining and stroma, and tone from nuclei to the whole tumor. |
| `tests/aplastic.js` | Measures cellularity in the cervical spine, a rib, the ilium and the lumbar spine beside Normal and AML. Checks unchanged trabeculae and yellow marrow, T cells, absent megakaryocytes, reticulin, iron and pancytopenia. |
| `tests/bone-density.js` | Compares cortical width and trabecular area at matched sites in osteoporosis, osteopetrosis and Normal. Checks cartilage remnants, osteoclasts and spared joints. |
| `tests/hip-fracture.js` | Checks both cortical breaks, joint and marrow hemorrhage, preserved marrow fat, bone fragments and unaffected hip structures. |
| `tests/gout.js` | Checks marginal erosion, giant cells, displaced folds, intervening fluid and preserved knee structures. Matches H&E clefts with yellow and blue needles at right angles under compensated polarized light. |
| `tests/cppd.js` | Checks calcium pyrophosphate deposits within cartilage and meniscus, neutrophilic synovitis, preserved bone and weak positive birefringence in joint fluid. |
| `tests/ra.js` | Checks synovitis and unequal erosions in both knees, inflammatory cells, pannus and the preserved weight-bearing surfaces in the OA comparison. |
| `tests/ra-nodule.js` | Checks skin elevation, displaced fat, the necrotic center, palisading histiocytes and preserved epicondyle. |
| `tests/psoriasis.js` | Checks three plaques, their margins, rete ridges, dilated capillaries, parakeratosis, neutrophils and follicular openings. |
| `tests/eczema.js` | Checks spongiosis, lymphocyte exocytosis, a vesicle with a roof and floor, serum crust, perivascular inflammation and switching to psoriasis. |
| `tests/psa.js` | Checks synovitis, osteoclasts at a marginal erosion, new bone at the ligament attachment and preserved cartilage. |
| `oa.js` | Checks the medial knee, spared structures, surface damage, bone changes and shifted tiles. |
| `giardia.js` | Checks trophozoite profiles, paired nuclei, preserved villi and tile alignment across H&E and Giemsa. |
| `infections.js` | Checks *Helicobacter*, *Histoplasma*, *Naegleria* and herpes simplex: the tissue at each finding, what every stain picks out and leaves alone, the size of the yeasts and amebae, bacteria outside the epithelium, unequal temporal lobes, spared organs and shifted tiles. |
| `library-scale.js` | Adds 500 overlapping synthetic cases to a temporary coronal model. Counts outline checks on small and overview tiles and checks the ordering of combined lesions. Adds 500 synthetic stains and checks that drawing a tile skips inactive entries. |
| `library-ui.js` | Adds 1,000 synthetic cases in Chromium. Tests the categories, syndromes under each affected system, combined filters, loading more entries and keyboard navigation through paged search results. Uses a simulated clock to check how long the title card stays up at a finding and at an ordinary stop, by hand and in auto-play. Checks that moving the slide dismisses the card, that it stays clear of the other panels and its ampersand. |
| `pathology-memory.js` | Checks that matched cases and syndromes share geometry, that older shapes are released across case switches and that rebuilding them reproduces the same pixels. Use `memory.js` to measure actual browser memory. |
| `links.js` | Tests per-finding stain defaults, explicit stain and H&E links, the mobile diagnosis and stain menus, scope notes, the CD138 esophageal control and Back on desktop and mobile, links between lesions and their syndromes, Normal comparison with the same stain, stable case, finding and tour URLs, exact views, navigation, history, male and female anatomy in normal comparisons, clipboard fallback and reopening a desktop field on a phone. Checks the same field across UIP, NSIP and normal lung, including a finding unique to UIP. Requires Playwright. |
| `tests/gestational.js` | Checks the six-way uterine comparison on desktop and phones, the normal placenta, search, automatic and manual stains and shared links. Uses controlled workers and runs with `--viewer`. |
| `cases.js` | Tests guided stain changes during navigation, search and autoplay, manual overrides, all system tours, filtering, case navigation, VHL, FAP, Li-Fraumeni, Gorlin, DICER1, NF1 and NF2 searches and normal comparisons, switching anatomy in breast and prostate cancer, a high-power male rib metastasis, the **All cases** button on desktop and phone, real worker rendering, comparison in place and phone fallback. |
| `thyroid.js` | Checks septal bends and width, follicular and capillary linings, capsule, papillary margins, epithelial crowding, vascular cores, redraws and mean colour. |
| `endocrine.js` | Checks both adrenal glands, cortical zones, vein and pineal microanatomy including redraws at a shifted origin. |
| `lymphoid.js` | Follows a secondary follicle from the capsule to the medulla and measures light and dark zone separation across magnifications. |
| `stroma.js` | Tests a mesothelial row, fibroblasts, leukocyte labels and the relative abundance of precursors in rib and femoral marrow. |
| `peripheral.js` | Checks both sensory fibre paths, satellite cell coverage, lamellar sheaths, Schwann cell nuclei, axons and myelin. |
| `microvessels.js` | Compares red cells, wall geometry, separation and labelling of submucosal arterioles, venules and lymphatics. |
| `immune.js` | Tests hepatic, splenic and nodal profiles, shifted tiles and red cell enrichment of splenic sinuses. |
| `marrow.js` | Checks blood, platelets, marrow, bone surfaces and the nuclei of an osteoclast. |
| `optic.js` | Traces the disc through the lamina to the chiasm and checks the sheaths and colour over zoom. Follows the arachnoid with its cells along both sides, round the edge of the dura at the skull and to its end behind the globe. |
| `papilla.js` | Traces the ampullary lips and sphincter, measures the lining around each turn and checks submucosal vessel clearance and colour over zoom. |
| `maturation.js` | Measures erythroid nuclear area and stain and checks indented, band-shaped and segmented granulocytic nuclei. Tests the rendered precursor positions for regular rows. |
| `nephron.js` | Checks corpuscle variation, patency of the urinary pole, medullary hairpins and changes in lining. Measures red cell filling and alignment in paired vasa recta. |
| `sweat.js` | Traces the heel and trunk ducts to the surface, counts turns and checks clear, dark and myoepithelial cells. |
| `ileocecal.js` | Checks the passage into the caecum, the valve muscle cores and the transition around both lips. |
| `retinal.js` | Follows the central retinal vessels through the optic nerve and disc and compares vessel walls. |
| `ciliary.js` | Checks the iris roots, both epithelial layers of every fold and contact of zonular fibres with folds and lens. |
| `lashes.js` | Traces four shafts across the lid margins, including the follicular openings, and checks the mean colour of the lid across zoom levels. |
| `valves.js` | Checks layer order, endothelium and contrast in eight coronal leaflet profiles. |
| `venous.js` | Traces the openings of the pulmonary, caval, hepatic and adrenal veins through blood on the coronal slide. Follows blood through the open mitral and tricuspid valves, checks all eight leaflet attachments and verifies the caval wall at its tour stop. Checks the structures in front and the tour views in both sexes. |
| `detail.js` | Checks white cell, capillary and pituicyte labels, the integrity of bronchiolar nuclear profiles and changes in mean colour during zoom in longitudinal muscle and corpus luteum. |
| `coverings.js` | Checks that no organ covers the wall of a coronal bowel loop, the duodenojejunal flexure, the cecum, the sigmoid colon or the third part of the duodenum, and that no ovarian tumor covers a loop. Checks exposed mesothelium, opposed peritoneal surfaces, attachments and adventitia in the thorax, abdomen and pelvis at four magnifications. |
| `urethra.js` | Follows the male urethral lumen to the surface, including the linings in the prostate, bulb, shaft, fossa and meatus. Traces the female lumen and checks all three epithelial regions, the venous plexus and the external sphincter in both sexes. |
| `conduction.js` | Walks the sinus node and nodal artery, follows the AV node into the His bundle, and checks myocardial nuclei, discs, capillaries and stain across six resolutions. |
| `cardiac-valves.js` | Traces both sets of chordae into the papillary muscles. Checks the pulmonary hinge, sagittal mitral orifice, aortomitral curtain and the chamber names on the two faces of each outflow valve. |
| `thoracic-vessels.js` | Tests the three arch openings, brachiocephalic venous confluence, caval and pulmonary venous connections, coronary walls and sagittal aorta. |
| `thoracic-airway.js` | Checks tracheal basal and goblet cells and walks the folded bronchiolar wall from its cilia or club cells to the adventitia. |
| `pulmonary.js` | Checks paired airways and arteries, the arterial lining and coat, septal capillaries and smooth muscle at alveolar openings. |
| `chest-wall.js` | Crosses both pleural leaves, the lung fissures, intercostal layers and neurovascular bundle, sternal joints and diaphragm. |
| `mediastinum.js` | Crosses the pericardium on both sides in both sections. Checks esophageal glands and the nuclei of the adult thymus. |
| `endocardium.js` | Follows the lining from blood to muscle in all four chambers and both atrioventricular openings. Checks the bends at the venous openings, the atrial tour view and the ventricular Purkinje fibres in both sexes. |
| `urinary.js` | Traces both ureters from the renal pelves to the bladder and both bladder necks into the urethra. Checks the ureteric muscle layers, smooth trigone, lining around each opening, continuity of the wall above the prostate and tour stops. Counts the strands of muscularis mucosae across the dome in all three sections and confirms that the trigone and ureters have none. |
| `gastric.js` | Checks the gastroesophageal junction, open pylorus, pyloric sphincter and stomach muscle layers. Measures relative pit depth in each region. Checks nuclear clearance across the body glands, low-power tiles on a fresh worker, both curvatures, the sagittal cardia and continuity across a cardiac fold. |
| `abdominal-vessels.js` | Checks the superior mesenteric vessels, the junction behind the pancreas, all three anterior visceral origins on the aorta and their walls. |
| `colonic.js` | Checks haustral contours, the entire transverse colon lining, taeniae, muscle and plexus positions, the free serosa and mesocolic attachment, depth of invasion in both colon cancers and the mesenteric vessels beside the small bowel. |
| `adipose.js` | Follows a septum beside the right adrenal gland across seven pixel sizes and checks that the adjoining cells stay in their own lobule. |
| `pancreatobiliary.js` | Follows the lumens to the ampulla and checks the shared outer wall against the adjacent acini. Checks the neck of the gallbladder, the duodenal lining, both sections of the pancreatic duct, endocrine cells, capillaries and islet zoom transitions. |
| `gastric-vessels.js` | Traces the left gastric vessels to the coeliac trunk and portal vein, including the hidden confluence. Checks the open arterial lumen and wall at the gastric and splenic origins. |
| `sulci.js` | Checks the fluid layer over the cerebral convexity, fold markers against the tissue, both banks of the insular, cingulate and calcarine sulci, the visual stripe, the callosal margin and medial temporal continuity. |
| `diencephalon.js` | Checks the deep nuclei, fornix and septal attachment, continuity of the pineal stalk with the gland, ventricular height, lining and plexus attachments. Traces the third ventricle around the adhesion and through the aqueduct, and follows fluid from the velum interpositum past the pineal gland to the cleft behind the colliculi. Checks exposed surfaces and a 2 to 6.5 mm gap at the vermis. |
| `galen.js` | Follows the great cerebral vein into the straight sinus, checks both walls through their junction and verifies blood findings in the veins and basilar artery when switching cases. |
| `cerebellum.js` | Checks the rounded ends of fissures and the order of layers across folia in both planes, the Purkinje row, both dentate nuclei, the junction of pons and cerebellum, and the sagittal vermis and occipital lobe with pia and fluid on either side of the tentorium. Measures the slope and length of the straight sinus, vermis height and depth of the cisterna magna. |
| `medulloblastoma.js` | Checks the classic tumor against the normal vermis, traces the residual ventricular channel along the brainstem and out through the median aperture into the cisterna magna, finds surviving granule cells beside the margin and checks all seven stops after switching cases in both anatomies. |
| `brainstem.js` | Measures the tectum–splenium distance and spans of the colliculi, aqueduct and fourth ventricle. Checks the motor nuclei, bilateral tracts, roots of VII and VIII and olivary folds, and follows the aqueduct into the fourth ventricle. Checks the opening at Magendie and the continuity of the central canal at the obex. Checks that projected sagittal nuclei retain their identity at high power and that nearby tracts and transverse sections stay unmarked. |
| `cord.js` | Compares grey matter across four levels and follows the central canal, commissures, cervical roots, conus and cauda equina. Finds the spinal arachnoid with its cells between dura and fluid in all three planes, and the pia with its cells on the cord and in the ventral fissure. |
| `pia.js` | Follows the pia of the cerebrum, the cerebellum and the hippocampal sulcus in both planes and in six cases that redraw the cortex. Checks its thickness, its cells and its tone over zoom, and that its deep face cuts no nucleus. |
| `neck.js` | Follows the jugular walls and carotid branches in both anatomies. Checks the sheath, vagus, carotid body, its capsule and its colour through zoom. |
| `ear.js` | Crosses the eardrum, ossicular joints and oval window. In each of the five cochlear profiles on both sides, measures the bony lamina, the bridge and the basilar membrane, and checks the limbus and inner sulcus, both membranes and the sensory rows. |
| `eye.js` | Checks the rectus insertions, lid openings, iris muscles and corneal layers. |
| `head-glands.js` | Checks salivary acini and ducts, parathyroid repeatability and pituitary tone. |
| `larynx.js` | Checks the laryngeal folds, laryngeal cartilages, trachea and the change in esophageal muscle. |
| `oral.js` | Follows the palatal and gingival lining, floor of the mouth and both von Ebner ducts. |
| `sinonasal.js` | Samples sinus linings, turbinates, nasopharynx and tonsillar surfaces. Follows the tables and marrow of the frontal bone from the forehead to the back of the orbital roof, and the layers of the sphenoid across the sella, dorsum sellae, clivus, optic canal, apex of the orbit and roof of the nasopharynx. Checks the suture in the orbital roof, the diaphragma sellae with its venous sinuses, the basilar plexus, the layers of the basilar artery, the fluid on both sides of it and the prevertebral muscles. No plain muscle may be left between any of these. |
| `hippocampus.js` | Follows the ventricular lining into the alveus and fimbria, checks the open sulcus, traces the CA and dentate layers, and measures shape and alignment of identified pyramidal cells on both sides. Checks the distribution and zoom range of hilar mossy cells and interneurons. |
| `cortical.js` | Checks cortical neuron profiles, the orientation and nuclear contrast of a motor Betz cell, and appearance after a change of plane. |
| `splenic.js` | Traces the splenic artery and vein to four hilar branches. Checks the sleeves of connective tissue and the portal confluence behind the pancreas. Checks white pulp clearance, red pulp cells and zoom transitions. |
| `tests/liver.js` | Measures nine medical liver diseases and cirrhosis in the same eight lobules. Checks that the vessels stay in place, how far each tract widens, which inflammatory cells fill it and cross its edge, and what becomes of the bile duct. In PBC the lymphocytes must circle the duct, in PSC the rings must stay clear of the vessels, and the border of the acetaminophen necrosis must run through the middle of its finding. Compares fat, ballooned cells, iron, globules, necrosis and pericellular collagen between zones. Follows CK7, HBsAg, copper, PAS-D, reticulin and trichrome, and finds closed nodules in cirrhosis. Tests that no other organ changes. |
| `tests/liver-masses.js` | Traces the edges of six masses at one site, checks that the liver beside them is displaced and that it is untouched farther out. Where there is no capsule, the central veins at the edge must be whole. The bands of focal nodular hyperplasia must taper before the edge. Every pseudogland must lie inside a plate, every bile plug on the wall between two cells and clear of their nuclei, and most of the epithelium of the cholangiocarcinoma must form glands. Measures the thickness of the plates and the number and size of nuclei against Normal. Compares reticulin, CD34, glypican-3, LFABP, glutamine synthetase, β-catenin, CRP, SAA, arginase-1, CK7 and albumin RNA. Begins a new engine at the edge of each benign mass, as a worker may. |
| `tests/liver-hilar.js` | In the perihilar cholangiocarcinoma, measures the stricture and its gradual narrowing, the ducts above it, the portal vein and tumor around the nerve. Checks its stains and the small vessels in the collagen of both cholangiocarcinomas. |
| `tests/liver-zoom.js` | Draws 22 fields of the liver tumors, cirrhosis, normal and medical liver at 4, 8, 16 and 32 µm per pixel, six of them in a stain, and compares color, contrast and the places of light and dark with the close-up averaged down. Fails if nuclei, plates, fat or stained cells vanish or appear between two tile levels. Checks that the mean color of fourteen stains holds as well. |
| `tests/liver-cells.js` | Maps which hepatocyte every place belongs to, in normal liver, MASH, cirrhosis and the tumors, and fails if a sinusoid, even one thinner than the grid, cuts cells into pieces, if a border crosses a nucleus, or if too many cells are splinters or have no nucleus. |
| `hepatic.js` | Follows both hepatic ducts to their interlobular branches, checks both sides of the walls against the full outlines and verifies the lining, portal vessels and lobule tour. Samples complete portal triads, central vein walls and the change to low power. |
| `nodes.js` | Checks cervical and thoracic nodes around each capsule in both anatomies, including hilar vessels, adjacent landmarks and the position of each tour label. |
| `bronchi.js` | Traces each airway from its parent in both coronal anatomies. Checks the lobes, nearby vessels and nodes, wall layers, alveolar openings and tour labels. |
| `spermatic.js` | Checks the germ cell stages and compares the lining, stereocilia, muscle coat and sperm density in the epididymal head and tail. Traces the duct system in both sections and checks the rectal wall beside the seminal vesicle and the tour stops. Also checks the cord contents, scrotal septum and coverings of the testis. |
| `ejaculatory.js` | Traces the distal vas deferens and the duct of the seminal vesicle to their common outlet on the seminal colliculus. Checks the muscle coats, linings and both tour stops. |
| `prostatic.js` | Traces each of the seven gland ducts, their tributaries and the acini they drain in the two male sections. Checks their openings, neighbours and tour labels. |
| `prostate.js` | Measures the nuclei in high-power views of folded prostatic glands in both planes. Checks for fragments, clumps and loss of either row of nuclei. Also checks that distant duct edges cannot leave false lumens in the prostate. |
| `pelvis.js` | Checks the iliac bifurcations and the order of the pelvic muscles, fat spaces and posterior attachments in both anatomies. |
| `ovary.js` | Follows the ovarian ligaments, follicle layers and luteal folds. Checks blood in a septal vessel and both cell types on the ampullary folds. |
| `uterine.js` | Measures gland lumens at the ends of the uterine cavities and checks the endocervical clefts, squamocolumnar junction, rugae and clitoral profile. |
| `seminal.js` | Checks the folded seminal vesicle and both cell rows in the two sections, the bulbourethral duct through its opening and the margins of erectile sinuses. |
| `tubal.js` | Traces both tubal lumina from the uterine cavity to the peritoneal space. Checks the muscle layers, folded fringe, ciliated and secretory cells and a single attachment to each ovary. |
| `foot.js` | Checks both legs, ankles and heels in both sexes, including the interosseous membrane and perforating vessels. Measures separation of the shafts, cover over the fibula and the relative height of the malleoli. Follows the layers across the ankle and subtalar joints and checks the curvature of the posterior facet, tendon sheaths, nerve, origin of the plantar aponeurosis, heel pad and plantar skin. |
| `skin.js` | Traces thin and thick skin at six sites, checks rete ridges, melanin caps and keratohyalin, and compares the granular layer across zoom levels. |
| `hair.js` | Traces a scalp hair from the ostium through both sheaths to the bulb and compares a follicle cut at a slant, one at rest and one rooted in the fat. Checks that individual nuclei remain distinct in a tangential section of the outer root sheath in Normal and alopecia areata. |
| `tests/hair-rows.js` | Reads every follicle in both planes and sexes. Checks that none runs into another, into bone, into the epidermis or out of the search window, that the nipple has none, that hairs point down the body on both sides, and that the number and coarseness of the hairs suit the site and sex. |
| `tests/scalp.js` | Measures the scalp along the vault in both planes: its thickness, the whole skull under it, the order of its layers, the muscles at the forehead, temple and neck, and the tone of each layer. |
| `sebaceous.js` | Checks sebocyte maturation, the rows of dark cells around each lobe, ducts and specialised glands including the opening of a gland of Montgomery. |
| `apocrine.js` | Traces a patent axillary lumen into a hair canal at four resolutions. Also checks the two limbs of a dermal capillary loop. |
| `receptors.js` | Follows the entering fibre of a Meissner corpuscle and checks the core, lamellae and clearance of Pacinian corpuscles. |
| `subcutis.js` | Checks septal vessels and a cutaneous nerve, the skin and fascia boundaries, and adipocyte membership at heel septa. |
| `stops.js` | Runs the viewer’s search and checks each named target at the search resolution and at 0.5 µm per pixel in the relevant anatomies. Reports the central label and share of lumen or glass. A stop marked `<<<` is centred on lumen or mostly empty: some are meant to be (a ventricle, an airway); compare the count with the reference. `FIND FAILED` means a stop's named structure was not found, and is an error. |
| `diff.js [plane sex [step_mm]]` | Working build against the reference on a grid at 2, 33 and 260 µm per pixel, listed by organ. Shows which organs changed at the sampled points and separates a change of organ, of part name, and of colour only. |
| `same.js plane sex x0 y0 x1 y1 [px[,px] [tiles]]` | Is a box exactly as it was? Every pixel of it in both builds at the pixel sizes given (default 100 µm), counted by level, then random tiles at 1, 4 and 16 µm per pixel. Ends `same` or `differs`. For a change that must leave a part of the body, or another plane, untouched. |
| `noworker.js [throw\|dead]` | Opens the built page in a headless browser with web workers failing. The page must fall back to the main thread and fill the view. |
| `landmarks.js` | Checks the coordinates and tissue names of the extra search results across all relevant sections and anatomies. |
| `atlas.js` | Exercises search and slide labels with controlled worker replies. Checks the initial labels on desktop and phone, keyboard and touch navigation, magnification, empty lumens, overlap, projected nuclei, stale answers and inactivity when switched off. |
| `labels.js` | Delays point lookups in the built viewer. Checks hover, click and touch selection, dismissal, pin tracking during a pan, zoom gestures and stale replies after tour or anatomy changes. |
| `viewer.js` | Checks Fit, objective and keyboard behaviour, the level markers in both directions, small screens and high-density tile coverage. Delays distinctly coloured tiles to check switches in both directions, the overview, shared fields, background loading, worker limits with low or unknown memory and recovery after a worker fails. |

## Image audit

Run `node tools/images.js` from a Git checkout. Use `node tools/images.js --json` for JSON on standard output. The audit counts tracked and new non-ignored files, reports large images and checks local image links in Markdown, HTML and CSS. The checkout size excludes Git history and ignored files.

Missing image targets produce a nonzero exit status. Unlinked images are reported for review because external references and generated paths may still use them. The audit makes no changes. `node tools/tests/images.js` tests it in a temporary checkout.

## Looking

For the comparison sheets, choose `--case` for Normal and one diagnosis, `--group` for a `compareGroup` and `--compare` for a `compareWith` pair. A group uses the selected case’s coordinates for every row. In a group of sites (`compareSite`), each row uses the matching finding of its own case and there is no row for Normal. A pair needs matching finding IDs. Check the actual viewer too. The sheet uses square crops at the finding’s width, so the frame can differ from the one on screen.

| Tool | What it does |
| --- | --- |
| `render.js out.png cx cy width_um [W] [H]` | One view to a PNG. Prints the pixel size, microseconds per pixel and the label at the centre. |
| `flag.js out.png cx cy width_um [organ] [W] [H]` | The same view with every sample of one organ painted green (by default the body wall's plain "Skeletal muscle"), and the share of the view it takes. Shows the strips of the wall's own tissue left between named muscles, tendons and ligaments laid into it. |
| `biopsy.js out.png case samples [W]` | A biopsy above the place it was taken from, and a list of what it contains. The samples are written as in a link, for example `hepatitis-c core16_-120_640_-104_627`. Use `-` for normal tissue, and `PLANE`, `SEX` and `STAIN` as above. `ZOOM=u,v[,um]` adds a close view at a point of the glass in mm. |
| `biopsy.js out.webp --tour missed-scar edge-and-center` | Draws stops of the Biopsies tour with their sites and titles, two in a row. |
| `biopsy.js out.webp --scale "Punch, skin=biopsy-psoriasis" "Shave=cut-through-the-base"` | Draws the samples of tour stops and quiz questions at one scale, each under its title. |
| `sheet.js name "cx,cy,width;..." [cols] [size]` | Several views in one contact sheet, `out/name.png`. The same place at several widths is the quickest way to see a tissue across magnifications. |
| `ba.js out.webp --group earlycolon 2 5 7` | Compares bowel wall depth, submucosal invasion and the mesocolic attachment in Normal, Early and Advanced. |
| `ba.js out.webp --group glotticscc 1 4 7` | Compares Normal, Early and Advanced at the extent of invasion, vocalis and paraglottic space. |
| `ba.js out.webp --case gbm 1 2 3` | Compares normal and affected tissue at the same coordinates in the working build. Supply finding numbers starting at 1 or omit them for all findings. Each column uses the plane and anatomy of its finding. |
| `ba.js out.webp --case ecca 1 2 6 --modes=own` | Shows each finding in its own stain, in normal tissue and in the case. |
| `ba.js out.webp --normal accreta 1 2 3 4 6` | Draws the matched normal fields alone. Use findings 7 to 11 for villi and the basal plate, then `--case accreta 12 14 15 17` for the upper margin and two sites of attachment. |
| `ba.js out.webp --group accreta 16 14 19 23` | Compares normal placenta, accreta, increta and percreta across the wall. Use `--case percreta 10 11 13 14` to see the maternal vessels and follow villi through the serosa. |
| `ba.js out.webp --group complete-mole 1 2 3` | Compares normal placenta with complete, partial and invasive moles. Use `--group partial-mole 4 5 6` for villous detail, `--group invasive-mole 7 8 9` for the uterine wall or `STAIN=p57 node tools/ba.js out.webp --group complete-mole 10 11` for nuclear staining. |
| `ba.js out.webp --stains chl 6 7 8 --modes=he,cd30,cd15,pax5,cd20` | Compares three classic Hodgkin lymphoma cell profiles. |
| `ba.js out.webp --group nlphl 6 --modes=he,cd20,pax5,cd30,pd1` | Aligns the LP cell and Reed–Sternberg cell across stains, with Normal in the first row. |
| `ba.js out.webp --group mcl 3 --modes=he,cd5,cd23,cyclind1` | Compares the same nodal field in H&E and three stains. For marrow, use `--stains lpl 3 4 --modes=he,cd20,cd138,kappa,lambda`. |
| `ba.js out.webp --group reactive 1 3 --modes=bcl2` | Compares BCL2 in Normal, five B-cell lymphomas and a reactive node at two powers. |
| `ba.js out.webp --group uc-bladder 5 7 8` | Compares invasion of the lamina propria, muscle and deepest tissue in the renal pelvis, ureter, bladder and male urethra. Add `--modes=he,ck7,gata3` with one finding for stains. |
| `ba.js out.webp --stains hgsc 3 10 17` | Compares H&E with p53 in the fimbria, ovarian tumor and omentum. |
| `ba.js out.webp --group wdlps 1 2 3` | Shows Normal and three thigh tumors at matched positions. Use `--stains lgfms 7 8 9` for MUC4 or `--stains wdlps 5 9 --modes=he,mdm2,cdk4,mdm2-fish` to compare immunostains and FISH. |
| `ba.js out.webp --sexes "Chin -93 201 5200 1"` | Draws the same normal field in female and male anatomy: a name, x and y in millimeters, the width in µm and the plane. |
| `ba.js out.webp --compare uc 3 2 12 13` | Compares UC and Crohn’s in the descending colon, terminal ileum and rectum. |
| `ba.js out.webp --stains celiac 6 7 8` | Compares the lamina propria and surface epithelium in H&E and CD3. |
| `ba.js out.webp --stains alzheimers 5 6 9 10 11` | Shows tangles, threads and plaques in H&E, amyloid-β and phospho-tau. |
| `ba.js out.webp --case oa 1 2 3 4 5 6` | Shows the joint and cartilage against Normal. Use `--case oa 7 8 9 10 11` for the bone. |
| `ba.js out.webp --stains tb 5 6 7` | Shows the granuloma in H&E and AFB. Use `--stains giardia 2 3 4 5` for H&E and Giemsa in duodenum, or `--stains hpylori 5` for one field in four stains. |
| `ba.js out.webp --stains amyloid [finding…]` | Shows each selected field in H&E, Congo red and polarized Congo red in three rows. For example, use `--stains amyloid 6 9 10 11` for the kidney plate. |
| `ba.js out.webp --group et 3 4` | Compares the same marrow fields in Normal, PV, ET, pre-PMF, overt PMF and CML. Use `STAIN=cd61` to see megakaryocytes or `STAIN=reticulin` to compare fibrosis. |
| `ba.js out.webp --group myeloma-al 1 13` | Compares matched kidney and marrow fields in Normal, AL, Myeloma and Both. Use `STAIN=lambda` to compare a single marker across the group. |
| `ba.js out.webp --group lch 10 --modes=he,s100,cd1a,langerin,cd163` | Compares one field across a group of cases, with a column for each stain. |
| `ba.js out.webp --stains myeloma 1 2 4` | Uses the stain catalogue to label H&E, CD138, kappa and lambda. To select specific rows, use e.g. `--stains myeloma-al 1 2 3 --modes=he,congo,polarized,lambda`. |
| `ba.js out.webp --group fvptc 2 3 4 5 7 8` | For two cases that form a pair, compares Normal and both of them. Use `--group graves 2 3 4` for Graves disease with papillary carcinoma, or `--group aplastic 1 4 7 10 8` for aplastic anemia with AML. In a sheet of stains, such as `--group aplastic 4 --modes=he,cd61,cd138,reticulin`, the second case appears only if the slide offers it those stains. |
| `ba.js out.webp --group idc 8 idc-tnbc/9 10 --modes=own --no-normal` | Compares findings across a group, each in the stain it opens with. `idc-tnbc/9` borrows a finding from another case. `--no-normal` leaves out the row of normal tissue. Add `"--titles=Outline;Growth"` for headings that fit every row. |
| `ba.js out.webp --case ilc 3 -95.6,404.6,1000 "--titles=Growth;Another field"` | Adds any field to a sheet, given as x and y in mm and the width in µm. |
| `ba.js out.webp --compare uip [finding…]` | Puts UIP above NSIP in matching fields. Use one-based numbers from the first case, or omit them to draw all matched pairs. Either case can come first. |
| `ba.js out.png plane sex "name cx cy width [plane] [sex]" ...` | Before-and-after sheet: reference build above, working build below, each view named. Use underscores for spaces in a name. For pull requests. |
| `truth.js out.png plane sex cx cy width_um [N]` | Three panels: reference, working, and the working build rendered eight times finer and averaged down. The third is what the first two should look like. Prints how far each is from it. |
| `shot.js out.png W H [mobile] action ...` | Screenshot of the real page after actions (`stop:12 wait:6000 key:s click:#id shot`). For the interface, the tour and phone layout. |

## Finding and probing

| Tool | What it does |
| --- | --- |
| `id.js plane sex px x,y ...` | Colour, organ and part at points. |
| `probe.js x0 y0 x1 y1 steps [px]` | The labels along a line: where a layer starts and ends. |
| `find.js "Part name" cx cy radius_mm step_um px` | The nearest place a part name occurs, as the tour's named stops do. |
| `debug.js "expression"` | Evaluates an expression inside the engine built from plain source: shapes, organ lists, anything the interface does not expose. Also usable as a module: `const {API,ev}=require('./tools/debug.js')`. |

## Measuring tone and speed

Run these separately on the rebuilt page and engine. The full suite includes `time.js setup` and the zoom audits. These additional checks distinguish viewer behaviour, rendering speed and browser memory.

```sh
node tools/tests/performance.js
node tools/time.js tour 0 0
REF_PATHOLOGY='' PATHOLOGY=skinscc node tools/time.js 0 0 "Pearl 267.33482 673.07528"
node tools/memory.js build/ref/index.html
node tools/memory.js
```

- **Viewer behaviour.** `tests/performance.js` uses controlled worker replies to test the High performance switch, retries, tile eviction and field preservation. It needs Playwright.
- **Speed.** Time each affected plane and field. The example compares a skin SCC field with normal tissue at the same coordinates in the reference build. To compare the same disease in both builds, omit `REF_PATHOLOGY=''`. A few per cent can be noise on a shared machine. Look for a consistent change across rounds larger than the variation between them.
- **Browser memory.** `memory.js` needs Playwright and Linux with readable `/proc/*/smaps_rollup`. It opens a dedicated Chromium instance, loads the default coronal slide and zooms in three times. It reports proportional memory in MiB for renderers and for the whole browser, with peaks sampled every half second. Set `WIDTH`, `HEIGHT`, `DPR`, `CORES` and `GIB` to model a viewport and hardware hints. `GIB=0` removes the memory hint. These settings do not limit the RAM available to Chromium.

| Tool | What it does |
| --- | --- |
| `farfine.js plane sex far_px x0 y0 x1 y1 [step_um] [fine_px]` | The calibration tool. For each label of the far view in a box: its colour, the true mean of the fine view at the same points, the difference, and the flat stain amounts that would reproduce the mean. `ORG=pattern` limits it to matching organs. |
| `levels.js plane sex x0 y0 x1 y1 [max_px]` | Mean colour of a box at each level from 0.5 to 256 µm per pixel, with the step between levels. Keep the box within one tissue, a millimetre or two across. |
| `texture.js [--ref]` | Measures local contrast across consecutive zoom levels over the same field, then checks that the stain stays put during a pan and that clear lumens stay clear. With `--ref`, it also compares mean colour, labels and high-power pixels to the reference build. Where liver, spleen, node and stomach have new cells, it checks fine contrast and exact overlap after a pan. The splenic artery moved, so this field also compares the same physical extent at 1, 4 and 8 µm per pixel. |
| `lod.js plane sex [rows] [--ref]` | Zoom-level audit: for patches of every organ in a plane, the largest step in mean colour between neighbouring levels, worst first. With `--ref`, also which patches got better or worse than the reference by more than 1.5. Patches are small, so coarse textures are noisy: confirm with `levels.js`. |
| `time.js plane sex "name cx cy" ...` | Best processor time per 64 × 64 tile at 1, 4, 20 and 65 µm per pixel, plus the percentage change in each of three rounds when a reference is present. Set `ROUNDS` to change the count. Each build runs in its own process, warming up at up to 60 tour stops and the requested fields. Use `"name cx cy cx2 [cy2]"` for a moving target, with working coordinates last. |
| `time.js tour [plane sex]` | Times up to ten tour stops spread over the selected plane. Defaults to coronal female anatomy. |
| `time.js setup` | Reports each plane’s median wall time to first sample and retained array-buffer memory after garbage collection. With a reference, it also reports CPU time changes by round. |
| `cands.js [plane [sex [tiles]]]` | Candidates that never draw: over random tiles at five pixel sizes, how many of the organs `cull()` lists for a tile come within reach of none of its samples, and which organs those most often are. Each costs every sample of its tile one look at a grid. For a new piece with a large box, a coarse grid or a long reach (`ext`). |

`lib.js` holds what the tools share: engines from a build directory, the extent of each plane, the tour stops, seeded random numbers, a PNG writer and the stain fit.

## Calibrating a far tone: an example

The granular layer of the cerebellum looked darker from far off than at high power. Measure it:

```
ORG=Cerebell node tools/farfine.js 0 0 32 15 110 55 140 150
```

Each row is a label of the view at 32 µm per pixel. `d` is how far that view is from the true mean of the view at 1 µm per pixel over the same points. If `d` is more than a unit or two, set the flat tone the tissue uses from far off to the `H` and `E` printed (or the three `HEY` values when `B off` is large), rebuild, and run it again. Then look at the transition:

```
node tools/levels.js 0 0 30 122 31 123
node tools/sheet.js granular "30.5,122.5,400;30.5,122.5,1600;30.5,122.5,6400;30.5,122.5,25000"
```
