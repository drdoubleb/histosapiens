# Tools

Most of the tools run in plain Node (tested with Node 22). The picture sheets (`sheet.js`, `ba.js`) need Python 3 with Pillow, and the browser tools (`noworker.js`, `atlas.js`, `labels.js`, `viewer.js`, `cases.js`, `links.js`, `library-ui.js`, `memory.js`, `tests/performance.js`, `tests/gestational.js`, `shot.js`) need the `playwright` package and Chrome or Chromium (`CHROME=path` picks one).

Run `node build.js` first: the tools read `build/engine.js`. Everything they write goes to `out/` or `build/`, both ignored by git.

Common settings, as environment variables:

| Variable | Meaning |
| --- | --- |
| `PLANE` | 0 coronal (default), 1 sagittal, 2 the slide of transverse sections. For tools that do not take the plane as an argument. |
| `SEX` | 0 female (default), 1 male. |
| `BUILD` | Directory of the build under test. Default `build/`. `BUILD=build/ref/build` runs any tool on the reference build. |
| `PATHOLOGY` | Optional case ID for rendering, probes and timing. Use `ptc`, `ftc`, `colon`, `pdac`, `adenoma`, `pv`, `et`, `pre-pmf`, `pmf`, `cml`, `aml`, `chl`, `fl`, `reactive`, `tb`, `giardia`, `hpylori`, `histoplasmosis`, `naegleria`, `hsv`, `porokeratosis`, `lichen-sclerosus`, `alopecia`, `uc`, `crohn`, `celiac`, `alzheimers`, `oa`, `hgsc`, `mfs`, `lgfms`, `osteo`, `mel`, `gbm`, `med`, `dnmb`, `acc`, `tonguescc`, `larynxscc`, `glotticscc`, `skinscc`, `ka`, `bcc`, `okc`, `lung`, `uip`, `nsip`, `gct`, `idc`, `pca`, `rcc`, `athero`, `amyloid`, `myeloma`, `myeloma-al`, `lch`, `ecd`, `rdd`, `lupus`, `cowden`, `vhl`, `fap`, `lfs`, `gorlin`, `dicer1`, `nf1`, `nf2`, `ppb`, `cystic-nephroma`, `slct`, `cafe-au-lait`, `cutaneous-neurofibroma`, `plexiform-neurofibroma`, `lisch`, `vestibular-schwannoma`, `meningioma`, `ependymoma`, `renal-vhl`, `serous-cystadenoma`, `hemangioblastoma`, `duodenal-adenoma` or another individual lesion ID from `src/pathology/`. Use `PLANE=1` for tongue SCC, the Lisch nodules and *Naegleria*, and `PLANE=2` for the spinal ependymoma. Use `PLANE=1` with `PATHOLOGY=placenta` for a normal gravid uterus or `PATHOLOGY=accreta`, `PATHOLOGY=increta`, `PATHOLOGY=percreta`, `PATHOLOGY=complete-mole`, `PATHOLOGY=partial-mole`, `PATHOLOGY=invasive-mole` or `PATHOLOGY=chorioamnionitis` for the matched cases. Compare `eps`, `pstt`, `ett`, `psn` and `choriocarcinoma` in the sagittal uterine wall. Use `SEX=1` for prostate cancer when rendering a field. Leave both unset for the regression suite. |
| `STAIN`, `REF_STAIN` | Optional `cd61`, `reticulin`, `cd20`, `cd3`, `cd10`, `bcl2`, `ki67`, `cd30`, `cd15`, `pax5`, `p57`, `hpl`, `p63`, `hcg`, `p53`, `muc4`, `abeta`, `ptau`, `afb`, `giemsa`, `congo`, `polarized`, `cd138`, `kappa`, `lambda`, `s100`, `cd1a`, `langerin` or `cd163` on the working and reference engines. H&E is the default. For example, `PATHOLOGY=amyloid STAIN=polarized node tools/render.js out/heart.png 73.2015 485.9685 290`. Use `REF_STAIN=''` for an older reference without stain support. |
| `REF_PATHOLOGY` | Optional case to use in the reference engine instead of `PATHOLOGY`. For example, `REF_PATHOLOGY='' PATHOLOGY=gbm node tools/time.js 0 0 "Tumor -27 50"` compares the tumor with normal tissue in an older build. |
| `CHECK_JOBS` | Maximum concurrent checks in `check.js`. Default one for each processor core, up to eight, with 2 GB of memory for each. |
| `REF` | Directory of the build to compare against. Default `build/ref/build`, written by `ref.js`. |

Coordinates are millimetres, y from 0 at the vertex. Coronal: x is 0 at the midline, the viewer's left negative. Sagittal: anterior is negative. Widths and pixel sizes are micrometres.

## Before a pull request

```
git fetch origin main && node tools/ref.js FETCH_HEAD
node tools/check.js            # choose one mode below for the change
```

While editing pathology, run a focused check by case ID. Each command below rebuilds the page and tests just the requested cases.

```
node tools/check.js --cases skinscc ka
node tools/check.js --cases larynxscc --related
node tools/check.js --cases ppb,tb --related
```

Use spaces or commas between IDs. `--related` adds direct comparison partners, other cases in the same comparison group, members of a selected syndrome and syndromes that include a selected case. It expands the requested list once. The runner prints the IDs, rejects unknown IDs and leaves the full suite’s cache untouched.

The check validates catalogue links and runs the guided field tests for every selected finding. It checks H&E tiles at 11 scales in each applicable anatomy, labels, normal comparisons, return visits, and shifted crops for every listed stain. To repeat it on an existing build, use `node tools/pathology.js --cases skinscc ka`. The complete runs below also cover unguided fields and tissue-specific tests.

Use `--quick` while working for the build, fuzz and tour stop checks. Before a pull request, choose one of these runs.

- `node tools/check.js` checks rendering, anatomy, pathology, tour stops, the reference comparison, the page without workers, file size and tour length.
- `node tools/check.js --viewer` adds the browser tests for viewer controls, labels, search, cases and links. Use it for viewer changes.
- `node tools/check.js --full` adds the browser tests, zoom audits and set-up measurements. Use it after changes to tone or level of detail.

Timing varies with the host and case count. A cold run with browser tests can take half an hour on four shared cores. Use the focused check above for short iterations. The runner starts one check for each processor core, up to eight, and leaves 2 GB of memory for each (`CHECK_JOBS` sets another number). The scan runs in eight parts and the set-up time is measured last, alone.

The README's page size and number of stops, the tour and case stops, the search destinations and the random samples are checked first, which takes about a minute. If one of them fails, the run ends there and says how many checks it left out, because the correction would make most of them run again. So does a difference between the source and the built engine. After any later failure the other checks still finish, so one run shows every failure.

Each engine check that passes is kept in `build/checks.json`, even if another fails or the run is interrupted. It is not run again while everything it reads is the same: the built engine, its own script and the files that script loads, the tour stops, the Node runtime and its options and, for the comparison and the zoom audits, the reference build. After an edit to one test only that test runs again. After an edit that changes the built engine they all do. The runner names every check it reuses and prints the comparison and zoom lists again so that they can be read. `--fresh` with any of the runs ignores kept results. Build, reference, anatomy and stain overrides turn reuse off. The runner always rebuilds the page, checks where stops land, draws the page without workers, runs the selected browser tests when Playwright is installed and measures set-up time. If the working and reference engines are byte for byte the same, it does not compare them point by point.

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
| `ref.js [git-ref]` | Builds a reference engine from a commit (default `main`) into `build/ref/`. |
| `node build.js --check` | Not in this folder, but the first check: the built engine (typed slots, comments stripped) must render exactly what the plain source does. `check.js` uses `--compare`, which makes the same comparison and writes nothing. |
| `fuzz.js [n]` | Random samples around every tour stop at random magnifications. Every sample must have a colour. Catches NaN, exceptions and endless loops. |
| `tiles.js` | Renders random tiles and compares their pixels with single samples at the same points; then samples points twice with another in between. A pixel must not depend on the tile it is drawn in, or on what was sampled before it. |
| `lookup.js [--time]` | Compares the built organ index against a full search of the source organ list in both anatomies, including strip boundaries. With `--time` it also compares point lookup with the reference in four alternating rounds. |
| `scan.js [pattern] [--part 1/8]` | Small tiles over the places in `regions.js` at many pixel sizes, chosen on both sides of the sizes where tissues change detail. Every tile must be whole; every sample must have a colour, an organ and a part name. `--list` shows the groups. |
| `regions.js` | The places `scan.js` visits. Add a group when you add a tissue: a point on each part and each border. |
| `profiles.js` | Measures how far lumens and nuclear rows drift from the centres of four crowded kidney profiles. Redraws eight fields across planes and zoom levels, including both sides of the 16 µm per pixel threshold, to check the profile cache. |
| `sinusoids.js` | Checks whether elongated nuclei follow the sinusoid wall and red cells stay in the lumen in four liver fields, including two beside duct tips. Checks red cell shape variation, repeatability across zooms, planes and tile boundaries, and blood colour at low power. |
| `myology.js` | Checks both poles and the equator of the muscle spindle, endomysial detail, synovial folds, cartilage, meniscal tie fibres and the caval opening. |
| `bone.js` | Measures the course and aspect ratio of canals in both limbs and a rib. Checks vascular containment, surface layers and tone through zoom changes. |
| `spine.js` | Traces each of the 23 mobile discs into both endplates. Follows the clivus, dura and ligaments across the craniocervical junction. Checks spinal ligaments, attachments, the fused sacrum and the sacrococcygeal and interpubic discs. |
| `hand.js` | Follows seven intrinsic tendons through their entheses. Checks both digital bundles, the three finger clefts and the capsule beside the ulna. |
| `knee.js` | Checks the thigh, ligament insertions and both menisci. Traces cartilage and fluid across both tibiofemoral compartments and the proximal tibiofibular joint. |
| `ball.js` | Checks the shoulder and hip landmarks on both sides and in both sexes. Checks the muscle layers between the scapula and the first two ribs, and the clearance from the first three ribs to the lung, including the cortex, periosteum and visceral pleura. Measures femoral offset and neck–shaft angle. Traces the layers from head to socket and measures the fluid cleft every two degrees along the bearing surfaces. |
| `forearm.js` | Checks both arms in both sexes, including the radial nerve, septum and central band of the interosseous membrane. Measures the elbow carrying angle, the forearm axis above and below midshaft, the direction of the third metacarpal and the taper of the outline. Checks the hand tour targets, the thumb and the gaps between fingers. |
| `renal.js` | Checks the tilt and relative heights of the kidneys, both capsules and the fat between them at each upper pole, the renal hila and the kidney and adrenal tour views in both sexes. Also checks both lips of each ureteropelvic junction and the taper of the caval muscle at the right renal vein. |
| `alveoli.js` | Checks pneumocyte and capillary profiles, air fraction, colour and both nasal vestibule transitions. |
| `bowel.js` | Checks villus capillaries, lacteals, ileal domes, appendiceal follicles, regional goblet density, submucosal ganglia and an anal duct opening into a crypt. |
| `glands.js` | Tests centroacinar and myoepithelial nuclei, eccrine duct rows and ceruminous glands. |
| `glomeruli.js` | Checks loop lumens, mesangium, vascular pole, macula densa, papillary drainage and medullary colour. |
| `mammary.js` | Traces the five ducts to separate lobules, tests three acinar branches on each and checks the two epithelial layers. |
| `pathology.js` | Checks the epithelium and underlying cells of lung and kidney cysts in DICER1 syndrome. Checks matched plasma cell cases, variation in perinuclear clearing, CD138 membrane and cytoplasmic staining, epithelial controls, light chains in marrow, gut and node, lytic bone loss, casts beside glomerular amyloid, the depth and lining of UIP foci, myocardial and renal infiltration, hepatic sinusoids, abdominal fat, stain alignment, negative controls and shifted tiles. Tests every finding at multiple powers in each applicable anatomy, including switching off and back on, tile agreement, finding labels, differences in gland formation between hepatic deposits, crypt spacing at the stalk–head junction, independent selection of the carcinoma, adenomas and hamartomatous polyps and syndrome composition. Checks also cover callosal spread, nuclear contrast through successive zoom levels, pseudopalisading and vascular tufts, Homer Wright rosettes, growth along alveolar septa, follicular carcinoma invasion and bone deposits, multiple nuclei within a giant cell, the preserved joint surface, breast in situ and invasive patterns, the course of the renal vein tumor thrombus and eccentric coronary narrowing. It checks for return trips between sections, cortical destruction with muscle invasion, lymphoma along intact trabeculae, and the skin, nodal and distant components of melanoma. It measures bile duct patency across the pancreatic mass, checks the inflammatory background in Hodgkin lymphoma and tests for reactive bone around intact trabeculae in prostate metastases. It also checks the taper of a pancreatic gland, compressed prostatic glands beneath the perineurium, the absence of venous tumor thrombus in VHL and the absence of distant deposits in FAP. Further tests cover epithelial continuity in duodenal dysplasia, stromal sheets in hemangioblastoma, bilateral honeycomb change, fibroblastic foci, thickened septa and the spared rim in NSIP. |
| `reactive.js` | Checks B and T cell distributions, germinal center polarity, immunoblasts and granulocytes in reactive and normal nodes. |
| `fl-stains.js` | Checks the follicular lymphoma panel in nodes and paratrabecular aggregates for both anatomies. |
| `chl-stains.js` | Checks Reed–Sternberg, mononuclear and lacunar cells against background controls and shifted tile crops. |
| `histio.js` | Checks which cells take up S100, CD1a, langerin and CD163 in Langerhans cell histiocytosis, Erdheim–Chester disease and Rosai–Dorfman disease, the nuclear share of the cells, matched fields, the bevel of the skull lesion, sclerosis at both knees with normal epiphyses, preserved kidney, aorta and dura, inward displacement of the cortex, normal epidermal controls and switching between the cases, in both sexes. |
| `syndromes.js` | Checks adrenal capsular invasion in Li-Fraumeni syndrome, internodular reticulin and jaw cyst layers in Gorlin syndrome, and all six epidermal attachments in both the BCC case and Gorlin syndrome. Checks that tumor replaces the basal row at each attachment, basal cells remain intact between attachments and clefts lie outside the palisade. Checks Sertoli tubules, Leydig cells, heterologous mucinous glands and preservation of the adjacent ovary in DICER1. Checks basal pigment, expanded fascicles and iris architecture in NF1. In NF2, follows CN VII, the arachnoid at the dural attachment, tapering thickness and vascular congestion in the dural tail, whorls, the displaced dorsal horn, gliosis and both types of rosette. |
| `tb.js` | Checks pulmonary granulomas, specific cell profiles, residual lung and localized AFB signal. |
| `placenta.js` | Checks the gravid cavity, cord vessels, villi and both circulations. Compares normal implantation, accreta, increta and percreta at matched fields. Checks the span of attachment, villi between residual muscle bundles, the width of the serosal break and vascularity on both sides. Tests repeatable tiles after switching and restoration of ordinary anatomy. |
| `gestational.js` | Checks the distribution of neutrophils in the membranes and cord, gland preservation, PSN confinement, muscle and vessel invasion, hemorrhage and necrosis in five matched uterine cases, localization of hPL, p63, Ki-67 and β-hCG, and restoration of normal tissue. |
| `moles.js` | Checks villous populations, the uterine cavity, myometrial invasion and outer wall preservation, p57 and restoration of normal tissue in all three mole comparisons. |
| `hgsc.js` | Checks ovarian and peritoneal disease, preservation of the hepatic capsule and liver, architecture and nuclear p53 at each site. |
| `stic.js` | Checks the right fimbrial lesion, intact stroma, mitotic figure and p53 contrast with adjacent epithelium. |
| `mfs.js` | Checks superficial extension, cellularity, vessels, atypical cells and absence of MUC4 staining in myxofibrosarcoma. |
| `lgfms.js` | Checks the intramuscular tumor, whorls, capillary arcades, collagen rosettes and the distribution of MUC4. |
| `mpn.js` | Checks shared positions in PV, ET, pre-PMF, overt PMF and CML, the distribution of precursors, bone and fat, megakaryocyte size and clustering, CD61, silver-positive fibers and return to earlier cases. |
| `mpn-blood.js` | Samples circulating red cells, platelets and leukocytes in the five MPN cases, tests CD61 and compares adjacent zoom levels. |
| `mpn-fibrosis.js` | Measures the angle between spindle nuclei and adjacent collagen in rendered overt PMF marrow and checks that shifted tiles agree. |
| `mpn-spleen.js` | Checks the enlarged splenic outline and adjacent organs, lineage mix in the red pulp and the size of CD61-positive cells in PMF and CML. |
| `scc.js` | Checks the common forearm field and the change in epidermal maturation, structures involved in early and advanced glottic SCC, cells surrounding keratin pearls and the difference between the two keratoacanthoma craters. |
| `derm.js` | Checks the number and staining of retained nuclei in both cornoid lamellae, scalp follicle changes, the thickness and order of layers at both sites of lichen sclerosus, spared tissue and restoration of normal skin. |
| `ibd.js` | Compares the depth and distribution of bowel injury, crypt activity, continuity across the upper rectal fold, granulomas and spared fields in UC and Crohn’s disease. |
| `celiac.js` | Compares villi, crypts and intraepithelial lymphocytes with normal duodenum and checks CD3 localization. |
| `alzheimers.js` | Checks temporal horns, CA1 and CA3 survival, dentate preservation and complementary plaque and tangle staining. |
| `oa.js` | Checks the medial knee, spared structures, surface damage, bone changes and shifted tiles. |
| `giardia.js` | Checks trophozoite profiles, paired nuclei, preserved villi and tile alignment across H&E and Giemsa. |
| `infections.js` | Checks *Helicobacter*, *Histoplasma*, *Naegleria* and herpes simplex: the tissue at each finding, what every stain picks out and leaves alone, the size of the yeasts and amebae, bacteria outside the epithelium, unequal temporal lobes, spared organs and shifted tiles. |
| `library-scale.js` | Adds 500 overlapping synthetic cases to a temporary coronal model. Counts outline checks on small and overview tiles and checks the ordering of combined lesions. Adds 500 synthetic stains and checks that drawing a tile skips inactive entries. |
| `library-ui.js` | Exercises browsing and searching a large pathology library in Chromium. |
| `pathology-memory.js` | Verifies that matched cases and syndromes share geometry built on demand, that memory stays bounded across case switches and that rebuilding the geometry reproduces the same pixels. |
| `links.js` | Tests per-finding stain defaults, explicit stain and H&E links, the mobile diagnosis and stain menus, scope notes, the CD138 esophageal control and Back on desktop and mobile, Normal comparison with the same stain, stable case, finding and tour URLs, exact views, navigation, history, male and female anatomy in normal comparisons, clipboard fallback and reopening a desktop field on a phone. Checks the same field across UIP, NSIP and normal lung, including a finding unique to UIP. Requires Playwright. |
| `tests/gestational.js` | Checks the six-way uterine comparison on desktop and phones, the normal placenta, search, automatic and manual stains and shared links. Uses controlled workers and runs with `--viewer`. |
| `cases.js` | Tests guided stain changes during navigation, search and autoplay, manual overrides, all system tours, filtering, case navigation, VHL, FAP, Li-Fraumeni, Gorlin, DICER1, NF1 and NF2 searches and normal comparisons, switching anatomy in breast and prostate cancer, a high-power male rib metastasis, the **All cases** button on desktop and phone, real worker rendering, comparison in place and phone fallback. |
| `thyroid.js` | Checks the follicular and capillary linings, capsule, papillary margins, vascular cores, redraws and mean colour. |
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
| `coverings.js` | Checks serosa and adventitia on opposing surfaces of the esophagus, stomach, gallbladder and pelvic organs at four magnifications. |
| `urethra.js` | Follows the male urethral lumen to the surface, including the linings in the prostate, bulb, shaft, fossa and meatus. Traces the female lumen and checks all three epithelial regions, the venous plexus and the external sphincter in both sexes. |
| `conduction.js` | Walks the sinus node and nodal artery, follows the AV node into the His bundle, and checks myocardial nuclei, discs, capillaries and stain across six resolutions. |
| `cardiac-valves.js` | Traces both sets of chordae into the papillary muscles. Checks the pulmonary hinge, sagittal mitral orifice, aortomitral curtain and the chamber names on the two faces of each outflow valve. |
| `thoracic-vessels.js` | Tests the three arch openings, brachiocephalic venous confluence, caval and pulmonary venous connections, coronary walls and sagittal aorta. |
| `thoracic-airway.js` | Checks tracheal basal and goblet cells and walks the folded bronchiolar wall from its cilia or club cells to the adventitia. |
| `pulmonary.js` | Checks paired airways and arteries, the arterial lining and coat, septal capillaries and smooth muscle at alveolar openings. |
| `chest-wall.js` | Crosses both pleural leaves, the lung fissures, intercostal layers and neurovascular bundle, sternal joints and diaphragm. |
| `mediastinum.js` | Crosses the pericardium on both sides in both sections. Checks esophageal glands and the nuclei of the adult thymus. |
| `endocardium.js` | Follows the lining from blood to muscle in all four chambers and both atrioventricular openings. Checks the bends at the venous openings, the atrial tour view and the ventricular Purkinje fibres in both sexes. |
| `urinary.js` | Traces both ureters from the renal pelves to the bladder and both bladder necks into the urethra. Checks the ureteric muscle layers, smooth trigone, lining around each opening, continuity of the wall above the prostate and tour stops. |
| `gastric.js` | Checks the gastroesophageal junction, open pylorus, pyloric sphincter and stomach muscle layers. Measures relative pit depth in each region. Checks nuclear clearance across the body glands, low-power tiles on a fresh worker, both curvatures, the sagittal cardia and continuity across a cardiac fold. |
| `abdominal-vessels.js` | Checks the superior mesenteric vessels, the junction behind the pancreas, all three anterior visceral origins on the aorta and their walls. |
| `colonic.js` | Checks haustral contours, the entire transverse colon lining, taeniae, muscle and plexus positions, serosa and the mesenteric vessels beside the small bowel. |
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
| `hair.js` | Traces a scalp hair from the ostium through both sheaths to the bulb and compares an off-axis cut. Checks that individual nuclei remain distinct in a tangential section of the outer root sheath in Normal and alopecia areata. |
| `sebaceous.js` | Checks sebocyte maturation, ducts and specialised glands including the opening of a gland of Montgomery. |
| `apocrine.js` | Traces a patent axillary lumen into a hair canal at four resolutions. Also checks the two limbs of a dermal capillary loop. |
| `receptors.js` | Follows the entering fibre of a Meissner corpuscle and checks the core, lamellae and clearance of Pacinian corpuscles. |
| `subcutis.js` | Checks septal vessels and a cutaneous nerve, the skin and fascia boundaries, and adipocyte membership at heel septa. |
| `stops.js` | Runs the viewer’s search and checks each named target at the search resolution and at 0.5 µm per pixel in the relevant anatomies. Reports the central label and share of lumen or glass. A stop marked `<<<` is centred on lumen or mostly empty: some are meant to be (a ventricle, an airway); compare the count with the reference. `FIND FAILED` means a stop's named structure was not found, and is an error. |
| `diff.js [plane sex [step_mm]]` | Working build against the reference on a grid at 2, 33 and 260 µm per pixel, listed by organ. Shows exactly which organs a change touched, and separates a change of organ, of part name, and of colour only. |
| `same.js plane sex x0 y0 x1 y1 [px[,px] [tiles]]` | Is a box exactly as it was? Every pixel of it in both builds at the pixel sizes given (default 100 µm), counted by level, then random tiles at 1, 4 and 16 µm per pixel. Ends `same` or `differs`. For a change that must leave a part of the body, or another plane, untouched. |
| `noworker.js [throw\|dead]` | Opens the built page in a headless browser with web workers failing. The page must fall back to the main thread and fill the view. |
| `landmarks.js` | Checks the coordinates and tissue names of the extra search results across all relevant sections and anatomies. |
| `atlas.js` | Exercises search and slide labels with controlled worker replies. Checks the initial labels on desktop and phone, keyboard and touch navigation, magnification, empty lumens, overlap, projected nuclei, stale answers and inactivity when switched off. |
| `labels.js` | Delays point lookups in the built viewer. Checks hover, click and touch selection, dismissal, pin tracking during a pan, zoom gestures and stale replies after tour or anatomy changes. |
| `viewer.js` | Checks Fit, objective and keyboard behaviour, small screens and high-density tile coverage. Delays distinctly coloured tiles to check switches in both directions, the overview, shared fields, background loading, worker limits with low or unknown memory and recovery after a worker fails. |

## Testing while editing

To keep editing while the full local suite runs, first prepare the reference and the offline page. Then launch a snapshot in one terminal.

```
git fetch origin main && node tools/ref.js FETCH_HEAD
node build.js
node tools/snapshot.js --viewer
```

Wait for **Snapshot … ready**. In a second terminal you can now change source files, run `node tools/check.js --cases …` or rebuild the page for a preview. The snapshot tests the inputs it captured, including uncommitted edits. It copies the reference engine if present, uses the same flags as `check.js`, and stores reusable results in `out/snapshot-checks.json`. It never replaces the working page or the working build cache. Leave `BUILD` and `REF` unset. The temporary copy under `out/` is removed on completion.

Read the last line and the exit status. A pass with matching inputs exits 0. A failed check exits 1. If the captured version passed but the inputs have since changed, the runner exits 2 and identifies the earlier snapshot. Review that result against the version it describes. Run a new check on the final version of the batch. The snapshot does not rebuild the working `index.html`, so remember to commit the page generated from the final source. On a busy computer, set `CHECK_JOBS=2` to leave more room for editing and rendering.

## Image audit

Run `node tools/images.js` from a Git checkout, or add `--json` to save a machine-readable report. It counts working files known to Git plus new, non-ignored files. It reports image sizes, the largest images, unlinked candidates and missing local targets in Markdown, HTML and CSS. The checkout total excludes history and ignored files. A deployment can include a different set of files.

Missing targets produce a nonzero exit status. Unlinked files only trigger a report. Check external links, pull requests and any generated paths before considering removal. The audit reads files locally and makes no changes. Test it with `node tools/tests/images.js` in a temporary checkout.

## Looking

| Tool | What it does |
| --- | --- |
| `render.js out.png cx cy width_um [W] [H]` | One view to a PNG. Prints the pixel size, microseconds per pixel and the label at the centre. |
| `flag.js out.png cx cy width_um [organ] [W] [H]` | The same view with every sample of one organ painted green (by default the body wall's plain "Skeletal muscle"), and the share of the view it takes. Shows the strips of the wall's own tissue left between named muscles, tendons and ligaments laid into it. |
| `sheet.js name "cx,cy,width;..." [cols] [size]` | Several views in one contact sheet, `out/name.png`. The same place at several widths is the quickest way to see a tissue across magnifications. |
| `ba.js out.webp --case id [finding…]` | Compares normal and affected tissue at the same coordinates in the working build. Supply finding numbers starting at 1 or omit them for all findings. Each column uses the plane and anatomy of its finding. |
| `ba.js out.webp --normal accreta 1 2 3 4 6` | Draws the matched normal fields alone. Use findings 7 to 11 for villi and the basal plate, then `--case accreta 12 14 15 17` for the upper margin and two sites of attachment. |
| `ba.js out.webp --group accreta 16 14 19 23` | Compares normal placenta, accreta, increta and percreta across the wall. Use `--case percreta 10 11 13 14` to see the maternal vessels and follow villi through the serosa. |
| `ba.js out.webp --group complete-mole 1 2 3` | Compares normal placenta with complete, partial and invasive moles. Use `--group partial-mole 4 5 6` for villous detail, `--group invasive-mole 7 8 9` for the uterine wall or `STAIN=p57 node tools/ba.js out.webp --group complete-mole 10 11` for nuclear staining. |
| `ba.js out.webp --stains chl 6 7 8 --modes=he,cd30,cd15,pax5,cd20` | Compares three Hodgkin cell profiles. Use `STAIN=bcl2` with `--group reactive 1 3` for a four-way node comparison. |
| `ba.js out.webp --stains hgsc 3 10 17` | Compares H&E with p53 in the fimbria, ovarian tumor and omentum. |
| `ba.js out.webp --compare mfs 1` | Shows both tumors in the same view of the left thigh. Use `--stains lgfms 7 8 9` for MUC4 in the deep tumor. |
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

For a memory comparison on Linux, run `CHROME=/usr/bin/chromium node tools/memory.js build/ref/index.html` and then `CHROME=/usr/bin/chromium node tools/memory.js`. Each run opens a dedicated browser, loads the default coronal slide and zooms in three times. It reports renderer and whole-browser proportional memory in MiB using `/proc`, including peaks sampled every half second. Set `WIDTH`, `HEIGHT`, `DPR`, `CORES` and `GIB` to model a particular viewport, pixel ratio, core count and device memory hint. Use `GIB=0` for a browser without that hint. The hint does not limit the RAM available to Chromium.

| Tool | What it does |
| --- | --- |
| `farfine.js plane sex far_px x0 y0 x1 y1 [step_um] [fine_px]` | The calibration tool. For each label of the far view in a box: its colour, the true mean of the fine view at the same points, the difference, and the flat stain amounts that would reproduce the mean. `ORG=pattern` limits it to matching organs. |
| `levels.js plane sex x0 y0 x1 y1 [max_px]` | Mean colour of a box at each level from 0.5 to 256 µm per pixel, with the step between levels. Keep the box within one tissue, a millimetre or two across. |
| `texture.js [--ref]` | Measures local contrast across consecutive zoom levels over the same field, then checks that the stain stays put during a pan and that clear lumens stay clear. With `--ref`, it also compares mean colour, labels and high-power pixels to the reference build. Where liver, spleen, node and stomach have new cells, it checks fine contrast and exact overlap after a pan. The splenic artery moved, so this field also compares the same physical extent at 1, 4 and 8 µm per pixel. |
| `lod.js plane sex [rows] [--ref]` | Zoom-level audit: for patches of every organ in a plane, the largest step in mean colour between neighbouring levels, worst first. With `--ref`, also which patches got better or worse than the reference by more than 1.5. Patches are small, so coarse textures are noisy: confirm with `levels.js`. |
| `time.js plane sex "name cx cy" ...` | Milliseconds per 64-pixel tile at 1, 4, 20 and 65 µm per pixel at the places given, reference then working, with the change in each of three rounds (`ROUNDS=n` for more). A place the change moved is given as `"name cx cy cx2 [cy2]"`: the reference is timed at the first place and the working build at the second, so the same tissue is compared. `time.js tour [plane sex]` does the same at ten tour stops spread over the plane: what a change costs everywhere else. `time.js setup` gives the time to set each plane up and the memory it keeps. Each build runs in a process of its own after a tour of sixty stops of the plane (fewer leave the JavaScript engine in a state no viewer stays in, and two builds in different ones), the two taking turns to go first, and tile time is processor time; even so identical builds differ by a few per cent on a shared machine, so trust only a difference that keeps its sign over the rounds. |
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
