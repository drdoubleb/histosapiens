# Histo sapiens before pathology

> **Historical review of #118.** The [normal histology follow-up](normal-histology.md) shows subsequent corrections to the slide, including the optic disc, renal papilla, valve layers, epithelial junctions and cell types. The numbers and open findings below refer to the earlier build.

**Start with a single reversible thyroid case.** The atlas already supports following an organ from the whole section to a specific cell. The main risk for pathology is a normal structure that could be mistaken for disease. Examples include an apparently obstructed duct, a clipped nucleus that resembles atypia and a label that implies too many white cells. This pass corrects examples in all three categories. It leaves the existing thyroid surprise in place.

The comparison is against [6bdd11c](https://github.com/drdoubleb/histosapiens/commit/6bdd11cf12c5db0e61480826bab57f56c066f6ab). The review combined whole sections, selected fields at multiple powers, tracing surfaces and lumens, the tissue definitions and the built viewer. It covers both anatomies in the coronal and sagittal sections and the shared transverse slide. The images are rendered from the app. This is a sampled review of a teaching model. This review did not independently validate cell frequencies, dimensions or diagnoses against specimens.

## What changed on the slide

Each pair shows the original field above the revised one. The tour comparison follows the original and revised destinations. The other pairs use fixed coordinates.

### Follow the blood

Four leaflet bases floated clear of the wall. In the first field, blood could pass around the base of a closed aortic cusp. Both tricuspid attachments and one mitral attachment also needed adjustment. The valves retain their existing positions at the free edges. Checks now trace all eight attachments and follow blood through both open atrioventricular orifices.

![Four valve insertions before and after closing the gaps](review-valves.webp)

### Follow the urethra and the peritoneum

In the male sagittal section a cap of skin and dartos crossed the outlet. The lumen now runs to the surface. The prostatic urothelium gives way to a thinner pseudostratified columnar lining with basal cells. Stratified squamous epithelium lines the fossa navicularis and turns onto the glans. This represents one common pattern. Regional variation and glands of Littré remain outside the model.

![Prostatic apex, bulb, navicular fossa and external opening before and after the changes](review-urethra.webp)

On the sagittal slide, compare the two sides of the rectum just above the pelvic reflection, then follow the anterior wall below the pouch. The serosa now ends with the peritoneum. The distinction between serosa and adventitia also follows the exposed surfaces of the uterus, cervix, vaginal vault and abdominal esophagus. The gallbladder retains its bare liver bed. These distinctions will matter if a lesion extends through a wall.

### Find the cell named by the tour

**Blood** used to label the area around a leukocyte as well as the cell. In a 500 µm square at (46, 478) mm, 11,982 of 62,500 sampled points read “Leukocyte”. With the label confined to the cell, 393 do. The labelled area fell from 19.2% to 0.63% with the same cells in view. These area measurements cannot be used as a differential count.

**Inferior vena cava** used to show portal blood. Now the thin media and longitudinal smooth muscle in the adventitia are in view. In **Colon**, **Spinal cord**, **Ventral horn** and **Dorsal nucleus of Clarke**, the average of several matching positions could fall between cells. The tour now checks the centre again at high power and can choose a nearby actual match.

![Blood, caval wall, a colonic crypt and ventral horn at the old and new tour centres](review-tour.webp)

The longitudinal cord sections identify neurons without assuming a motor function. The transverse ventral horn still identifies motor neurons. In the inferior olive a capillary retains its own label. In the posterior pituitary the last pixel sampled can no longer make an empty site read as a pituicyte.

### Zoom without changing the apparent tissue

In a folded bronchiole, counting epithelial nuclei separately at every local radius split a nucleus into several dark slivers. One count around the profile preserves the row. The test field now has 17 intact dark profiles away from the frame. Longitudinal skeletal muscle and corpus luteum now approach the colour of their resolved cells more closely as the viewer zooms out.

![Bronchiolar nuclei, corpus luteum and thigh muscle at the same coordinates](review-detail.webp)

The largest change in the mean of any one RGB channel between adjacent powers fell in all four test fields. The scale is 0–255. The test uses the same 4,096 points in a 1.2 mm square at 1, 2, 4, 8, 16, 32 and 64 µm per pixel.

| Coronal field in mm | Before | After |
| --- | ---: | ---: |
| Thigh (70, 1080) | 3.24 | 1.86 |
| Interosseous muscle (289, 875) | 2.94 | 2.55 |
| Corpus luteum (−45, 845) | 7.95 | 2.69 |
| Corpus luteum (45, 845) | 7.49 | 2.83 |

A separate survey followed 1,860 patches across the five slide and anatomy combinations, including corresponding tissue in both sexes. It measures the largest step in mean RGB colour between 256 and 1 µm per pixel with all three channels combined. With a threshold of 1.5 RGB units, 80 patches improved and none worsened. Unchanged jumps remain, especially at thin boundaries.

## What to keep

The lung already supports a useful sequence from cartilage and glands in a bronchus to their loss in a bronchiole and the appearance of alveolar openings. The ureters, ureteric orifices, bladder necks, hepatic duct branches and ejaculatory ducts can be traced across their junctions. The seven sagittal level markers make the transverse slide understandable. These are good patterns for a case tour. Show the region, then the transition, then one diagnostic field.

## Where to spend detail next

The left field shows the uninterrupted dark choroid and pink sclera between disc and nerve. The middle field shows why a recognisable tuft is insufficient for teaching the distribution of a glomerular lesion. At right, trace the papillary nuclei along both the lumen and the fibrovascular core. Several end in a straight or sharply curved cut.

![Unresolved optic disc, glomerular tuft and papillary epithelial boundaries](review-open.webp)

| Priority | Finding at low or intermediate power | What would improve the teaching value |
| --- | --- | --- |
| First case | The last two stops always show a papillary thyroid microcarcinoma. The nuclei stop at the edges of the epithelial band. | Restore the underlying follicles in a normal view. Fit whole nuclei and cytoplasm to the papilla while protecting the core, its stromal cells and red cells. A trial rounded the epithelium but crowded the core and sometimes cost nearly twice as much to draw. It was left out. |
| Next anatomical correction | In the sagittal eye at y = 118 mm, the optic disc is separated from the nerve by choroid and sclera. The nerve uses peripheral nerve sheaths. | Open a scleral canal, add a lamina cribrosa, keep the anterior axons unmyelinated and continue posteriorly with CNS myelin, pial septa and meninges. |
| Before abdominal or pelvic invasion | The coronal left renal vein crosses below the third duodenal part. The sagittal section shows the usual superior relationship. The bladder dome and the posterior duodenal and mesenteric attachments are simplified. | Use the sagittal view for the crossing. Reconcile the projections before tracing spread between planes. Match the peritoneal slit to the bladder wall throughout the dome. |
| Before cardiac cases | The sagittal aortic root ends blindly near (−37, 445) mm. The coronal projection overlaps a pulmonary cusp and a tricuspid leaflet. | Decide which outflow tract the sagittal cut should follow. Add papillary muscles, chordae, differentiated valve layers and a clearer pericardial sac for valve or pericardial disease. |
| Before mucosal or ductal cases | The nasal vestibular transition near (−86.5, 132) mm is ruler-straight. The duodenal papilla and duct outlet warrant another pass. The anal transition zone, anal glands and ileocecal valve lips are simplified or absent. | Follow the lining along the surface through each junction. Keep true abrupt changes of epithelium sharp. Show the duct entering the lumen in the same field. |
| Before reproductive cases | The ovaries show follicular and luteal examples on both sides alongside proliferative endometrium. The vulvar vestibule and clitoral complex are poorly represented. Several projected breast ducts end behind the nipple. | Keep the cycle examples explicit. Add a coherent cycle state if hormone-dependent disease needs it. Trace the relevant duct to a terminal duct–lobular unit before placing an intraductal lesion. |
| Lower priority for a first case | Intracranial arteries, arch branches, upper-limb neurovascular continuity, digital bundles and tendons are incomplete. The heel section has no forefoot. | Add vessels and tendons where a reader could trace a lesion or injury. Keep structures outside the plane for a separate section. |

### Which cells are worth adding

| Before teaching… | Normal comparator that would help most |
| --- | --- |
| Inflammation in stomach or bowel | Give the lamina propria a recognisable background of lymphocytes and plasma cells and add sparse, appropriately distributed intraepithelial lymphocytes. Vary villus height and goblet density by region. Retain the existing Paneth cells, Brunner glands and Peyer patches. Include the submucosal plexus for enteric neuropathy. |
| Glomerular disease | Tie nuclei to individual capillary loops and mesangial areas. Establish the vascular pole, macula densa and juxtaglomerular apparatus. Show a papilla entering a minor calyx for obstructive disease. |
| Alveolar injury | Place occasional cuboidal type II cells at septal corners and show flattened lining and capillary profiles. There are already red cells and macrophages. Keep the air spaces mostly empty. |
| Marrow or lymphoid disease | Organise marrow around sinusoids and haematopoietic islands. Give trabeculae a quieter lining with intermittent osteoblasts and occasional osteoclasts. Improve nodal sinus histiocytes, splenic periarteriolar sheaths, cords and sinuses. The three illustrated white cell patterns omit monocytes and basophils. Platelets would be most useful in a dedicated blood field. |
| Gland or skin lesions | Add pancreatic centroacinar cells, myoepithelial support around appropriate acini and a distinct two-layer eccrine duct. Give ceruminous glands an apocrine appearance. Show hepatic macrophages cautiously where morphology supports the interpretation. |

**Keep the default readout selective.** A reader can locate a goblet cell or a megakaryocyte on H&E. Routine H&E alone does not reliably identify the hormone of an individual islet cell, every thyroid C cell, Merkel cell, Langerhans cell or glial subtype. Use a separate explanatory overlay or a relevant stain if that distinction becomes the point of a case.

## Navigation and zoom

* **Fit and objectives.** At 1280 × 720 with the panel open, the centre of the screen can be 505 mm to the left of the coronal midline, off the slide. Pressing an objective from Fit now starts on a pancreatic islet, sagittal myocardium or the pons, depending on the slide. A pan, a point chosen with the mouse or a tour destination takes precedence. [Compare the first 10× view with the panel open](review-objective.webp).
* **Changing direction.** Successive zoom keys build on the intended destination even during a flight. Fit survives panel changes and resizing. Previous wraps from launch to the last stop. Space activates a focused control. The last tour button remains reachable on short touch screens.
* **Large screens.** At 6,144 × 3,840 device pixels the cortical layers stop could require 888 visible tiles for a plan holding 675. In that situation the viewer uses one coarser level for the field. This trades a little fine detail for consistent resolution without raising the cache limit.
* **Tour density.** All 15 searched targets land on the requested label at the search power and 0.5 µm per pixel. Of 277 stops, 28 were flagged for a lumen at centre or more than 60% lumen or glass. The four over 60% are the nasal vestibule, fungiform papilla, seminal vesicle and cervical cord. Their empty space shows a surface, folds or roots. Keep that context, and make any future case tour short and separate from the atlas.
* **Residual colour changes.** The renal medulla near (85, 750) mm is the most useful next target. At 12,000 fixed points in a 1.6 mm field, mean green fell from 185.9 to 178.4 between 16 and 8 µm per pixel. Narrow fascia, gastric glands and small nodes also appear in the zoom audit. Compare the whole field as well as points selected by organ before adjusting a tone. At an edge, the coarse pixel legitimately includes other tissues.

## Cost and checks

**Finding tissue.** The renderer now looks first at organs in the relevant 32 mm strip and its neighbour. The list preserves drawing order and both anatomies. A tile taller than 32 mm uses the full list. In a separate comparison against the full search, 60,000 queries agreed exactly, including probes along strip boundaries. This primarily helps cursor identification and tour searches.

In four alternating rounds of 30,000 point probes per plane, median processor time in µs per probe went from 46.66 to 12.66 coronal, 16.41 to 9.15 sagittal and 5.12 to 4.84 transverse. Absolute times varied substantially with machine load. In another run the coronal measurement was 19.58 to 5.01 µs. The gain in a whole rendered tile is much smaller because it looks up candidate organs only once.

**Drawing tissue.** Three rounds at ten tour stops per plane gave the following median changes in processor time. Positive numbers mean slower drawing. Individual rounds varied substantially on the shared host. Treat small differences as inconclusive, including the possible transverse slowdown.

| Plane | 1 µm/px | 4 µm/px | 20 µm/px | 65 µm/px |
| --- | ---: | ---: | ---: | ---: |
| Coronal, female | −3% | −3% | −3% | −4% |
| Sagittal, male | −2% | −2% | −1% | −3% |
| Transverse | +3% | +2% | +2% | +2% |

The first coronal timing pass preceded the final leaflet adjustments. A separate interleaved check on the complete build at nine coronal tour fields found medians within 1% at all four powers. The same interleaved check on the transverse slide measured +5%, +7%, +1% and +1%. Recheck on an idle machine before drawing conclusions about small changes. Some individual fields have a more obvious cost.

| Example | Before → after, ms per 64 × 64 tile at 1 µm per pixel | Interpretation |
| --- | ---: | --- |
| Inferior vena cava stop | 2.39 → 4.04 | The new field includes three layers of the wall in place of a field of blood. |
| Prostatic apex | 5.68 → 5.65 | This crowded junction was already expensive. |
| Bulb | 4.29 → 2.64 | The two overlapping sections now share the lining. |
| Fossa navicularis | 1.59 → 2.30 | The squamous lining now has differentiated layers. |
| Meatus, posterior lip | 4.71 → 4.01 | The centre of this view has changed from a cap of tissue to the edge of the opening. |

**Setting up each plane.** Median wall times to first sample in this run were 3,578 → 3,334 ms coronal, 893 → 1,249 ms sagittal and 144 → 118 ms transverse. Setup is sensitive to concurrent work. Even a separate reference-against-itself run gave 1,075 → 1,475 ms sagittal. Retained typed arrays were unchanged to 0.1 MiB at 123.3, 56.8 and 1.8 MiB respectively.

The page grew from 682,761 to 687,621 bytes, or about 264 to 266 KB compressed. The comparison plates are separate from the viewer. Each worker can retain about 182 MiB of typed arrays after visiting every plane. Three workers can therefore hold about 546 MiB before the tile cache, graphics and JavaScript objects. The index adds small lists of references per worker. Test sustained switching on a physical phone before adding large case-specific grids. Chromium at phone dimensions exercises layout and controls but cannot establish a phone's memory limit.

**Checks against the reference.** The source and built engines agreed on 1,644 tiles. Random sampling covered 1,716,000 positions. All 103,228 regional tiles passed. The tile test compared 764,800 pixels and repeated 114,400 queries with no mismatches. On the 7,239,612-point comparison grid at 2, 33 and 260 µm per pixel, 195 changes of organ were confined to valve attachments and the male urethral outlet region. The transverse slide was unchanged at all three resolutions. Rare junctions still need direct inspection.

With two real workers in Chromium the 1280 × 720 and 390 × 844 views both reached the same leukocyte. With animation enabled, wheel and double-click zoom retained the selected point. Switching from the ventral horn to the sagittal cord and back to coronal blood produced the correct labels with no missing visible tiles. Separate browser checks exercised delayed replies, the overview, a blocked worker and the 6K tile budget.

The checks include 160 covering probes, continuity of the urethra, the venous inlets and valve insertions, bronchiolar nuclear profiles and 20 additional regional scripts. Two old checks needed attention. The ventricular wall probe now sits just above the attached tricuspid leaflet. The ankle seam check now uses 4 µm per pixel, where collagen texture is retained and fine stain grain has faded. Reintroducing the original seam in isolation still failed the test on both sides.

**Reproduce the checks** from the repository root with Node, Playwright and Chromium. Set `CHROME` to the browser executable if needed.

```sh
node tools/ref.js 6bdd11c
node tools/check.js --full
node tools/lookup.js --time
node tools/texture.js --ref
node tools/time.js tour 0 0
node tools/time.js tour 1 1
node tools/time.js tour 2 0
node tools/time.js 0 0 "thyroid 20 270" "cava -23.9 650 -4.25 650"
node tools/time.js 1 1 "apex -48.675 905.805" "bulb -70.28 912.47" "fossa -93.02 975" "meatus -93.8 997.92"
```

## First pathology case

1. Make the existing thyroid focus optional. Allow switching between the lesion and normal follicles at the same coordinates and magnification. Keep a case entry point so the surprise remains discoverable. Whether to reveal the diagnosis immediately is a teaching choice.
2. Give each case its own tile, overview, label and tour lookup state. Ignore late worker replies for a different case. Reuse the normal anatomy grids and only recompute what can change. Check both directions while zooming, on the next tour stop and with workers unavailable.
3. At low power require a believable distribution and interface with adjacent normal tissue. At intermediate power follow the papillae and vessels. At high power verify overlap, grooves and intact nuclear margins. Check that reverting to normal restores both the original tissue and its readout.
4. Before generalising, try a diffuse process and one that crosses a tissue boundary. These exercise different parts of the model. Add missing normal cell populations as each case needs them.
