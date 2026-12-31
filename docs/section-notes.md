# Section notes and open questions

These notes record decisions, limitations and places worth inspecting again when changing a particular section. Use the [contributor guide](../CLAUDE.md) for current instructions and the [engine notes](engine-notes.md) for shared rendering rules. Coordinates are in millimetres. Commands and paths start at the repository root.

Read the relevant section before moving anatomy. Recheck earlier observations on the current slide. Update or remove resolved items in the same pull request and preserve the reasons for deliberate choices. Timings below are historical observations from particular machines.

## Earlier review findings

The reviews of [#71](https://github.com/drdoubleb/histosapiens/pull/71) and [#72](https://github.com/drdoubleb/histosapiens/pull/72) flagged nipple duct openings, hair shafts ending at the surface and slit lines at low power. Inspect the affected field again before assuming an earlier limitation still applies.

- In the sagittal nasopharynx inspect the squamous to respiratory junction for the straight boundary previously also seen in the nasal vestibule.
- Earlier timings were slower at 1 to 4 µm per pixel than before #71 and #72, mostly from tissue they added. The measured increases were hairline (76.3, 98) 15 to 20% at 1 µm (plain dermis where a follicle was), axilla (172.2, 398.3) 20 to 35% (the apocrine glands), breast (sagittal female -105, 428) and duodenum (-48, 693) 3 to 9% with the same work per sample. The wall joins of the fix-up cost about 25% at 1 µm at the papilla and 20% at the bladder fold by the neck (sagittal -51.4, 887.9).

## Abdominal vessels and breast

- Where the left renal vein's mouth on the vena cava lies in front of the right renal artery's mouth on the aorta, a tab of aortic wall shows below the vein at (-1.5, 749.5) in a 5 mm field. This is a consequence of the overlap.
- Each of the five projected lactiferous ducts now reaches a distinct lobule. Their tips share a rotated or reflected branching outline. After changing the lobule lattice, check all five connections with `node tools/mammary.js`.
- Toward the chest wall the sheets of collagen taper off over 2.5 mm (`brBack` in `brFat`), so the breast ends in whole fat cells. `brWhole` leaves out a lobule or duct that would reach the back or the dermis. `tests/breast.js` walks along this edge at two powers.
- `buUnit` finds the lobule or duct nearest a point and keeps the last 64 of them until the case, stain, sex or plane changes. What it keeps for one must follow from the unit and the case alone.
- Round the triple-negative carcinoma, tissue is drawn from the place where it used to lie (`tnBack`). It is pushed 1.18 mm at the border and not at all beyond 3.4 mm. A cell there has to be judged by where its middle lies now, which `tnNow` finds.
- The front of the two spiculated carcinomas goes round whole fat cells where the breast has fat, and is a smooth line through collagen. Fat is trapped only where there was fat. An acinus that the front would cross is gone (`idcSpares`), and the stroma of a lobule turns fibrous within 150 µm of it.
- The files of lobular carcinoma follow the fibers of the normal collagen (`ilcCourse`) from starting places 31 µm apart, so they turn wherever the collagen turns. `ilcCrowd` sets how many there are, from broad noise and from bands drawn out along the fibers (`ilcBand`). Another noise decides whether they are long, short and scattered or two abreast. Where files meet, the one with the higher rank keeps its cells (`ilcSettle`), whichever is drawn first. The rings follow the outline of the duct or lobule. A cell stands only where there is collagen all round it. In fat, the seams between adipocytes open by up to 11 µm, and an adipocyte that would be left as a remnant is gone as a whole.

## Hepatic plates

In the [coronal and sagittal liver](hepatic-plates.webp), the branching sinusoid defines the space available to a hepatocyte. Keep the vessel open at branch points when placing single or paired nuclei. An endothelial nucleus follows the wall and an occasional probable Kupffer cell bulges into the lumen. The [perisinusoidal deposits](pathology/perisinusoidal-amyloid.webp) make interruptions conspicuous. Inspect (−109.133, 628.628) and (−80.193, 620.012) in H&E, Congo red and polarized light. The sinusoid test also covers the sagittal liver at (−55, 544).

- The [edge of a portal tract](portal-tract.webp) is a smooth outline (`tractFrom`), scalloped by the hepatocytes that touch it (`plateScallop`). `livClose` ends each sinusoid behind the limiting plate. Compare the tract at (−91.707, 587.506) with its neighbors, because the profile of a tract varies with the place where the plane cuts it.
- The medical liver cases, the four masses at (−93.5, 578.5) and the perihilar carcinoma at (−33.3, 639.5) belong to the coronal section. In the sagittal section the liver keeps its lobules in the medical cases and changes with them, and none of the masses appears.
- `hepaticWiden` opens the intrahepatic ducts above the stricture of the perihilar carcinoma. The wall thins as they widen. It returns 0 for every other case, and `tools/hepatic.js` checks the ducts in Normal.
- The nerve of the perihilar carcinoma at (−36.42, 641.35) lies in fat that has no nerve in Normal.

## Hand and wrist

The following limb notes describe the coronal section. The left side mirrors the right, so each location has a counterpart at the opposite x coordinate.

- The lunate and trapezoid meet another bone within 3 mm all the way round. The seam of the coordinate along their surface (`hEnds` in `src/06b_hand.js`) falls in cartilage at (258.05, 804.15) and (277.51, 831.29). The trapezoid may show cells changing direction along a line there. The capitate now closes at (267.54, 832.19), in a gap of 3.46 mm beyond the cartilage.
- The hand includes seven intrinsic tendon slips and one proper palmar digital artery and nerve on the radial side of each middle finger. The long flexors and extensors, palmar arch, nails and remaining digital bundles are omitted. Interosseous ligaments use the neighbouring pair of bones within a carpal row and between adjacent metacarpal bases II to V. The patch beside the ulnar head belongs to the capsule.
- Compared with the plain muscle the hand replaced, the wrist drew more slowly by 60 to 90% at 1 to 20 µm per pixel (about 3.7 ms a tile, which is what the thyroid takes), and the palm by about 65% at 1 µm. Setting up the hands takes about 0.2 s and 6.6 MB.
- Longitudinal muscle now uses the measured far stain. `tools/detail.js` checks the thigh and hand. Cross-cut muscle has a separate renderer.

## Elbow

- The elbow requires wider arms (`widenArms` in `src/06c_elbow.js`). The width is about 70 mm across the upper arm, 66 just above the elbow, 71 at the epicondyles and 73 over the forearm’s muscle bellies, up from about 57. The change fades at the shoulder (y 440). The new distal outline takes over below the muscle bellies. The skin's pattern elsewhere is exactly as it was, but the arm's own skin, fat and muscle are wider. The coronal cut now shows parts of brachialis and triceps on the two sides of the lateral intermuscular septum. The radial nerve and its accompanying artery are shown in cross section. The biceps belly is anterior to the cut. Brachial vessels and the full plexus are omitted.
- Of the fossae only the coronoid is drawn (`EFO`, `eFossa` in `src/06c_elbow.js`), as a hollow closed all round with the anterior fat pad in it, on the reading that a plane through the middle of the trochlea passes in front of the thin plate between it and the olecranon fossa. The radial fossa is left out as too shallow for this plane, and the olecranon fossa and process lie behind it. If the owner reads the plane otherwise, the hollow is one entry in `EFO`.
- Under each collateral ligament the capsule fills what is left of the hollow that the ligament bridges (`ECP` in `src/06c_elbow.js`). Capsule and ligament together are 2.7 to 3.7 mm laterally and 2.2 to 3.8 mm medially.
- The capsule follows the separation of the two nearest bones (`hJoint`). On the humerus it runs a little above the joint line at each side and stops short of the fossae.
- The joint code (`hJoint`) works from the two nearest bones. At the lateral recess the capitulum, radial head and annular ligament are about equally near. The annular ligament (`thin`) counts only for points on its near side. The capsule recedes near a third bone only within 2 mm of it there (`rc1`, `rc0`). The elbow’s capsule has one thickness and a rounded outer edge (`uni`). In the hand the capsule uses a continuous collagen texture. Its extent still depends on the nearest bones.

## Carrying angle

- The elbow lies 8 mm nearer the trunk (`ACS` in `src/06_world.js`). The coronal forearm keeps its carrying angle through the wrist. `armLean` continues past the old cutoff, and `ulnaLean` takes out the extra lateral slope of the distal ulna. The wrist origin is (265, 799). `HRT` subtracts the third metacarpal’s angle in the palm from the angle of the forearm. Run `node tools/forearm.js` after building to check the rendered axes and hand landmarks on both sides. The thumbs reach about 356 mm from the midline on glass that extends to 370 mm.
- The side of each arm towards the trunk (out to 205 mm from the midline, y 470 to 740) has its wall drawn by an organ (`armWall`), so that its fat is as deep as before the arm moved. Tiles of that strip are 5 to 10% slower than they were at 1 to 4 µm per pixel (medial skin at the elbow 3.1 to 3.4 ms a tile) and up to 25% at low power, where a tile takes under a millisecond. A third sampler for those tiles, as `sampleS()` is for the hand, would take the cost away at the price of a third copy of `sample()`.
- The hand outline now takes over between y 692 and 700, where it coincides with the body outline. It starts tapering independently at y 720. `HPALM`, the pronator quadratus and the tendon of extensor carpi ulnaris are in the wrist frame. The upper arm still has the humerus up to 3 mm nearer the medial side of the arm at (205, 470).
- The joint and ligaments moved together without changing `ERO`. The humeral shaft leans 6.7° from square to the joint line and the forearm's shafts 4.5° the other way, each over the length where the bone widens (y 555 to 595, and 630 to 654). If the joint line should lie otherwise, turn `ERO` and the two rates in `ALB` together.
- The body wall’s unnamed muscle fibres are vertical in the upper arm. Starting at y 692 the distal forearm fibres turn gradually to follow the shafts (`handDeep`).

## Shoulder and hip

- The two bearing surfaces follow concentric arcs with a uniform 65 µm fluid cleft. The cartilage varies in thickness along the arc. `node tools/ball.js` checks the order of the layers across the joint and the width of the cleft.
- In this section the glenoid is about 30 mm tall. The scapular blade extends under supraspinatus and the ischium continues below the socket. Both are partial profiles. The section does not trace the whole scapula or the pelvic ring.
- The proximal femoral shaft moves laterally to give about 41 mm of femoral offset at a neck–shaft angle of 130°. The shift fades out above the knee. `node tools/ball.js` measures both on the slide, using the shaft at y 990 and 1050 mm.
- The costal face of the blade shows portions of subscapularis and serratus anterior. `node tools/ball.js` checks the clearance from ribs 1 and 2 and the order of these muscles along the shortest line to each rib.
- Supraspinatus is the only cuff muscle shown all the way to its insertion. The subscapularis tendon lies outside this section. The long head of biceps and the acromioclavicular disc are left out. The hip capsule is drawn as one layer without separate ligamentous thickenings.

## Foot and ankle

- The section passes through the talar body and posterior subtalar facet. The midfoot, metatarsals and toes lie anterior to the cut. A view along the arch would need a separate section. The Achilles insertion is posterior to this one.
- The deltoid ligament has deep tibiotalar and superficial tibiocalcaneal fibres here. The section shows the interosseous part of the distal tibiofibular syndesmosis and a single synovial fold under it. It simplifies the course of the tendons through the tunnel to closed cross sections. The plantar branches of the tibial nerve and the arterial bifurcation are omitted.
- The coronal cut catches the origin of the central band of the plantar aponeurosis on the medial calcaneal tubercle. Its bundles run forward out of the plane. Abductor hallucis and abductor digiti minimi are cut across. Quadratus plantae and flexor digitorum brevis are omitted. Flexor digitorum longus narrows into a tendon. The rest of the calf shows partial muscle profiles.
- The five tendons are cut across. Use signed distance for the collagen of the epitenon and outer sheath. Distance along a closed outline jumps from the perimeter to zero and leaves a seam at high power.
- `node tools/foot.js` checks the clearance of the shafts, the mortise and subtalar facet, the tarsal tunnel, the plantar origin and the heel pad. Keep the two receptor stops on the thick skin of the sole if its outline changes.

## Frontal bone and sphenoid

Sagittal section.

- The forehead, the bone round the frontal sinus and the orbital roof share one traced outline (`frB` in `src/07_sagittal.js`), which ends at the optic canal. `frontalBone` divides it at the sphenofrontal suture (x about -47) and names what lies behind that the sphenoid. `frontalBone` takes its depth from that outline and eases to the depth used by `skullFn` above the forehead (y 61.081). The body of the sphenoid has an outline of its own (`sph`), and `sphenoidBone` eases to the skull on the clivus (y 134). No canal or cell lies across the change of depth at either level. If the cranial cavity moves, choose them again. `tools/sinonasal.js` checks the order of the layers.
- `sph` gives way to the optic nerve’s sheath (`canal`), the orbit, the pituitary, the ethmoid (`ethmoidIn`), the pons, and the nasal lining by the thickness it is drawn with (`lining`). If the wall of the nose or nasopharynx changes in `gut.reg`, the bone follows. The brainstem's distances reach only 2 mm. Rounding against them before the other terms draws the whole outline in, so that term comes last.
- The sella and the dorsum stand away from the outline of the cranial cavity (`S.cavS`), so `sphenoidBone` carries its own dura and arachnoid. In front of the sella they ease over to the skull's between x -21 and -19.5.
- The upper surface of the diaphragma sellae is a curve (`top` in `src/07_sagittal.js`) laid over the outlines of the bone's dura and of the pituitary. If either moves, lay it again. The intercavernous sinuses and the channels of the basilar plexus are placed by hand within the dura.
- Longus capitis, rectus capitis anterior, longus colli and the retropharyngeal space stand last in the sagittal list. Their outlines run on under the pharynx, the bones and the mediastinal fat, so a change in any of those leaves no strip of wall. `tools/sinonasal.js` checks this.
- The model deliberately omits the cavernous sinuses and the posterior clinoid processes (to either side of this section), the ophthalmic artery (below and lateral to the nerve) and a suture with the occipital bone (fused in the adult).
- The skull goes by the outline of the cranial cavity (`S.cavS`) and the spine by the axis of its canal. They do not meet at the foramen magnum, so two small organs stand in front of both there (`basion` and `opisthion` in `src/05c_tissues_sagittal.js`), each with a curve of its own for the face of the dura. If the cavity, the first points of the spine (`cc`), the dens or the arch of the atlas move, lay these curves and `S.tip` again. `tools/spine.js` follows both rims.

## Arachnoid and pia

All three planes.

- One function draws the arachnoid everywhere (`arachnoidSheet` in `src/05u_tissues_arachnoid.js`). Distance along the sheet runs on from the skull into the canal. In the sagittal section `arF` and `arB` carry it over at y 157.5 in front and 158 behind. In the coronal section `foramenC` draws the side of the foramen magnum and `sacC` the sac below y 168. If the lining is moved, `tools/cord.js` finds a step or a gap.
- The two sides of the coronal sac cannot both agree with the skull, so on the left the count runs backwards for a stretch (`o.K`). A cell on a turning point is a mirror image of itself, not a cut one.
- `nx`, `ny` and `t` turn the cells of the strands. The skull passes fixed values that suit a level surface. On steep sides the nuclei still stand upright as the strands turn.
- `opticMouth` finds where the sheath of the optic nerve meets the skull and rounds the edge of the dura there (`OMR`). Distance along the arachnoid runs on from the skull round that edge into the sheath. The space closes behind the globe because `opticSac` falls below the pia. `tools/optic.js` follows all of it.
- `piaSheet` draws the pia of the cord, the brainstem and the brain and places its cells by position alone, so organs can hand over without a seam. It is asked from 5 µm below its deep face (`PIR`), because a glial cell there goes whole to one side. Whatever draws its own cells against that face (a case, for instance) has to leave out those that the pia would cut, by the depth of their centre. It stops where the cerebral peduncle runs into the cerebral white matter.
- `under` says what the pia lies on (cord, cerebrum, cerebellum or hippocampus). `piaUnder` repeats the lattice of the glial cells there and has to follow it if it changes. `tools/pia.js` counts the nuclei that are cut.
- The posterior median septum, the pia of the optic nerve and the sheaths of the nerve roots remain plain bands.
- At the side of the foramen magnum (13.3, 166 coronal) marrow of the occipital bone reaches the epidural fat without a cortex.

## Vessels of the cerebrum

Coronal and sagittal sections.

- `src/05w_tissues_leptomeninges.js` places the arteries and veins of the subarachnoid space (`lmSite`, `lmStands`), and `src/05w_tissues_cortical_vessels.js` those that enter the cortex (`pvSite`, `pvStands`). Everything follows from the outline of the pia. If a gyrus moves, its vessels move with it, so check the findings that name one: the artery at (42.04, 35.09) and the arteriole at (53.45, 42.05) in amyloid angiopathy, the clotted vein at (-30.92, 15.25) and the arteriole at (-45.05, 25.8) in the sagittal section.
- `lmFind` and `pvFind` give the distance to the nearest vessel and leave its slot in `lmN` and `pvN`. Ask them at the middle of a cell to keep it clear of a wall. They keep short lists for squares of 320 and 210 µm, so a point costs little. The arterioles of the deep nuclei (`m` 3) stand on the same lattice, wherever a whole one fits into the thalamus, pallidum, putamen or caudate (`pvDeep`).
- Neurons and glia keep clear of the vessels of the cortex and of the space around them (`pvClear`). That space is uneven, and a case can widen it or thicken the wall into it, so `pvEdge` gives its edge as the open case draws it.
- Organs that border on the fluid stand in `S.lmC` (coronal) and `S.lmS` (sagittal), each with how far it reaches beyond its outline. Add a new one there, or vessels will be drawn against it.
- No vessels are drawn around the brainstem and cerebellum or in the cisterns at the base (`lmHere`). The tests of these spaces treat strands and vessels as part of the fluid (`space` in `tools/lib.js`).

## Substantia nigra and locus coeruleus

All three sections.

- `snPlace` in `src/05w_tissues_nigra.js` says what lies at a point, from reticulata (1) to compacta (2), or the locus coeruleus (3). Neurons group around centers a few hundred micrometers apart. The sagittal section shows both nuclei projected from beside the midline.
- The far tones (`SFH`, `SFE`, `SFY`, `SFK`) were measured for this density. If neurons are added or lost in Normal, measure them again.

## Vermis, tentorium and quadrigeminal cistern

Sagittal section.

- The tentorium falls at about 38° from below the splenium to the confluence and the straight sinus is about 50 mm long. Adult ranges are 27 to 52° and 40 to 70 mm. `tools/cerebellum.js` measures both and checks the layers from the occipital lobe down to the folia. `tools/diencephalon.js` keeps the cistern between 2 and 6.5 mm deep behind the colliculi. An earlier version had a nearly level tentorium, a low vermis and a cistern as tall as the midbrain and pons. Compare the proportions of a new space with a real midsagittal section before drawing its details.
- If the outline of the vermis (`vermis` in `src/07_sagittal.js`) or a fissure changes, all folds and Purkinje cells move, because they are laid out from the topmost point. Then look again at the margin of the medulloblastoma (52.82, 123.55), the folds beside it and the extension into the fourth ventricle (27.58, 121.55). See `tools/cerebellum.js` and `tools/medulloblastoma.js`.
- The clival surface follows the dorsum independently of the pons. The basilar plexus lies within its dura. The artery sits in front of the pons, drawn before the sphenoid because that renderer supplies some of the surrounding fluid. If the pons moves, check the prepontine space for a second rim of bone from the underlying skull outline. `tools/sinonasal.js` follows this gap in both anatomies.
- The lower border of the cerebrum (`cer`) follows the tentorium with fluid between. If one moves, move the other.
- The colliculi together span about 13 mm vertically. The vermis spans about 54.5 mm. Its lower border allows 9 to 11 mm of fluid down to the dura beneath its middle. Shortening it further in isolation would enlarge that space.
- The lower roof of the fourth ventricle clips the tela. Its free edge borders the foramen of Magendie. Keep the outlet open through the ependyma as well as the tela. Measure from the ventricular lining towards the lumen (`plexusDepth` with `inward`) to keep the plexus attached. The obex meets the central canal at y 139.5 in both `brainstemS` and the fourth ventricle.
- The cistern is cut into the cerebrum like a sulcus. It stands last in `scl`, so that `scl[3]` stays the calcarine sulcus. The front of `cistern` runs hidden beneath the organs that border it. If one of them moves, `tools/diencephalon.js` finds bare tissue or a closed passage.
- The lower cleft can stay narrow while the space above the gland grows too large. `tools/brainstem.js` separately checks the tectum–splenium span, about 12 mm including tissue and vessels. For imaging comparisons see [the CNS guide](cns/README.md).
- `crest` guides both the callosum and its sulcus. `lined` adds pia to free faces and skips the callosal margin covered by the fornix. The septum tapers where the two meet. Earlier patches of white matter left a sharp notch above the tela.
- `roof3` guides the third ventricle, tela and choroid plexus together. The paired columns of the fornix turn out of the plane behind the anterior commissure. Extending them under the ventricle can leave a detached strip in the hypothalamus.
- The outline of the great cerebral vein continues as the lumen of the straight sinus. `tools/galen.js` follows the blood, endothelium and wall. The paired internal cerebral veins, quadrigeminal arteries and trochlear nerves are omitted.

## Cochlea

Coronal section.

- `COS` in `src/05e_tissues_ear.js` holds for each of the five profiles its place, the widths of the basilar membrane and the bridge, the height of the reticular lamina and the thickness of the membrane. The widths follow table 1 of Raufer and colleagues (2020), read at the distance from the base at which each profile lies. `node tools/ear.js` measures them on the slide.
- All parts of the partition are placed by `u`, the distance outwards from the habenula. The far tones of the organ of Corti (`OCZ`) are area means of each stretch over all five profiles. Measure them again if a cell changes size.
- The modiolus is compact bone, although it is porous in life. The spiral ganglion and the canals cut some Haversian canals of the temporal bone at their edges.

## Spine and limb sections

- The sagittal section passes between the paired facets and sacroiliac joints. The sacrum shows small residual central lines within continuous bone. Keep the 46 endplate contacts covered by `tools/spine.js`.
- The coronal cut passes behind the patella, rectus femoris and quadriceps tendon. The distal iliotibial tract leaves the plane. The two bearing compartments of the knee and the smaller proximal tibiofibular joint have separate checks in `tools/knee.js`.
- The [synovial folds and fat pad](pathology/synovium.webp) have a thin intima over loose vascular stroma. The side folds turn into the recess above each meniscus and leave fluid beside the articular cartilage. Centrally, the lining rounds the end of the fat pad between the condyles. The [crystal arthritis comparison](pathology/README.md#pseudogout) shows how a tophus or acute inflammation changes the medial recess.
- The [meniscal free edges](pathology/meniscus.webp) follow the gap between the two cartilage surfaces. Check the medial tip near (75.52, 1265.52), the lateral tip near (122.2, 1265.7) and the upper attachment near (67.52, 1260.58). Follow the capsular collagen into the vascular rim and watch the lobules of fat above it as the view crosses 30 µm per pixel.
- [Rheumatoid arthritis](pathology/README.md#rheumatoid-arthritis) affects both knees, with deeper marginal erosions on the left and central cartilage preserved. The same left knee in OA shows severe medial wear. The [rheumatoid nodule](pathology/README.md#both-knees-and-an-elbow-nodule) lifts the skin over the medial epicondyle of the left humerus. The olecranon lies posterior to the cut.
- The [psoriatic plaques](pathology/README.md#plaque-psoriasis) lie on the lateral skin of both knees and the left elbow. The cut misses the skin directly over the patella and olecranon. [Eczema](pathology/README.md#eczema-spongiotic-dermatitis) uses the same left knee field. Check the follicular openings near (147.17, 1258.87) and (147.1, 1260.74). The first passes through the shaft and the second grazes the canal.
- Both knees are spared by the arthritis in the psoriasis case. The [left index finger](pathology/README.md#psoriatic-arthritis) shows the collateral ligament attachment of the distal interphalangeal joint. The extensor tendon and nail unit are dorsal to this cut.
- Oblique osteons follow a representative lean in each major shaft. Bone ends and short bones mostly retain round profiles. Individual perforating vessels between osteons are omitted. The spindle represents three intrafusal fibres in one longitudinal cut. Its fine sensory endings are omitted.

## Hair

`src/05x_tissues_hair.js` settles what stands in each slot of a row of follicles. The kinds and their measures are the lists beginning `HK` there and in `src/03_tissues_basic.js`. `hairZones` in `src/06_world.js` and `src/07_sagittal.js` says which kind grows where and how many body hairs stand at a place. [Compare the sites](skin/README.md#hair-by-site-and-sex).

- Androgens make fine hairs coarse and add no follicles, so the number is the same in both sexes at each site. A second, finer row (`HKU`, `HKV`) stands between coarse hairs and keeps it so. Change the share of coarse hairs to alter one sex, not the number.
- Density follows the published order: scalp and face, then upper arm, back, chest, forearm, thigh and leg. The counts of Otberg and colleagues (2004), as later reviews quote them, fall more than tenfold from the forehead to the thigh. The slide falls about sixfold, because sections of the scalp and face have room for no more follicles and a leg with one hair in 2 cm would show too little.
- Each follicle is drawn in a straight frame set at its opening (fields 35 to 41 of `hairRec`), however the skin curves. Where a part has an outline of its own but the body's list of hairs, such as the hand, the follicle follows the skin instead (`hqO`).
- Stops, labels and tests point at some follicles. `HPIN` keeps those as plain textbook cuts: in the plane, straight and growing. `HBARE` leaves a slot empty where a follicle would cover a finding. When a case moves onto hairy skin, look for follicles cut off at its edge. The skin of the ovarian teratoma draws its hairs from the same rows, and two of its findings point at one follicle and its gland.
- The lobes of a sebaceous gland (`SBL`) meet along seams. `sebSpot` says what lies at a place in the gland, and `sebWhole` whether a nucleus of the dark rim has room there. Its answer follows from the number of the nucleus, never from the pixel, or the nucleus is cut. A gland is placed so that `sebTurn` keeps its lobes off the sheath of its own hair and `sebUnder` keeps them below the epidermis.
- The nipple and areola have sebaceous glands without a hair (`bare` in the zones of that outline). Their canal ends just below the duct.
- `node tools/tests/hair-rows.js` checks every follicle in both planes and sexes: none may run into another, into bone, into the epidermis or out of the search window, and hairs must point down the body. It also counts them by site. After changing the size or number of follicles, measure their share of the dermis again (`HKHF`, `HKHG`, and `HKFF` for the fat), because the low-power tone depends on it.

## Scalp

`src/06k_scalp.js` holds the outline of the head and the layers under the fat. [See them on the slide](skin/README.md#the-layers-of-the-scalp).

- The outlines were first drawn too close to the skull, and behind the vertex inside it. `SCC` (coronal) and `SCS` (sagittal) say how far each stretch has since been moved out. The count along the skin runs as before (`keepCount`), so every hair, label and lesion beyond the head stays where it was. After changing a table, look for corners at the nape, brow and ear.
- The coronal skin within 10 mm of the vertex has not moved, because the scalp stops, the labels of the hair and alopecia areata are there. The scalp is 4.6 mm thick at that vertex and 4.1 mm to either side of it. Farther out it reaches 6 mm.
- `scalpAt` gives the layers at a place, measured from the outer table of the skull (`S.tabC`, `S.tabS`). Beyond the scalp the wall of the rest of the body takes over: at the neck, the ears and the brow.
- The scalp's muscles are the frontalis in the sagittal section and the temporalis in the coronal one. The section passes between the two bellies of the occipitalis. The larger vessels of the scalp are not drawn.
- `node tools/tests/scalp.js` measures the thickness, the bone and the order of the layers along the vault in both planes, and the tone of each layer from 0.5 to 48 µm per pixel. The far tones are measured (`SLT` and the last line of `scalpCol`). Measure them again after changing a texture.

## Squamous tumors and keratoacanthoma

- Compare the [tongue](pathology/README.md#squamous-cell-carcinoma-of-the-tongue), [vocal fold](pathology/README.md#squamous-cell-carcinoma-of-the-larynx), [skin](pathology/README.md#squamous-cell-carcinoma-of-the-skin) and [keratoacanthomas](pathology/README.md#keratoacanthoma) when changing the shared cells. The tongue, vocal fold and keratoacanthoma use `keratinSheets` in `src/08scc.js`. Skin SCC has a separate surface texture in `src/08scc_skin.js`. Inspect short clefts, variation in sheet thickness and retained nuclei where appropriate. Check both the mature and involuting craters.
- Compare the true fold at the same coordinates in Normal, Early and Advanced. Follow the ligament, vocalis and paraglottic space. The coronal section shows several fronts of invasion and cannot show the full extent along the cord. Keep the surface comparison aligned when modifying one stage.
- `node tools/scc.js` checks architecture in all five cases. Use the [focused checks](../CLAUDE.md#the-loop) as well, and inspect the transitions in the working page.

## Histiocytic neoplasms

Coronal cases `lch`, `ecd` and `rdd`.

- Tiles in the lesions take 3.7 to 5.8 ms at 1 µm per pixel and 5.7 to 8.4 ms at 4 µm, against 2.8 to 3.4 ms for the thyroid. The cost falls only on an open case. The heaviest are the two edges of the skull lesion, where bone, marrow and infiltrate meet. Collagen is drawn only where the cells leave it in view.
- Neighbouring levels differ by up to about 3 units of green, at 4 µm per pixel in the skin of ECD, where the vacuoles come in, and between 2 and 0.5 µm in the immunostains.
- In the skull lesion the tables, the trabeculae and the infiltrate each have a front of their own (`lskTable`, `lskPlate` and `lskFront` in `src/08histio_bone.js`), all read from one level `lskLevel`. A Haversian canal, a megakaryocyte or an osteoclast stays or goes whole. `lskSite` settles once for each patch of the native marrow whether it stays, and a fat cell that has lost a neighbour to the infiltrate is drawn round by the lesion (`lskFat`), because the native one is flat on that side. The trabeculae come from the native bone (`trabN`), so a spicule always continues a trabecula of the normal skull.
- CD1a fills the cytoplasm of the Langerhans cells as well as the membrane, at the owner’s request. Keep it.
- The nodes grow over the sternocleidomastoid by their order in the list, as every mass does here. The muscle is not displaced. The outline of the neck is the normal one.
- The jaw, pituitary stalk, lungs, heart and orbits are left normal in all three cases. There is no sagittal or transverse lesion.

## Graves disease, the follicular variant and aplastic anemia

Coronal case `fvptc`, and `graves` and `aplastic` in the coronal and sagittal sections.

- In `src/08graves.js`, `grvSurface` gives the distance above the nearest basement membrane. Nuclei, vessels, stromal cells and vacuoles each ask for it at their own center. What is kept for a site has to depend on that site alone.
- A nucleus settles toward the base from its place on the lattice. The loop that draws it looks two sites away, so `grvSeed` turns down any that would settle farther. Without that limit some nuclei are cut along a straight line.
- The goiter pushes the carotid sheath, jugular vein and vagus outward in the coronal section. The jugular vein and the subcutaneous fat give way. In the sagittal section the skin moves forward 2.1 mm and the fat behind it thins. The trachea, bones, globe, optic nerve and ends of both rectus muscles stay in place. `tools/tests/graves.js` measures all of these.
- `gravesRectus` counts the fibers and the septa across the whole thickness of the muscle, so both spread apart in the belly and match Normal near either end. `grvInset` leaves out any cell that the muscle’s outline or the optic nerve would cut. The inner face that the muscle had before it swelled now lies inside the belly and must not count as an outline (`grvFace`).
- `fvptc` uses the nodule, capsule and tongue of invasion of `ftc` (`ftcPrimary` in `src/08f_follicular.js`). A change to that outline moves both, and the matched findings depend on it. The bone deposits and the tumor in the vein belong to `ftc` alone. Both share the wall of the capsular vein (`ftcVeinWall`). Its muscle cells lie singly and in loose bundles, because a ring of evenly spaced nuclei looks artificial.
- Aplastic marrow replaces red marrow wherever it occurs and leaves yellow marrow and bone alone. About 10% of the marrow in C2, a rib, the ilium and L3 is not fat. Normal has 52 to 55% and AML 83 to 85%. Normal marrow has no modeled T cells, so do not use Normal as a control for CD3.
- Tiles in the goiter take 5.6 to 9.1 ms from 1 to 64 µm per pixel, about three times the normal thyroid. The heaviest is 2 µm, where every nucleus in view has to find its place. The eye muscles take 1.6 to 4.5 ms, up to twice the normal muscle, the follicular variant 1.7 to 4.1 ms and aplastic marrow 2.2 to 2.8 ms. The cost falls only on an open case.
- The cases leave out proptosis, dermopathy, bleeding, infection and any effect of treatment.

## Medical kidney disease

`mcd`, `fsgs`, `membranous`, `iga-nephropathy`, `diabetic-nephropathy`, `pign`, `mpgn` and `crescentic` form the group `glomerular`, `ati` and `ain` the group `tubules`. `lupus` and `amyloid` use the same tufts. The rules for the layout are in the [engine notes](engine-notes.md#glomerular-tufts).

- **One corpuscle carries the comparison.** The guided fields lie in the corpuscle at (-100.377, 752.146), lattice cell (-155, 1157) in `tfShowI` and `tfShowJ`. It always has a scar in FSGS and nodules in diabetic nephropathy. The wall at (-100.4297, 752.0986) is open in every case and carries a hump in `pign`. After a change to a rule or a seed, look at every finding again and at the points to click on.
- **What the light microscope may not show.** Minimal change disease must match Normal pixel for pixel on every stain except EM. The test holds it to that.
- **FSGS.** `spared` leaves 58% of the tufts normal by light microscopy. All of them have effaced feet, as in the primary form.
- **Tubules.** `tubScale` shrinks each profile about its seed and `tubGap` measures the space that opens. Severity follows `tubLoad`, so whole groups of tubules are spared. Each tubule has its own share of shed cells and of lymphocytes in its lining. `tubFit` places the nuclei along the outline at their true size, however small the tubule is drawn, and `tubRoom` finds how large a cell or capillary fits between the tubules. The outlines are bent. `unbend` finds where a nucleus lies on the section, so that a long one stays straight and none is cut beside a corpuscle. The glomeruli, medulla and large vessels stay normal.
- **Crescents.** `src/08gn_crescent.js` gives a tuft a crescent in `T.cres` (direction, half its angle and thickness) and breaks in `T.gaps`. `tuftSettle` takes the room that is left, so the loops are pushed together and none is cut. The guided corpuscle always has the same crescent. Its breaks lie at (-100.3393, 752.1948), (-100.3419, 752.1951), (-100.3665, 752.1932) and (-100.405, 752.1887). `tubMode` 3 adds red cell casts and a sparse infiltrate.
- **MPGN.** `split` in the rule stands for a second membrane beneath the endothelium. Its distance from the first comes from `tuftInner`, on silver and PAS as on EM. The guided loop and its neighbors are held in place, so that the wall stays in the field.
- **Corpuscles are sparse.** The lattice has one site in 650 µm, fewer than in life. A denser lattice would move every guided field in the kidney.
- **Seats.** `renalSeat` in `src/04d_tissues_renal_vessels.js` settles once for each site what stands there: a corpuscle, an artery with or without a vein, or nothing. It also decides whether there is room beside the medulla, the sinus and the capsule, so that nothing is cut by a border that runs through the site. An arcuate artery needs to lie within 470 µm of the medulla. `raFind` measures the distance to an artery and its vein.
- **Not modeled.** Fibrous crescents, ANCA vasculitis on its own, chronic changes in the glomerular diseases, protein droplets in the tubules, IgM, C1q, kappa and lambda in the tuft, and the ultrastructure of anything outside the tuft. Amyloid has no PAS or silver.
- **Micrographs.** Dimensions follow published measurements: a membrane of [300 to 350 nm](https://pmc.ncbi.nlm.nih.gov/articles/PMC6121820/), feet of [429 ± 49 nm and 1.5 slits per micrometer in donors](https://pmc.ncbi.nlm.nih.gov/articles/PMC3472108/), and [779 ± 198 nm for the membrane in diabetic kidney disease](https://pmc.ncbi.nlm.nih.gov/articles/PMC8071659/).

## Hypertension

`nephrosclerosis`, `hypertensive-heart` and `hypertensive-brain` are cases of their own. `hypertension` combines them with `athero`. Each member leaves the organs of the others alone, and `tools/tests/hypertension.js` holds them to that.

- **Kidney.** `tubMode` 4. `hnScars` walks round the outline of a kidney once and lists its scars, wedges with their base at the capsule. `hnLoad` tells how scarred a place is. From it follow the fate of each corpuscle (`hnFate`), of each tubule (`hnTubule`) and the small solid glomeruli that stand close together in a scar (`hnStands`). The dip of the capsule (`hnDip`) enters through `kidney`, where the fat outside draws whatever lies above the sunken surface. The guided corpuscle is spared and a little larger than in Normal.
- **Malignant hypertension.** `tubMode` 5, a case of its own that is paired with `nephrosclerosis` and not part of `hypertension`, because both change the same vessels. `mhForm` settles what becomes of an artery: layered, swollen or clotted. `mhIntima` draws the first two. The number of layers and the cells in each follow from the mean thickness of the intima and not from its thickness in one direction, so that every nucleus is whole. `mhBlood` places the hemorrhages, and `castKind` and `mhSpill` fill the tubules and the tissue there. `TUFT_RULES` holds the clotted and the collapsed tufts.
- **Collagen between tubules** follows the contour lines of a field, the distance from the nearest tubule, vessel or glomerulus plus smooth noise (`hnStrand`). Two crossing sets of stripes looked like a weave.
- **A rule may overwrite the registers of the lattice.** `hnTubule` looks up other lattices. A caller has to keep `vI`, `vJ`, `vDx` and `vDy` before it asks such a rule for the first time (see `tubDeep`).
- **Heart.** `lvWall` moves the lining of the left ventricle inwards. The grid of the outline knows distances only 2 mm inside it, so farther in the distance comes from the oval itself. `lvField` gives the territory of the left ventricle, and a thin septum hides the change from wide to normal fibers. The papillary muscles keep their size.
- **Brain.** The hemorrhage works like that of amyloid angiopathy, but the deep nuclei are organs of their own. `dhBehind` draws whatever lay at a place before it was displaced. The arterioles of the deep nuclei are the fourth kind of place (`m` 3) in `pvSite`. Neurons and glia keep clear of them through `dgClear`.
- **Not modeled.** Microaneurysms, arteries within the heart muscle and the fibrosis around them, blood in the ventricles, hemorrhages in the pons and cerebellum, and any change in the sagittal and transverse sections.

## Skeletal muscle and its disorders

Transverse cases `polymyositis`, `dermatomyositis`, `ibm`, `mitochondrial-myopathy`, `dmd` and `neurogenic-atrophy`. `dermatomyositis` also has coronal findings.

- **Lengthwise muscle.** `muscleRow` in `src/03_tissues_basic.js` counts fibers in a coordinate in which all are evenly wide. A septum lies on the border between two fibers and pushes both sides apart, so fiber numbers have to come from that coordinate, as they do for the tongue in `sccFibers`. Septa used to be drawn over the fibers and cut them. The owner asked for septa that are neither straight nor abrupt. Keep the tapering ends, the bends and the uneven width. The small interwoven bundles of the tongue have perimysium round them and none within (`musPlain`), because a septum would end bluntly where one bundle meets the next.
- **The block.** `myOutline` goes round the fascicles that are kept, so none is cut. The fascicle at (84.7, 71.35) and the focus at (84.5, 71.47) are fixed by hand, because the matched findings of all six cases lie there. After a change to a seed or to the spacing, look at every finding again. Fibers move under the captions.
- **The list.** `myList` settles the fibers of a fascicle when one is first drawn, 14 to 29 ms for each fascicle and case. Whatever asks about another place while a point is being drawn goes through `myAside`. Without it the first tile of an engine came out differently.
- **Whole cells.** A point belongs to the fiber in which it lies deepest (`myAt`), because the side between a large and a small fiber is curved. Every fiber whose cell a capillary reaches has to list it. Whether an infiltrating cell or a fibroblast stands at a site is asked of its middle, never of the pixel. `tools/tests/muscle.js` checks all of these.
- **Internal nuclei.** 2.8% of the normal fibers have one. More than about 3% would be abnormal.
- **Tone.** `MYTONE` in `src/08myo_stain.js` holds the light that each case and stain averages to, with separate rows for the edges in dermatomyositis, the foci, fat, and the patches of ALS. After a change to the drawing, measure it again. The largest step between neighboring levels is 3.5 units, in normal ATPase at 27 µm per pixel, where single fibers give way to the tone of the fascicle.
- **Stains.** Tissue outside the block keeps a faint image of its H&E in the trichrome and the three enzyme stains, and takes only the blue counterstain in the seven immunostains. MHC class II, desmin, TDP-43 and the acid phosphatase, oil red O and PAS stains of a full biopsy panel are not modeled.
- **Electron microscope.** `src/08myo_em.js` draws the same list as density, for `dermatomyositis`, `ibm` and `mitochondrial-myopathy`. `meBand` gives how far the plane lies from a Z disc, from the lean of the fiber and an offset for each myofibril. `meHas`, `meHasBig` and `meHasSmall` settle what stands at each place of three lattices, myofibrils first, and keep the answers in a store of their own. Ask them by the place in the lattice and never by the pixel. `meZone` repeats the crescents and strands of `myRagged`, so the mitochondria lie where the trichrome is red. The capillary at (88.577, 73.226) stands at the same place in Normal and in dermatomyositis. Look at it again after any change to the list. Beyond 0.9 µm per pixel `meFar` takes over with measured tones, and from 0.34 µm `meMean` stands for a myofibril with all that lies around it. After a change to what lies between the myofibrils, measure `MEIB` and `MEALL` again.
- **Between the myofibrils.** `src/08myo_net.js` holds each myofibril as a polygon. `mnBuild` settles what stands at its corners and along its sides, from numbers that every neighbor computes alike. A mitochondrion swells at a corner, where three myofibrils meet, and narrows to a neck or a tail between two, as in [a transverse section of human muscle](https://pmc.ncbi.nlm.nih.gov/articles/PMC6513570/) (Figure 2A). Measured the same way, its median width is 0.33 µm there and 0.2 µm here, where the myofibrils are a third narrower. The space is wider beside the I band than beside the A band, as in [this study of three species](https://pmc.ncbi.nlm.nih.gov/articles/PMC9561657/). Loose mitochondria, glycogen, crystals and the scraps in a vacuole ask once whether all of them has room (`meFree`, `meLoose`, `meFits`). Add nothing there that decides by the pixel.
- **ALS.** `src/08als.js` keeps, shrinks or removes the motor neurons of the normal slide where `alsMn` is set and thins the tract by `alsTr`. The pons and midbrain set both to 0. The coronal and sagittal cord stay normal.
- **Skin.** `lupusSkin` draws the interface dermatitis of dermatomyositis on the outer thigh, between 1012 and 1096 mm.
- **Cost.** Tiles in the normal block take 2.0 to 3.0 ms. With a case open they take 3 to 6.6 ms, most in inclusion body myositis at 4 µm per pixel, where each cell and vacuole has to find its place. The degenerated tract takes 6.7 ms, against 5.0 for normal white matter cut across. The block adds about 30 ms to setting up the transverse slide. Lengthwise muscle takes 15 to 30% longer than before at 1 µm per pixel (2.3 to 2.5 ms) and 5 to 10% at 4 to 20 µm. From 48 µm the narrow septa are left out, and the cost is as before.
- Adult-sized fibers in Duchenne dystrophy are deliberate, so that all six cases share one block.

## Follicular lymphoma, and β-catenin in the bowel

Coronal case `fl`, and the bowel of `fap` in the coronal and sagittal sections.

- `flCell` in `src/08q_lymphoma.js` settles every small cell of the lymphoma once, at its own middle, and keeps it in `flTable`. A centrocyte is an ellipse along the widest way through its cell. Waves around the rim give it corners and flat or hollow sides, and in some the membrane folds in. If you change the size, number or shape of the nuclei, fit `flMean` again, which gives the tone from afar.
- In the marrow a lymphoma cell takes a place only where it fits all the way round (`flSeat`). The cases `sll` and `lpl` use the same function.
- `src/08bcat.js` holds β-catenin for the bowel. `bcRare` gives the share of adenoma nuclei that stain and `bcShare` that of the carcinoma, which rises toward the front (`bcFront`). By area, 0% of nuclei stain in normal epithelium, 5% in the adenomas, 24% in the high-grade dysplasia beside the cancer, 17% in well-formed glands, 38% in the malignant glands, 29% in cribriform growth, 94% in the nests at the front and 98% in buds. `tools/tests/bowel-catenin.js` holds them within limits.
- The membranes follow the cells. `bcGap` finds the edge of a cell in each kind of row, and `bcNext` that between two irregular tumor cells. A new way of laying out a lining needs a case in `bcGap`.
- The stain takes up to 20% longer in the bowel than the unstained drawing did, and H&E takes no longer.
- The duodenal adenomas follow the colonic ones, although [reports](pathology/README.md#β-catenin-in-the-bowel) of nuclear staining are more frequent there. The squamous lining of the anal canal and the pancreas, liver and stomach are not modeled. The stain is offered with `fap` and `cmtc`. The single cases `colon`, `adenoma`, `duodenal-adenoma` and `earlycolon` share the drawing but do not offer it, because an ordinary colorectal cancer or adenoma is not typically stained for β-catenin.

## Abdominal wall and desmoid tumors

Sagittal cases `desmoid` and `desmoid-mesentery`. The second is also a member of `fap`.

- **The plane.** A true midsagittal section passes through the linea alba. Like the eye and the breast, the wall is drawn from beside the midline, so that it shows the rectus abdominis in its sheath. It replaces a strip of unnamed skeletal muscle that tapered away above the stomach and left none in front of the liver. [Compare before and after](abdominal-wall.webp).
- **Levels.** `ABWB` in `src/05x_tissues_rectus.js` lists the attachment to the xiphoid process (486 mm), two tendinous intersections (612 and 728) and the tendon to the pubis (from 868). The posterior layer of the sheath ends at the arcuate line (`ABW_ARC`, 782). `abwTables` keeps the front and back of the muscle every 0.5 mm.
- **What made room.** The front of the liver moved back by about 3 mm at 540 mm, and the front of the peritoneal cavity by up to 4 mm between 500 and 640. The rest of both outlines is measured on the grid it always had.
- **Fibers.** `abwLane` lays out a whole number of fibers between the two surfaces. Each ends at its own level beside an intersection and narrows to a tip with a few nuclei. `musLo` and `musHi` keep the ordinary nuclei off the tips.
- **Fat behind the wall.** A fat cell belongs to the wall or to the cavity by its middle (`abwBack`, `abwOut`). `periF` asks `abwOut` only where `pc.front` is set. The coronal mesentery uses the same function.
- **The tumor.** `desmoidTissue` in `src/08desmoid.js` draws both. A site gives it the direction of the fascicles, the zones of collagen, myxoid stroma and keloid-like fibers, and the distance to whatever is left of the host (`room`). A nucleus, vessel or thick fiber stands where it is clear of the others along its whole length, and each is settled once. There are about 1,200 cells per mm², with nuclei 15 by 2.7 µm at the median and some up to 26 µm long.
- **One direction at each spot.** `dsWay` gives the direction of the fibers at any point. Each fascicle turns from the common direction (`aim`) by an angle of its own, and the angle changes gradually from one fascicle to the next, so that the fibers sweep round. Cells, vessels and thick fibers ask at their own middle. The strands of collagen are drawn in patches of about 150 µm (`dsPat`). Each patch takes on the direction, the bend and the spread of the fibers at its middle, and the next one goes on the same way. At first every cell near a border could follow either fascicle, and nuclei crossed there. `tools/tests/desmoid.js` now looks for neighbors that cross. [Compare before and after](pathology/desmoid-fascicles.webp).
- **Lists of neighbors.** `dsNear`, `dsPats` and `dsClose` keep the numbers of the fascicles, patches and vessels near a small square, never their places in the tables, which later tiles overwrite. Up to 26 fascicles and 18 patches can matter within one square. With fewer, square patches appeared.
- **In the muscle.** `dwBundles` spreads the fibers mostly between bundles, so they fan out as bundles do. Every fiber keeps its number from Normal. `dwLeft` narrows and interrupts it, `dwCleft` opens a cleft beside it and `dwSeptum` keeps the septa of the normal muscle in line at both ends of the mass.
- **Whole cells.** The sheath, the fascia and the outermost fibers all ask (see [where a tissue ends](engine-notes.md#where-a-tissue-ends)). A stretched fiber measures its nuclei from `dwIn`, the edge it really has where a septum or a fiber that it touches takes over. In the tumor, a vessel asks for room every 26 µm along its limbs, and a lymphocyte by its middle (`dsAlone`).
- **Displaced organs.** `P.moved` holds copies of organs for a case (see [case selection](engine-notes.md#case-selection-and-memory)). `DML` in `src/08desmoid_mesentery.js` moves two loops and a node. The nearer loop goes just so far that its invaded wall lies where its opposite wall was, so Normal shows both muscle coats in that field.
- **In the fat.** `dmFront` gives how far the tumor has passed a place, and each fat cell stays or goes by its own middle. Tumor runs ahead along the septa. Beside tumor a fat cell is rounder and collagen fills its corners (`dmFatCell`).
- **In the bowel wall.** `dmBundle` parts the muscle coat into bundles. `smusOk` asks for each nucleus of the inner coat whether it lies whole in one of them. The invasion stops at 0.75 mm of a wall 1.55 mm thick, short of the submucosa.
- **Tone.** Between 0.5 and 256 µm per pixel the mean color of either tumor stays within about 3 units, in H&E and in β-catenin. The largest step between neighboring levels is 1.5. The far tones follow `if(w<1)` in `desmoidTissue`. Measure them again after changing the density of the cells or the collagen.
- **Cost.** From 0.5 to 20 µm per pixel, the median tile takes 3.9 to 5.4 ms in the abdominal wall tumor and 3.1 to 4.8 ms in the mesentery. The slowest take 7 to 11 ms, among trapped fibers, near lymphocytes and in the invaded muscle coat. The sweeping fibers take 8 to 16% more time at cellular powers than the crossing fascicles did. From 1 to 20 µm, normal rectus takes 2.4 to 2.6 ms, against 2.0 to 2.1 for the unnamed muscle before, and up to 3.4 ms at an intersection or beside the vessels. The thyroid takes 2.4 to 2.8 ms on the same machine. `abwDeep` skips the layers on either side for points well inside the muscle.
- Both cases use the female section. The male one stays normal, because two more loops lie there where the mass has pushed these.
- `tools/tests/desmoid.js` checks the wall in Normal, the two tumors and their stain.
- While drawing the invaded wall, nuclei at the outer edge of the normal muscle coat turned out to be cut by the serosa. `tube` now sets `cellEdge` there too, so each is whole or absent. [Compare before and after](muscle-coat-edge.webp). The thin layer under the peritoneum had the same flaw, on every surface. Its nuclei now move in by a few µm (`fibFit`).

## Urothelial carcinoma

Coronal cases `uc-pelvis`, `uc-ureter` and `uc-bladder`, and sagittal case `uc-urethra`. All four use the male anatomy.

- `src/08uc.js` draws one tumor in a frame fixed to each site, with u along the wall and v outward through it, in µm. The top of the file lists what a site supplies. The cores of the papillae and the nests are two fields built when a site is first drawn (`fronds` and `nests`) and released with `retainFields`. The small tables that stay take about 115 KB in each worker.
- Nuclei, red cells, fat cells and pieces of tubule are each decided at their own center. `ucPlace` remembers the answer for a nucleus, because finding its surroundings costs far more than drawing it. Its key includes the number of the tumor (`uc`, 0 to 5). Give a new lesion a number of its own.
- A nucleus with no room to stand beside an edge lies along it, and in a thin cord along the cord (`ucEdgeways`). Without this rule, narrow cords run for 100 µm and more with no nuclei. `ucSpace` holds the clearance of an upright nucleus, minus the half-width of one that lies along the edge, or 0 where there is none. `rim` in `ucCells` makes the outermost strip paler at low power to match.
- In the ureter, `ucUreterNative` finds the place that a point had before the tumor pushed it. The lateral wall moves by up to 1.75 mm and the medial wall by 0.62 mm. The ureter’s own distance field ends at 4 mm. A second one (`o.wide`) takes over between 2.6 and 3.4 mm so that the fat comes to rest without a step.
- In the kidney, `ucKidneyLost` removes medullary tubules in pieces 27 µm long and cortical profiles whole. The remaining medullary tubules narrow to a rounded tip, and `medLo` and `medHi` in `src/04_tissues_organs.js` keep nuclei and red cells away from it. Glomeruli stay whole, and nests pass around them.
- On the normal slide no capsule separates the kidney from the sinus fat. `sinusEdge` in `src/04_tissues_organs.js` assigns each cortical tubule and each fat cell to one side by its own center. The fat follows the last tubules and loose connective tissue fills the gaps. In the medulla the tubules close one after another at the border (`medEnd`). The capsule turns in over the lip of the hilum and ends there. The tumor of the pelvis finds the border with `renalOwn` and `sinusGap`. Tiles along it take 5 to 7 ms from 0.5 to 4 µm per pixel, against about 3.5 ms before.
- Fat cells shrink and round off beside a tumor. Collagen runs out between them for up to 150 µm (`ucFatLoss`, `ucFatRim`), so no front stops along a line of whole cells. `ucClear` keeps the nuclei and capillaries of the scar out of the remaining fat cells. From 30 µm per pixel the strands count as a measured share of the tissue.
- The normal bladder has thin strands of muscularis mucosae. `strands` in `src/06_world.js` and `src/07_sagittal.js` holds four distances along the outline in mm. Strands appear between the first two and disappear between the last two, so the trigone has none. `uroFind` returns the nearest strand and vein, and `uroFits` keeps other nuclei and vessels clear of both. A line through the wall between the middle two distances crosses a strand about four times in five. Tiles in the lamina propria take 4 to 8 ms from 0.3 to 4 µm per pixel, against 4 to 5 ms before.
- In the scar, strands survive within 1.75 mm of either end of the bladder tumor and thin out beside the nests (`ucSpared`). The middle of the tumor has none.
- The detrusor ends in whole bundles at both borders (see [interlacing smooth muscle](engine-notes.md#interlacing-smooth-muscle)). At the male bladder neck the last bundles thin out in the fibromuscular stroma (`detrusorNeck`), and the outer connective tissue thins away with them.
- The urethral tumor grows from the front wall of the prostatic urethra. `ucProWall` moves the mucosa there as a whole, by up to 1.5 mm, while the stroma stays. `ucProAcini` lists the acini behind that wall. Each moves in one piece, by less the farther it lies from the lumen, and is flattened as the tissue closes up (`prFlat`). Those in the path of the tumor are lost or survive whole, and the nests keep clear of the survivors (`ucProSpare`). Nothing moves at the capsule or the bladder neck (`ucProYields`). `tools/tests/urothelial.js` compares the capsule and the bulb with Normal and checks that glands stay whole.
- `ucProPlace` repeats the geometry of `prostaticDuct()`, including the lip of its opening, so change both together. `prostaticTrees(true)` supplies the outline of the ducts. `ucProEnd` sets where the carcinoma stops, a little farther along the upper branch than the lower.
- On the normal slide, the lamina propria of the prostatic urethra has no outer border. `prostaticLamina` in `src/06i_prostatic.js` lets strands of muscle from the stroma fray into it, and each nucleus belongs to one tissue by its own center. Toward the bladder and the apex the sphincter lies there instead (`prTake`).
- The urothelium turns into each prostatic duct of the sagittal section around a lip. `prLips` walks the lips once, so that cells stay whole along the bend. The lining then thins to the two rows of the duct.
- Basal cells of the benign prostatic glands take up CK7, more in some glands than in others. An occasional one stains weakly for GATA3 (`prMark` in `src/05b_tissues_more.js`).
- The trigone has no folds. Position in the flat lesion there runs along the wall in µm from its middle. `ucCisEnd` is set so that the tumor nuclei reach the first normal cells. On the bare stretch, `ucCling` places single cells on the basement membrane, and `ucCisTop` ends the lining on either side in whole cells.
- Normal urothelium takes up GATA3, CK7, CK20 and p53 wherever it occurs (`uroMark`, and `uroBand` at low power). The renal pelvis therefore also stains for CK7 in the renal tumor cases. Collecting ducts take up GATA3 as well as CK7.
- Tumor and scar outside the wall carry the name of the layer they have reached (`Periureteral fat`, `Extraperitoneal fat` or `Prostate`). The normal slide calls the fat around the ureter `Mesentery`.
- `compareSite` makes the case buttons change the site (`compare` in `src/viewer/library.js`). `tools/links.js` follows them around all four sites and back.
- Tiles in the tumors take 4 to 10 ms from 0.5 to 8 µm per pixel and up to 12 ms in the scarred kidney, against 2 to 5 ms for the tissue they replace. At 20 and 65 µm they take 1 to 9 ms. Building the papillae and nests adds 0.1 to 0.3 s to the first tile. The cost falls only on an open case.
- The cases leave out tumor in vessels, nerves and nodes, and squamous or glandular differentiation. Hyperplastic muscularis mucosae, whose thicker bundles can resemble detrusor, is left out as well.

## Infections

Coronal cases `hpylori`, `histoplasmosis` and `hsv`, and sagittal cases `naegleria` and `bacterial-meningitis`.

- `src/08encephalitis.js` draws the injured cortex for both brain infections. `enK` says which one (1 *Naegleria*, 2 herpes), and `enCortex` has to be called with it set. What a load of zero gives is the native cortex exactly, so neither lesion has an edge of its own.
- `pus` in `src/08meningitis.js` draws the exudate of *Naegleria* and of bacterial meningitis. Each passes its own load and, for the amebae, a rule that keeps cells off them. The two cases have to match cell by cell in the fields they share (`tools/tests/meningitis.js`).
- A cell or organism asks for density at its own center (`enRed`, `hcReach`, `ngAmong`). A density read at the pixel cuts red cells and vacuoles, and the nearest site alone cuts the buds off the yeasts.
- Herpes ulcers are placed by distance along the lining (`hvU` in `src/08herpes.js`). If the outline of the esophagus moves, find these places again.
- The model leaves the hippocampus, insula and cingulate gyrus normal in herpes encephalitis, the gastric body normal in *H. pylori*, and the spleen, marrow and nodes normal in histoplasmosis. The olfactory bulb lies outside the *Naegleria* section.
- Each organism stain takes up only what its case models. In Normal it shows the counterstain.
- Tiles in the lesions take 3.1 to 7.6 ms at 1 µm per pixel and 3.7 to 7.1 ms at 4 µm, against about 2.8 ms for the thyroid. The heaviest are the edge of an esophageal ulcer and the injured cortex. The cost falls only on an open case. `enCell` and `hfS` keep an answer for the other samples of the same cell or follicle. Each is a pure function of its site and must stay one.

## Degeneration, bleeding and infarction of the brain

Coronal cases `caa`, `acute-infarct`, `subacute-infarct`, `old-infarct` and `global-ischemia`. `dlb` has coronal and transverse findings, and `parkinson` all three.

- `src/08brain_injury.js` holds what the cases share. `clotTissue` takes a function that lays out the clot at any place, so that a white cell can be judged at its own middle. `nativeClear` says whether a place is free of the cells that Normal has there. Ask it before adding a cell to brain that is still alive.
- One function gives the edge of the infarct at every age (`infarctIn` in `src/08ischemia.js`), and `infarctDead` leaves out the molecular layer. The territory stops short of the claustrum, which is an organ of its own. `reaction` fades toward it.
- The acute infarct swells (`swollenPia` in `src/08infarct.js`). It redraws the pia of the left hemisphere from the grooves kept in `S.grooves`, on a grid twice as fine. The layers of the cortex, the strands and all vessels take their places from `piaAway`, so they move with it. Where nothing swells the pia is exactly that of Normal. The grid takes about 0.1 seconds to build, once, when a tile of the brain first needs it. A finding near the pia has other coordinates in this case than in the later stages.
- The channels of the recanalized embolus have a coat of uneven thickness, which `vesselRing` cannot draw. `channelWall` scatters the muscle cells along the wall, each judged at its own middle. The scar follows a channel over the first 40 µm (`channelScar`) and then turns back to its own direction.
- The hemorrhage of amyloid angiopathy moves the tissue around it (`caaBack`). Everything beyond `CAO` radii, and the surface of the hemisphere, stays in place.
- The clot in the carotid artery lies on the plaque of the atherosclerosis case, so the three infarcts name `athero` as a member. If `carotidRise` changes, look at the torn cap again. The distance grid of the artery ends 1.6 mm from its wall. `carotidBank` goes on from there in a straight line.
- The strands of the old cavity are borders between the cells of a lattice, like those of the meninges, but keep their width where they meet (`cavStrand`).
- Tiles in the lesions take about 3 to 5 ms at 1 and 4 µm per pixel, against 1.5 to 2.5 ms for the brain they replace and 1.8 ms for a normal sulcus with its vessels. The cost falls only on an open case.
- The model leaves out a shift of the midline in the acute infarct, shrinkage of the hemisphere around an old one, infarcts and ventriculitis in meningitis, and Lewy bodies in the olfactory bulb and amygdala.

## Performance ideas to remeasure

These are earlier experiments and estimates. Measure the current code before pursuing them.

- Several coronal structures already share mirrored grids. For the remaining symmetric pairs built separately with `both(...)`, investigate `mirS`. The original estimate across paired organs was roughly 100 ms of setup and 8 MB per worker. Existing left and right grids can differ by a fraction of a step. Show the owner a before-and-after sheet before changing the appearance.
- The outlines the hand traces at set-up (about 70 ms in `traceF`) could be worked out by `build.js` and stored in the page, for about 26 KB. Half of what `traceF` costs for the hand's outline and the wrist is the search for a place to start, which a starting point given by the caller would save without storing anything.
- Compare memory on a busy laptop and a phone as well as a large desktop. The browser’s memory hint is an estimate of installed RAM and cannot show how much is free.
- An earlier Node experiment raised the inlining budget with `node --max-inlined-bytecode-size-cumulative=3000`. Ten places drew 5% faster at each of the four pixel sizes, the scalp 15% at 1 µm per pixel. A web page cannot set this option. To have that in a browser the build would have to write the small helpers (`sstep`, `det`, `h2`, `hi`, `vnoise`) into the tissues that call them, or the heaviest tissues call fewer. Writing `tissueAt()` into `sample()` by hand was tried and gained nothing.
- An earlier count found an unused candidate on about a fifth of tiles at 1 to 4 µm per pixel and a third at 65. `near()` allows two steps of an organ's grid as a margin, which for the coarse ones (lungs, mediastinum, mesentery) is 4 mm, and the deltoid and gluteus medius reach 7.9 mm beyond their outlines for their edges.

## Tone checks

- The far epidermis uses the mean depth of the rete ridges and separate tones for keratin and living layers. On the trunk, `node tools/farfine.js 0 0 32 -154.2 596 -153.88 599 3 0.5` measures the far label "Epidermis" within two levels of the fine view in each channel. The scalp is less exact in blue where hair crosses the band.
- Earlier audits showed sampling noise in deep fascia (a one-pixel edge), thin bone patches at 128 to 64 µm per pixel and the pituitary pars intermedia. Check the field directly if it appears in the audit.
