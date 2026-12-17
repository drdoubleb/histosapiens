# From a lash follicle to a sweat pore

Start with **Ciliary body** and **Eyelash** in the sagittal tour. Each plate shows [the slide after #119](https://github.com/drdoubleb/histosapiens/commit/d6dd1b21740f3c1c19f4d5aa3792a45736675bd7) above and the same field in this revision below. The pictures come from the renderer. The slide itself stays self-contained.

## Eye and lids

**Ciliary body.** Follow the dark posterior surface of the iris into the root. Four processes project towards the lens on each side of the section. At high power, trace the paler non-pigmented layer on the chamber side, the pigmented layer beneath it and the capillaries inside the fold. The thin pink lines that reach the lens capsule are zonular fibres. They fade at low magnification.

![Ciliary processes, iris root, capillaries and epithelial layers at the first fold, and the lower zonule](refine-ciliary.webp)

**Eyelash.** Follow a shaft past the opening of a gland of Zeis and out through the lid margin. At the opening, distinguish the pale canal alongside the shaft from a break across the shaft. Both shafts in each lid now run continuously from the follicle into the palpebral fissure.

![Upper and lower lashes crossing the lid margins and a close view of the follicle opening](refine-lashes.webp)

**Central retinal vessels.** Start at the optic disc and trace the artery and vein back through the lamina cribrosa into the optic nerve. The artery lies above the wider vein in this section. Compare their walls. At the disc, one arterial branch and one venous tributary run along the inner retina. A short profile marks where each companion branch leaves the section.

![Entry through the sheath, the optic disc, branches at the cup and vessels within the lamina](refine-optic.webp)

The eye is projected into the sagittal section. The number of processes, fibres and lashes in the drawing reflects this view. The paired vessels show a selected path through the disc. Peripheral retinal circulation lies outside the model.

## Marrow maturation

In the coronal tour, go from **Bone marrow** to **Marrow maturation**. Look for a larger erythroblast with basophilic cytoplasm and a smaller one with a dense round nucleus and pink rim. Compare an indented nucleus, a band and linked lobes. The labels describe representative appearances in H&E. The distribution of profiles is illustrative and should not be used for a differential count.

The plate below shows the earlier spacing. [Compare the current marrow field](slide-refinements/README.md#kidney-bone-marrow-and-stomach) to see the more irregular spacing and overlapping cytoplasm.

![Marrow cords with erythroid and granulocytic precursors at increasing magnification](refine-marrow.webp)

## Kidney

Compare neighbouring corpuscles in **Glomerulus**. The number of lobules and the plane of section vary. Look for the macula densa at **Juxtaglomerular apparatus**. On the opposite side of this corpuscle, **Urinary pole** shows the capsular space opening into the proximal tubule. Notice how the lining becomes cuboidal and develops a brush border.

At **Loop of Henle** follow the thin descending limb around the bend into the thin ascending limb. In the shorter loop, the epithelium becomes cuboidal before the bend. Each coronal kidney has both examples. These are separate cuts through the nephron. The tubule from a specific glomerulus leaves the section before it can be traced to a particular loop or collecting duct.

![Different glomerular profiles, urinary pole, long loop and change from proximal straight to thin descending limb](refine-kidney.webp)

## Heel

Compare the two dark cell layers of the **Eccrine duct** with the paler secretory tubule. At **Sweat pore** the duct winds through the epidermis as the acrosyringium. Trace it upwards on screen, past the Pacinian corpuscle and back to the coil. One winding duct is projected into the plane to show the whole path. Elsewhere, the slide shows portions of coils and ducts cut across.

![A secretory bend joining the duct, the course to the sole, the spiral through the epidermis and the surface opening](refine-skin.webp)

## Gut

**Ileocecal valve.** The upper lip projects farther into the caecum than the lower one. Follow the two tongues of circular muscle into the cores. On the ileal side the villi shorten towards each free edge. On the caecal side the lining has straight crypts. The lips stay apart so you can see the passage between them. The blank upper-right panel shows the space that the new free edge occupies. It was entirely lumen in the earlier slide.

![Both lips and their muscle cores, with villi and crypts meeting around a free margin](refine-ileum.webp)

**Ampullary opening.** At the major duodenal papilla, follow the lumen between the two lips. Each now carries a continuous row of columnar cells round the turn. Farther along the duodenal face, the lamina propria deepens and the crypts resume.

![Open ampulla and the columnar lining at the upper and lower lips](refine-papilla.webp)

## Revisit a field

Centres are in millimetres. Widths are in micrometres. For example, after running `node build.js`, use `PLANE=1 node tools/render.js out/fold.png -81.242 112.253 230` to see the first ciliary process.

| Field | Plane | x | y | Width |
| --- | --- | ---: | ---: | ---: |
| Iris root | Sagittal | −81.478 | 111.468 | 650 |
| Ciliary process | Sagittal | −81.242 | 112.253 | 230 |
| Lower zonule | Sagittal | −80.875 | 123.612 | 3150 |
| Upper lash | Sagittal | −86.746 | 112.739 | 350 |
| Lower lash | Sagittal | −85.377 | 124.856 | 475 |
| Central retinal vessels | Sagittal | −61.55 | 118 | 550 |
| Erythroid and myeloid cells | Coronal | 143.141 | 409.387 | 80 |
| Urinary pole | Coronal | −100.492 | 752.122 | 165 |
| Long loop | Coronal | −81.860 | 751.467 | 275 |
| Short loop | Coronal | −90.1665 | 754.403 | 225 |
| Proximal straight to thin segment | Coronal | −94.05 | 752.720 | 275 |
| Eccrine coil and duct | Coronal | 95.741 | 1750.616 | 185 |
| Acrosyringium | Coronal | 95.851 | 1752.600 | 805 |
| Sweat pore | Coronal | 95.8245 | 1753.092 | 199 |
| Upper ileocecal lip | Coronal | −115.25 | 800.98 | 4080 |
| Lower ileocecal lip | Coronal | −115.65 | 805.86 | 2400 |
| Upper ampullary lip | Coronal | −43.18 | 709.738 | 340 |
| Lower ampullary lip | Coronal | −42.93 | 710.915 | 340 |
