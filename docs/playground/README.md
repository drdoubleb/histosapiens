# How Histo sapiens draws a field

Open the [tissue playground](../../playground.html) from the circled **?** on the slide. Choose an example and press **Play**, or select a numbered step. The field opens at the finished H&E view so you can also start by moving a slider.

[![Thyroid follicles with controls for spacing, jitter and cell height](controls.webp)](controls.webp)

Every point in the drawing has coordinates in micrometres. The browser uses those coordinates to look up the same cells each time. This makes it possible to change one rule and compare the result at the same spot. Point to a structure or tap it to see its name. The zoom buttons change the field width, and the scale bar follows.

## Four experiments

Read each row from left to right. The first two rows use the same trick to pack very different structures together.

[![Four drawing steps for thyroid follicles, adipocytes, red cells and a keratin pearl](steps.webp)](steps.webp)

1. **Thyroid follicles.** Choose **Borders** and take **Position jitter** to zero. Each point now owns a square. Move the slider back up and notice how each border stays halfway between two points. In **Lining**, try `height + 15 * r^2`. Each follicle keeps its own value of `r` between zero and one. Squaring it leaves most lining cells short and makes a few rings much thicker.
2. **Adipose tissue.** Move between **Borders** and **Rims**. Increasing **Corner rounding** opens up spaces between the fat cells. At **H&E**, set the angle to `pi / 2`. Look for the flattened nuclei at the lower edges. A fixed angle makes a pattern that the usual random angles conceal.
3. **Sickle cell disease.** Compare **Discs** with **Bending**. Set **Sickling probability** to zero and then raise it. Change **Bend factor** and watch the same cells curve. The probability is a drawing control. It has no clinical interpretation. This field isolates red cells and omits white cells, platelets and other findings on the full slide.
4. **Keratin pearl.** Follow the pink sheets of keratin out to the flattened cells in **Rings**. At **H&E**, change **Cell maturation** and look at the surrounding squamous carcinoma cells. The nucleus-free core remains in place.

**Try another** supplies a second equation. **Restore** puts the original equation back, keeping the sliders. **Reset** returns the whole example to its starting settings. An incomplete or invalid expression leaves a working equation in use while you edit.

**View on slide** opens the corresponding teaching field. **Back to slide** returns to the view you came from. Changes in the playground stay on that page.

## Where the drawings come from

The playground uses the slide’s [geometry and nuclei](../../src/01_core.js), [section texture](../../src/08_section.js) and [squamous cell routines](../../src/08scc.js). Its [tissue examples](../../src/playground/tissues.js) and [red cells](../../src/playground/blood.js) separate the drawing operations for teaching. Compare the original [thyroid](../../src/04_tissues_organs.js), [fat](../../src/03_tissues_basic.js) and [sickle cell](../../src/08scd_blood.js) code.

The full slide also accounts for the anatomy around each field, neighbouring tissues and the detail visible at each magnification. The four steps describe how the browser constructs a picture. They do not represent biological development or disease progression.
