# Working on Histo sapiens

Histo sapiens is a teaching slide for pathologists. Readers can move from a whole section down to individual nuclei, compare the same field across diagnoses and stains, and share a link to it. Preserve the histology at every scale, smooth navigation and the single offline page.

## Repository rules

- **The owner merges.** Check the current branch, local edits and any open pull request first. Continue related work on its branch. For new work, branch from current `origin/main`. Never push to `main` or force-push.
- Keep a related group of cases and its refinements together. For major new anatomy, keep each pull request to one reviewable component. If a fix would visibly change something outside the request, show a comparison and ask the owner first.
- **Edit the sources.** GitHub Pages serves the generated `index.html` and `how-it-works.html`. Run `node build.js` from the repository root and commit the pages with the change to their sources. If generated pages conflict, resolve the source changes and rebuild. Keep `build/`, `out/` and local dependencies out of commits.
- Update the reader’s [README](README.md) and the relevant illustrated guide when what the reader sees changes. Put durable teaching plates in `docs/` and temporary comparisons in `out/`. Run `node tools/images.js` for image changes. Keep existing images, including unlinked ones, unless the owner requests removal.

## Where to work

| Task | Start here |
| --- | --- |
| Pathology cases and stains | [Adding a case](README.md#adding-a-case), [comparisons](README.md#comparisons-and-combined-cases) and [stains](README.md#adding-a-stain). Use `src/pathology/` for the catalogue and top-level `src/08*.js` files for most lesion drawing. |
| Normal anatomy and tissue | [Source map](README.md#repository-layout), [engine notes](docs/engine-notes.md) and the relevant [section notes](docs/section-notes.md). Check each plane and anatomy where the structure occurs. |
| Viewer, search and sharing | `viewer.html` contains the page, workers, tile cache and `STOPS`. Under `src/viewer/`, use `library.js` for cases and comparisons, `atlas.js` and `landmarks.json` for search and labels, and `links.js` for shared views. `codes.js` and `share.js` make the QR codes. `lists.js` and `own.js` hold a reader’s own tours and quizzes. |
| Quiz | [Adding quiz questions](README.md#adding-quiz-questions). Each case carries its own `quiz` entry with a clinical history and features to click on. `quiz.json` holds the normal structures. Under `src/viewer/`, `questions.js` builds the questions and `quiz.js` the panel. |
| Biopsies | [Taking a biopsy](README.md#taking-a-biopsy) and the [engine notes](docs/engine-notes.md#biopsies). `src/08z_biopsy.js` cuts and draws them, `src/viewer/biopsy.js` has the instruments, and `src/viewer/biopsies.json` the tour and the quiz questions. |
| Painting histology by numbers | The page behind the question mark beside the title, `how-it-works.html`. Its recipes, equations and controls are in `src/how/`. See [Adding a recipe](README.md#adding-a-recipe). |
| Build and tools | `src/assemble.cjs` supplies both the builder and the debugger. `build.js` generates the page and Node engine. See the [tool reference](tools/README.md#check-reference) for checks and dependencies. |

## The loop

Use Node 22 or later. The build and engine checks need no packages. [Browser tests](tools/README.md#browser-and-image-tools) use Playwright with Chrome or Chromium. Comparison sheets need Python 3 with Pillow.

1. **Prepare the reference** for slide work with `git fetch origin main && node tools/ref.js FETCH_HEAD`. This builds a comparison copy of main. Refresh it if the base changes.
2. **Check the change while editing.** Each `check.js` command builds the working page. Keep its inputs and `build/` stable until that command finishes. To render or preview without a check, run `node build.js`.
   - For cases, run `node tools/check.js --cases larynxscc --related` with one or more affected IDs. This always checks the selected fields afresh. Run the relevant tissue test separately when iterating on a specific feature.
   - `--related` expands the list once through comparison pairs, groups and direct membership. Name additional cases that share rendering code or borrow findings. For a review of squamous differentiation, use `node tools/check.js --cases larynxscc tonguescc skinscc ka --related`. For colon findings reused in FAP, include `colon fap`.
   - For general engine changes, `node tools/check.js --quick` checks samples, tours and README figures. It also compares plain and built rendering across the catalogue. The [focused case check](tools/README.md#while-editing) is usually faster for individual cases.
3. **Inspect the result** in the working `index.html` and at [matched positions](README.md#rendering-a-field). Update the README’s decimal KB figures from the check summary and the tour count when they change. The size estimate printed by `build.js` uses a different calculation.
4. **Test a batch in a separate terminal.** Choose one run covering the change. Leave rendering overrides unset. Use `CHECK_JOBS=2` if testing slows down editing.

| Change | Command |
| --- | --- |
| Anatomy or pathology | `node tools/snapshot.js` |
| Viewer, navigation, comparisons or link behaviour | `node tools/snapshot.js --viewer` |
| Tone or level of detail | `node tools/snapshot.js --full` (includes the viewer checks) |

**After `Snapshot … ready`, keep adding cases.** Edit, rebuild previews and run focused checks in the working directory while the isolated copy runs. Monitor the run yourself. Exit 1 means it failed or stopped. Investigate and rerun after fixes. Exit 2 means the captured version passed and the working inputs changed. Keep the result with that version, then run the appropriate suite on the settled batch. See [snapshot details and cache reuse](tools/README.md#testing-while-editing).

For documentation alone, check the affected links, examples and images. Verify changed README figures with `--quick`. For tools, run the relevant [tool tests](tools/README.md#check-reference) and exercise the changed commands. Use the slide workflow above when the change also affects rendering or the viewer.

## Reviewing cases

- **Plan the teaching sequence.** Begin with orientation, then show the diagnostic fields. Describe what is visible at that magnification and what the section leaves out. Choose [comparisons](README.md#comparisons-and-combined-cases) that answer a diagnostic question at a plausible shared site. Make clear which staging features a single section can establish.
- **Review representative slides.** Use supplied or published micrographs to judge architecture, colour and cell arrangement. Check whether a striking feature is typical of the site and subtype or varies between examples. For [immunohistochemistry](README.md#adding-a-stain), compare the same cells with H&E and check the stain against real sections at several powers.
- **Start from Normal.** Identify what the lesion replaces, displaces and spares. Follow plausible tissue planes and barriers. Vary the response where appropriate, including changes in epithelial maturation, thinning or bending of muscle, collagen around nests and inflammation beyond the margin. Preserve genuinely sharp diagnostic borders.
- **Show the effect on neighboring tissue.** For tumors, cysts and other space-occupying lesions, model the response appropriate to the site and growth pattern. A pushing border can bow or compress neighboring tubules and vessels. Infiltrating nests can entrap or destroy scattered profiles. Move walls, lumina, contents, labels and stains together. Compare with Normal at the edge and beyond it, and verify that the effect fades into unaffected anatomy.
- **Inspect the joins.** Render each new interface at 1, 4 and 16 µm per pixel and at nuclear detail. Look at both ends, lumens, the deepest front and isolated foci. Look for clipped cells, uniform rims, abrupt texture changes, repeating stripes and growth over intact structures. Check every use of a shared texture, including keratin on surfaces, in plugs and in pearls. See [drawing and tone](docs/engine-notes.md#tone-across-magnifications).
- **Check the teaching fields.** Add specific expectations for diagnostic findings and spared controls. Try the search terms, opening link, labels, finding sequence and both directions of each comparison. Confirm stains show the intended targets and return cleanly to H&E. Give each new case or syndrome a quiz entry with a clinical history and, for a case, features to click on. Answer its questions at both levels, with a look at the stains. Click on every part of each feature and just beside it. When controls or layout change, inspect desktop and phone views in light and dark mode, including the collapsed panel.
- **Keep inactive cases inexpensive.** Use indexed outlines and build heavy contours only on demand. Register their release and check a return visit after two unrelated families. Keep captions and search data out of workers. See [case selection and memory](docs/engine-notes.md#case-selection-and-memory).

## Before opening the pull request

For slide changes, complete the following review.

- Confirm `check: passed` and `Working inputs still match` (exit 0) on the final slide batch. Read the summary for missing reference or browser coverage. Resolve unexpected skips or report precisely what could not run. Inspect the normal-slide `diff` for unrelated changes. Expect `organ changed` to be zero unless anatomy moved deliberately. Review zoom outliers when applicable.
- **Measure rendering changes** with the [timing and memory tools](tools/README.md#measuring-tone-and-speed) on a quiet machine. Time the changed fields with the case active and the normal tour in each affected plane separately. Report consistent changes, setup cost, memory and page size. See [performance priorities](docs/engine-notes.md#performance-priorities). For worker or tile-cache changes, also run `node tools/tests/performance.js` separately.
- **Verify the deliverable.** The snapshot builds its own page. Rebuild the working page from final sources and check the staged diff, including `index.html`. Check that only intended files are included. For visible changes, provide the standalone page for preview and a before-and-after or matched comparison sheet with [ba.js](tools/README.md#looking). Use screenshots for interface changes.
- Write for a pathologist. Lead with what changed and where to look. Summarise the measured costs, joins inspected, tests, skips and remaining limitations. Leave the pull request open for the owner.
