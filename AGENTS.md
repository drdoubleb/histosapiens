# Working on Histo sapiens

Read [the contributor guide](CLAUDE.md) for this repository’s workflow and the owner’s review preferences. It links to the [case authoring instructions](README.md#adding-a-case), [engine notes](docs/engine-notes.md), [section notes](docs/section-notes.md) and [tool reference](tools/README.md). Consult the sections relevant to the change.

- Work on a feature branch. Keep related changes together, open a pull request and leave merging to the owner. Never push to `main` or force-push.
- Edit the sources and rebuild with `node build.js`. Commit the generated `index.html` and `how-it-works.html` with the change. Provide the standalone slide for preview and review the actual fields at several magnifications.
- When a tumor or other lesion affects nearby structures, show how it displaces, compresses, traps or destroys them. Compare the margin with Normal and check that unaffected tissue beyond it is preserved.
- **Match IHC to real stained sections.** Use representative images of the marker in the relevant tissue to judge the low-power pattern and the staining of individual cells. Check [localization, variation and internal controls](README.md#adding-a-stain).
- **Check cases as you edit.** Run `node tools/check.js --cases larynxscc --related` with the affected IDs. Name other cases that share a renderer or reuse findings. Save the comprehensive checks for a batch.
- **Keep working during longer checks.** Follow [The loop](CLAUDE.md#the-loop) to prepare the reference and launch the right `node tools/snapshot.js` run separately. After `Snapshot … ready`, continue adding cases, rebuilding previews and running focused checks.
- **Monitor the run yourself.** Investigate failures and rerun after fixes. Exit 2 means the earlier snapshot passed and the working inputs changed. Before opening the slide pull request, verify the final batch with a matching snapshot (exit 0), review any skipped checks and confirm the working page is current.
