# Working on Histo sapiens

Read [CLAUDE.md](CLAUDE.md) for the repository's editing, visual review and pull request instructions.

## Adding pathology cases

- **Check the cases you’re editing.** Run `node tools/check.js --cases larynxscc --related`, replacing the example with one or more case IDs. Save the comprehensive checks for a batch.
- **Keep working during longer checks.** Prepare the reference and page as described in [The loop](CLAUDE.md#the-loop). Start `node tools/snapshot.js` in a separate terminal with the appropriate flags. Once it prints `Snapshot … ready`, continue adding cases, rebuilding previews and running focused checks in the working directory.
- **Follow the run through completion yourself.** Investigate failures and rerun after fixing them. Exit 2 means only the earlier snapshot passed. Before opening the pull request, verify that the appropriate suite passed on the final batch with `Working inputs still match` (exit 0).
