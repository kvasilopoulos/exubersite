# Changelog

Open tasks of this repo are under Planned (top of a `### Next` group = next); `/task done` moves one
into a dated section below, so this file is both the task list and the changelog. Cross-repo work and
decisions live in the vault todo (`/todo`).

## Planned
- [ ] #1 2026-12-14 Python tabs of the guide: use pyexuber's own R-style printing. Started: pyexuber 2236ff5 gives every result class a `__repr__` in the layout of R's print methods (unreleased); until then `scripts/run_guide_python.py` patches `LbiTestResult.__repr__` itself (website 617213a). Next: after the next pyexuber release, bump `PYEXUBER` in `scripts/sync_guide.py`, delete all of `r_style()` from the runner (`RPrint`, the summary/datestamp wrappers, `lbi_test_repr`, `r_num`, `r_table`), re-sync, and push. 2026-12-15: pyexuber now gives summary(), datestamp(), rootstamp_episodes() and the radf_tt/radf_sign variants R-style printing too (uncommitted); a preview of the guide with no runner patches printed every cell in R's layout. Tables use pyexuber's layout (TRUE/FALSE, NA, no row numbers), so those cells change on re-sync. (Blocked: pyexuber release)
