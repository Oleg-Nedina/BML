# SESSION4 — Matched MD presentation figures

**Date:** 30 November 2026.
**Execution policy:** user runs Python; assistant inspects files and prepares code.
No shell, Python, VMD, NAMD or Git commands executed by the assistant.

## Source audit

- Inspected `05_analysis/`, original plotter `10`, analysis Tcl `09`, shared
  multi-seed utilities, requested presentation table and regenerated WT images.
- All five systems have s1/s2/s3 Q-time, observables and tagged residue-Q tables.
  Header/endpoint checks: Q(0)=1, RMSD(0)=0, last frame 1250 for all 15 replicas.
  Full-grid validation is implemented for the user's Python run, not claimed
  from endpoint inspection alone.
- The matched analysis maps Q columns 4–7 to 1–27/28–60/61–93/94–118. Residue
  files identify `Yang1998_Frame0_DCD`. No pilot regional data are used.
- Existing presentation and analysis reports both list n=3 for all five systems
  and contain the approximate Q_all/RMSD values supplied in the request.
  This is a report inspection, not an independently executed numerical check.
- Existing initial-cell differences WT–mutants remain a methodological caveat.

## Prepared implementation

- Added `scripts/plot_matched_presentation.py`, reusing the shared data
  validators/configuration reader/sample statistics and the WT plotter's style.
  Neither original plotter nor shared modules were edited.
- Six separate figures: raw-time-point inter-seed Q/RMSD mean ± SD, final-window
  per-seed points plus group mean ± SD, regional Q and exact critical counts.
- Exact five-system order/colors; all 15 seeds required, no n=1 fallback.
- Added four-observable summaries, seven fixed sensitivity windows, per-seed
  region/count tables, historical consistency checks and provenance.
- PNG/numerical output confined to the requested new `regenerated/` directory;
  six vector copies go to `06_presentation/regenerated_matched_comparison/`.
  No WT/triple-only figures, extra scientific analyses or coordinate calculations.
- Operational sources, definitions and checklist recorded in the new output
  directory's README. Frame-0 Q is each trajectory's own reference, not shared WT.

## Pending user validation

Run `--check-only`, share numerical discrepancies if any, then export. The
assistant has reviewed code statically only; the summaries, SD bands, sensitivity
CSV and six new figures have **not** been generated or independently verified.
Visual overlap/clipping/readability checks await rendered output.
Original numerical data, reports, configurations and figures are preserved.
No commit or push.
