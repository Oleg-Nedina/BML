# SESSION3 — WT pilot figure regeneration for the final presentation

**Date:** 30 November 2026.
**Mode:** read-only source/data inspection and creation of separate scripts/docs;
the user executes Python/VMD under `AGENTS.md`. No shell, Python, VMD or Git
commands were run by the assistant. No commit or push.

## Findings

- Inspected baseline configurations/tables, Tcl analysis and native-contact
  wrappers, original plotters and report plotting scripts, characterization
  reports, saved region figure and residue figure.
- Configurations specify 2 fs and `dcdfreq 1000`: 0.002 ns/frame. Saved
  temporal endpoints are 750/1250, consistent with 1.5/2.5 ns relative to frame 0.
- The saved Q table starts at 1, whereas report prose describes an older
  PDB-reference analysis. Do not combine the two.
- Current Tcl region selections follow Yang, but saved temporal headers omit
  boundaries and the saved residue report retains older ANK assignments.
  Regional Q provenance remains unverified; merely changing a legend is unsafe.
- Original pilot DCDs are absent. Available DCDs in `04_md_simulations/WT/`
  belong to later different-seed runs, not this baseline.
- Saved Qᵢ at K37/H68/T103 is 0.4000/0.7742/0.6271. Do not label all selected
  mutation sites as Qᵢ<0.60. WT identities checked directly in deposited ATOM records.
- Existing RMSF uses all frames, with unequal trajectory durations; no matched
  RMSF can be inferred from aggregated data.

## Separate implementation

- `scripts/plot_wt_presentation.py`: reusable raw-data plots, validation,
  provenance and separate 300-dpi PNG/vector PDF exports. Four figures can use
  saved tables; fifth deliberately blocked without verified regional data.
- `scripts/recompute_wt_slide_data.tcl`: optional targeted recovery if original
  pilots are restored; validates saved Q/RMSD/full RMSF/reference contact counts,
  then writes corrected regional Q and first-1.5-ns RMSF only to a new subdirectory.
- Usage, methods and validation checklist:
  `PRESENTAZIONE/immagini/02_wt_baseline/regenerated/README.md`.
- Original numerical data, scripts, figures, VMD images, configs and reports preserved.

## Validation still pending

Code reviewed statically only. No numerical recomputation or figure export was
performed. User must run `--check-only`, then plot and share the output for
visual validation. The fifth figure needs original pilot recovery; no claim
that its saved regional boundaries or the absent trajectory headers were verified.

**Sources:** files named above; `02_wt_baseline/unstable_residues_report.txt`,
`q_per_residue_400K.dat`, `wt_{300,400}K.conf`, `scripts/03_analyze_wt_baseline.tcl`,
`scripts/VMDextensions.tcl`, `report/01_protein_characterization.md`,
`report/02_wild_type_characterization_and_baseline.md`.

## Subsequent user run and styling-only revision

- The four PNGs and `provenance.json` are now present. The metadata records a
  user export at 2026-11-30 14:19 UTC, Python 3.12.3, NumPy 2.5.5, Matplotlib
  3.11.2, with no numerical recomputation. Read all four images: large detached
  top legends and generous margins were visible in that first version.
- On the user's subsequent request, regional Q is **excluded**, not a pending
  fifth output. Removed its export/recovery path from the plotter; the standalone
  historical Tcl recovery script and all numerical files remain untouched.
- Updated only plotting/style code and accompanying operational documentation:
  shared light-grey panels, more visible solid grey grids, boxed axes, compact
  margins, nearby legends, and a clearer lower-panel T103 callout.
- Original frame-level data, temperature colors, windows, labels, thresholds,
  functional mask, mutation sites and time conversion are unchanged. The plotter
  can export only the four allowlisted figure names, plus their project-required
  vector copies and its export metadata.
- This revision has only been reviewed statically: updated PNG/PDF rendering,
  final overlap/clipping checks and visual approval await the user's next run.
  No reports, original figures, simulation files or numerical tables were changed;
  no assistant execution, commit or push.

## Q-only presentation zoom

- On the user's next request, changed only the global-Q display limits to
  0.72–0.88 with ticks every 0.02. Original values, x-axis, title, legend,
  colors, background/grid and 1.5 ns marker remain unchanged.
- Added `--q-time-only` to overwrite only
  `PRESENTAZIONE/immagini/02_wt_baseline/regenerated/WT_Q_time.png`, leaving
  PDFs, all other figures and the existing provenance JSON untouched.
  Embedded PNG metadata explains the truncated y-axis and off-scale Q(0)=1.
- Reviewed code statically; execution and inspection of the zoomed PNG await
  the user. No numerical recomputation, commit or push.

- Subsequent user adjustment: global-Q limits are now **0.70–1.00**, with
  ticks every **0.05**. Updated PNG metadata and console message accordingly;
  Q(0)=1 lies at the upper limit. The PNG-only export option remains unchanged.
  This replaces the earlier 0.72–0.88 display range; execution remains with the user.

- On the next request, moved the global-Q legend to the upper-left corner.
  RMSD already used that position; other plots, numerical values and axis
  limits are unchanged. PNG regeneration remains user-executed.

## Residue-figure VMD palette alignment

- Read `notes/01_images/04_ankyrin_modules.png`: blue/red/bright green/purple
  modules, with the Yang boundaries confirmed by `notes/01_protein_analysis.md`.
  `report/01_utilities/03_ankyrin_modules.png` could not be decoded by the reader.
- Retrieved official VMD `Scene.C` default RGB definitions (lines 219–225):
  blue (0,0,1), red (1,0,0), green (0,1,0), purple (0.65,0,0.65), ColorIDs
  0/1/7/11. Source:
  https://www.ks.uiuc.edu/Research/vmd/doxygen/Scene_8C-source.html.
  No saved session-specific custom RGB values were found; these are the official
  base colors, not sampled RGB values affected by 3D lighting.
- Applied the palette to the existing regional headings and both panels'
  background spans at 12% opacity. Temperature curves and every numerical
  selection, boundary, annotation, marker, threshold, axis, legend and note
  remain unchanged.
- Added `--structural-only` for PNG-only regeneration, mutually exclusive with
  `--q-time-only`. It leaves all other figures, PDFs and the existing provenance
  JSON untouched; embeds the palette source in the PNG itself.
- No metrics recalculated and no Python/VMD execution by the assistant.
  Rendering and final visual inspection await the user's command. No commit/push.
