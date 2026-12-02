# Final WT versus triple-mutant comparison

**Prepared, not yet executed or rendered by the assistant.** Run the new
plotter yourself under the repository execution policy. Previous figures and
original numerical results remain unchanged.

## Run from `BML/`

Linux/WSL, using the existing project environment:

```bash
"$HOME/.venvs/bml/bin/python" -B scripts/plot_wt_triple_presentation.py --check-only
```

Windows PowerShell, with NumPy/Matplotlib available to the Python launcher:

```powershell
py -B scripts/plot_wt_triple_presentation.py --check-only
```

1. Check-only validates the six required replicas, frame/residue coverage,
   definitions, cached STRIDE assignments, seed identities and numerical agreement
   with the existing WT/triple and H-bond/helix tables, including the five saved
   local-profile checkpoints. It writes no figures, tables or export metadata.
   **Stop and share the output before exporting**, including any warnings.
2. After reviewing the check-only output, remove `--check-only` from the same
   command to produce only the three requested figures, each as
   **300-dpi PNG and vector PDF in this directory**, plus the supporting tables
   and export metadata. The same three PDFs are archived in
   `06_presentation/regenerated_wt_triple/` under the project PDF rule.
   No original plotter or MD/VMD analysis is executed.

Command source: `scripts/plot_wt_triple_presentation.py`, `main()` and its
`--check-only` argument. `-B` prevents Python bytecode-cache writes. SciPy is
not needed: no new tests are introduced and no unverified historical p-values
are retained.

## Figures and summaries

- `01_WT_vs_triple_local_analysis.{png,pdf}`: three aligned panels, all
  118 residues; full-trajectory Cα RMSF, final-window residue Qᵢ and descriptive
  difference in mean Qᵢ. Same exact VMD region colors and 12% shading as the
  baseline script. K37L/H68G/T103L guides, functional-mask strip and exploratory
  Qᵢ=0.60 threshold are included.
- `02_WT_vs_triple_helical_persistence.{png,pdf}`: H1–H7, three individual seed
  values and mean ± sample SD; H3/H7 subtly highlighted, **H6 retained**.
  Error bars may extend past 100%; they are not capped.
- `03_WT_vs_triple_functional_mask_RMSD.{png,pdf}`: complete 0–2.5 ns
  inter-seed mean ± SD and final-window seed points plus group mean ± SD.
- `supporting_summary.csv` and `supporting_summary.md`: all 17 requested
  observables/helix values, individual seeds, inter-seed statistics, signed
  absolute-unit differences, relative percent changes and percentage points.
- `consistency_checks.csv`, `provenance.json`, `run_status.json`: traceable
  numerical comparisons, source hashes and export completion state.

## Source definitions and safeguards

- Source `09_analyze_matched_validation.tcl` aligns **the global protein
  backbone** to its own DCD frame 0, then measures RMSD on the original
  24-residue functional-mask backbone. **No mask-only fit** is performed.
  The mask is checked against the baseline analysis's original mask definition
  and every saved Qᵢ mask column; no pilot numerical tables are used.
- RMSF files use all frames, **0–2.50 ns**. Saved Qᵢ values use
  **1.75–2.50 ns**, frames **875–1250 inclusive**, relative to each trajectory's
  own initial heavy-atom native-contact network (4.5 Å). ΔQᵢ therefore compares
  retention fractions, not a shared list of WT contacts.
- Source `12_analyze_hbonds_and_helices.tcl` supplies `*_helices_geom.dat`
  fractions at every saved frame. Persistence is the average fraction of
  native-helix residues assigned **STRIDE `H`**, not a whole-helix survival
  probability. `G/I` assignments are not counted as α-helix.
- The STRIDE matrices are sampled every **two** frames. They are used to verify
  the cached helix fractions, **not** to replace the full-frame persistence data.
- Native helices: H1 3–12; H2 15–23; H3 39–44; H4 49–57; H5 71–77;
  H6 82–89; H7 112–117. Source definitions and table column order are checked.
- H-bonds use **only** `*_hbonds35_prot.dat` and `*_hbonds35_bb.dat`:
  `-dist 3.5 -ang 30 -polar yes -type unique`. The angle is deviation from
  linearity. The backbone selection is **all protein backbone**, not just the
  seven helices. Generic `*_hbonds.dat` files are never used as fallbacks.
- Critical counts: for each seed, Qᵢ<0.60, at least 30 initial contacts, no
  functional-mask positions, residues 4–115. Do not count after pooling Qᵢ.
- Summary differences distinguish **percentage points** from **relative %**.
  The older report's `100×ΔQ` values labeled `%` are pp differences; the new
  table labels them correctly without changing the source report.
- Historical p-values are omitted, not relabeled as significant or nonsignificant.
  They were unadjusted Welch tests and are not independently reverified here.
  All presented differences remain descriptive; no per-residue tests are added.
- Existing WT/mutant cell differences remain documented. This plotting pass
  neither corrects them nor establishes equilibration, thermostability or
  preservation of biochemical binding function.

Primary sources: `scripts/09_analyze_matched_validation.tcl`,
`scripts/12_analyze_hbonds_and_helices.tcl`, original plotters `11`/`12`,
the two presentation tables requested by the user, and the previous matched
summary if present. Shared readers/statistics and previous plotting-style
functions are imported safely; their executable `main` routines are not called.

## Validation still required

Inspect all three PNGs/PDFs for readable region/mutation labels, unobscured
curves and error bars, all 118 residues, a symmetric ΔQᵢ axis, visible H6 values,
matching WT/triple colors and a 24-position mask. Confirm the run status says
`three_figures_exported_visual_review_pending`. Successful export does not
replace scientific or visual review.
