# WT pilot figures — separate regeneration

## Current status

**Four-figure set only; regional Q is excluded.**
The previous four exports are present, and their metadata records a user run on
30 November 2026. The new grey-background/layout revision has not yet been run
or visually validated. Repository rules require the user to execute Python.
No original data, figures, VMD images, configurations or reports were changed.

Run from `BML/`, using an environment with NumPy and Matplotlib:

```bash
python3 scripts/plot_wt_presentation.py --check-only
python3 scripts/plot_wt_presentation.py
```

On Windows, use `py` instead of `python3`. The first command checks data without
writing anything; the second overwrites only the four listed PNG figures and
their vector copies, and refreshes export provenance. The plotting API is
documented in the script and at
https://matplotlib.org/stable/api/_as_gen/matplotlib.pyplot.savefig.html.
There is no SciPy dependency.

### Available from saved tables

- `WT_RMSD_time.png`
- `WT_Q_time.png`
- `WT_Rg_SASA.png` (horizontal panels)
- `WT_structural_regions_corrected.png` (K37, H68, T103 in **both** panels)

PNG exports are 300 dpi. Vector copies go to
`06_presentation/regenerated_wt_baseline/`, satisfying the project PDF rule.
RMSD and global Q use identical dimensions and a 0–2.5 ns axis. No smoothing,
bands, extrapolation or thresholds on global Q are applied.
All panels use a shared light-grey background (`#f2f2f2`) and visible solid
grey grid (`#c7c7c7`, linewidth 0.8, alpha 0.8), retaining low-opacity regional
shading in the residue-level plot. Legends sit inside or immediately below the
axes; no detached top legends. Figure margins and panel gaps are reduced.
`provenance.json` records inputs, CRC32 fingerprints, runtime versions, methods,
window definitions, export status and limitations when the user runs the script.
CRC32 is a reproducibility fingerprint, not a cryptographic authenticity claim.

### Excluded: `WT_Q_regions.png`

The legacy `q_time_*.dat` headers name `Q_ANK1..4` but do **not** specify boundaries.
The saved `unstable_residues_report.txt` still assigns 28–34 to ANK1, 61–67 to
ANK2, etc., unlike the current analysis script. This does not prove which
boundaries produced the temporal columns, but prevents certifying them from the
current code alone. Simply relabeling those columns would be unsafe.

Neither original `02_wt_baseline/wt_300K.dcd` nor `wt_400K.dcd` is present in this
checkout. The DCDs in `04_md_simulations/WT/` are later, different-seed runs and
must **not** be used as substitutes.

The current request explicitly excludes this figure rather than asking for its
recovery. The plotter contains no regional-Q export or recovery path and ignores
any recovery cache. Do **not** run `scripts/recompute_wt_slide_data.tcl` for this
styling task; that historical script remains untouched.

`WT_Alpha_Hbonds.png`, `fig5_wt_baseline_plots.png` and
`fig5b_wt_analysisMD_observables.png` are also excluded. An explicit output
allowlist prevents this plotter from exporting anything beyond the four retained
figure names. Existing original figures are never removed or overwritten.

## Scientific audit and interpretation

**Primary sources:** `scripts/03_analyze_wt_baseline.tcl`,
`scripts/VMDextensions.tcl:391–408`, `02_wt_baseline/wt_300K.conf` and
`wt_400K.conf`. Structural regions follow Yang et al. (1998),
doi:10.1016/S0969-2126(98)00063-X, as recorded in
`report/01_protein_characterization.md` and
`report/01_utilities/02_ankyrin_region_summary.csv`.

- **Timing:** 2 fs × `dcdfreq 1000` = 2 ps = **0.002 ns/frame**.
  The saved tables span frames **0–750** and **0–1250**, consistent with
  **1.5 ns** and **2.5 ns** relative to frame 0. These are configuration/table
  checks, not independent confirmation of the absent DCD headers or run logs.
- **Reference:** the current analysis loads PSF + DCD, **not** a reference PDB.
  RMSD and Q use each trajectory's own first DCD frame; saved RMSD(0)=0 and Q(0)=1.
  The script comment calling this frame “minimized” is not independent evidence
  of its exact output timestep.
- **Native contacts:** `protein and noh`, 4.5 Å, via VMD `measure contacts`.
  The wrappers implement no explicit exclusion by sequence separation.
  VMD excludes directly bonded atom pairs; that is **not** exclusion of all
  sequence-neighbour residue contacts.
  See https://www.ks.uiuc.edu/Research/vmd/current/ug/node138.html.
- **Regional Q:** reference contacts between a region selection and the whole
  protein selection, using the original VMD counting convention (overlapping
  selections). It is **not** an arithmetic mean of per-residue Qᵢ or four
  disjoint contributions that can simply be added.
- **Residue Qᵢ:** residue heavy atoms against all other residue heavy atoms;
  the saved report specifies frames **875–1250 of 1251**, i.e. **1.75–2.50 ns**,
  selected using `int(0.70 * nframes)`. This window is not certified equilibrated.
- **RMSF:** the existing tables cover all frames, 0–750 at 300 K and 0–1250
  at 400 K, after backbone alignment to their respective frame 0.
  Unequal durations remain explicitly disclosed; a matched RMSF
  cannot be reconstructed from aggregated RMSF values.
- **Rg/SASA:** original `measure rgyr $protein` and
  `measure sasa 1.4 $protein`; both use the protein selection, including hydrogens.
  No mass-weight option is passed to `measure rgyr`: the official VMD `measure`
  documentation specifies equal weights by default. Do not repeat the report's
  description of these saved values as mass-weighted Rg.
- **Site identities:** original `01_structures/raw/2MYO.pdb` Cα ATOM records
  identify LYS37, HIS68 and THR103. CHARMM HSD68 is displayed as WT **H68**.
  Current saved Qᵢ values are **K37: 0.4000; H68: 0.7742; T103: 0.6271**.
  Only K37 is below 0.60 in this saved table. Selection for later mutagenesis
  must not be equated with passing the exploratory low-Qᵢ screen.
- No additional unstable-residue scatter is shown, avoiding the older plotter's
  incorrect candidate criteria (`Qᵢ < 0.65`, inconsistent contact minimum).
- The report's older Q description (first DCD Q≈0.825, late Q≈0.695) and mutation
  Qᵢ values do not describe the current saved table. They were **not** used as
  numerical inputs, and reports remain unchanged.
- Region colors are blue/red/green/purple, matching the characterization caption
  and the user's mapping. The supplied `03_ankyrin_modules.png` could not be
  decoded by the image-reading tool, so its exact pixel colors were not verified.

## Before using the slides

- Confirm the console reports 751/1251 frames, 0.002 ns/frame and the correct endpoints.
- Inspect all exported PNGs/PDFs: readable legends, no clipped annotations,
  original Q=1 visible, and 300 K ends at 1.5 ns.
- Check K37, H68, T103 labels, dashed lines and markers in both residue panels.
- Confirm region boundaries at **27.5, 60.5, 93.5** and low-opacity region colors.
- After the new run, `provenance.json` must say `four_figures_exported`, list
  the four exclusions, and record the grey panel/grid styling. Old exports and
  their metadata do not validate the new rendering before the user runs it.
- Rendering success does not establish equilibration, contact-definition
  equivalence with old reports, statistical significance or experimental stability.
