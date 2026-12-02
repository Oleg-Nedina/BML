# Matched MD — five systems, three seeds, 400 K

**Status: implementation prepared; numerical aggregation and rendering must be
executed by the user.** Original results and figures remain untouched.

## Run from `BML/`

```bash
"$HOME/.venvs/bml/bin/python" scripts/plot_matched_presentation.py --check-only
"$HOME/.venvs/bml/bin/python" scripts/plot_matched_presentation.py
```

1. The first command checks the 15 replicas, timing, columns, mask, reference tag,
   seven windows and consistency with both existing summary tables and the
   approximate checkpoints. It writes nothing. Share any discrepancy output
   before treating the plots as validated.
2. The second exports only the six requested matched-comparison figures and
   summaries into this directory. It does not rerun MD/VMD or change anything in
   `05_analysis/`, the WT pilot directory, original reports or WT/triple figures.
   The environment needs only NumPy and Matplotlib, not SciPy.

On Windows, use an equivalent Python environment and `py` in place of the
environment's interpreter. All project paths are relative to `BML/`.

## Outputs

- `01_all_variants_Q_time.png`
- `02_all_variants_Q_seeds.png`
- `03_all_variants_RMSD_time.png`
- `04_all_variants_RMSD_seeds.png`
- `05_all_variants_Q_regions.png`
- `06_all_variants_critical_residues.png`

PNG resolution is 300 dpi. Project-required vector copies of the same six
figures go to `06_presentation/regenerated_matched_comparison/`.
The shared WT plotter provides grey panels/grid, fonts and figure proportions.
System colors remain WT red, K37L blue, T103L orange, double green and triple
`#6a3d9a`; VMD region colors apply only to regional labels.

Numerical outputs:

- `numerical_summary.txt`: individual seed means, group means ± sample SD,
  methods, configurations and discrepancies.
- `final_window_summary.csv`: RMSD, Q all-all, Q hydrophilic-all, Q hydrophobic-small.
- `window_sensitivity.csv`: those four observables for **all seven requested
  intervals**, ending at 2.50 ns, without window selection based on performance.
- `regional_q_summary.csv`: four region-to-protein contact fractions.
- `critical_residue_counts.csv`: counts per seed and inter-seed statistics.
- `consistency_checks.csv`: calculated values, rounded historical values,
  tolerances and differences, including per-seed checks where available.
- `provenance.json`: input SHA256 hashes, runtime versions, settings and methods.
- `run_status.json`: distinguishes incomplete/error output from six successful
  exports. Even successful exports still require visual review.

All final-window CSV statistics use frames 875–1250 inclusive (376 observations
per seed). CSV means retain more precision than the concise text summary.
The three individual points are offset deterministically (left-to-right: s1,
s2, s3), never connected; filled diamonds to their right show group means.
Error bars/bands are **SD, not confidence
intervals**.

## Sources and scientific definitions

- `scripts/09_analyze_matched_validation.tcl`, lines 77–105, 126–218:
  backbone alignment/RMSD, heavy-atom contacts, selections and residue Qᵢ.
- `scripts/10_plot_final_validation_bekker.py`, lines 120 and 124–129:
  exact critical screen and final-30% convention. The new script does **not**
  import/run this original plotter, which would overwrite its original report.
- `scripts/ale_multiseed/multiseed_common.py`: reused configuration readers,
  frame/residue validation, tagged Qᵢ loading and seed-axis sample statistics.
- `04_md_simulations/<system>/*_400K_seed<1,2,3>.conf`: 2 fs timestep,
  `dcdfreq 1000`, 1,250,000 MD steps; time = actual frame index × 0.002 ns.
- Only `05_analysis/<system>_s<1,2,3>_{q_time,observables,q_per_residue}.dat`
  are numerical inputs. No WT pilot numerical tables are loaded.
- Existing comparison tables:
  `PRESENTAZIONE/supporto_tabelle/01_bekker_table2_e_varianza_5_sistemi.txt`
  and `05_analysis/bekker_table2_and_epistasis_report.txt`.
- Yang et al. (1998), doi:10.1016/S0969-2126(98)00063-X:
  N-terminal 1–27; repeat 1 28–60; repeat 2 61–93; C-terminal 94–118.
- NumPy sample statistics:
  https://numpy.org/doc/stable/reference/generated/numpy.std.html.

Q columns, including the frame column at index zero:

| Index | Saved column | Use |
|---|---|---|
| 1 | `Q_all` | Global all-all |
| 2 | `Q_phil_all` | Hydrophilic-all |
| 3 | `Q_phob_small` | Hydrophobic-small |
| 4 | `Q_ANK1` | N-terminal 1–27 |
| 5 | `Q_ANK2` | Repeat 1, 28–60 |
| 6 | `Q_ANK3` | Repeat 2, 61–93 |
| 7 | `Q_ANK4` | C-terminal 94–118 |

Backbone RMSD is column 1 of `*_observables.dat`, not functional-mask RMSD.
Q is calculated against **each trajectory's own frame-0 contact network**,
not a common WT structure; the cutoff is 4.5 Å on protein heavy atoms.
There is no explicit sequence-separation filter in the native-contact wrappers.
Regional Q is region-to-whole-protein native-contact retention, **not an
arithmetic mean of per-residue Qᵢ**.
The `Yang1998_Frame0_DCD` tags, current analysis selections, saved headers and
report comparisons are checked. This is not a new coordinate-level calculation.

Critical residues are counted **separately for each seed**, using its saved,
final-window mean Qᵢ: strictly `<0.60`, contacts `>=30`, functional mask `0`,
residues `4..115`. Counting below threshold after averaging Qᵢ across seeds would
be a different analysis and is not done.

## Validation and limitations

- Every frame is preserved; no interpolation, truncation to shortest trajectory
  or temporal moving average. Q(0)=1 and RMSD(0)=0 are required.
- Temporal bands use SD across three contemporaneous replica values. Summary
  SD uses the three **within-seed temporal means**, not pooled frames.
- Plot limits include all displayed points/error bars; temporal Q limits also
  account for individual trajectories, with preferred 0.70–1.02 coverage.
- Compare `--check-only` output with the historical tables. A mismatch beyond
  their printed rounding is reported with its source and delta; never corrected
  by substituting historical/expected values.
- Existing WT/mutant initial-cell differences are reported from configurations.
  No new setup adjustment or quantification of their effect is attempted.
- Relative timing is configuration/table based, not a fresh DCD-header audit.
  The final 30% does not automatically establish equilibration; the SD does not
  establish significance or predict experimental melting temperatures.
- Before presentation, inspect all six PNGs/PDFs: visible frame-0 Q, unobscured
  curves/error bars, matching panel scales, readable legends and no clipping.
  The assistant has not executed this script or validated newly rendered images.
