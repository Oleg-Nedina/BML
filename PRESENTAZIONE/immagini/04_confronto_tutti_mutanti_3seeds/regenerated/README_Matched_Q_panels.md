# Standalone matched-Q panels A, B and C

**Status:** the original three exports and their saved audit now exist; the
stored audit records 160 passing checks. The **black-error-bar / zero-baseline
revision of the chemical chart is prepared but not yet executed**.
Under `AGENTS.md`, the user runs Python; the assistant has not rendered this revision.

## Revise only the existing chemical chart (current request)

From `BML/`, Windows PowerShell:

```powershell
py scripts/plot_matched_q_panels.py --chemical-only --check-only
```

This checks all 15 recomputed mean/SD pairs and 45 seed means against the
existing `matched_q_panels_final_window.csv` with **zero tolerance**, verifies
the actual bar/error-bar/cap coordinates, and checks numeric labels for overlap.
It writes no figures or audit files. Share the output for validation.

After a successful check:

```powershell
py scripts/plot_matched_q_panels.py --chemical-only
```

This explicitly replaces only `Matched_Q_chemical_classes.png` and its matching
PDF in `06_presentation/regenerated_matched_comparison/`.
On Linux/WSL use `"$HOME/.venvs/bml/bin/python"` instead of `py`, with the same
script and flags.

The revised bars end at the unchanged means. Black ±sample-SD error bars use
1.2-point strokes and 3-point caps, with no pale rectangles. The y-axis starts
at 0 (upper limit 1.05, for legend/label headroom). Mean labels remain
three-decimal, 10.5-point text, now horizontal with a 5-point gap above each
upper error bar. The caption is exactly:

> Error bars represent ± sample SD across seed means (n = 3), not confidence intervals.

The existing colours, system/class ordering, `r` coefficients, fonts, margins,
grid, background, figure dimensions, 400 K temperature and 1.75–2.50 ns
analysis window are unchanged. Neither temporal figure is rendered or saved.
SHA256 checks verify that both temporal PNGs/PDFs **and the original CSV/audit
files** are byte-for-byte unchanged before/after export.

Previous chemical PNG/PDF bytes and a separate `checks.csv` / `provenance.json`
are preserved in a newly created
`chemical_class_revisions/<UTC_timestamp>/` directory. The old three-figure
provenance remains the historical record of the initial pale-cap exports;
the revision's provenance describes the updated chemical chart.

Source for error-bar options:
https://matplotlib.org/stable/api/_as_gen/matplotlib.axes.Axes.errorbar.html.
The numerical sources and original methods are unchanged; see below.

Matplotlib 3.10 compatibility: cap colour is checked through
`Line2D.get_markeredgecolor()`, not `get_color()`. A cap is an underscore marker;
`errorbar` assigns `ecolor` to its marker edge even if the unused connecting-line
colour retains the default `C0`. Both colours are now explicitly set to black.
Reference:
https://github.com/matplotlib/matplotlib/blob/v3.10.8/lib/matplotlib/axes/_axes.py#L3771-L3786.
This fixes the false “Error-bar cap colour, size or thickness changed” failure
without relaxing any mean/SD comparison.

## Initial three-figure export (not the targeted revision command)

Linux/WSL, using the existing project environment:

```bash
"$HOME/.venvs/bml/bin/python" scripts/plot_matched_q_panels.py --check-only
```

This checks the original five systems and all 15 Q tables, runs the original
numerical helpers without running the original plotter's main body, compares
results with the saved report, and inspects every plotted mean, SD polygon,
bar height and error-bar interval in memory. It saves no figures or reports.
Share the output before regarding the new plots as verified.

After a successful check:

```bash
"$HOME/.venvs/bml/bin/python" scripts/plot_matched_q_panels.py
```

This repeats the checks and saves the three PNGs, vector PDFs and audit files.
Without `--chemical-only`, it refuses to overwrite **any** of its existing
outputs, including audit files. There is deliberately no general `--force` flag.
If an initial export is interrupted, preserve
the partial files and discuss a new output location rather than deleting them.

Windows PowerShell, with NumPy and Matplotlib installed in the selected Python:

```powershell
py scripts/plot_matched_q_panels.py --check-only
```

```powershell
py scripts/plot_matched_q_panels.py
```

The commands have the same meaning on Windows; no SciPy, VMD or NAMD is needed.
Paths inside the script are relative and platform-independent.

## Expected figure paths

In this existing directory:

- `Matched_Q_hydrophilic_all_time.png`
- `Matched_Q_all_all_time.png`
- `Matched_Q_chemical_classes.png`

Project-required vector copies, with the same stems:
`06_presentation/regenerated_matched_comparison/*.pdf`.

All figures are 11.5 × 5.8 inches at 300 dpi (3450 × 1740 PNG pixels), with the
WT plotter's margins, DejaVu Sans fonts/sizes, light-grey background, solid
grid, white framed legend, two-decimal Q ticks and 0.85-point mean curves.
Both temporal figures share time and Q limits, including the full ±SD bands.
No panel letters, moving averages, interpolation or image cropping are used.
The chemical chart alone now uses the zero-based axis described above.

The WT screenshot is a **style reference only**. Its 300 K pilot data and
1.5 ns endpoint marker do not belong to the matched panels and are not added.

Colours in all three figures: WT red `#d62728`, K37L blue `#1f77b4`,
T103L orange `#ff7f0e`, double green `#2ca02c`, triple purple `#6a3d9a`.
Temporal SD bands have 13% opacity in the same hue. Chemical-class bars use
the main colours, end exactly at the means, and have conventional black
symmetric ±SD error bars. Numeric mean labels retain the original three-decimal format.
The legend/footer spells out the double/triple identities.

## Original inputs and unchanged numerical methods

Numerical data: **only** the 15 files
`05_analysis/<system>_s<1,2,3>_q_time.dat`, where system is:

1. `WT`
2. `K37L`
3. `T103L`
4. `K37L_T103L`
5. `K37L_H68G_T103L`

Each has 1251 observations, frames 0–1250, at 400 K. Time conversion is checked
against `04_md_simulations/<system>/*_400K_seed<1,2,3>.conf`.
No H68G-only series or additional temperature is present in the original panel.

| Original panel | Column(s), counting frame as column 0 | Aggregation |
|---|---|---|
| A | 2, `Q_phil_all` | Frame-wise seed mean ± sample SD, `ddof=1` |
| B | 1, `Q_all` | Same as A |
| C | 2, 1, 3: hydrophilic–all, all–all, hydrophobic–small | Temporal mean per seed over frames 875–1250 inclusive, then mean ± sample SD of the three seed means |

The final window is **1.75–2.50 ns**, 376 observations per seed, using
`max(1, int(nframes * 0.70))`, exactly as the original. Frame-level fluctuations
are not substituted for between-seed SD. The SD is not a confidence interval.

Q retains each trajectory's own frame-0 native-contact reference, protein
heavy atoms and a 4.5 Å contact cutoff. No explicit sequence-separation filter
is added. The literature `r` values in A/B/C are preserved as annotations,
not recomputed or interpreted as correlations measured in these simulations.

### Sources

- Original composite:
  `PRESENTAZIONE/immagini/04_confronto_tutti_mutanti_3seeds/fig9_matched_q_time_and_repeats.png`
  and `06_presentation/fig9_matched_q_time_and_repeats.pdf` (inspected).
- Original calculations: `scripts/10_plot_final_validation_bekker.py`,
  lines 124–127, 165–181, 200–206, 346–409. Only the pure `stack_ts`,
  `get_seed_vals` and `get_stat` definitions are extracted using Python's AST.
  Importing/executing the complete original script would overwrite its outputs
  and is deliberately avoided.
- Saved numerical cross-check:
  `05_analysis/bekker_table2_and_epistasis_report.txt`, main table.
- Q definitions: `scripts/09_analyze_matched_validation.tcl`, lines 126–180;
  contact wrappers: `scripts/VMDextensions.tcl`, lines 391–408.
- Graphical reference:
  `PRESENTAZIONE/immagini/02_wt_baseline/regenerated/WT_Q_time.png`;
  configuration: `scripts/plot_wt_presentation.py`, lines 234–251, 291–305.
  Existing `scripts/plot_matched_presentation.py` supplies the consistent
  palette, labels, directories and shared style wrapper.
- Shared I/O/independent statistics:
  `scripts/ale_multiseed/multiseed_common.py`.
- NumPy SD:
  https://numpy.org/doc/stable/reference/generated/numpy.std.html.
- Matplotlib export:
  https://matplotlib.org/stable/api/_as_gen/matplotlib.pyplot.savefig.html.
- Original literature annotation: Bekker, Ma & Kamiya (2019),
  *Protein Science* 28:429–438, Table II.

## Verification outputs and acceptance criteria

- `matched_q_panels_checks.csv`: comparisons, array sizes, maximum absolute
  differences, tolerances and PASS status. Plotted temporal coordinates/band
  bounds and bar/whisker values must match the original helper results exactly;
  independent floating-point calculations allow `1e-14`; the historical report
  allows only its four-decimal rounding (`0.0000500001`).
- `matched_q_panels_final_window.csv`: all 15 class/system combinations,
  individual seed means, group means, SD and exact window.
- `matched_q_panels_provenance.json`: SHA256 input hashes, library versions,
  methods, colours, frame window, random seeds and output paths.

Success requires all numerical checks to pass **and** visual inspection of
the exported PNG/PDF files: no clipped labels, unobscured curves/SD, readable
five-system comparisons, matching temporal scales and no panel letters.
Do not claim runtime verification before running the script. The assistant's
inspection of the original report is not a fresh numerical recomputation.

This is a descriptive replot, not evidence that the final window is equilibrated,
that setup differences have been resolved, or that a mutant has a higher
experimental melting temperature.
