# WT versus triple mutant — supporting summary

400 K; three independent velocity seeds per system. Final window: **1.75–2.50 ns inclusive (frames 875–1250; 376 observations per seed)**.
Triple = **K37L + H68G + T103L**. Values are mean ± **sample inter-seed SD (ddof=1)**, not confidence intervals. Seed values are ordered s1 / s2 / s3.

## Final-window observables

| Metric | WT seeds | WT mean ± SD | Triple seeds | Triple mean ± SD | Δ (Triple − WT) | Relative Δ (%) |
|---|---|---|---|---|---|---|
| Global Q all-all (fraction) | 0.7521 / 0.7578 / 0.7589 | 0.7563 ± 0.0036 | 0.7786 / 0.7765 / 0.7780 | 0.7777 ± 0.0011 | +0.0214 (+2.14 pp) | +2.83% |
| Q hydrophilic-all (fraction) | 0.7337 / 0.7371 / 0.7340 | 0.7349 ± 0.0019 | 0.7563 / 0.7525 / 0.7582 | 0.7557 ± 0.0029 | +0.0207 (+2.07 pp) | +2.82% |
| Backbone RMSD (Å) | 5.25 / 3.68 / 5.18 | 4.70 ± 0.88 | 3.30 / 4.07 / 4.14 | 3.84 ± 0.47 | -0.86 Å | -18.39% |
| Functional mask RMSD (Å) | 6.44 / 3.49 / 5.90 | 5.28 ± 1.57 | 2.89 / 4.76 / 4.42 | 4.02 ± 0.99 | -1.25 Å | -23.73% |
| Radius of gyration (Å) | 15.83 / 14.41 / 15.29 | 15.18 ± 0.72 | 14.97 / 14.61 / 15.66 | 15.08 ± 0.54 | -0.10 Å | -0.63% |
| SASA (Å²) | 8202.8 / 7432.5 / 7934.1 | 7856.5 ± 391.0 | 7646.8 / 7602.3 / 7882.9 | 7710.7 ± 150.8 | -145.8 Å² | -1.86% |
| Overall α-helical content (%) | 49.22 / 50.52 / 47.65 | 49.13 ± 1.43 | 53.11 / 59.25 / 51.96 | 54.78 ± 3.92 | +5.64 pp | +11.49% |
| Total intraprotein H-bonds (3.5 Å / 30°) (bonds) | 44.6 / 44.7 / 44.1 | 44.5 ± 0.4 | 45.1 / 51.2 / 46.6 | 47.6 ± 3.2 | +3.1 bonds | +7.06% |
| Backbone H-bonds (3.5 Å / 30°) (bonds) | 30.3 / 31.6 / 27.4 | 29.7 ± 2.2 | 31.3 / 33.0 / 31.8 | 32.0 ± 0.9 | +2.3 bonds | +7.67% |
| Critical scaffold residues (residues) | 20.0 / 20.0 / 19.0 | 19.7 ± 0.6 | 11.0 / 14.0 / 16.0 | 13.7 ± 2.5 | -6.0 residues | -30.51% |

## Native α-helical persistence

| Metric | WT seeds | WT mean ± SD | Triple seeds | Triple mean ± SD | Δ (Triple − WT) | Relative Δ (%) |
|---|---|---|---|---|---|---|
| H1 persistence (3–12) (%) | 99.4 / 99.5 / 98.8 | 99.3 ± 0.4 | 99.7 / 99.8 / 99.5 | 99.7 ± 0.2 | +0.40 pp | +0.40% |
| H2 persistence (15–23) (%) | 97.6 / 99.4 / 60.1 | 85.7 ± 22.2 | 99.0 / 80.2 / 95.2 | 91.5 ± 9.9 | +5.76 pp | +6.72% |
| H3 persistence (39–44) (%) | 48.4 / 99.8 / 49.9 | 66.0 ± 29.3 | 77.6 / 96.5 / 93.5 | 89.2 ± 10.2 | +23.18 pp | +35.12% |
| H4 persistence (49–57) (%) | 99.5 / 96.6 / 95.6 | 97.2 ± 2.0 | 99.0 / 99.3 / 98.1 | 98.8 ± 0.6 | +1.57 pp | +1.61% |
| H5 persistence (71–77) (%) | 99.8 / 71.7 / 99.9 | 90.5 ± 16.3 | 97.2 / 94.6 / 99.4 | 97.1 ± 2.4 | +6.57 pp | +7.26% |
| H6 persistence (82–89) (%) | 99.5 / 99.8 / 99.0 | 99.5 ± 0.4 | 74.8 / 99.8 / 99.6 | 91.4 ± 14.4 | -8.06 pp | -8.10% |
| H7 persistence (112–117) (%) | 83.8 / 85.2 / 40.0 | 69.6 ± 25.7 | 81.6 / 86.1 / 86.3 | 84.7 ± 2.7 | +15.03 pp | +21.58% |

**Δ is a signed difference in native units**, not its absolute magnitude. **pp = percentage points**. Relative Δ is 100 × (Triple − WT) / WT; for fraction-valued Q, the pp difference is 100 × ΔQ. A missing relative change means the WT denominator is zero.

## Methods and interpretation

- RMSF: full trajectories (0–2.50 ns). Qᵢ: final 30% (1.75–2.50 ns). Mean ± inter-seed SD, n = 3.
- Qᵢ uses each trajectory's own initial contact network, not a shared WT network; ΔQᵢ compares retention fractions, not identical contact pairs.
- Reference contacts: protein heavy atoms, cutoff 4.5 A, VMD measure contacts; no explicit sequence-separation filter in the wrappers.
- After global backbone alignment, relative to each trajectory's own initial structure; no independent fit of the mask.
- Mask: original 24 residue positions from the analysis Tcl, checked against every saved residue-mask column. Structural preservation does not prove binding function.
- Helical persistence: for each seed, average the existing native-helix STRIDE-H residue fractions over frames 875..1250, then compute inter-seed mean and sample SD.
- Use all-frame helices_geom H fractions, not the every-two-frame STRIDE matrix as a substitute. Codes for G/I are not counted as alpha-helix.
- H-bonds: only *_hbonds35_prot.dat and *_hbonds35_bb.dat; -dist 3.5 -ang 30 -polar yes -type unique, as in analysis 12. The 30-degree cutoff is deviation from linearity.
- Backbone H-bonds use protein and backbone across the whole protein, not a selection restricted to the seven native helices.
- Critical scaffold count is calculated separately for each seed: mean Q_i<0.60, initial contacts>=30, mask=0, residues 4..115.
- Rg preserves the original VMD measure rgyr without mass weighting; SASA preserves the original protein selection and 1.4 A probe.
- All summary values use the final 1.75..2.50 ns window. Only the local RMSF profiles use full 0..2.50 ns trajectories.
- Error bars/bands are sample SD across three independent seed-derived values (ddof=1), not confidence intervals. No temporal or residue smoothing.
- All differences are descriptive. No per-residue hypothesis tests are performed. Historical unadjusted Welch p-values are not carried forward because this script does not independently reverify them; no significance claims are made.
- Relative percent change = 100*(Triple-WT)/WT. For fractions, percentage-point difference = 100*(Triple-WT); for values already in %, it equals Triple-WT. Percentage points are not relative percentage changes.
- Source/header/cache checks do not constitute an independent coordinate-level recalculation or a fresh DCD-header audit. The final window alone does not establish equilibration or experimental thermostability.
- Functional-mask residues (PDB numbering): `4, 5, 7, 8, 9, 11, 12, 14, 16, 17, 34, 36, 41, 44, 45, 47, 66, 67, 69, 77, 78, 80, 99, 100`.
- H6 is included without selection or censoring. H3/H7 highlighting is presentational and is not a significance annotation.

## Consistency checks and limitations

196 comparisons with existing numerical tables; **0 discrepancies** beyond printed rounding.
See `consistency_checks.csv` for every source, tolerance and difference. Computed data are never replaced with expected or historical values.
- Existing WT/triple initial cell vectors differ; no setup change or new effect estimate is made.

No original p-values are retained, and no new inferential test is performed. In particular, local ΔQᵢ, helical differences and functional-mask RMSD differences must not be described as statistically significant from these plots.

Source definitions: `scripts/09_analyze_matched_validation.tcl`, `scripts/12_analyze_hbonds_and_helices.tcl`; historical comparisons: `PRESENTAZIONE/supporto_tabelle/02_tabella_confronto_1vs1_WT_vs_Triplo.txt` and `03_tabella_hbonds_e_7_eliche_H1_H7.txt`. Original files are unchanged.

Rendered output still requires visual inspection for overlap, clipping and readability.
