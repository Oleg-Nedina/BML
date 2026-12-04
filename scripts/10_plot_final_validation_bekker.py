#!/usr/bin/env python3
"""
10_plot_final_validation_bekker.py
Unified multi-seed (n = 1..3 velocity seeds) 400 K MD comparison across all variants
in 05_analysis/ (WT, K37L, T103L, K37L_T103L, K37L_H68G_T103L, optional H68G).
Structural regions: Yang et al. (1998) — N-term (1–27), Repeat 1 (28–60),
Repeat 2 (61–93), C-term (94–118).

Outputs (100% clean, presentation-ready English):
  1. 05_analysis/bekker_table2_and_epistasis_report.txt
  2. 06_presentation/fig9_matched_q_time_and_repeats.pdf
  3. 06_presentation/fig10_per_residue_delta_qi_and_rmsf.pdf
  4. 06_presentation/fig11_epistatic_cycle_and_observables.pdf
"""

import os
import sys
import re
import glob
import numpy as np
from scipy import stats
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from palette_style import (
    apply_figma_style, save_pdf_png,
    RED, OFFWHITE, LIGHTBLUE, SKYBLUE, MIDBLUE, DARKBLUE, SLATE,
    VARIANT_COLORS, REGION_FILLS,
)
apply_figma_style()

os.makedirs("05_analysis", exist_ok=True)
os.makedirs("06_presentation", exist_ok=True)

VARIANT_ORDER = ["WT", "K37L", "T103L", "K37L_T103L", "K37L_H68G_T103L", "H68G"]
VARIANT_LABELS = {
    "WT":              "WT (2MYO)",
    "K37L":            "K37L (Rep1)",
    "T103L":           "T103L (C-term)",
    "K37L_T103L":      "K37L+T103L (Double)",
    "K37L_H68G_T103L": "K37L+H68G+T103L (Triple)",
    "H68G":            "H68G (Rep2)",
}
SHORT_XLABELS = {
    "WT":              "WT\n(2MYO)",
    "K37L":            "K37L\n(Rep1)",
    "T103L":           "T103L\n(C-term)",
    "K37L_T103L":      "Double\nK37L+T103L",
    "K37L_H68G_T103L": "Triple\n3-Mut",
    "H68G":            "H68G\n(Rep2)",
}
BUILDMODEL_DDG = {
    "WT":              (0.000, 0.000),
    "K37L":            (-2.438, 0.870),
    "T103L":           (-1.150, 0.143),
    "K37L_T103L":      (-3.652, 0.656),
    "K37L_H68G_T103L": (-5.032, 0.210),
    "H68G":            (-1.730, 0.009),
}

ANK_BOUNDS = REGION_FILLS


def _seed_sort_key(path):
    m = re.search(r"_s(\d+)_", os.path.basename(path))
    return int(m.group(1)) if m else 999


data_by_var = {}

for vname in VARIANT_ORDER:
    q_files = sorted(glob.glob(f"05_analysis/{vname}_s*_q_time.dat"), key=_seed_sort_key)
    if not q_files:
        continue

    reps = []
    for qf in q_files:
        m = re.search(r"_s(\d+)_", os.path.basename(qf))
        seed_id = int(m.group(1)) if m else len(reps) + 1
        prefix = qf.replace("_q_time.dat", "")
        obs_f = f"{prefix}_observables.dat"
        rmsf_f = f"{prefix}_rmsf.dat"
        qi_f = f"{prefix}_q_per_residue.dat"
        hb_f = f"{prefix}_hbonds.dat"

        q_arr = np.loadtxt(qf)
        obs_arr = np.loadtxt(obs_f) if os.path.exists(obs_f) else None
        rmsf_arr = np.loadtxt(rmsf_f) if os.path.exists(rmsf_f) else None
        hb_arr = np.loadtxt(hb_f) if os.path.exists(hb_f) else None

        res_ids, res_names, n_cont, qi_vals, is_mask = [], [], [], [], []
        if os.path.exists(qi_f):
            with open(qi_f) as f:
                for line in f:
                    if not line.startswith("#") and line.strip():
                        p = line.split()
                        res_ids.append(int(p[0]))
                        res_names.append(p[1])
                        n_cont.append(int(p[2]))
                        qi_vals.append(float(p[3]))
                        is_mask.append(int(p[4]))
        res_ids = np.array(res_ids)
        n_cont = np.array(n_cont)
        qi_vals = np.array(qi_vals)
        is_mask = np.array(is_mask)

        scaffold_unstable_60 = int(np.sum((is_mask == 0) & (res_ids > 3) & (res_ids < 116) & (n_cont >= 30) & (qi_vals < 0.60)))
        scaffold_unstable_75 = int(np.sum((is_mask == 0) & (res_ids > 3) & (res_ids < 116) & (n_cont >= 30) & (qi_vals < 0.75)))
        total_unstable = int(np.sum((res_ids > 3) & (res_ids < 116) & (n_cont >= 30) & (qi_vals < 0.75)))

        nf = len(q_arr)
        f_start = max(1, int(nf * 0.70))
        q_win_mean = np.mean(q_arr[f_start:, 1:], axis=0)
        q_win_std = np.std(q_arr[f_start:, 1:], axis=0)
        obs_win_mean = np.mean(obs_arr[f_start:, 1:], axis=0) if obs_arr is not None else np.zeros(6)
        obs_win_std = np.std(obs_arr[f_start:, 1:], axis=0) if obs_arr is not None else np.zeros(6)
        hb_win_mean = float(np.mean(hb_arr[f_start:, 1])) if hb_arr is not None else 0.0
        hb_win_std = float(np.std(hb_arr[f_start:, 1])) if hb_arr is not None else 0.0

        reps.append({
            "seed_id": seed_id,
            "q_arr": q_arr,
            "obs_arr": obs_arr,
            "rmsf_arr": rmsf_arr,
            "hb_arr": hb_arr,
            "qi_vals": qi_vals,
            "res_ids": res_ids,
            "res_names": res_names,
            "is_mask": is_mask,
            "n_cont": n_cont,
            "q_win": q_win_mean,
            "q_win_std": q_win_std,
            "obs_win": obs_win_mean,
            "obs_win_std": obs_win_std,
            "hb_win": hb_win_mean,
            "hb_win_std": hb_win_std,
            "scaffold_unstable": scaffold_unstable_75,
            "scaffold_unstable_60": scaffold_unstable_60,
            "total_unstable": total_unstable,
        })

    data_by_var[vname] = reps

if not data_by_var:
    print("WARNING: No files found in 05_analysis/. Run scripts/09_analyze_matched_validation.tcl first.")
    raise SystemExit(0)

active_vars = [v for v in VARIANT_ORDER if v in data_by_var]
max_seeds = max(len(data_by_var[v]) for v in active_vars)


def get_seed_vals(reps, key, col=None):
    return [float(r[key][col] if col is not None else r[key]) for r in reps]


def get_stat(reps, key, col=None):
    vals = get_seed_vals(reps, key, col)
    if len(reps) >= 2:
        return float(np.mean(vals)), float(np.std(vals, ddof=1))
    r = reps[0]
    std_key = f"{key}_std"
    sval = float(r[std_key][col] if col is not None else r[std_key]) if std_key in r else 0.0
    return float(vals[0]), sval


def welch_p(reps_mut, reps_wt, key, col=None):
    if len(reps_mut) < 2 or len(reps_wt) < 2:
        return None
    v1 = get_seed_vals(reps_mut, key, col)
    v2 = get_seed_vals(reps_wt, key, col)
    _, pval = stats.ttest_ind(v1, v2, equal_var=False)
    return float(pval) if np.isfinite(pval) else None


def fmt_p(p):
    if p is None:
        return "n/a"
    stars = "***" if p < 0.001 else ("**" if p < 0.01 else ("*" if p < 0.05 else ("†" if p < 0.10 else "")))
    return f"p={p:.3f}{stars}"


def stack_ts(reps, arr_key, col):
    min_nf = min(len(r[arr_key]) for r in reps)
    mat = np.array([r[arr_key][:min_nf, col] for r in reps])
    t_ns = np.linspace(0.0, 2.50, min_nf)
    mean = np.mean(mat, axis=0)
    sd = np.std(mat, axis=0, ddof=1) if len(reps) >= 2 else np.zeros(min_nf)
    return t_ns, mean, sd, mat


# ==============================================================================
# 1. TEXT REPORT: 05_analysis/bekker_table2_and_epistasis_report.txt
# ==============================================================================
report_out = "05_analysis/bekker_table2_and_epistasis_report.txt"
with open(report_out, "w") as f:
    f.write("==============================================================================================================================================================\n")
    f.write(" TABLE II (BEKKER, MA & KAMIYA 2019): MULTI-SEED MATCHED MD COMPARISON AT 400 K (FINAL 30% WINDOW: 1.75–2.50 ns)\n")
    f.write(" Structural Regions: Yang et al. (1998) — N-term (1–27), Repeat 1 (28–60), Repeat 2 (61–93), C-term (94–118)\n")
    f.write(" Uncertainty: inter-seed sample SD (± σ, ddof=1) when Seeds >= 2; Welch's two-sided t-test vs Wild-Type.\n")
    f.write("==============================================================================================================================================================\n")
    f.write(f"{'System':<18} {'Seeds':<6} {'ΔΔG_FoldX(kcal/mol)':<21} {'Q: phil-all (r=.84)':<21} {'Q: all-all (r=.79)':<20} {'Q: phob-small':<18} {'RMSD_BB (Å)':<15} {'Unst(<.75 / <.60)'}\n")
    f.write("-" * 154 + "\n")

    for vname in active_vars:
        reps = data_by_var[vname]
        n_s = len(reps)
        ddg_m, ddg_s = BUILDMODEL_DDG.get(vname, (0.0, 0.0))
        q_all_m, q_all_s = get_stat(reps, "q_win", 0)
        q_phil_m, q_phil_s = get_stat(reps, "q_win", 1)
        q_ps_m, q_ps_s = get_stat(reps, "q_win", 2)
        rmsd_m, rmsd_s = get_stat(reps, "obs_win", 0)
        unst75_m, unst75_s = get_stat(reps, "scaffold_unstable")
        unst60_m, unst60_s = get_stat(reps, "scaffold_unstable_60")

        f.write(
            f"{vname:<18s} {n_s:<6d} "
            f"{ddg_m:+6.2f} ± {ddg_s:.2f}        "
            f"{q_phil_m:.4f} ± {q_phil_s:.4f}      "
            f"{q_all_m:.4f} ± {q_all_s:.4f}     "
            f"{q_ps_m:.4f} ± {q_ps_s:.4f}   "
            f"{rmsd_m:4.2f} ± {rmsd_s:4.2f}    "
            f"{unst75_m:4.1f}±{unst75_s:3.1f} / {unst60_m:4.1f}±{unst60_s:3.1f}\n"
        )

    if "WT" in data_by_var and len(data_by_var["WT"]) >= 2:
        wt_reps = data_by_var["WT"]
        f.write("\n==============================================================================================================================================================\n")
        f.write(" STATISTICAL SIGNIFICANCE vs WILD-TYPE (Welch's two-sided t-test, inter-seed: * p<0.05, ** p<0.01, † p<0.10)\n")
        f.write("==============================================================================================================================================================\n")
        f.write(f"{'Mutant vs WT':<18} {'ΔQ_phil (p-val)':<22} {'ΔQ_all (p-val)':<22} {'ΔQ_Rep1 (p-val)':<22} {'ΔRMSD_BB (p-val)':<22} {'ΔMask3AAA (p-val)':<22} {'ΔSASA Å² (p-val)'}\n")
        f.write("-" * 154 + "\n")
        for vname in active_vars:
            if vname == "WT":
                continue
            reps = data_by_var[vname]
            metrics_p = [
                ("q_win", 1, "{:+.4f}"),
                ("q_win", 0, "{:+.4f}"),
                ("q_win", 4, "{:+.4f}"),
                ("obs_win", 0, "{:+.2f}Å"),
                ("obs_win", 1, "{:+.2f}Å"),
                ("obs_win", 3, "{:+.0f}"),
            ]
            cols = []
            for k, c, fmt in metrics_p:
                dm = get_stat(reps, k, c)[0] - get_stat(wt_reps, k, c)[0]
                pv = welch_p(reps, wt_reps, k, c)
                cols.append(f"{fmt.format(dm)} ({fmt_p(pv)})")
            f.write(f"{vname:<18s} {cols[0]:<22s} {cols[1]:<22s} {cols[2]:<22s} {cols[3]:<22s} {cols[4]:<22s} {cols[5]}\n")

    f.write("\n==============================================================================================================================================================\n")
    f.write(" REGION-RESOLVED STABILITY (YANG ET AL. 1998), INTERFACES & GLOBAL OBSERVABLES (μ ± σ inter-seed)\n")
    f.write("==============================================================================================================================================================\n")
    f.write(f"{'System':<18} {'Q_Nterm':<14} {'Q_Rep1':<14} {'Q_Rep2':<14} {'Q_Cterm':<14} {'Q_int(N1/12/2C)':<21} {'Rg (Å)':<14} {'SASA (Å²)':<15} {'Alpha(%)':<13} {'Mask3AAA_RMSD'}\n")
    f.write("-" * 158 + "\n")
    for vname in active_vars:
        reps = data_by_var[vname]
        qa1, qa1s = get_stat(reps, "q_win", 3)
        qa2, qa2s = get_stat(reps, "q_win", 4)
        qa3, qa3s = get_stat(reps, "q_win", 5)
        qa4, qa4s = get_stat(reps, "q_win", 6)
        qi12, _ = get_stat(reps, "q_win", 7)
        qi23, _ = get_stat(reps, "q_win", 8)
        qi34, _ = get_stat(reps, "q_win", 9)
        rgyr_m, rgyr_s = get_stat(reps, "obs_win", 2)
        sasa_m, sasa_s = get_stat(reps, "obs_win", 3)
        alph_m, alph_s = get_stat(reps, "obs_win", 4)
        m_rmsd, m_rmsd_s = get_stat(reps, "obs_win", 1)
        f.write(
            f"{vname:<18s} "
            f"{qa1:.3f}±{qa1s:.3f}   {qa2:.3f}±{qa2s:.3f}   {qa3:.3f}±{qa3s:.3f}   {qa4:.3f}±{qa4s:.3f}   "
            f"{qi12:.3f}/{qi23:.3f}/{qi34:<6.3f}  "
            f"{rgyr_m:.2f} ± {rgyr_s:<5.2f}  "
            f"{sasa_m:.0f} ± {sasa_s:<5.0f}   "
            f"{alph_m*100.0:4.1f} ± {alph_s*100.0:<4.1f}  "
            f"{m_rmsd:.2f} ± {m_rmsd_s:.2f} Å\n"
        )

    f.write("\n==============================================================================================================================================================\n")
    f.write(" PER-SEED REPRODUCIBILITY BREAKDOWN (s1, s2, s3) — FINAL 30% WINDOW (1.75–2.50 ns)\n")
    f.write("==============================================================================================================================================================\n")
    f.write(f"{'System / Seed':<24} {'Q_all':<10} {'Q_phil':<10} {'Q_Rep1':<10} {'Q_Cterm':<10} {'RMSD_BB(Å)':<12} {'3AAA_RMSD(Å)':<14} {'Rg(Å)':<10} {'SASA(Å²)':<11} {'Crit<.60'}\n")
    f.write("-" * 124 + "\n")
    for vname in active_vars:
        for r in data_by_var[vname]:
            lbl = f"{vname} [s{r['seed_id']}]"
            f.write(
                f"{lbl:<24s} "
                f"{r['q_win'][0]:<10.4f} {r['q_win'][1]:<10.4f} {r['q_win'][4]:<10.4f} {r['q_win'][6]:<10.4f} "
                f"{r['obs_win'][0]:<12.2f} {r['obs_win'][1]:<14.2f} {r['obs_win'][2]:<10.2f} {r['obs_win'][3]:<11.0f} "
                f"{r['scaffold_unstable_60']:d}\n"
            )
    f.write("==============================================================================================================================================================\n")

print(f"[OK] Saved English Bekker Table II report: {report_out}")


# ==============================================================================
# 2. FIGURE 9: 06_presentation/fig9_matched_q_time_and_repeats.pdf
# ==============================================================================
seed_tag = f"n = {max_seeds} seeds, μ ± σ" if max_seeds >= 2 else "n = 1 seed"
fig, axes = plt.subplots(2, 2, figsize=(15.0, 9.4))
fig.suptitle(f"Matched MD at 400 K ({seed_tag}): Native Contact Retention Q(t) & Regional Stability",
             fontsize=14, fontweight="bold", y=0.98)

# Panel A: Q: hydrophilic-all(t)
ax = axes[0, 0]
ax.axvspan(1.75, 2.50, color=LIGHTBLUE, alpha=0.25, label="Final 30% window (1.75–2.50 ns)")
for vname in active_vars:
    reps = data_by_var[vname]
    t_ns, q_mean, q_sd, _ = stack_ts(reps, "q_arr", 2)
    win_m, win_s = get_stat(reps, "q_win", 1)
    lw = 2.4 if vname in ("WT", "K37L_T103L", "K37L_H68G_T103L") else 1.6
    ax.plot(t_ns, q_mean, color=VARIANT_COLORS[vname], lw=lw,
            label=f"{VARIANT_LABELS[vname]} ({win_m:.3f}±{win_s:.3f})")
    if len(reps) >= 2:
        ax.fill_between(t_ns, q_mean - q_sd, q_mean + q_sd, color=VARIANT_COLORS[vname], alpha=0.14)
ax.set_xlabel("Simulation Time at 400 K (ns)", fontweight="bold", fontsize=10.2)
ax.set_ylabel("Q: hydrophilic-all (r = 0.84 vs Tm)", fontweight="bold", fontsize=10.2)
ax.set_ylim(0.64, 1.03)
ax.set_title("A. Polar Native Contacts Q: hydrophilic-all(t)", fontweight="bold", fontsize=11.5)
ax.grid(True, linestyle=":", alpha=0.55)
ax.legend(loc="upper right", fontsize=8.3)

# Panel B: Q: all-all(t)
ax = axes[0, 1]
ax.axvspan(1.75, 2.50, color=LIGHTBLUE, alpha=0.25, label="Final 30% window")
for vname in active_vars:
    reps = data_by_var[vname]
    t_ns, q_mean, q_sd, _ = stack_ts(reps, "q_arr", 1)
    win_m, win_s = get_stat(reps, "q_win", 0)
    lw = 2.4 if vname in ("WT", "K37L_T103L", "K37L_H68G_T103L") else 1.6
    ax.plot(t_ns, q_mean, color=VARIANT_COLORS[vname], lw=lw,
            label=f"{VARIANT_LABELS[vname]} ({win_m:.3f}±{win_s:.3f})")
    if len(reps) >= 2:
        ax.fill_between(t_ns, q_mean - q_sd, q_mean + q_sd, color=VARIANT_COLORS[vname], alpha=0.14)
ax.set_xlabel("Simulation Time at 400 K (ns)", fontweight="bold", fontsize=10.2)
ax.set_ylabel("Q: all-all (r = 0.79 vs Tm)", fontweight="bold", fontsize=10.2)
ax.set_ylim(0.64, 1.03)
ax.set_title("B. Global Native Contacts Q: all-all(t)", fontweight="bold", fontsize=11.5)
ax.grid(True, linestyle=":", alpha=0.55)
ax.legend(loc="upper right", fontsize=8.3)

# Panel C: Bekker Chemical Classes Barplot
ax = axes[1, 0]
classes = ["Q: hydrophilic-all\n(r = 0.84 vs Tm)", "Q: all-all\n(r = 0.79 vs Tm)", "Q: hydrophobic-small\n(r = 0.76 vs Tm)"]
col_indices = [1, 0, 2]
x = np.arange(len(classes))
w = 0.80 / len(active_vars)
c_tops, c_bots = [], []
for i, vname in enumerate(active_vars):
    reps = data_by_var[vname]
    means = [get_stat(reps, "q_win", c)[0] for c in col_indices]
    stds = [get_stat(reps, "q_win", c)[1] for c in col_indices]
    c_tops.extend([m + s for m, s in zip(means, stds)])
    c_bots.extend([m - s for m, s in zip(means, stds)])
    offset = (i - (len(active_vars) - 1) / 2.0) * w
    bars = ax.bar(x + offset, means, width=w * 0.90, yerr=stds, capsize=3,
                  color=VARIANT_COLORS[vname], label=VARIANT_LABELS[vname], edgecolor=DARKBLUE, linewidth=0.7,
                  error_kw={"ecolor": DARKBLUE, "lw": 0.9})
    for b, m, s in zip(bars, means, stds):
        ax.text(b.get_x() + b.get_width() / 2.0, m + s + 0.005, f"{m:.3f}",
                ha="center", va="bottom", fontsize=7.5, rotation=90, fontweight="bold", color=DARKBLUE)
ax.set_xticks(x)
ax.set_xticklabels(classes, fontweight="bold", fontsize=9.5)
ax.set_ylabel("Mean Q-Value ± σ (Final 30%)", fontweight="bold", fontsize=10.2)
ax.set_ylim(max(0.50, min(c_bots) - 0.06), min(1.04, max(c_tops) + 0.08))
ax.set_title("C. Native Contact Classes (Bekker et al. 2019)", fontweight="bold", fontsize=11.5)
ax.grid(True, axis="y", linestyle=":", alpha=0.55)
ax.legend(loc="lower right", fontsize=8.0)

# Panel D: Region-Resolved Barplot (Yang et al. 1998)
ax = axes[1, 1]
rep_labels = ["N-term\n(1–27)", "Repeat 1\n(28–60)", "Repeat 2\n(61–93)", "C-term\n(94–118)"]
rep_cols = [3, 4, 5, 6]
x = np.arange(len(rep_labels))
d_tops, d_bots = [], []
for i, vname in enumerate(active_vars):
    reps = data_by_var[vname]
    means = [get_stat(reps, "q_win", c)[0] for c in rep_cols]
    stds = [get_stat(reps, "q_win", c)[1] for c in rep_cols]
    d_tops.extend([m + s for m, s in zip(means, stds)])
    d_bots.extend([m - s for m, s in zip(means, stds)])
    offset = (i - (len(active_vars) - 1) / 2.0) * w
    bars = ax.bar(x + offset, means, width=w * 0.90, yerr=stds, capsize=3,
                  color=VARIANT_COLORS[vname], label=VARIANT_LABELS[vname], edgecolor=DARKBLUE, linewidth=0.7,
                  error_kw={"ecolor": DARKBLUE, "lw": 0.9})
    for b, m, s in zip(bars, means, stds):
        ax.text(b.get_x() + b.get_width() / 2.0, m + s + 0.005, f"{m:.3f}",
                ha="center", va="bottom", fontsize=7.5, rotation=90, fontweight="bold", color=DARKBLUE)
ax.axhline(0.60, color=RED, ls="--", lw=1.4, label="Threshold Q = 0.60")
ax.set_xticks(x)
ax.set_xticklabels(rep_labels, fontweight="bold", fontsize=9.5)
ax.set_ylabel("Regional Q-Value ± σ (Final 30%)", fontweight="bold", fontsize=10.2)
ax.set_ylim(max(0.50, min(d_bots) - 0.06), min(1.04, max(d_tops) + 0.08))
ax.set_title("D. Region-Resolved Stability (Yang et al. 1998)", fontweight="bold", fontsize=11.5)
ax.grid(True, axis="y", linestyle=":", alpha=0.55)
ax.legend(loc="lower right", fontsize=7.8)

plt.tight_layout(rect=[0, 0, 1, 0.94])
fig9_path = "06_presentation/fig9_matched_q_time_and_repeats.pdf"
save_pdf_png(fig, fig9_path)
print(f"[OK] Saved English comparative figure: {fig9_path} (+ transparent PNG)")


# ==============================================================================
# 3. FIGURE 10: 06_presentation/fig10_per_residue_delta_qi_and_rmsf.pdf
# ==============================================================================
fig, axes = plt.subplots(3, 1, figsize=(14.6, 10.6), sharex=True)
fig.suptitle(f"Per-Residue Stability & Flexibility at 400 K ({seed_tag})",
             fontsize=14, fontweight="bold", y=0.98)

wt_qi = np.mean([r["qi_vals"] for r in data_by_var["WT"]], axis=0)
res_ids = data_by_var["WT"][0]["res_ids"]

# Panel A: <Q_i> per residue
ax = axes[0]
for name, r1, r2, col in ANK_BOUNDS:
    ax.axvspan(r1 - 0.5, r2 + 0.5, color=col, alpha=0.40, zorder=0)
    if r2 < 118:
        ax.axvline(r2 + 0.5, color=MIDBLUE, ls="--", lw=0.85, alpha=0.65)
    ax.text((r1 + r2) / 2.0, 1.03, name, ha="center", va="top", fontsize=9.0, fontweight="bold", color=DARKBLUE)

for vname in ["WT", "K37L", "K37L_T103L", "K37L_H68G_T103L"]:
    if vname not in data_by_var:
        continue
    qmat = np.array([r["qi_vals"] for r in data_by_var[vname]])
    qi_m = np.mean(qmat, axis=0)
    lw = 2.2 if vname in ("WT", "K37L_H68G_T103L") else 1.5
    ls = "--" if vname == "WT" else "-"
    ax.plot(res_ids, qi_m, color=VARIANT_COLORS[vname], lw=lw, ls=ls, label=VARIANT_LABELS[vname])
    if len(qmat) >= 2 and vname in ("WT", "K37L_H68G_T103L"):
        qi_sd = np.std(qmat, axis=0, ddof=1)
        ax.fill_between(res_ids, qi_m - qi_sd, qi_m + qi_sd, color=VARIANT_COLORS[vname], alpha=0.16)

ax.axhline(0.60, color=RED, ls=":", lw=1.5, label="Critical threshold ⟨Qᵢ⟩ = 0.60")
ax.set_ylabel("⟨Qᵢ⟩ at 400 K", fontweight="bold", fontsize=10.2)
ax.set_ylim(0.25, 1.07)
ax.set_xlim(0, 119)
ax.set_title("A. Per-Residue Native Contact Retention ⟨Qᵢ⟩ (Final 30%, μ ± σ)", fontweight="bold", fontsize=11.2)
ax.grid(True, linestyle=":", alpha=0.55)
ax.legend(loc="lower right", fontsize=8.5, ncol=3)

# Panel B: Δ<Q_i> = Triple - WT
ax = axes[1]
for name, r1, r2, col in ANK_BOUNDS:
    ax.axvspan(r1 - 0.5, r2 + 0.5, color=col, alpha=0.40, zorder=0)
    if r2 < 118:
        ax.axvline(r2 + 0.5, color=MIDBLUE, ls="--", lw=0.85, alpha=0.65)

target_v = "K37L_H68G_T103L" if "K37L_H68G_T103L" in data_by_var else active_vars[-1]
t_qi = np.mean([r["qi_vals"] for r in data_by_var[target_v]], axis=0)
delta_qi = t_qi - wt_qi
bar_cols = [MIDBLUE if d >= 0 else RED for d in delta_qi]
ax.bar(res_ids, delta_qi, color=bar_cols, width=0.8, alpha=0.88,
       label="Δ⟨Qᵢ⟩ (Triple − WT): Blue = Stabilized (+), Red = Reduced (−)")
if "K37L_T103L" in data_by_var:
    d_qi_dbl = np.mean([r["qi_vals"] for r in data_by_var["K37L_T103L"]], axis=0) - wt_qi
    ax.plot(res_ids, d_qi_dbl, color=DARKBLUE, lw=1.4, alpha=0.90, label="Δ⟨Qᵢ⟩ (Double − WT)")
ax.axhline(0.0, color=DARKBLUE, lw=1.0)
ymax_dq = max(0.24, float(np.max(np.abs(delta_qi))) * 1.28)
for mr, mlabel in [(37, "K37L"), (68, "H68G"), (103, "T103L")]:
    ax.axvline(mr, color=DARKBLUE, ls="--", lw=1.1, alpha=0.8)
    ax.text(mr, ymax_dq * 0.90, mlabel, ha="center", va="top", fontsize=8.5, fontweight="bold", color=DARKBLUE,
            bbox=dict(boxstyle="round,pad=0.2", fc=OFFWHITE, ec=DARKBLUE, lw=1.0))
ax.set_ylabel("Δ⟨Qᵢ⟩ (Mut − WT)", fontweight="bold", fontsize=10.2)
ax.set_ylim(-ymax_dq, ymax_dq)
ax.set_title("B. Per-Residue Native Contact Gain Δ⟨Qᵢ⟩ Relative to Wild-Type", fontweight="bold", fontsize=11.2)
ax.grid(True, linestyle=":", alpha=0.55)
ax.legend(loc="lower right", fontsize=8.6)

# Panel C: Cα RMSF
ax = axes[2]
for name, r1, r2, col in ANK_BOUNDS:
    ax.axvspan(r1 - 0.5, r2 + 0.5, color=col, alpha=0.40, zorder=0)
    if r2 < 118:
        ax.axvline(r2 + 0.5, color=MIDBLUE, ls="--", lw=0.85, alpha=0.65)

max_rmsf_y = 4.5
for vname in active_vars:
    rmat = np.array([r["rmsf_arr"][:, 1] for r in data_by_var[vname]])
    rmsf_m = np.mean(rmat, axis=0)
    lw = 2.4 if vname in ("WT", "K37L_H68G_T103L") else 1.5
    ax.plot(res_ids, rmsf_m, color=VARIANT_COLORS[vname], lw=lw,
            label=f"{VARIANT_LABELS[vname]} (mean: {np.mean(rmsf_m):.2f} Å)")
    if len(rmat) >= 2 and vname in ("WT", "K37L_H68G_T103L"):
        rmsf_sd = np.std(rmat, axis=0, ddof=1)
        ax.fill_between(res_ids, np.maximum(0.0, rmsf_m - rmsf_sd), rmsf_m + rmsf_sd,
                        color=VARIANT_COLORS[vname], alpha=0.16)
        max_rmsf_y = max(max_rmsf_y, float(np.max(rmsf_m + rmsf_sd)) * 1.12)
    else:
        max_rmsf_y = max(max_rmsf_y, float(np.max(rmsf_m)) * 1.12)

ax.set_xlabel("Residue Number (1–118)", fontweight="bold", fontsize=10.5)
ax.set_ylabel("Cα RMSF (Å)", fontweight="bold", fontsize=10.2)
ax.set_ylim(0.0, max_rmsf_y)
ax.set_title("C. Per-Residue Flexibility Cα RMSF (μ ± σ inter-seed)", fontweight="bold", fontsize=11.2)
ax.grid(True, linestyle=":", alpha=0.55)
ax.legend(loc="upper left", fontsize=8.3, ncol=2)

plt.tight_layout(rect=[0, 0, 1, 0.95])
fig10_path = "06_presentation/fig10_per_residue_delta_qi_and_rmsf.pdf"
save_pdf_png(fig, fig10_path)
print(f"[OK] Saved English per-residue figure: {fig10_path} (+ transparent PNG)")


# ==============================================================================
# 4. FIGURE 11: 06_presentation/fig11_epistatic_cycle_and_observables.pdf
# ==============================================================================
fig, axes = plt.subplots(2, 2, figsize=(14.8, 9.2))
fig.suptitle(f"Multi-Metric Summary at 400 K ({seed_tag}): RMSD, Compactness, Critical Residues & FoldX vs MD",
             fontsize=13.5, fontweight="bold", y=0.98)

x = np.arange(len(active_vars))
xlabels = [SHORT_XLABELS.get(v, v) for v in active_vars]

# Panel A: Global Backbone RMSD vs 3AAA Functional Mask RMSD
ax = axes[0, 0]
bb_means = [get_stat(data_by_var[v], "obs_win", 0)[0] for v in active_vars]
bb_stds = [get_stat(data_by_var[v], "obs_win", 0)[1] for v in active_vars]
mk_means = [get_stat(data_by_var[v], "obs_win", 1)[0] for v in active_vars]
mk_stds = [get_stat(data_by_var[v], "obs_win", 1)[1] for v in active_vars]

w_bar = 0.36
b1 = ax.bar(x - w_bar/2, bb_means, width=w_bar, yerr=bb_stds, capsize=3, color=MIDBLUE, edgecolor=DARKBLUE,
            error_kw={"ecolor": DARKBLUE, "lw": 1.0}, label="Global Backbone (1–118)")
b2 = ax.bar(x + w_bar/2, mk_means, width=w_bar, yerr=mk_stds, capsize=3, color=DARKBLUE, edgecolor=DARKBLUE,
            error_kw={"ecolor": DARKBLUE, "lw": 1.0}, label="Functional Mask 3AAA (24 res)")
top_a = max([m + s for m, s in zip(bb_means + mk_means, bb_stds + mk_stds)])
for b, m, s in zip(b1, bb_means, bb_stds):
    ax.text(b.get_x() + b.get_width()/2, m + s + top_a * 0.02, f"{m:.2f}Å", ha="center", va="bottom", fontsize=8.2, fontweight="bold", color=MIDBLUE)
for b, m, s in zip(b2, mk_means, mk_stds):
    ax.text(b.get_x() + b.get_width()/2, m + s + top_a * 0.02, f"{m:.2f}Å", ha="center", va="bottom", fontsize=8.2, fontweight="bold", color=DARKBLUE)
ax.set_xticks(x)
ax.set_xticklabels(xlabels, fontsize=9.0, fontweight="bold")
ax.set_ylabel("Mean RMSD ± σ (Å)", fontweight="bold", fontsize=10.2)
ax.set_ylim(0, top_a * 1.25)
ax.set_title("A. Backbone vs Functional Mask (3AAA) RMSD", fontweight="bold", fontsize=11.5)
ax.grid(True, axis="y", linestyle=":", alpha=0.55)
ax.legend(loc="upper right", fontsize=8.8)

# Panel B: Total SASA & Radius of Gyration
ax = axes[0, 1]
sasa_means = [get_stat(data_by_var[v], "obs_win", 3)[0] for v in active_vars]
sasa_stds = [get_stat(data_by_var[v], "obs_win", 3)[1] for v in active_vars]
rgyr_means = [get_stat(data_by_var[v], "obs_win", 2)[0] for v in active_vars]

bars = ax.bar(x, sasa_means, width=0.52, yerr=sasa_stds, capsize=3,
              color=[VARIANT_COLORS[v] for v in active_vars], alpha=0.92, edgecolor=DARKBLUE,
              error_kw={"ecolor": DARKBLUE, "lw": 1.0})
min_sasa = min([m - s for m, s in zip(sasa_means, sasa_stds)])
max_sasa = max([m + s for m, s in zip(sasa_means, sasa_stds)])
for b, m, s, rg in zip(bars, sasa_means, sasa_stds, rgyr_means):
    ax.text(b.get_x() + b.get_width()/2, m + s + 60, f"{m:.0f} Å²\n(Rg={rg:.2f}Å)",
            ha="center", va="bottom", fontsize=8.0, fontweight="bold", color=DARKBLUE)
ax.set_xticks(x)
ax.set_xticklabels(xlabels, fontsize=9.0, fontweight="bold")
ax.set_ylabel("Mean Total SASA ± σ (Å²)", fontweight="bold", fontsize=10.2)
ax.set_ylim(max(5000, min_sasa - 600), max_sasa + 680)
ax.set_title("B. Solvent Exposure (SASA) & Compactness (Rg)", fontweight="bold", fontsize=11.5)
ax.grid(True, axis="y", linestyle=":", alpha=0.55)

# Panel C: Critical Scaffold Residues (<Q_i> < 0.60)
ax = axes[1, 0]
unst60_means = [get_stat(data_by_var[v], "scaffold_unstable_60")[0] for v in active_vars]
unst60_stds = [get_stat(data_by_var[v], "scaffold_unstable_60")[1] for v in active_vars]
bars = ax.bar(x, unst60_means, width=0.52, yerr=unst60_stds, capsize=3,
              color=[VARIANT_COLORS[v] for v in active_vars], alpha=0.92, edgecolor=DARKBLUE,
              error_kw={"ecolor": DARKBLUE, "lw": 1.0})
top_c = max(10.0, max([m + s for m, s in zip(unst60_means, unst60_stds)]))
for b, m, s in zip(bars, unst60_means, unst60_stds):
    diff = m - unst60_means[0]
    d_str = f"({diff:+.1f})" if abs(diff) > 1e-6 else "(WT)"
    ax.text(b.get_x() + b.get_width()/2, m + s + top_c * 0.025, f"{m:.1f} res\n{d_str}",
            ha="center", va="bottom", fontsize=8.4, fontweight="bold", color=DARKBLUE)
ax.set_xticks(x)
ax.set_xticklabels(xlabels, fontsize=9.0, fontweight="bold")
ax.set_ylabel("Critical Scaffold Residues (⟨Qᵢ⟩ < 0.60)", fontweight="bold", fontsize=10.2)
ax.set_ylim(0, top_c * 1.28)
ax.set_title("C. Reduction of Critical Scaffold Residues (⟨Qᵢ⟩ < 0.60)", fontweight="bold", fontsize=11.5)
ax.grid(True, axis="y", linestyle=":", alpha=0.55)

# Panel D: FoldX BuildModel ΔΔG vs MD Q_all
ax = axes[1, 1]
qa_vals_all, qa_sds_all = [], []
for vname in active_vars:
    ddg_m, ddg_s = BUILDMODEL_DDG.get(vname, (0.0, 0.0))
    qa_m, qa_s = get_stat(data_by_var[vname], "q_win", 0)
    qp_m, _ = get_stat(data_by_var[vname], "q_win", 1)
    qa_vals_all.append(qa_m)
    qa_sds_all.append(qa_s)
    ax.errorbar([ddg_m], [qa_m], xerr=[ddg_s], yerr=[qa_s], fmt="o", ms=9.5,
                color=VARIANT_COLORS[vname], markeredgecolor=DARKBLUE, markeredgewidth=0.9,
                ecolor=DARKBLUE, elinewidth=1.0, capsize=4,
                label=f"{VARIANT_LABELS[vname]} (Q_all={qa_m:.3f})")
    ax.text(ddg_m, qa_m + qa_s + 0.0025, SHORT_XLABELS[vname].split("\n")[0], ha="center", va="bottom",
            fontsize=8.5, fontweight="bold", color=DARKBLUE)

ddg_arr = np.array([BUILDMODEL_DDG[v][0] for v in active_vars])
qall_arr = np.array(qa_vals_all)
if len(ddg_arr) >= 3:
    slope, intercept, r_val, _, _ = stats.linregress(ddg_arr, qall_arr)
    x_line = np.linspace(min(ddg_arr) - 0.5, 0.5, 50)
    ax.plot(x_line, slope * x_line + intercept, color=MIDBLUE, ls="--", lw=1.4,
            label=f"Linear trend (r = {r_val:.2f})")

ymin_d = min(m - s for m, s in zip(qa_vals_all, qa_sds_all)) - 0.014
ymax_d = max(m + s for m, s in zip(qa_vals_all, qa_sds_all)) + 0.018
ax.set_xlabel("FoldX BuildModel ΔΔG (kcal/mol, more negative = more stable)", fontweight="bold", fontsize=10.0)
ax.set_ylabel("Mean Q: all-all ± σ at 400 K", fontweight="bold", fontsize=10.2)
ax.set_ylim(ymin_d, ymax_d)
ax.invert_xaxis()
ax.set_title("D. FoldX Energy Prediction vs 400 K MD Stability", fontweight="bold", fontsize=11.5)
ax.grid(True, linestyle=":", alpha=0.55)
ax.legend(loc="lower right", fontsize=8.0)

plt.tight_layout(rect=[0, 0, 1, 0.94])
fig11_path = "06_presentation/fig11_epistatic_cycle_and_observables.pdf"
save_pdf_png(fig, fig11_path)
print(f"[OK] Saved English multi-metric summary figure: {fig11_path} (+ transparent PNG)")
