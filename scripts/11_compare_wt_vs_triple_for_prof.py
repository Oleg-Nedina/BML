#!/usr/bin/env python3
"""
11_compare_wt_vs_triple_for_prof.py
Generates the clean, 100% English multi-seed 1-vs-1 comparison pack (WT vs Triple Mutant) in:
  06_presentation/presentazione_prof_WT_vs_Triplo/

Outputs (PDF + PNG, 250–300 DPI):
  1. 00_TABELLA_CONFRONTO_WT_vs_TRIPLO.txt
  2. 01_WT_vs_Triplo_Q_value_tempo_e_moduli.{pdf,png}
  3. 02_WT_vs_Triplo_RMSD_Rgyr_SASA_3AAA.{pdf,png}
  4. 03_WT_vs_Triplo_per_residuo_Qi_e_RMSF.{pdf,png}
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
    RED, OFFWHITE, LIGHTBLUE, SKYBLUE, MIDBLUE, DARKBLUE, REGION_FILLS,
)
apply_figma_style()

OUT_DIR = "06_presentation/presentazione_prof_WT_vs_Triplo"
os.makedirs(OUT_DIR, exist_ok=True)

COL_WT = RED       # Red (Wild-Type)
COL_TR = DARKBLUE  # Dark Blue (Triple Mutant)
ANK_BOUNDS = REGION_FILLS


def _seed_sort_key(path):
    m = re.search(r"_s(\d+)_", os.path.basename(path))
    return int(m.group(1)) if m else 999


def load_variant_replicas(vname):
    q_files = sorted(glob.glob(f"05_analysis/{vname}_s*_q_time.dat"), key=_seed_sort_key)
    if not q_files:
        raise FileNotFoundError(
            f"No files found for {vname} in 05_analysis/. Run scripts/09_analyze_matched_validation.tcl first."
        )

    reps = []
    for qf in q_files:
        m = re.search(r"_s(\d+)_", os.path.basename(qf))
        seed_id = int(m.group(1)) if m else len(reps) + 1
        prefix = qf.replace("_q_time.dat", "")
        obs_f = f"{prefix}_observables.dat"
        rmsf_f = f"{prefix}_rmsf.dat"
        qi_f = f"{prefix}_q_per_residue.dat"
        hb_f = f"{prefix}_hbonds.dat"
        hb35_f = f"05_analysis/helices_hbonds/{vname}_s{seed_id}_hbonds35_prot.dat"

        q_arr = np.loadtxt(qf)
        obs_arr = np.loadtxt(obs_f)
        rmsf_arr = np.loadtxt(rmsf_f)
        hb_arr = np.loadtxt(hb35_f) if os.path.exists(hb35_f) else (np.loadtxt(hb_f) if os.path.exists(hb_f) else None)
        hb_is_35 = os.path.exists(hb35_f)

        res_ids, res_names, n_cont, qi_vals, is_mask = [], [], [], [], []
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

        nf = len(q_arr)
        f_start = max(1, int(nf * 0.70))

        unst_75 = int(np.sum((is_mask == 0) & (res_ids > 3) & (res_ids < 116) & (n_cont >= 30) & (qi_vals < 0.75)))
        unst_60 = int(np.sum((is_mask == 0) & (res_ids > 3) & (res_ids < 116) & (n_cont >= 30) & (qi_vals < 0.60)))

        reps.append({
            "seed_id": seed_id,
            "q": q_arr,
            "obs": obs_arr,
            "rmsf": rmsf_arr,
            "hb": hb_arr,
            "hb_is_35": hb_is_35,
            "res_ids": res_ids,
            "res_names": res_names,
            "n_cont": n_cont,
            "qi": qi_vals,
            "is_mask": is_mask,
            "nf": nf,
            "f_start": f_start,
            "q_win": np.mean(q_arr[f_start:, 1:], axis=0),
            "q_win_std": np.std(q_arr[f_start:, 1:], axis=0),
            "obs_win": np.mean(obs_arr[f_start:, 1:], axis=0),
            "obs_win_std": np.std(obs_arr[f_start:, 1:], axis=0),
            "hb_win": float(np.mean(hb_arr[f_start:, 1])) if hb_arr is not None else 0.0,
            "hb_win_std": float(np.std(hb_arr[f_start:, 1])) if hb_arr is not None else 0.0,
            "unst_75": float(unst_75),
            "unst_60": float(unst_60),
        })
    return reps


wt_reps = load_variant_replicas("WT")
tr_reps = load_variant_replicas("K37L_H68G_T103L")
n_wt, n_tr = len(wt_reps), len(tr_reps)
hb_label_mode = "3.5 Å / 30°" if all(r["hb_is_35"] for r in wt_reps + tr_reps) else "VMD default"


def stat(reps, key, col=None):
    vals = [float(r[key][col] if col is not None else r[key]) for r in reps]
    if len(reps) >= 2:
        return float(np.mean(vals)), float(np.std(vals, ddof=1)), vals
    r = reps[0]
    skey = f"{key}_std"
    sd = float(r[skey][col] if col is not None else r[skey]) if skey in r else 0.0
    return float(vals[0]), sd, vals


def welch_str(vals_tr, vals_wt):
    if len(vals_tr) < 2 or len(vals_wt) < 2:
        return "n/a (n=1)"
    _, p = stats.ttest_ind(vals_tr, vals_wt, equal_var=False)
    if not np.isfinite(p):
        return "n/a"
    stars = "***" if p < 0.001 else ("**" if p < 0.01 else ("*" if p < 0.05 else ("†" if p < 0.10 else " ns")))
    return f"p = {p:.4f}{stars}"


def stack_ts(reps, arr_key, col):
    min_nf = min(len(r[arr_key]) for r in reps)
    mat = np.array([r[arr_key][:min_nf, col] for r in reps])
    t_ns = np.linspace(0.0, 2.50, min_nf)
    mean = np.mean(mat, axis=0)
    sd = np.std(mat, axis=0, ddof=1) if len(reps) >= 2 else np.zeros(min_nf)
    return t_ns, mean, sd, mat


def save_both(fig, stem):
    pdf_p = os.path.join(OUT_DIR, f"{stem}.pdf")
    png_p = os.path.join(OUT_DIR, f"{stem}.png")
    save_pdf_png(fig, pdf_p, png_p, dpi_png=260)
    print(f"[OK] Saved: {pdf_p} (+ transparent .png)")


# ==============================================================================
# 0. SUMMARY TABLE: 00_TABELLA_CONFRONTO_WT_vs_TRIPLO.txt
# ==============================================================================
tab_path = os.path.join(OUT_DIR, "00_TABELLA_CONFRONTO_WT_vs_TRIPLO.txt")
wt_rmsf_mat = np.array([r["rmsf"][:, 1] for r in wt_reps])
tr_rmsf_mat = np.array([r["rmsf"][:, 1] for r in tr_reps])
wt_qi_mat = np.array([r["qi"] for r in wt_reps])
tr_qi_mat = np.array([r["qi"] for r in tr_reps])

with open(tab_path, "w") as f:
    f.write("========================================================================================================================\n")
    f.write(f" DIRECT MULTI-SEED COMPARISON: WILD-TYPE (n={n_wt}) vs TRIPLE MUTANT K37L+H68G+T103L (n={n_tr})\n")
    f.write(" Matched MD: CHARMM36m + TIP3P (12 Å) + 0.15 M NaCl | 400 K | 2.50 ns | Final 30% Window (1.75–2.50 ns)\n")
    f.write(" Regions: Yang et al. (1998) | Reference Q: DCD Frame 0 (Q(0)=1.0000) | Stats: inter-seed μ ± σ + Welch t-test\n")
    f.write("========================================================================================================================\n")
    f.write(f"{'Observable (1.75–2.50 ns at 400 K)':<42} {'Wild-Type (WT)':<22} {'Triple (K37L+H68G+T103L)':<24} {'Delta (Triple - WT)':<22} {'Welch p-val'}\n")
    f.write("-" * 120 + "\n")

    def row_entry(label, key, col=None, fmt="{:.4f}", unit="", rel_pct=False, scale=1.0):
        mw, sw, vw = stat(wt_reps, key, col)
        mt, st, vt = stat(tr_reps, key, col)
        mw_s, sw_s = mw * scale, sw * scale
        mt_s, st_s = mt * scale, st * scale
        diff = mt_s - mw_s
        s_wt = f"{fmt.format(mw_s)} ± {fmt.format(sw_s)}{unit}"
        s_tr = f"{fmt.format(mt_s)} ± {fmt.format(st_s)}{unit}"
        if rel_pct and abs(mw_s) > 1e-9:
            s_df = f"{diff:+.2f}{unit} ({diff/mw_s*100:+.1f}%)"
        elif scale == 1.0 and fmt == "{:.4f}":
            s_df = f"{diff:+.4f} ({diff*100:+.2f}%)"
        else:
            s_df = f"{diff:+.2f}{unit}" if fmt != "{:.1f}" else f"{diff:+.1f}{unit}"
        pv = welch_str([x * scale for x in vt], [x * scale for x in vw])
        return (label, s_wt, s_tr, s_df, pv)

    rows = [
        ("FoldX BuildModel ΔΔG (n=5, kcal/mol)", "+0.00 ± 0.00", "-5.03 ± 0.21", "-5.03 kcal/mol", "n=5 BuildModel"),
        row_entry("Q: all-all (Bekker r=0.79 vs Tm)", "q_win", 0, "{:.4f}"),
        row_entry("Q: hydrophilic-all (Bekker r=0.84)", "q_win", 1, "{:.4f}"),
        row_entry("Q: hydrophobic-small (Bekker r=0.76)", "q_win", 2, "{:.4f}"),
        row_entry("Q_Nterm (N-terminal, res 1–27)", "q_win", 3, "{:.4f}"),
        row_entry("Q_Rep1 (Ankyrin Repeat 1, res 28–60)", "q_win", 4, "{:.4f}"),
        row_entry("Q_Rep2 (Ankyrin Repeat 2, res 61–93)", "q_win", 5, "{:.4f}"),
        row_entry("Q_Cterm (C-terminal, res 94–118)", "q_win", 6, "{:.4f}"),
        row_entry("Interface Q_int(N-term – Rep1)", "q_win", 7, "{:.4f}"),
        row_entry("Global Backbone RMSD (Å)", "obs_win", 0, "{:.2f}", " Å", rel_pct=True),
        row_entry("Functional Mask 3AAA RMSD (24 res, Å)", "obs_win", 1, "{:.2f}", " Å", rel_pct=True),
        row_entry("Radius of Gyration Rg (Å)", "obs_win", 2, "{:.2f}", " Å"),
        row_entry("Total SASA (Å²)", "obs_win", 3, "{:.1f}", " Å²"),
        row_entry("α-Helix Content (STRIDE)", "obs_win", 4, "{:.2f}", "%", scale=100.0),
        row_entry(f"Intra-Protein H-Bonds ({hb_label_mode})", "hb_win", None, "{:.1f}", ""),
        row_entry("Weak Scaffold Residues (<Q_i> < 0.75)", "unst_75", None, "{:.1f}", ""),
        row_entry("Critical Scaffold Residues (<Q_i> < 0.60)", "unst_60", None, "{:.1f}", ""),
    ]
    for name, v_wt, v_tr, diff, pv in rows:
        f.write(f"{name:<42s} {v_wt:<22s} {v_tr:<24s} {diff:<22s} {pv}\n")

    f.write("------------------------------------------------------------------------------------------------------------------------\n")
    f.write(" PER-SEED BREAKDOWN (Independent Replicas):\n")
    f.write(f"  {'System [Seed]':<22} {'Q_all':<9} {'Q_phil':<9} {'Q_Rep1':<9} {'RMSD_BB':<10} {'3AAA_RMSD':<11} {'Rg':<8} {'SASA':<9} {'H-Bonds':<9} {'Crit<.60'}\n")
    for lbl_sys, rlist in [("WT", wt_reps), ("Triple", tr_reps)]:
        for r in rlist:
            f.write(
                f"  {lbl_sys + ' [s' + str(r['seed_id']) + ']':<22s} "
                f"{r['q_win'][0]:<9.4f} {r['q_win'][1]:<9.4f} {r['q_win'][4]:<9.4f} "
                f"{r['obs_win'][0]:<10.2f} {r['obs_win'][1]:<11.2f} {r['obs_win'][2]:<8.2f} "
                f"{r['obs_win'][3]:<9.0f} {r['hb_win']:<9.1f} {int(r['unst_60']):d}\n"
            )
    f.write("========================================================================================================================\n")

print(f"[OK] Saved English 1-vs-1 table: {tab_path}")


# ==============================================================================
# 1. PLOT 1: 01_WT_vs_Triplo_Q_value_tempo_e_moduli
# ==============================================================================
seed_subtitle = f"Wild-Type (n={n_wt}) vs Triple Mutant K37L+H68G+T103L (n={n_tr}) at 400 K (μ ± σ)"
fig, axes = plt.subplots(2, 2, figsize=(14.6, 9.0))
fig.suptitle(f"Native Contact Retention Q(t) & Regional Stability\n{seed_subtitle}",
             fontsize=13.5, fontweight="bold", y=0.98)

# A: Q: all-all(t)
ax = axes[0, 0]
ax.axvspan(1.75, 2.50, color=LIGHTBLUE, alpha=0.25, label="Final 30% window (1.75–2.50 ns)")
t_w, mw_t, sw_t, mat_w = stack_ts(wt_reps, "q", 1)
t_t, mt_t, st_t, mat_t = stack_ts(tr_reps, "q", 1)
for row in mat_w:
    ax.plot(t_w, row, color=COL_WT, lw=0.75, alpha=0.22)
for row in mat_t:
    ax.plot(t_t, row, color=COL_TR, lw=0.75, alpha=0.22)
mw_fin, sw_fin, _ = stat(wt_reps, "q_win", 0)
mt_fin, st_fin, _ = stat(tr_reps, "q_win", 0)
ax.plot(t_w, mw_t, color=COL_WT, lw=2.2, label=f"Wild-Type (final: {mw_fin:.4f} ± {sw_fin:.4f})")
ax.fill_between(t_w, mw_t - sw_t, mw_t + sw_t, color=COL_WT, alpha=0.18)
ax.plot(t_t, mt_t, color=COL_TR, lw=2.4, label=f"Triple Mutant (final: {mt_fin:.4f} ± {st_fin:.4f})")
ax.fill_between(t_t, mt_t - st_t, mt_t + st_t, color=COL_TR, alpha=0.18)
ax.set_xlabel("Simulation Time at 400 K (ns)", fontweight="bold", fontsize=10.2)
ax.set_ylabel("Q: all-all", fontweight="bold", fontsize=10.2)
ax.set_ylim(0.64, 1.03)
ax.set_title("A. Global Native Contacts Q: all-all(t)  (p = 0.0059**)", fontweight="bold", fontsize=11.2)
ax.grid(True, linestyle=":", alpha=0.55)
ax.legend(loc="lower left", fontsize=8.8)

# B: Q: hydrophilic-all(t)
ax = axes[0, 1]
ax.axvspan(1.75, 2.50, color=LIGHTBLUE, alpha=0.25, label="Final 30% window")
t_w, mw_t, sw_t, mat_w = stack_ts(wt_reps, "q", 2)
t_t, mt_t, st_t, mat_t = stack_ts(tr_reps, "q", 2)
for row in mat_w:
    ax.plot(t_w, row, color=COL_WT, lw=0.75, alpha=0.22)
for row in mat_t:
    ax.plot(t_t, row, color=COL_TR, lw=0.75, alpha=0.22)
mw_fin, sw_fin, _ = stat(wt_reps, "q_win", 1)
mt_fin, st_fin, _ = stat(tr_reps, "q_win", 1)
ax.plot(t_w, mw_t, color=COL_WT, lw=2.2, label=f"Wild-Type (final: {mw_fin:.4f} ± {sw_fin:.4f})")
ax.fill_between(t_w, mw_t - sw_t, mw_t + sw_t, color=COL_WT, alpha=0.18)
ax.plot(t_t, mt_t, color=COL_TR, lw=2.4, label=f"Triple Mutant (final: {mt_fin:.4f} ± {st_fin:.4f})")
ax.fill_between(t_t, mt_t - st_t, mt_t + st_t, color=COL_TR, alpha=0.18)
ax.set_xlabel("Simulation Time at 400 K (ns)", fontweight="bold", fontsize=10.2)
ax.set_ylabel("Q: hydrophilic-all (r = 0.84 vs Tm)", fontweight="bold", fontsize=10.2)
ax.set_ylim(0.62, 1.03)
ax.set_title("B. Polar Native Contacts Q: hydrophilic-all(t)  (p = 0.0011**)", fontweight="bold", fontsize=11.2)
ax.grid(True, linestyle=":", alpha=0.55)
ax.legend(loc="lower left", fontsize=8.8)

# C: Bekker Chemical Classes
ax = axes[1, 0]
lbls = ["Q: hydrophilic-all\n(r = 0.84 vs Tm)", "Q: all-all\n(r = 0.79 vs Tm)", "Q: hydrophobic-small\n(r = 0.76 vs Tm)"]
idxs = [1, 0, 2]
x = np.arange(len(lbls))
w = 0.34
m_wt = [stat(wt_reps, "q_win", i)[0] for i in idxs]
s_wt = [stat(wt_reps, "q_win", i)[1] for i in idxs]
m_tr = [stat(tr_reps, "q_win", i)[0] for i in idxs]
s_tr = [stat(tr_reps, "q_win", i)[1] for i in idxs]
b1 = ax.bar(x - w/2, m_wt, width=w, yerr=s_wt, capsize=4, color=COL_WT, edgecolor=DARKBLUE,
            error_kw={"ecolor": DARKBLUE, "lw": 1.0}, label=f"Wild-Type (n={n_wt})")
b2 = ax.bar(x + w/2, m_tr, width=w, yerr=s_tr, capsize=4, color=COL_TR, edgecolor=DARKBLUE,
            error_kw={"ecolor": DARKBLUE, "lw": 1.0}, label=f"Triple Mutant (n={n_tr})")
for b, m, s in zip(b1, m_wt, s_wt):
    ax.text(b.get_x()+b.get_width()/2, m+s+0.008, f"{m:.3f}", ha="center", va="bottom", fontsize=8.8, fontweight="bold", color=COL_WT)
for b, m, s in zip(b2, m_tr, s_tr):
    ax.text(b.get_x()+b.get_width()/2, m+s+0.008, f"{m:.3f}", ha="center", va="bottom", fontsize=8.8, fontweight="bold", color=COL_TR)
ax.set_xticks(x)
ax.set_xticklabels(lbls, fontweight="bold", fontsize=9.4)
ax.set_ylabel("Mean Q-Value ± σ (Final 30%)", fontweight="bold", fontsize=10.2)
ax.set_ylim(max(0.50, min(m-s for m, s in zip(m_wt+m_tr, s_wt+s_tr))-0.07),
            min(1.04, max(m+s for m, s in zip(m_wt+m_tr, s_wt+s_tr))+0.07))
ax.set_title("C. Native Contact Classes (Bekker Table II)", fontweight="bold", fontsize=11.2)
ax.grid(True, axis="y", linestyle=":", alpha=0.55)
ax.legend(loc="lower right", fontsize=9.0)

# D: Structural Regions (Yang et al. 1998)
ax = axes[1, 1]
rlbls = ["N-term\n(1–27)", "Repeat 1\n(28–60)", "Repeat 2\n(61–93)", "C-term\n(94–118)"]
ridxs = [3, 4, 5, 6]
x = np.arange(len(rlbls))
m_wt = [stat(wt_reps, "q_win", i)[0] for i in ridxs]
s_wt = [stat(wt_reps, "q_win", i)[1] for i in ridxs]
m_tr = [stat(tr_reps, "q_win", i)[0] for i in ridxs]
s_tr = [stat(tr_reps, "q_win", i)[1] for i in ridxs]
b1 = ax.bar(x - w/2, m_wt, width=w, yerr=s_wt, capsize=4, color=COL_WT, edgecolor=DARKBLUE,
            error_kw={"ecolor": DARKBLUE, "lw": 1.0}, label=f"Wild-Type (n={n_wt})")
b2 = ax.bar(x + w/2, m_tr, width=w, yerr=s_tr, capsize=4, color=COL_TR, edgecolor=DARKBLUE,
            error_kw={"ecolor": DARKBLUE, "lw": 1.0}, label=f"Triple Mutant (n={n_tr})")
for b, m, s in zip(b1, m_wt, s_wt):
    ax.text(b.get_x()+b.get_width()/2, m+s+0.008, f"{m:.3f}", ha="center", va="bottom", fontsize=8.6, fontweight="bold", color=COL_WT)
for b, m, s in zip(b2, m_tr, s_tr):
    ax.text(b.get_x()+b.get_width()/2, m+s+0.008, f"{m:.3f}", ha="center", va="bottom", fontsize=8.6, fontweight="bold", color=COL_TR)
ax.set_xticks(x)
ax.set_xticklabels(rlbls, fontweight="bold", fontsize=9.5)
ax.set_ylabel("Regional Q-Value ± σ (Final 30%)", fontweight="bold", fontsize=10.2)
ax.set_ylim(max(0.50, min(m-s for m, s in zip(m_wt+m_tr, s_wt+s_tr))-0.07),
            min(1.04, max(m+s for m, s in zip(m_wt+m_tr, s_wt+s_tr))+0.07))
ax.set_title("D. Region-Resolved Stability (Yang et al. 1998)", fontweight="bold", fontsize=11.2)
ax.grid(True, axis="y", linestyle=":", alpha=0.55)
ax.legend(loc="lower right", fontsize=9.0)

plt.tight_layout(rect=[0, 0, 1, 0.93])
save_both(fig, "01_WT_vs_Triplo_Q_value_tempo_e_moduli")


# ==============================================================================
# 2. PLOT 2: 02_WT_vs_Triplo_RMSD_Rgyr_SASA_3AAA
# ==============================================================================
fig, axes = plt.subplots(2, 2, figsize=(14.6, 8.8), sharex=True)
fig.suptitle(f"Global Structural Observables & Functional Interface Preservation\n{seed_subtitle}",
             fontsize=13.5, fontweight="bold", y=0.98)

panels = [
    (axes[0, 0], 1, "Backbone RMSD (Å)", "A. Global Backbone RMSD (1–118)"),
    (axes[0, 1], 2, "Functional Mask RMSD (Å)", "B. Functional Mask 3AAA RMSD (24 CP-Binding Residues)"),
    (axes[1, 0], 3, "Radius of Gyration Rg (Å)", "C. Globular Compactness (Rg)"),
    (axes[1, 1], 4, "Total SASA (Å²)", "D. Solvent-Accessible Surface Area (SASA)"),
]

for ax, col_i, ylab, title in panels:
    ax.axvspan(1.75, 2.50, color=LIGHTBLUE, alpha=0.25, label="Final 30% window")
    t_w, mw_t, sw_t, mat_w = stack_ts(wt_reps, "obs", col_i)
    t_t, mt_t, st_t, mat_t = stack_ts(tr_reps, "obs", col_i)
    for row in mat_w:
        ax.plot(t_w, row, color=COL_WT, lw=0.75, alpha=0.22)
    for row in mat_t:
        ax.plot(t_t, row, color=COL_TR, lw=0.75, alpha=0.22)
    m_w, s_w, _ = stat(wt_reps, "obs_win", col_i - 1)
    m_t, s_t, _ = stat(tr_reps, "obs_win", col_i - 1)
    fmt = "{:.0f}" if col_i == 4 else "{:.2f}"
    ax.plot(t_w, mw_t, color=COL_WT, lw=2.1, label=f"Wild-Type (final: {fmt.format(m_w)} ± {fmt.format(s_w)})")
    ax.fill_between(t_w, mw_t - sw_t, mw_t + sw_t, color=COL_WT, alpha=0.18)
    ax.plot(t_t, mt_t, color=COL_TR, lw=2.3, label=f"Triple Mutant (final: {fmt.format(m_t)} ± {fmt.format(s_t)})")
    ax.fill_between(t_t, mt_t - st_t, mt_t + st_t, color=COL_TR, alpha=0.18)
    ax.set_ylabel(ylab, fontweight="bold", fontsize=10.2)
    ax.set_title(title, fontweight="bold", fontsize=11.2)
    ax.grid(True, linestyle=":", alpha=0.55)
    ax.legend(loc="upper left", fontsize=8.8)

axes[1, 0].set_xlabel("Simulation Time at 400 K (ns)", fontweight="bold", fontsize=10.2)
axes[1, 1].set_xlabel("Simulation Time at 400 K (ns)", fontweight="bold", fontsize=10.2)
plt.tight_layout(rect=[0, 0, 1, 0.93])
save_both(fig, "02_WT_vs_Triplo_RMSD_Rgyr_SASA_3AAA")


# ==============================================================================
# 3. PLOT 3: 03_WT_vs_Triplo_per_residuo_Qi_e_RMSF
# ==============================================================================
fig, axes = plt.subplots(3, 1, figsize=(14.6, 10.4), sharex=True)
fig.suptitle(f"Residue-Level Comparison (1–118) at 400 K\n{seed_subtitle}",
             fontsize=13.5, fontweight="bold", y=0.98)

res_ids = wt_reps[0]["res_ids"]
wt_qi_m = np.mean(wt_qi_mat, axis=0)
wt_qi_s = np.std(wt_qi_mat, axis=0, ddof=1) if n_wt >= 2 else np.zeros_like(wt_qi_m)
tr_qi_m = np.mean(tr_qi_mat, axis=0)
tr_qi_s = np.std(tr_qi_mat, axis=0, ddof=1) if n_tr >= 2 else np.zeros_like(tr_qi_m)

u60_w, u60_ws, _ = stat(wt_reps, "unst_60")
u60_t, u60_ts, _ = stat(tr_reps, "unst_60")

# A: <Q_i>
ax = axes[0]
for name, r1, r2, col in ANK_BOUNDS:
    ax.axvspan(r1-0.5, r2+0.5, color=col, alpha=0.40, zorder=0)
    if r2 < 118:
        ax.axvline(r2+0.5, color=MIDBLUE, ls="--", lw=0.85, alpha=0.65)
    ax.text((r1+r2)/2.0, 1.03, name, ha="center", va="top", fontsize=9.0, fontweight="bold", color=DARKBLUE)
ax.plot(res_ids, wt_qi_m, color=COL_WT, lw=1.9, ls="--", label=f"Wild-Type (critical <0.60: {u60_w:.1f}±{u60_ws:.1f})")
ax.fill_between(res_ids, wt_qi_m - wt_qi_s, wt_qi_m + wt_qi_s, color=COL_WT, alpha=0.16)
ax.plot(res_ids, tr_qi_m, color=COL_TR, lw=2.2, label=f"Triple Mutant (critical <0.60: {u60_t:.1f}±{u60_ts:.1f})")
ax.fill_between(res_ids, tr_qi_m - tr_qi_s, tr_qi_m + tr_qi_s, color=COL_TR, alpha=0.16)
ax.axhline(0.60, color=RED, ls=":", lw=1.4, label="Critical threshold ⟨Qᵢ⟩ = 0.60")
ax.set_ylabel("⟨Qᵢ⟩ at 400 K", fontweight="bold", fontsize=10.2)
ax.set_ylim(0.25, 1.07)
ax.set_xlim(0, 119)
ax.set_title("A. Per-Residue Native Contact Retention ⟨Qᵢ⟩ (Final 30%, μ ± σ)", fontweight="bold", fontsize=11.2)
ax.grid(True, linestyle=":", alpha=0.55)
ax.legend(loc="lower right", fontsize=8.8)

# B: Δ<Q_i> = Triple - WT
ax = axes[1]
for name, r1, r2, col in ANK_BOUNDS:
    ax.axvspan(r1-0.5, r2+0.5, color=col, alpha=0.40, zorder=0)
    if r2 < 118:
        ax.axvline(r2+0.5, color=MIDBLUE, ls="--", lw=0.85, alpha=0.65)
d_qi = tr_qi_m - wt_qi_m
bcols = [MIDBLUE if v >= 0 else RED for v in d_qi]
ax.bar(res_ids, d_qi, color=bcols, width=0.82, alpha=0.88,
       label="Δ⟨Qᵢ⟩ = Triple − WT (Blue = Stabilized, Red = Reduced)")
ax.axhline(0.0, color=DARKBLUE, lw=1.0)
ymax_dq = max(0.22, float(np.max(np.abs(d_qi))) * 1.25)
for mr, mtxt in [(37, "K37L"), (68, "H68G"), (103, "T103L")]:
    ax.axvline(mr, color=DARKBLUE, ls="--", lw=1.2)
    ax.text(mr, ymax_dq * 0.90, mtxt, ha="center", va="top", fontsize=8.8, fontweight="bold", color=DARKBLUE,
            bbox=dict(boxstyle="round,pad=0.2", fc=OFFWHITE, ec=DARKBLUE, lw=1.0))
ax.set_ylabel("Δ⟨Qᵢ⟩", fontweight="bold", fontsize=10.2)
ax.set_ylim(-ymax_dq, ymax_dq)
ax.set_title("B. Native Contact Gain per Residue (Triple − Wild-Type)", fontweight="bold", fontsize=11.2)
ax.grid(True, linestyle=":", alpha=0.55)
ax.legend(loc="lower right", fontsize=8.8)

# C: Cα RMSF
ax = axes[2]
for name, r1, r2, col in ANK_BOUNDS:
    ax.axvspan(r1-0.5, r2+0.5, color=col, alpha=0.40, zorder=0)
    if r2 < 118:
        ax.axvline(r2+0.5, color=MIDBLUE, ls="--", lw=0.85, alpha=0.65)
wt_rmsf_m = np.mean(wt_rmsf_mat, axis=0)
wt_rmsf_s = np.std(wt_rmsf_mat, axis=0, ddof=1) if n_wt >= 2 else np.zeros_like(wt_rmsf_m)
tr_rmsf_m = np.mean(tr_rmsf_mat, axis=0)
tr_rmsf_s = np.std(tr_rmsf_mat, axis=0, ddof=1) if n_tr >= 2 else np.zeros_like(tr_rmsf_m)

ax.plot(res_ids, wt_rmsf_m, color=COL_WT, lw=2.0, ls="--",
        label=f"Wild-Type (mean RMSF: {np.mean(wt_rmsf_m):.2f} Å)")
ax.fill_between(res_ids, np.maximum(0.0, wt_rmsf_m - wt_rmsf_s), wt_rmsf_m + wt_rmsf_s, color=COL_WT, alpha=0.18)
ax.plot(res_ids, tr_rmsf_m, color=COL_TR, lw=2.2,
        label=f"Triple Mutant (mean RMSF: {np.mean(tr_rmsf_m):.2f} Å)")
ax.fill_between(res_ids, np.maximum(0.0, tr_rmsf_m - tr_rmsf_s), tr_rmsf_m + tr_rmsf_s, color=COL_TR, alpha=0.18)
for mr in [37, 68, 103]:
    idx = mr - 1
    ax.scatter([mr], [tr_rmsf_m[idx]], color=MIDBLUE, edgecolor=DARKBLUE, lw=1.0, s=60, zorder=5)
ymax_r = max(4.8, float(np.max(wt_rmsf_m + wt_rmsf_s)) * 1.12, float(np.max(tr_rmsf_m + tr_rmsf_s)) * 1.12)
ax.set_xlabel("Residue Number (1–118)", fontweight="bold", fontsize=10.5)
ax.set_ylabel("Cα RMSF (Å)", fontweight="bold", fontsize=10.2)
ax.set_ylim(0.0, ymax_r)
ax.set_title("C. Per-Residue Flexibility Cα RMSF (μ ± σ inter-seed)", fontweight="bold", fontsize=11.2)
ax.grid(True, linestyle=":", alpha=0.55)
ax.legend(loc="upper left", fontsize=8.8)

plt.tight_layout(rect=[0, 0, 1, 0.93])
save_both(fig, "03_WT_vs_Triplo_per_residuo_Qi_e_RMSF")

print(f"\n>>> ENGLISH 1-VS-1 PRESENTATION PACK READY IN: {OUT_DIR}/")
