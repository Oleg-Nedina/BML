#!/usr/bin/env python3
"""
10_plot_single_runs_400K.py
Generates 100% English per-variant multi-seed (μ ± σ + individual seeds) plots
and summary reports inside 05_analysis/single_runs/<folder>/.
"""

import os
import sys
import re
import glob
import numpy as np
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from palette_style import (
    apply_figma_style, save_pdf_png,
    RED, OFFWHITE, LIGHTBLUE, SKYBLUE, MIDBLUE, DARKBLUE, SLATE,
    VARIANT_COLORS, REGION_FILLS, REGION_COLORS,
)
apply_figma_style()

RUN_SPECS = [
    ("WT",              "00_WT",              "Wild-Type (2MYO) — 400 K",                            [],            VARIANT_COLORS["WT"]),
    ("K37L",            "01_K37L",            "Single Mutant K37L (Repeat 1) — 400 K",               [37],          VARIANT_COLORS["K37L"]),
    ("T103L",           "02_T103L",           "Single Mutant T103L (C-terminal) — 400 K",            [103],         VARIANT_COLORS["T103L"]),
    ("K37L_T103L",      "03_K37L_T103L",      "Double Mutant K37L+T103L — 400 K",                    [37, 103],     VARIANT_COLORS["K37L_T103L"]),
    ("K37L_H68G_T103L", "04_K37L_H68G_T103L", "Triple Mutant K37L+H68G+T103L — 400 K",               [37, 68, 103], VARIANT_COLORS["K37L_H68G_T103L"]),
    ("H68G",            "05_H68G",            "Single Mutant H68G (Repeat 2) — 400 K",               [68],          VARIANT_COLORS["H68G"]),
]

ANK_BOUNDS = REGION_FILLS


def _seed_sort_key(path):
    m = re.search(r"_s(\d+)_", os.path.basename(path))
    return int(m.group(1)) if m else 999


def add_ank_shading(ax, ymin, ymax, label_top=True):
    for name, r1, r2, col in ANK_BOUNDS:
        ax.axvspan(r1 - 0.5, r2 + 0.5, color=col, alpha=0.40, zorder=0)
        if r2 < 118:
            ax.axvline(r2 + 0.5, color=MIDBLUE, linestyle="--", linewidth=0.85, alpha=0.65)
        if label_top:
            ax.text((r1 + r2) / 2.0, ymax - 0.03 * (ymax - ymin), name,
                    ha="center", va="top", fontsize=9.0, fontweight="bold", color=DARKBLUE)


def stat_reps(reps, key, col=None):
    vals = [float(r[key][col] if col is not None else r[key]) for r in reps]
    if len(reps) >= 2:
        return float(np.mean(vals)), float(np.std(vals, ddof=1))
    r = reps[0]
    skey = f"{key}_std"
    sd = float(r[skey][col] if col is not None else r[skey]) if skey in r else 0.0
    return float(vals[0]), sd


def stack_ts(reps, arr_key, col):
    min_nf = min(len(r[arr_key]) for r in reps)
    mat = np.array([r[arr_key][:min_nf, col] for r in reps])
    t_ns = np.linspace(0.0, 2.50, min_nf)
    mean = np.mean(mat, axis=0)
    sd = np.std(mat, axis=0, ddof=1) if len(reps) >= 2 else np.zeros(min_nf)
    return t_ns, mean, sd, mat


def process_variant(vname, folder_name, title_label, mut_resids, main_color):
    q_files = sorted(glob.glob(f"05_analysis/{vname}_s*_q_time.dat"), key=_seed_sort_key)
    if not q_files:
        return False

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

        if not (os.path.exists(obs_f) and os.path.exists(rmsf_f) and os.path.exists(qi_f)):
            continue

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
        unst75 = int(np.sum((is_mask == 0) & (res_ids > 3) & (res_ids < 116) & (n_cont >= 30) & (qi_vals < 0.75)))
        unst60 = int(np.sum((is_mask == 0) & (res_ids > 3) & (res_ids < 116) & (n_cont >= 30) & (qi_vals < 0.60)))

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
            "unst_75": float(unst75),
            "unst_60": float(unst60),
        })

    if not reps:
        return False

    n_s = len(reps)
    seed_lbl = f"n = {n_s} seeds, μ ± σ" if n_s >= 2 else "n = 1 seed"
    hb_tag = "3.5 Å / 30°" if all(r["hb_is_35"] for r in reps) else "VMD default"

    out_dir = os.path.join("05_analysis", "single_runs", folder_name)
    os.makedirs(out_dir, exist_ok=True)
    t_win_start = 1.75

    # PLOT 1: Global dynamics overview
    fig, axes = plt.subplots(2, 2, figsize=(13.8, 8.6), sharex=True)
    fig.suptitle(f"{title_label} ({seed_lbl}) — Global Dynamics Overview",
                 fontsize=13.2, fontweight="bold", y=0.98)

    ax = axes[0, 0]
    ax.axvspan(t_win_start, 2.50, color=LIGHTBLUE, alpha=0.25, label="Final 30% window (1.75–2.50 ns)")
    t_ns, m_bb, s_bb, mat_bb = stack_ts(reps, "obs", 1)
    _, m_mk, s_mk, mat_mk = stack_ts(reps, "obs", 2)
    for row in mat_bb:
        ax.plot(t_ns, row, color=main_color, lw=0.75, alpha=0.25)
    for row in mat_mk:
        ax.plot(t_ns, row, color=MIDBLUE, lw=0.70, ls="--", alpha=0.22)
    bb_m, bb_s = stat_reps(reps, "obs_win", 0)
    mk_m, mk_s = stat_reps(reps, "obs_win", 1)
    ax.plot(t_ns, m_bb, color=main_color, lw=2.2, label=f"Global Backbone (final: {bb_m:.2f} ± {bb_s:.2f} Å)")
    if n_s >= 2:
        ax.fill_between(t_ns, m_bb - s_bb, m_bb + s_bb, color=main_color, alpha=0.16)
    ax.plot(t_ns, m_mk, color=MIDBLUE, lw=1.9, ls="--", label=f"Functional Mask 3AAA (final: {mk_m:.2f} ± {mk_s:.2f} Å)")
    if n_s >= 2:
        ax.fill_between(t_ns, m_mk - s_mk, m_mk + s_mk, color=MIDBLUE, alpha=0.14)
    ax.set_ylabel("RMSD vs Frame 0 (Å)", fontweight="bold")
    ax.set_title("A. Backbone vs Functional Mask (3AAA) RMSD", fontweight="bold", fontsize=11.0)
    ax.grid(True, linestyle=":", alpha=0.55)
    ax.legend(loc="upper left", fontsize=8.6)

    ax = axes[0, 1]
    ax.axvspan(t_win_start, 2.50, color=LIGHTBLUE, alpha=0.25)
    t_ns, m_rg, s_rg, _ = stack_ts(reps, "obs", 3)
    _, m_sa, s_sa, _ = stack_ts(reps, "obs", 4)
    rg_m, rg_s = stat_reps(reps, "obs_win", 2)
    sa_m, sa_s = stat_reps(reps, "obs_win", 3)
    ax.plot(t_ns, m_rg, color=DARKBLUE, lw=2.0, label=f"Rg (final: {rg_m:.2f} ± {rg_s:.2f} Å)")
    if n_s >= 2:
        ax.fill_between(t_ns, m_rg - s_rg, m_rg + s_rg, color=DARKBLUE, alpha=0.16)
    ax.set_ylabel("Radius of Gyration Rg (Å)", fontweight="bold", color=DARKBLUE)
    ax.set_title("B. Compactness (Rg) & Solvent Exposure (SASA)", fontweight="bold", fontsize=11.0)
    ax.grid(True, linestyle=":", alpha=0.55)
    ax2 = ax.twinx()
    ax2.plot(t_ns, m_sa, color=RED, lw=1.6, alpha=0.88, label=f"SASA (final: {sa_m:.0f} ± {sa_s:.0f} Å²)")
    if n_s >= 2:
        ax2.fill_between(t_ns, m_sa - s_sa, m_sa + s_sa, color=RED, alpha=0.14)
    ax2.set_ylabel("Total SASA (Å²)", fontweight="bold", color=RED)
    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, loc="upper left", fontsize=8.6)

    ax = axes[1, 0]
    ax.axvspan(t_win_start, 2.50, color=LIGHTBLUE, alpha=0.25)
    t_ns, m_al, s_al, mat_al = stack_ts(reps, "obs", 5)
    m_al_p, s_al_p = m_al * 100.0, s_al * 100.0
    for row in mat_al:
        ax.plot(t_ns, row * 100.0, color=MIDBLUE, lw=0.75, alpha=0.22)
    al_m, al_s = stat_reps(reps, "obs_win", 4)
    ax.plot(t_ns, m_al_p, color=MIDBLUE, lw=2.1, label=f"α-Helix STRIDE (final: {al_m*100:.1f} ± {al_s*100:.1f}%)")
    if n_s >= 2:
        ax.fill_between(t_ns, m_al_p - s_al_p, m_al_p + s_al_p, color=MIDBLUE, alpha=0.16)
    ax.axhline(45.8, color=RED, ls=":", lw=1.2, label="WT 300 K reference (45.8%)")
    ax.set_xlabel("Simulation Time (ns)", fontweight="bold")
    ax.set_ylabel("α-Helix Content (%)", fontweight="bold")
    ax.set_ylim(20, 68)
    ax.set_title("C. Secondary Structure Preservation (STRIDE α-Helix)", fontweight="bold", fontsize=11.0)
    ax.grid(True, linestyle=":", alpha=0.55)
    ax.legend(loc="lower left", fontsize=8.6)

    ax = axes[1, 1]
    ax.axvspan(t_win_start, 2.50, color=LIGHTBLUE, alpha=0.25)
    if all(r["hb"] is not None for r in reps):
        t_hb, m_hb, s_hb, mat_hb = stack_ts(reps, "hb", 1)
        hb_m, hb_s = stat_reps(reps, "hb_win")
        k = np.ones(15) / 15.0
        for row in mat_hb:
            ax.plot(t_hb[8:-8], np.convolve(row, k, mode="same")[8:-8], color=DARKBLUE, lw=0.75, alpha=0.25)
        m_sm = np.convolve(m_hb, k, mode="same")
        s_sm = np.convolve(s_hb, k, mode="same")
        ax.plot(t_hb[8:-8], m_sm[8:-8], color=DARKBLUE, lw=2.1,
                label=f"H-Bonds ({hb_tag}, final: {hb_m:.1f} ± {hb_s:.1f})")
        if n_s >= 2:
            ax.fill_between(t_hb[8:-8], m_sm[8:-8] - s_sm[8:-8], m_sm[8:-8] + s_sm[8:-8], color=DARKBLUE, alpha=0.16)
    ax.set_xlabel("Simulation Time (ns)", fontweight="bold")
    ax.set_ylabel("Number of H-Bonds", fontweight="bold")
    ax.set_title(f"D. Intra-Protein Hydrogen Bonds ({hb_tag})", fontweight="bold", fontsize=11.0)
    ax.grid(True, linestyle=":", alpha=0.55)
    ax.legend(loc="upper right", fontsize=8.6)

    plt.tight_layout(rect=[0, 0, 1, 0.94])
    save_pdf_png(fig, os.path.join(out_dir, f"{vname}_01_dynamics_overview.pdf"))

    # PLOT 2: Q-value by chemical class & Yang 1998 region
    fig, axes = plt.subplots(1, 2, figsize=(14.2, 5.6), sharex=True)
    fig.suptitle(f"{title_label} ({seed_lbl}) — Native Contact Fraction Q(t)",
                 fontsize=13.0, fontweight="bold", y=0.99)

    ax = axes[0]
    ax.axvspan(t_win_start, 2.50, color=LIGHTBLUE, alpha=0.25, label="Final 30% window")
    for col_i, c_idx, col_c, cname in [
        (1, 0, DARKBLUE, "Q: all-all (r=0.79)"),
        (2, 1, MIDBLUE,  "Q: hydrophilic-all (r=0.84)"),
        (3, 2, RED,      "Q: hydrophobic-small (r=0.76)"),
    ]:
        t_q, mq, sq, _ = stack_ts(reps, "q", col_i)
        wm, ws = stat_reps(reps, "q_win", c_idx)
        ax.plot(t_q, mq, color=col_c, lw=2.0, label=f"{cname}: {wm:.4f} ± {ws:.4f}")
        if n_s >= 2:
            ax.fill_between(t_q, mq - sq, mq + sq, color=col_c, alpha=0.14)
    ax.set_xlabel("Simulation Time (ns)", fontweight="bold")
    ax.set_ylabel("Native Contact Fraction Q(t)", fontweight="bold")
    ax.set_ylim(0.55, 1.03)
    ax.set_title("A. Chemical Classes (Bekker et al. 2019)", fontweight="bold", fontsize=11.0)
    ax.grid(True, linestyle=":", alpha=0.55)
    ax.legend(loc="lower left", fontsize=8.6)

    ax = axes[1]
    ax.axvspan(t_win_start, 2.50, color=LIGHTBLUE, alpha=0.25)
    for col_i, c_idx, col_c, rname in [
        (4, 3, REGION_COLORS["N-term"], "N-terminal (1–27)"),
        (5, 4, REGION_COLORS["Rep1"],   "Ankyrin Repeat 1 (28–60)"),
        (6, 5, REGION_COLORS["Rep2"],   "Ankyrin Repeat 2 (61–93)"),
        (7, 6, REGION_COLORS["C-term"], "C-terminal (94–118)"),
    ]:
        t_q, mq, sq, _ = stack_ts(reps, "q", col_i)
        wm, ws = stat_reps(reps, "q_win", c_idx)
        ax.plot(t_q, mq, color=col_c, lw=2.0, label=f"{rname}: {wm:.4f} ± {ws:.4f}")
        if n_s >= 2:
            ax.fill_between(t_q, mq - sq, mq + sq, color=col_c, alpha=0.14)
    ax.axhline(0.60, color=RED, ls="--", lw=1.2, label="Threshold Q = 0.60")
    ax.set_xlabel("Simulation Time (ns)", fontweight="bold")
    ax.set_ylabel("Regional Q-Value", fontweight="bold")
    ax.set_ylim(0.55, 1.03)
    ax.set_title("B. Structural Regions (Yang et al. 1998)", fontweight="bold", fontsize=11.0)
    ax.grid(True, linestyle=":", alpha=0.55)
    ax.legend(loc="lower left", fontsize=8.5)

    plt.tight_layout(rect=[0, 0, 1, 0.93])
    save_pdf_png(fig, os.path.join(out_dir, f"{vname}_02_qvalue_repeats_and_classes.pdf"))

    # PLOT 3: Per-residue <Q_i> & Cα RMSF
    res_ids = reps[0]["res_ids"]
    res_names = reps[0]["res_names"]
    is_mask = reps[0]["is_mask"]
    n_cont = reps[0]["n_cont"]

    qi_mat = np.array([r["qi"] for r in reps])
    qi_mean = np.mean(qi_mat, axis=0)
    qi_sd = np.std(qi_mat, axis=0, ddof=1) if n_s >= 2 else np.zeros_like(qi_mean)

    rmsf_mat = np.array([r["rmsf"][:, 1] for r in reps])
    rmsf_mean = np.mean(rmsf_mat, axis=0)
    rmsf_sd = np.std(rmsf_mat, axis=0, ddof=1) if n_s >= 2 else np.zeros_like(rmsf_mean)

    u75_m, u75_s = stat_reps(reps, "unst_75")
    u60_m, u60_s = stat_reps(reps, "unst_60")

    unstable_scaf_mask = (is_mask == 0) & (res_ids > 3) & (res_ids < 116) & (n_cont >= 30) & (qi_mean < 0.75)
    severe_scaf_mask = (is_mask == 0) & (res_ids > 3) & (res_ids < 116) & (n_cont >= 30) & (qi_mean < 0.60)

    fig, axes = plt.subplots(2, 1, figsize=(14.2, 8.4), sharex=True)
    fig.suptitle(f"{title_label} ({seed_lbl}) — Per-Residue Stability & Flexibility",
                 fontsize=13.0, fontweight="bold", y=0.98)

    ax = axes[0]
    add_ank_shading(ax, 0.15, 1.08, label_top=True)
    bar_colors = []
    for r, m, u, sev in zip(res_ids, is_mask, unstable_scaf_mask, severe_scaf_mask):
        if r in mut_resids:
            bar_colors.append(DARKBLUE)
        elif m == 1:
            bar_colors.append(LIGHTBLUE)
        elif sev:
            bar_colors.append(RED)
        elif u:
            bar_colors.append("#f08080")
        else:
            bar_colors.append(MIDBLUE)

    ax.bar(res_ids, qi_mean, yerr=qi_sd if n_s >= 2 else None, capsize=1.5, error_kw={"lw": 0.6, "alpha": 0.6, "ecolor": DARKBLUE},
           color=bar_colors, width=0.82, edgecolor="none", zorder=3)
    ax.axhline(0.75, color=MIDBLUE, ls="--", lw=1.3, zorder=4,
               label=f"Weak threshold < 0.75 ({u75_m:.1f} ± {u75_s:.1f} res)")
    ax.axhline(0.60, color=RED, ls=":", lw=1.4, zorder=4,
               label=f"Critical threshold < 0.60 ({u60_m:.1f} ± {u60_s:.1f} res)")

    for mr in mut_resids:
        idx = int(mr - 1)
        ax.scatter([mr], [min(1.01, qi_mean[idx] + qi_sd[idx] + 0.03)], color=DARKBLUE, s=70, marker="v", zorder=5)
        ax.text(mr, min(0.99, qi_mean[idx] + qi_sd[idx] + 0.06), f"{res_names[idx]}{mr}\n({qi_mean[idx]:.2f})",
                ha="center", va="bottom", fontsize=8.2, fontweight="bold", color=DARKBLUE,
                bbox=dict(boxstyle="round,pad=0.2", fc=OFFWHITE, ec=DARKBLUE, lw=0.9))

    ax.set_ylabel("⟨Qᵢ⟩ ± σ (Final 30%)", fontweight="bold")
    ax.set_ylim(0.15, 1.08)
    ax.set_xlim(0, 119)
    ax.set_title(f"A. Per-Residue Native Contact Retention ⟨Qᵢ⟩ (Red < 0.60 [{u60_m:.1f}]; Soft Red < 0.75; Light Blue = 3AAA Mask)",
                 fontweight="bold", fontsize=10.5)
    ax.grid(True, axis="y", linestyle=":", alpha=0.55)
    ax.legend(loc="lower right", fontsize=8.6)

    ax = axes[1]
    ymax_rmsf = max(4.5, float(np.max(rmsf_mean + rmsf_sd)) * 1.14)
    add_ank_shading(ax, 0.0, ymax_rmsf, label_top=False)
    for row in rmsf_mat:
        ax.plot(res_ids, row, color=main_color, lw=0.75, alpha=0.25)
    ax.plot(res_ids, rmsf_mean, color=main_color, lw=2.2, marker="o", ms=2.8, zorder=3,
            label=f"Cα RMSF (mean: {np.mean(rmsf_mean):.2f} Å)")
    if n_s >= 2:
        ax.fill_between(res_ids, np.maximum(0.0, rmsf_mean - rmsf_sd), rmsf_mean + rmsf_sd,
                        color=main_color, alpha=0.18, zorder=2)
    for mr in mut_resids:
        idx = int(mr - 1)
        ax.scatter([mr], [rmsf_mean[idx]], color=RED if vname != "WT" else DARKBLUE, edgecolor=DARKBLUE, lw=0.9, s=75, zorder=5,
                   label=f"Mutated {res_names[idx]}{mr} (RMSF={rmsf_mean[idx]:.2f}±{rmsf_sd[idx]:.2f} Å)")
    ax.set_xlabel("Residue Number (1–118)", fontweight="bold")
    ax.set_ylabel("Cα RMSF (Å)", fontweight="bold")
    ax.set_ylim(0.0, ymax_rmsf)
    ax.set_title("B. Per-Residue Flexibility Cα RMSF (Individual Seeds + μ ± σ)", fontweight="bold", fontsize=11.0)
    ax.grid(True, linestyle=":", alpha=0.55)
    ax.legend(loc="upper left", fontsize=8.6)

    plt.tight_layout(rect=[0, 0, 1, 0.94])
    save_pdf_png(fig, os.path.join(out_dir, f"{vname}_03_per_residue_qi_and_rmsf.pdf"))

    # ENGLISH SUMMARY REPORT
    rep_path = os.path.join(out_dir, f"{vname}_summary_report.txt")
    with open(rep_path, "w") as f:
        f.write("==========================================================================================\n")
        f.write(f" MULTI-SEED SUMMARY REPORT ({seed_lbl}): {title_label}\n")
        f.write("==========================================================================================\n")
        f.write(f"Replicas analyzed : {n_s} (seeds: {[r['seed_id'] for r in reps]})\n")
        f.write("Analysis window   : Final 30% (1.75–2.50 ns at 400 K) | Regions: Yang et al. (1998)\n")
        f.write("------------------------------------------------------------------------------------------\n")
        for lbl, key, col, fmt, unit, scale in [
            ("Q: hydrophilic-all (Bekker r=0.84)", "q_win", 1, "{:.4f}", "", 1.0),
            ("Q: all-all         (Bekker r=0.79)", "q_win", 0, "{:.4f}", "", 1.0),
            ("Q: hydrophobic-small (r=0.76)",      "q_win", 2, "{:.4f}", "", 1.0),
            ("Global Backbone RMSD",               "obs_win", 0, "{:.2f}", " Å", 1.0),
            ("Functional Mask 3AAA RMSD",          "obs_win", 1, "{:.2f}", " Å", 1.0),
            ("Radius of Gyration (Rg)",            "obs_win", 2, "{:.2f}", " Å", 1.0),
            ("Total SASA",                         "obs_win", 3, "{:.1f}", " Å²", 1.0),
            ("α-Helix Content (STRIDE)",           "obs_win", 4, "{:.2f}", "%", 100.0),
            (f"Intra-Protein H-Bonds ({hb_tag})",  "hb_win", None, "{:.1f}", "", 1.0),
        ]:
            m_v, s_v = stat_reps(reps, key, col)
            f.write(f"  - {lbl:<37s}: {fmt.format(m_v*scale)} ± {fmt.format(s_v*scale)}{unit}\n")
        f.write("------------------------------------------------------------------------------------------\n")
        f.write(" PER-SEED BREAKDOWN:\n")
        f.write(f"  {'Seed':<8} {'Q_all':<9} {'Q_phil':<9} {'Q_Rep1':<9} {'RMSD_BB':<9} {'3AAA':<8} {'Rg':<8} {'SASA':<9} {'H-Bonds':<9} {'Crit<.60'}\n")
        for r in reps:
            f.write(
                f"  s{r['seed_id']:<7d} {r['q_win'][0]:<9.4f} {r['q_win'][1]:<9.4f} {r['q_win'][4]:<9.4f} "
                f"{r['obs_win'][0]:<9.2f} {r['obs_win'][1]:<8.2f} {r['obs_win'][2]:<8.2f} "
                f"{r['obs_win'][3]:<9.0f} {r['hb_win']:<9.1f} {int(r['unst_60']):d}\n"
            )
        f.write("==========================================================================================\n")

    print(f"[OK] Saved English per-variant multi-seed plots (n={n_s}) for {vname} in: {out_dir}/")
    return True


if __name__ == "__main__":
    n_done = 0
    for spec in RUN_SPECS:
        if process_variant(*spec):
            n_done += 1
    print(f"\n>>> Generated English per-variant multi-seed packs for {n_done} systems in 05_analysis/single_runs/!")
