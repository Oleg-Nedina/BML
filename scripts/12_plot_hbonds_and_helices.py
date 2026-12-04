#!/usr/bin/env python3
"""
12_plot_hbonds_and_helices.py
Generates 100% English, presentation-ready multi-seed (n = 1..3, μ ± σ with ddof=1
and Welch's two-sided t-test vs WT) figures & summary report for:
  1. Intra-protein & backbone Hydrogen Bonds (3.5 Å / 30° cutoff).
  2. Ensemble α-helix timeline & persistence / fraying of all 7 native α-helices (H1–H7),
     with focus on Repeat 1 (H3, H4) and the last helices (H6, H7 C-cap).

Outputs:
  - 06_presentation/presentazione_prof_WT_vs_Triplo/05_hbonds_comparison_WT_vs_Mutants.{pdf,png}
  - 06_presentation/presentazione_prof_WT_vs_Triplo/06_alpha_helices_timeline_and_H1_H7_behavior.{pdf,png}
  - 06_presentation/presentazione_prof_WT_vs_Triplo/05_hbonds_and_helices_summary.txt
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
    RED, OFFWHITE, LIGHTBLUE, SKYBLUE, MIDBLUE, DARKBLUE,
    VARIANT_COLORS, HELIX_CMAP,
)
apply_figma_style()

IN_DIR = "05_analysis/helices_hbonds"
OUT_DIR = "06_presentation/presentazione_prof_WT_vs_Triplo"
os.makedirs(OUT_DIR, exist_ok=True)

VARIANT_ORDER = ["WT", "K37L", "T103L", "K37L_T103L", "K37L_H68G_T103L"]
VARIANT_LABELS = {
    "WT":              "WT (2MYO)",
    "K37L":            "K37L (Rep1)",
    "T103L":           "T103L (C-term)",
    "K37L_T103L":      "K37L+T103L (Double)",
    "K37L_H68G_T103L": "K37L+H68G+T103L (Triple)",
}
SHORT_XLABELS = {
    "WT":              "WT\n(2MYO)",
    "K37L":            "K37L\n(Rep1)",
    "T103L":           "T103L\n(C-term)",
    "K37L_T103L":      "Double\nK37L+T103L",
    "K37L_H68G_T103L": "Triple\n3-Mut",
}

HELICES = [
    ("H1 (3–12)\nN-term",    0,   3,  12),
    ("H2 (15–23)\nN-term",   1,  15,  23),
    ("H3 (39–44)\nRep1",     2,  39,  44),
    ("H4 (49–57)\nRep1",     3,  49,  57),
    ("H5 (71–77)\nRep2",     4,  71,  77),
    ("H6 (82–89)\nRep2",     5,  82,  89),
    ("H7 (112–117)\nC-term", 6, 112, 117),
]


def _seed_sort_key(path):
    m = re.search(r"_s(\d+)_", os.path.basename(path))
    return int(m.group(1)) if m else 999


data = {}
for vname in VARIANT_ORDER:
    gfiles = sorted(glob.glob(f"{IN_DIR}/{vname}_s*_helices_geom.dat"), key=_seed_sort_key)
    if not gfiles:
        continue
    reps = []
    for gf in gfiles:
        m = re.search(r"_s(\d+)_", os.path.basename(gf))
        seed_id = int(m.group(1)) if m else len(reps) + 1
        pref = gf.replace("_helices_geom.dat", "")
        hb_p = np.loadtxt(f"{pref}_hbonds35_prot.dat")
        hb_b = np.loadtxt(f"{pref}_hbonds35_bb.dat")
        geom = np.loadtxt(gf)
        smat = np.loadtxt(f"{pref}_stride_matrix.dat")
        nf = min(len(geom), len(hb_p), len(hb_b))
        f_start = max(1, int(nf * 0.70))
        reps.append({
            "seed_id": seed_id,
            "hb_p": hb_p[:nf],
            "hb_b": hb_b[:nf],
            "geom": geom[:nf],
            "smat": smat,
            "nf": nf,
            "f_start": f_start,
        })
    data[vname] = reps

if not data or "WT" not in data:
    print("WARNING: No files found in 05_analysis/helices_hbonds/. Run scripts/12_analyze_hbonds_and_helices.tcl first.")
    raise SystemExit(0)

active_vars = [v for v in VARIANT_ORDER if v in data]
max_seeds = max(len(data[v]) for v in active_vars)
seed_tag = f"n = {max_seeds} seeds, μ ± σ" if max_seeds >= 2 else "n = 1 seed"


def mean_sd_interseed(vals, fallback_series=None):
    if len(vals) >= 2:
        return float(np.mean(vals)), float(np.std(vals, ddof=1))
    sd = float(np.std(fallback_series)) if fallback_series is not None else 0.0
    return float(vals[0]), sd


def welch_fmt(vals_m, vals_w):
    if len(vals_m) < 2 or len(vals_w) < 2:
        return "n/a"
    _, p = stats.ttest_ind(vals_m, vals_w, equal_var=False)
    if not np.isfinite(p):
        return "n/a"
    stars = "***" if p < 0.001 else ("**" if p < 0.01 else ("*" if p < 0.05 else ("†" if p < 0.10 else "")))
    return f"p={p:.3f}{stars}"


def stack_series(reps, key, col):
    min_nf = min(r["nf"] for r in reps)
    mat = np.array([r[key][:min_nf, col] for r in reps])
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
# 1. ENGLISH SUMMARY REPORT: 05_hbonds_and_helices_summary.txt
# ==============================================================================
wt_hb_tot_vals = [float(np.mean(r["hb_p"][r["f_start"]:, 1])) for r in data["WT"]]
wt_hb_bb_vals  = [float(np.mean(r["hb_b"][r["f_start"]:, 1])) for r in data["WT"]]

rep_path = os.path.join(OUT_DIR, "05_hbonds_and_helices_summary.txt")
with open(rep_path, "w") as f:
    f.write("====================================================================================================================================\n")
    f.write(" MULTI-SEED HYDROGEN BONDS (3.5 Å / 30°) & 7 NATIVE α-HELICES (H1–H7) AT 400 K (FINAL 30% WINDOW: 1.75–2.50 ns)\n")
    f.write(" Structural Regions: Yang et al. (1998) — N-term (1–27), Repeat 1 (28–60), Repeat 2 (61–93), C-term (94–118)\n")
    f.write(" Statistics: inter-seed μ ± σ (ddof=1) | Welch's two-sided t-test vs Wild-Type\n")
    f.write("====================================================================================================================================\n")
    f.write(f"{'System':<18} {'Seeds':<6} {'Total H-Bonds (3.5Å)':<22} {'Backbone H-Bonds':<22} {'H1%':<9} {'H2%':<9} {'H3%':<9} {'H4%':<9} {'H5%':<9} {'H6%':<9} {'H7%(C-cap)'}\n")
    f.write("-" * 136 + "\n")
    for vname in active_vars:
        reps = data[vname]
        hb_tot = [float(np.mean(r["hb_p"][r["f_start"]:, 1])) for r in reps]
        hb_bb  = [float(np.mean(r["hb_b"][r["f_start"]:, 1])) for r in reps]
        ht_m, ht_s = mean_sd_interseed(hb_tot, reps[0]["hb_p"][reps[0]["f_start"]:, 1])
        hb_m, hb_s = mean_sd_interseed(hb_bb,  reps[0]["hb_b"][reps[0]["f_start"]:, 1])

        h_strs = []
        for hi in range(7):
            col = 1 + hi * 3
            vals = [float(np.mean(r["geom"][r["f_start"]:, col]) * 100.0) for r in reps]
            hm, hs = mean_sd_interseed(vals, reps[0]["geom"][reps[0]["f_start"]:, col] * 100.0)
            h_strs.append(f"{hm:4.1f}±{hs:3.1f}" if len(reps) >= 2 else f"{hm:5.1f}%  ")

        f.write(
            f"{vname:<18s} {len(reps):<6d} "
            f"{ht_m:5.1f} ± {ht_s:4.1f}           "
            f"{hb_m:5.1f} ± {hb_s:4.1f}           "
            + " ".join(f"{s:<9s}" for s in h_strs) + "\n"
        )

    if len(data["WT"]) >= 2:
        f.write("\n------------------------------------------------------------------------------------------------------------------------------------\n")
        f.write(" WELCH'S TWO-SIDED T-TEST vs WILD-TYPE (inter-seed):\n")
        f.write(f"{'Mutant vs WT':<18} {'ΔTotal H-Bonds (p)':<24} {'ΔBackbone H-Bonds (p)':<24} {'ΔH3% Rep1 (p)':<22} {'ΔH6% Rep2 (p)':<22} {'ΔH7% C-cap (p)'}\n")
        f.write("-" * 136 + "\n")
        wt_h = {hi: [float(np.mean(r["geom"][r["f_start"]:, 1 + hi*3]) * 100.0) for r in data["WT"]] for hi in (2, 5, 6)}
        for vname in active_vars:
            if vname == "WT":
                continue
            reps = data[vname]
            ht_v = [float(np.mean(r["hb_p"][r["f_start"]:, 1])) for r in reps]
            hb_v = [float(np.mean(r["hb_b"][r["f_start"]:, 1])) for r in reps]
            h3_v = [float(np.mean(r["geom"][r["f_start"]:, 1 + 2*3]) * 100.0) for r in reps]
            h6_v = [float(np.mean(r["geom"][r["f_start"]:, 1 + 5*3]) * 100.0) for r in reps]
            h7_v = [float(np.mean(r["geom"][r["f_start"]:, 1 + 6*3]) * 100.0) for r in reps]
            f.write(
                f"{vname:<18s} "
                f"{np.mean(ht_v)-np.mean(wt_hb_tot_vals):+5.1f} ({welch_fmt(ht_v, wt_hb_tot_vals):<9s})        "
                f"{np.mean(hb_v)-np.mean(wt_hb_bb_vals):+5.1f} ({welch_fmt(hb_v, wt_hb_bb_vals):<9s})        "
                f"{np.mean(h3_v)-np.mean(wt_h[2]):+5.1f}% ({welch_fmt(h3_v, wt_h[2]):<9s})     "
                f"{np.mean(h6_v)-np.mean(wt_h[5]):+5.1f}% ({welch_fmt(h6_v, wt_h[5]):<9s})     "
                f"{np.mean(h7_v)-np.mean(wt_h[6]):+5.1f}% ({welch_fmt(h7_v, wt_h[6])})\n"
            )

    f.write("\n------------------------------------------------------------------------------------------------------------------------------------\n")
    f.write(" INTERNAL HELIX RMSD (Cα, Å) & END-TO-END DISTANCE d(N–C, Å) FOR H3, H4, H6, H7 (μ ± σ inter-seed):\n")
    f.write(f"{'System':<18} {'H3 (39-44) RMSD / d_NC':<28} {'H4 (49-57) RMSD / d_NC':<28} {'H6 (82-89) RMSD / d_NC':<28} {'H7 (112-117) RMSD / d_NC'}\n")
    f.write("-" * 136 + "\n")
    for vname in active_vars:
        reps = data[vname]
        cols_s = []
        for hi in [2, 3, 5, 6]:
            c_rmsd = 1 + hi * 3 + 1
            c_ee   = 1 + hi * 3 + 2
            rm_v = [float(np.mean(r["geom"][r["f_start"]:, c_rmsd])) for r in reps]
            ee_v = [float(np.mean(r["geom"][r["f_start"]:, c_ee])) for r in reps]
            rm_m, rm_s = mean_sd_interseed(rm_v, reps[0]["geom"][reps[0]["f_start"]:, c_rmsd])
            ee_m, ee_s = mean_sd_interseed(ee_v, reps[0]["geom"][reps[0]["f_start"]:, c_ee])
            cols_s.append(f"{rm_m:.2f}±{rm_s:.2f}Å / {ee_m:.2f}±{ee_s:.2f}Å")
        f.write(f"{vname:<18s} {cols_s[0]:<28s} {cols_s[1]:<28s} {cols_s[2]:<28s} {cols_s[3]}\n")

    f.write("\n------------------------------------------------------------------------------------------------------------------------------------\n")
    f.write(" PER-SEED BREAKDOWN (s1, s2, s3) — H-BONDS & HELIX PERSISTENCE (H1–H7):\n")
    f.write(f"{'System [Seed]':<24} {'HB_Tot':<9} {'HB_BB':<9} {'H1%':<7} {'H2%':<7} {'H3%':<7} {'H4%':<7} {'H5%':<7} {'H6%':<7} {'H7%'}\n")
    f.write("-" * 100 + "\n")
    for vname in active_vars:
        for r in data[vname]:
            ht = float(np.mean(r["hb_p"][r["f_start"]:, 1]))
            hb = float(np.mean(r["hb_b"][r["f_start"]:, 1]))
            hs = [float(np.mean(r["geom"][r["f_start"]:, 1 + hi*3]) * 100.0) for hi in range(7)]
            lbl = f"{vname} [s{r['seed_id']}]"
            f.write(f"{lbl:<24s} {ht:<9.1f} {hb:<9.1f} " + " ".join(f"{v:5.1f}%" for v in hs) + "\n")
    f.write("====================================================================================================================================\n")

print(f"[OK] Saved English H-Bonds & 7-Helices report: {rep_path}")


# ==============================================================================
# 2. PLOT 1: 05_hbonds_comparison_WT_vs_Mutants
# ==============================================================================
fig, axes = plt.subplots(1, 3, figsize=(16.6, 5.3))
fig.suptitle(f"Hydrogen-Bond Network at 400 K (Cutoff: 3.5 Å, 30° — {seed_tag})",
             fontsize=13.5, fontweight="bold", y=0.99)

# A: Total Intra-Protein H-Bonds
ax = axes[0]
ax.axvspan(1.75, 2.50, color=LIGHTBLUE, alpha=0.25, label="Final 30% window")
for vname in active_vars:
    reps = data[vname]
    t_ns, y_m, y_sd, _ = stack_series(reps, "hb_p", 1)
    k = np.ones(15) / 15.0
    y_sm = np.convolve(y_m, k, mode="same")
    s_sm = np.convolve(y_sd, k, mode="same")
    lw = 2.4 if vname in ("WT", "K37L_H68G_T103L") else 1.5
    ax.plot(t_ns[8:-8], y_sm[8:-8], color=VARIANT_COLORS[vname], lw=lw, label=VARIANT_LABELS[vname])
    if len(reps) >= 2 and vname in ("WT", "K37L_H68G_T103L"):
        ax.fill_between(t_ns[8:-8], y_sm[8:-8] - s_sm[8:-8], y_sm[8:-8] + s_sm[8:-8],
                        color=VARIANT_COLORS[vname], alpha=0.16)
ax.set_xlabel("Simulation Time at 400 K (ns)", fontweight="bold", fontsize=10.2)
ax.set_ylabel("Total Intra-Protein H-Bonds", fontweight="bold", fontsize=10.2)
ax.set_title("A. Total H-Bonds Over Time (30 ps moving avg)", fontweight="bold", fontsize=11.0)
ax.grid(True, linestyle=":", alpha=0.55)
ax.legend(loc="lower left", fontsize=8.2)

# B: Backbone-Backbone H-Bonds
ax = axes[1]
ax.axvspan(1.75, 2.50, color=LIGHTBLUE, alpha=0.25)
for vname in active_vars:
    reps = data[vname]
    t_ns, y_m, y_sd, _ = stack_series(reps, "hb_b", 1)
    k = np.ones(15) / 15.0
    y_sm = np.convolve(y_m, k, mode="same")
    s_sm = np.convolve(y_sd, k, mode="same")
    lw = 2.4 if vname in ("WT", "K37L_H68G_T103L") else 1.5
    ax.plot(t_ns[8:-8], y_sm[8:-8], color=VARIANT_COLORS[vname], lw=lw, label=VARIANT_LABELS[vname])
    if len(reps) >= 2 and vname in ("WT", "K37L_H68G_T103L"):
        ax.fill_between(t_ns[8:-8], y_sm[8:-8] - s_sm[8:-8], y_sm[8:-8] + s_sm[8:-8],
                        color=VARIANT_COLORS[vname], alpha=0.16)
ax.set_xlabel("Simulation Time at 400 K (ns)", fontweight="bold", fontsize=10.2)
ax.set_ylabel("Backbone H-Bonds (Helices)", fontweight="bold", fontsize=10.2)
ax.set_title("B. Backbone–Backbone H-Bonds Over Time", fontweight="bold", fontsize=11.0)
ax.grid(True, linestyle=":", alpha=0.55)

# C: Summary Barplot (Final 30%)
ax = axes[2]
x = np.arange(len(active_vars))
w = 0.36
m_tot, s_tot, m_bb, s_bb = [], [], [], []
for v in active_vars:
    reps = data[v]
    vt = [float(np.mean(r["hb_p"][r["f_start"]:, 1])) for r in reps]
    vb = [float(np.mean(r["hb_b"][r["f_start"]:, 1])) for r in reps]
    mt, st = mean_sd_interseed(vt, reps[0]["hb_p"][reps[0]["f_start"]:, 1])
    mb, sb = mean_sd_interseed(vb, reps[0]["hb_b"][reps[0]["f_start"]:, 1])
    m_tot.append(mt); s_tot.append(st)
    m_bb.append(mb);  s_bb.append(sb)

b1 = ax.bar(x - w/2, m_tot, width=w, yerr=s_tot, capsize=3, color=DARKBLUE, edgecolor=DARKBLUE,
            error_kw={"ecolor": DARKBLUE, "lw": 1.0}, label="Total H-Bonds")
b2 = ax.bar(x + w/2, m_bb,  width=w, yerr=s_bb,  capsize=3, color=MIDBLUE, edgecolor=DARKBLUE,
            error_kw={"ecolor": DARKBLUE, "lw": 1.0}, label="Backbone H-Bonds")
top_hb = max([m + s for m, s in zip(m_tot, s_tot)])
for b, m, s in zip(b1, m_tot, s_tot):
    ax.text(b.get_x()+b.get_width()/2, m+s+1.0, f"{m:.1f}", ha="center", va="bottom", fontsize=8.4, fontweight="bold", color=DARKBLUE)
for b, m, s in zip(b2, m_bb, s_bb):
    ax.text(b.get_x()+b.get_width()/2, m+s+1.0, f"{m:.1f}", ha="center", va="bottom", fontsize=8.4, fontweight="bold", color=MIDBLUE)
ax.set_xticks(x)
ax.set_xticklabels([SHORT_XLABELS.get(v, v) for v in active_vars], fontsize=8.5, fontweight="bold")
ax.set_ylabel("Mean H-Bonds ± σ (Final 30%)", fontweight="bold", fontsize=10.2)
ax.set_ylim(0, top_hb * 1.25)
ax.set_title("C. Mean H-Bonds in Final 30% Window", fontweight="bold", fontsize=11.0)
ax.grid(True, axis="y", linestyle=":", alpha=0.55)
ax.legend(loc="upper right", fontsize=8.5)

plt.tight_layout(rect=[0, 0, 1, 0.92])
save_both(fig, "05_hbonds_comparison_WT_vs_Mutants")


# ==============================================================================
# 3. PLOT 2: 06_alpha_helices_timeline_and_H1_H7_behavior
# ==============================================================================
fig = plt.figure(figsize=(16.2, 10.8))
gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1.0], hspace=0.48, wspace=0.36)
fig.suptitle(
    f"Secondary Structure & Native α-Helices (H1–H7) at 400 K ({seed_tag})\n"
    "(Yang et al. 1998 Regions — Focus on Repeat 1 [H3, H4] and Terminal Helices [H6, H7])",
    fontsize=13.2, fontweight="bold", y=0.98
)

cmap_occ = HELIX_CMAP


def ensemble_helix_matrix(reps):
    min_ns = min(len(r["smat"]) for r in reps)
    occ = np.mean([(r["smat"][:min_ns, 1:] == 2).astype(float) + 0.35 * (r["smat"][:min_ns, 1:] == 1).astype(float)
                   for r in reps], axis=0)
    return np.clip(occ, 0.0, 1.0).T


# A: Ensemble STRIDE Timeline — Wild-Type
ax1 = fig.add_subplot(gs[0, 0])
wt_occ = ensemble_helix_matrix(data["WT"])
im1 = ax1.imshow(wt_occ, aspect="auto", origin="lower", cmap=cmap_occ, vmin=0.0, vmax=1.0, extent=[0, 2.5, 1, 118])
for b in (27.5, 60.5, 93.5):
    ax1.axhline(b, color=RED, ls="--", lw=1.1)
for h_lbl, _, r1, r2 in HELICES:
    ax1.text(2.54, (r1+r2)/2.0, h_lbl.split("\n")[0], va="center", ha="left", fontsize=8.0, fontweight="bold", color=DARKBLUE, clip_on=False)
ax1.set_title(f"A. Ensemble α-Helix Occupancy — Wild-Type (n={len(data['WT'])})", fontweight="bold", fontsize=11.0)
ax1.set_xlabel("Simulation Time at 400 K (ns)", fontweight="bold", fontsize=10.0)
ax1.set_ylabel("Residue Number (1–118)", fontweight="bold", fontsize=10.0)

# B: Ensemble STRIDE Timeline — Triple Mutant
ax2 = fig.add_subplot(gs[0, 1])
tr_key = "K37L_H68G_T103L" if "K37L_H68G_T103L" in data else active_vars[-1]
tr_occ = ensemble_helix_matrix(data[tr_key])
im2 = ax2.imshow(tr_occ, aspect="auto", origin="lower", cmap=cmap_occ, vmin=0.0, vmax=1.0, extent=[0, 2.5, 1, 118])
for b in (27.5, 60.5, 93.5):
    ax2.axhline(b, color=RED, ls="--", lw=1.1)
for h_lbl, _, r1, r2 in HELICES:
    ax2.text(2.54, (r1+r2)/2.0, h_lbl.split("\n")[0], va="center", ha="left", fontsize=8.0, fontweight="bold", color=DARKBLUE, clip_on=False)
ax2.set_title(f"B. Ensemble α-Helix Occupancy — {VARIANT_LABELS[tr_key]} (n={len(data[tr_key])})", fontweight="bold", fontsize=11.0)
ax2.set_xlabel("Simulation Time at 400 K (ns)", fontweight="bold", fontsize=10.0)

# Centered horizontal colorbar between top and bottom rows
cax = fig.add_axes([0.33, 0.495, 0.34, 0.014])
cbar = fig.colorbar(im2, cax=cax, orientation="horizontal")
cbar.set_label("Replica Fraction in α-Helix (0.0 = Coil/Turn → 1.0 = α-Helix in all seeds)",
               fontweight="bold", fontsize=8.8)

# C: Barplot Persistence (%) of All 7 Native Helices H1–H7
ax3 = fig.add_subplot(gs[1, 0])
x = np.arange(7)
w_bar = 0.80 / len(active_vars)
for i, vname in enumerate(active_vars):
    reps = data[vname]
    vals, errs = [], []
    for hi in range(7):
        col = 1 + hi * 3
        v_list = [float(np.mean(r["geom"][r["f_start"]:, col]) * 100.0) for r in reps]
        vm, vs = mean_sd_interseed(v_list, reps[0]["geom"][reps[0]["f_start"]:, col] * 100.0)
        vals.append(vm)
        errs.append(vs if len(reps) >= 2 else 0.0)
    off = (i - (len(active_vars) - 1)/2.0) * w_bar
    ax3.bar(x + off, vals, width=w_bar*0.90, yerr=errs if len(reps) >= 2 else None, capsize=2.0,
            error_kw={"lw": 0.75, "ecolor": DARKBLUE}, color=VARIANT_COLORS[vname], edgecolor=DARKBLUE, lw=0.6,
            label=VARIANT_LABELS[vname])
ax3.set_xticks(x)
ax3.set_xticklabels([h[0] for h in HELICES], fontsize=8.3, fontweight="bold")
ax3.set_ylabel("α-Helix Persistence (%) ± σ (Final 30%)", fontweight="bold", fontsize=10.0)
ax3.set_ylim(0, 134)
ax3.set_title("C. Persistence of Each Native α-Helix (H1–H7, μ ± σ)", fontweight="bold", fontsize=11.0)
ax3.grid(True, axis="y", linestyle=":", alpha=0.55)
ax3.legend(loc="upper center", fontsize=7.6, ncol=2)

# D: Terminal Helices H6 & H7 End-to-End Distance
ax4 = fig.add_subplot(gs[1, 1])
ax4.axvspan(1.75, 2.50, color=LIGHTBLUE, alpha=0.25, label="Final 30% window")
for vname in ("WT", tr_key):
    reps = data[vname]
    t_ns, h6_m, h6_s, _ = stack_series(reps, "geom", 18)
    _,    h7_m, h7_s, _ = stack_series(reps, "geom", 21)
    h6_fin_m, h6_fin_s = mean_sd_interseed([float(np.mean(r["geom"][r["f_start"]:, 18])) for r in reps])
    h7_fin_m, h7_fin_s = mean_sd_interseed([float(np.mean(r["geom"][r["f_start"]:, 21])) for r in reps])
    k = np.ones(15) / 15.0
    h6_sm, h6_ss = np.convolve(h6_m, k, mode="same"), np.convolve(h6_s, k, mode="same")
    h7_sm, h7_ss = np.convolve(h7_m, k, mode="same"), np.convolve(h7_s, k, mode="same")
    lbl_v = "WT" if vname == "WT" else "Triple"
    ax4.plot(t_ns[8:-8], h6_sm[8:-8], color=VARIANT_COLORS[vname], ls="--", lw=1.8,
             label=f"{lbl_v} — H6 (82–89, final: {h6_fin_m:.1f}±{h6_fin_s:.1f} Å)")
    ax4.plot(t_ns[8:-8], h7_sm[8:-8], color=VARIANT_COLORS[vname], ls="-", lw=2.3,
             label=f"{lbl_v} — H7 C-cap (112–117, final: {h7_fin_m:.1f}±{h7_fin_s:.1f} Å)")
    if len(reps) >= 2:
        ax4.fill_between(t_ns[8:-8], h6_sm[8:-8] - h6_ss[8:-8], h6_sm[8:-8] + h6_ss[8:-8],
                         color=VARIANT_COLORS[vname], alpha=0.11)
        ax4.fill_between(t_ns[8:-8], h7_sm[8:-8] - h7_ss[8:-8], h7_sm[8:-8] + h7_ss[8:-8],
                         color=VARIANT_COLORS[vname], alpha=0.16)
ax4.set_xlabel("Simulation Time at 400 K (ns)", fontweight="bold", fontsize=10.0)
ax4.set_ylabel("Helix End-to-End Distance d(Cα_N–Cα_C) (Å)", fontweight="bold", fontsize=10.0)
ax4.set_title("D. Terminal Helices H6 & H7 Fraying / Stretching (μ ± σ)", fontweight="bold", fontsize=11.0)
ax4.grid(True, linestyle=":", alpha=0.5)
ax4.legend(loc="best", fontsize=8.2)

save_both(fig, "06_alpha_helices_timeline_and_H1_H7_behavior")
print(f"\n>>> ENGLISH H-BONDS & 7-HELICES ANALYSIS COMPLETE IN: {OUT_DIR}/")
