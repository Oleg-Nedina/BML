#!/usr/bin/env python3
"""
plot_wt_baseline.py
Fase 2 (ROAD2.md - Passo 2.4):
Genera 2 figure complete (300 DPI) per la presentazione in 06_presentation/:
  1. fig5_wt_baseline_plots.png:
     - A: Backbone RMSD(t) 300 K vs 400 K
     - B: Q-value nel tempo (all-all, hydrophilic-all e per Repeat ANK1..4)
     - C: RMSF(CA) per residuo 300 K vs 400 K
     - D: <Q_i> per singolo residuo a 400 K con soglia Bekker (0.60) e Functional Mask
  2. fig5b_wt_analysisMD_observables.png (Osservabili da analysisMD.tcl del Prof. Gautieri):
     - A: Contenuto di Alpha-Helix (%) nel tempo (300 K vs 400 K)
     - B: Numero di Legami a Idrogeno (Hbonds) nel tempo (300 K vs 400 K)
     - C: Raggio di Girazione Rgyr (Å) nel tempo (300 K vs 400 K)
     - D: SASA - Solvent Accessible Surface Area (Å^2) + Q-value per Repeat ANK1..4 a 400 K
"""

import os
import sys
import numpy as np
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from palette_style import (
    apply_figma_style, save_pdf_png,
    RED, OFFWHITE, LIGHTBLUE, SKYBLUE, MIDBLUE, DARKBLUE,
    REGION_FILLS, REGION_COLORS,
)
apply_figma_style()

os.makedirs("06_presentation", exist_ok=True)

# Caricamento dati principali
rmsd_300  = np.loadtxt("02_wt_baseline/rmsd_300K.dat")
rmsd_400  = np.loadtxt("02_wt_baseline/rmsd_400K.dat")
rmsf_300  = np.loadtxt("02_wt_baseline/rmsf_300K.dat")
rmsf_400  = np.loadtxt("02_wt_baseline/rmsf_400K.dat")
q_300     = np.loadtxt("02_wt_baseline/q_time_300K.dat")
q_400     = np.loadtxt("02_wt_baseline/q_time_400K.dat")
sasa_300  = np.loadtxt("02_wt_baseline/sasa_300K.dat")
sasa_400  = np.loadtxt("02_wt_baseline/sasa_400K.dat")
rgyr_300  = np.loadtxt("02_wt_baseline/rgyr_300K.dat")
rgyr_400  = np.loadtxt("02_wt_baseline/rgyr_400K.dat")
alpha_300 = np.loadtxt("02_wt_baseline/alpha_300K.dat")
alpha_400 = np.loadtxt("02_wt_baseline/alpha_400K.dat")
hb_300    = np.loadtxt("02_wt_baseline/hbonds_300K.dat")
hb_400    = np.loadtxt("02_wt_baseline/hbonds_400K.dat")

# Caricamento q_per_residue_400K.dat
res_ids, n_cont, mean_qi, is_mask = [], [], [], []
res_names = []
with open("02_wt_baseline/q_per_residue_400K.dat", "r") as f:
    for line in f:
        if line.startswith("#") or not line.strip():
            continue
        parts = line.split()
        res_ids.append(int(parts[0]))
        res_names.append(parts[1])
        n_cont.append(int(parts[2]))
        mean_qi.append(float(parts[3]))
        is_mask.append(int(parts[4]))

res_ids = np.array(res_ids)
n_cont  = np.array(n_cont)
mean_qi = np.array(mean_qi)
is_mask = np.array(is_mask)

def add_ank_bands(ax):
    for lbl, r_start, r_end, col in REGION_FILLS:
        ax.axvspan(r_start, r_end, color=col, alpha=0.40, zorder=0)
        if r_end < 118:
            ax.axvline(r_end, color=MIDBLUE, linestyle=":", linewidth=0.9, alpha=0.65)

# Time axes in nanoseconds (300 K = 1.50 ns, 400 K = 2.50 ns)
t_300 = np.linspace(0.0, 1.50, len(rmsd_300))
t_400 = np.linspace(0.0, 2.50, len(rmsd_400))

# ==============================================================================
# FIGURE 5A: Main WT Baseline Panel (RMSD, Q-value, RMSF, <Q_i> per residue)
# ==============================================================================
fig, axes = plt.subplots(2, 2, figsize=(14, 9.2), dpi=300)
plt.subplots_adjust(hspace=0.34, wspace=0.22)

# 1. Panel A: RMSD(t)
ax = axes[0, 0]
ax.plot(t_300, rmsd_300[:, 1], color=MIDBLUE, lw=2.0, label="WT 300 K (Control)")
ax.plot(t_400, rmsd_400[:, 1], color=RED, lw=2.0, label="WT 400 K (Thermal Stress)")
ax.set_title("A. Backbone RMSD Over Time", fontsize=12.5, fontweight="bold")
ax.set_xlabel("Simulation Time (ns)", fontweight="bold")
ax.set_ylabel("Backbone RMSD (Å)", fontweight="bold")
ax.grid(True, linestyle=":", alpha=0.55)
ax.legend(frameon=True, fontsize=9.5)

# 2. Panel B: Q-value over time
ax = axes[0, 1]
ax.plot(t_300, q_300[:, 1], color=MIDBLUE, lw=2.0, label="300 K — Q: all-all")
ax.plot(t_400, q_400[:, 1], color=RED, lw=2.2, label="400 K — Q: all-all")
ax.plot(t_400, q_400[:, 2], color=DARKBLUE, lw=1.7, ls="--", label="400 K — Q: hydrophilic-all")
ax.set_title("B. Fraction of Native Contacts Q(t)", fontsize=12.5, fontweight="bold")
ax.set_xlabel("Simulation Time (ns)", fontweight="bold")
ax.set_ylabel("Native Contact Fraction Q", fontweight="bold")
ax.set_ylim(0.55, 1.03)
ax.grid(True, linestyle=":", alpha=0.55)
ax.legend(frameon=True, fontsize=9.5)

# 3. Panel C: Per-residue RMSF (300 K vs 400 K)
ax = axes[1, 0]
add_ank_bands(ax)
ax.plot(rmsf_300[:, 0], rmsf_300[:, 1], color=MIDBLUE, lw=2.0, label="WT 300 K")
ax.plot(rmsf_400[:, 0], rmsf_400[:, 1], color=RED, lw=2.0, label="WT 400 K")
ax.set_title("C. Per-Residue Flexibility (Cα RMSF)", fontsize=12.5, fontweight="bold")
ax.set_xlabel("Residue Number (1–118)", fontweight="bold")
ax.set_ylabel("RMSF (Å)", fontweight="bold")
ax.set_xlim(1, 118)
ax.grid(True, linestyle=":", alpha=0.55)
ax.legend(frameon=True, fontsize=9.5)

# 4. Panel D: <Q_i> per residue at 400 K
ax = axes[1, 1]
add_ank_bands(ax)
ax.plot(res_ids, mean_qi, color=DARKBLUE, lw=1.7, zorder=2, label="⟨Qᵢ⟩ at 400 K (final 30%)")
cand_mask = (is_mask == 0) & (res_ids > 3) & (res_ids < 116) & (mean_qi < 0.65)
func_pts  = (is_mask == 1)
ax.scatter(res_ids[func_pts], mean_qi[func_pts], color=MIDBLUE, edgecolor=DARKBLUE, lw=0.6, s=34, zorder=3, label="Functional Mask (3AAA)")
ax.scatter(res_ids[cand_mask], mean_qi[cand_mask], color=RED, edgecolor=DARKBLUE, lw=0.6, s=50, zorder=4, label="Unstable Scaffold Candidates")
ax.axhline(0.60, color=RED, linestyle="--", lw=1.5, label="Threshold (Qᵢ = 0.60)")

non_masked_idx = np.where((is_mask == 0) & (res_ids > 3) & (res_ids < 116) & (n_cont >= 20))[0]
if len(non_masked_idx) > 0:
    worst_idx = non_masked_idx[np.argsort(mean_qi[non_masked_idx])[:5]]
    for idx in worst_idx:
        ax.annotate(
            f"{res_names[idx]}{res_ids[idx]}",
            (res_ids[idx], mean_qi[idx]),
            textcoords="offset points",
            xytext=(0, -13),
            ha="center",
            fontsize=8.5,
            fontweight="bold",
            color=RED
        )

ax.set_title("D. Per-Residue Native Contact Retention ⟨Qᵢ⟩ at 400 K", fontsize=12.5, fontweight="bold")
ax.set_xlabel("Residue Number (1–118)", fontweight="bold")
ax.set_ylabel("Mean Contact Fraction ⟨Qᵢ⟩", fontweight="bold")
ax.set_xlim(1, 118)
ax.set_ylim(0.15, 1.05)
ax.grid(True, linestyle=":", alpha=0.55)
ax.legend(loc="lower left", fontsize=8.8, frameon=True)

out_pdf1 = "06_presentation/fig5_wt_baseline_plots.pdf"
save_pdf_png(fig, out_pdf1)
print(f"[OK] Saved English WT baseline figure: {out_pdf1} (+ transparent PNG)")

# ==============================================================================
# FIGURE 5B: Additional WT Observables (Alpha-Helix %, H-Bonds, Rg, Region Q)
# ==============================================================================
fig2, axes2 = plt.subplots(2, 2, figsize=(14, 9.2), dpi=300)
plt.subplots_adjust(hspace=0.34, wspace=0.22)

# A: Alpha-Helix (%)
ax = axes2[0, 0]
ax.plot(t_300, alpha_300[:, 1] * 100.0, color=MIDBLUE, lw=2.0, label="WT 300 K")
ax.plot(t_400, alpha_400[:, 1] * 100.0, color=RED, lw=2.0, label="WT 400 K")
ax.set_title("A. α-Helix Content (%) Over Time (STRIDE)", fontsize=12.5, fontweight="bold")
ax.set_xlabel("Simulation Time (ns)", fontweight="bold")
ax.set_ylabel("α-Helicity (%)", fontweight="bold")
ax.grid(True, linestyle=":", alpha=0.55)
ax.legend(frameon=True, fontsize=9.5)

# B: Hydrogen Bonds
ax = axes2[0, 1]
ax.plot(t_300, hb_300[:, 1], color=MIDBLUE, lw=2.0, label="WT 300 K")
ax.plot(t_400, hb_400[:, 1], color=RED, lw=2.0, label="WT 400 K")
ax.set_title("B. Intra-Protein Hydrogen Bonds Over Time", fontsize=12.5, fontweight="bold")
ax.set_xlabel("Simulation Time (ns)", fontweight="bold")
ax.set_ylabel("Number of H-Bonds", fontweight="bold")
ax.grid(True, linestyle=":", alpha=0.55)
ax.legend(frameon=True, fontsize=9.5)

# C: Radius of Gyration
ax = axes2[1, 0]
ax.plot(t_300, rgyr_300[:, 1], color=MIDBLUE, lw=2.0, label="WT 300 K")
ax.plot(t_400, rgyr_400[:, 1], color=RED, lw=2.0, label="WT 400 K")
ax.set_title("C. Radius of Gyration (Rg) Over Time", fontsize=12.5, fontweight="bold")
ax.set_xlabel("Simulation Time (ns)", fontweight="bold")
ax.set_ylabel("Rg (Å)", fontweight="bold")
ax.grid(True, linestyle=":", alpha=0.55)
ax.legend(frameon=True, fontsize=9.5)

# D: Region-Resolved Q(t) at 400 K (Yang et al. 1998)
ax = axes2[1, 1]
ax.plot(t_400, q_400[:, 4], lw=2.0, color=REGION_COLORS["N-term"], label="N-terminal (1–27)")
ax.plot(t_400, q_400[:, 5], lw=2.2, color=REGION_COLORS["Rep1"],   label="Ankyrin Repeat 1 (28–60)")
ax.plot(t_400, q_400[:, 6], lw=2.0, color=REGION_COLORS["Rep2"],   label="Ankyrin Repeat 2 (61–93)")
ax.plot(t_400, q_400[:, 7], lw=2.0, color=REGION_COLORS["C-term"], label="C-terminal (94–118)")
ax.set_title("D. Region-Resolved Q(t) at 400 K (Yang et al. 1998)", fontsize=12.5, fontweight="bold")
ax.set_xlabel("Simulation Time (ns)", fontweight="bold")
ax.set_ylabel("Native Contact Fraction Q", fontweight="bold")
ax.set_ylim(0.50, 1.03)
ax.grid(True, linestyle=":", alpha=0.55)
ax.legend(frameon=True, fontsize=9.2)

out_pdf2 = "06_presentation/fig5b_wt_analysisMD_observables.pdf"
save_pdf_png(fig2, out_pdf2)
print(f"[OK] Saved English WT observables figure: {out_pdf2} (+ transparent PNG)")
