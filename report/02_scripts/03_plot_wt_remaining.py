from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "02_wt_baseline"
OUT = ROOT / "report" / "02_utilities"
OUT.mkdir(parents=True, exist_ok=True)
DT_NS = 0.002  # 2 ps between saved frames: verify using DCD/log if available


def md_series(variable, temp, column=1):
    """Return MD time from t=0 (Frame 0 of DCD) and values."""
    a = np.loadtxt(DATA / f"{variable}_{temp}.dat")
    return a[:, 0] * DT_NS, a[:, column]


plt.rcParams.update({
    "text.color": "#1d3557", "axes.labelcolor": "#1d3557", "axes.titlecolor": "#1d3557",
    "axes.edgecolor": "#1d3557", "xtick.color": "#1d3557", "ytick.color": "#1d3557",
    "legend.facecolor": "#f1faee", "legend.edgecolor": "#a8dadc",
    "figure.facecolor": "none", "axes.facecolor": "none",
})

TEMP_COLORS = {"300K": "#457b9d", "400K": "#e63946"}


def add_series(ax, variable, temp, column=1, multiplier=1.0):
    t, values = md_series(variable, temp, column)
    values = values * multiplier
    col = TEMP_COLORS[temp]
    ax.plot(t, values, color=col, linewidth=0.85, alpha=0.25)
    window = 25
    if len(values) >= window:
        smooth = np.convolve(values, np.ones(window) / window, mode="valid")
        offset = window // 2
        ax.plot(t[offset:-offset], smooth, color=col,
                linewidth=2.2, label=f"WT {temp} (50 ps avg)")
    else:
        ax.plot(t, values, color=col, linewidth=2.0, label=f"WT {temp}")
    return t, values


def finish_time_axes(ax):
    ax.axvspan(1.75, 2.50, color="#a8dadc", alpha=0.25, label="Final 30% (400 K)")
    ax.set_xlabel("Simulation Time (ns)", fontweight="bold", fontsize=10.5)
    ax.grid(color="#a8dadc", linestyle=":", alpha=0.55)
    ax.legend(fontsize=9.2, ncol=3, frameon=True)


# FIGURE 1: global expansion and solvent accessibility
fig, axes = plt.subplots(2, 1, figsize=(10, 7.6), sharex=True)
for temp in ("300K", "400K"):
    add_series(axes[0], "rgyr", temp)
    add_series(axes[1], "sasa", temp)
axes[0].set_ylabel("Radius of Gyration Rg (Å)", fontweight="bold", fontsize=10.5)
axes[0].set_title("Wild-Type Globular Compactness (Rg)", fontweight="bold", fontsize=12.2)
axes[1].set_ylabel("Total SASA (Å²)", fontweight="bold", fontsize=10.5)
axes[1].set_title("Wild-Type Solvent Exposure (SASA)", fontweight="bold", fontsize=12.2)
for ax in axes:
    finish_time_axes(ax)
fig.tight_layout()
fig.savefig(OUT / "WT_Rg_SASA.png", dpi=260, bbox_inches="tight", transparent=True)
plt.close(fig)

# FIGURE 2: secondary structure and hydrogen-bond counts
fig, axes = plt.subplots(2, 1, figsize=(10, 7.6), sharex=True)
for temp in ("300K", "400K"):
    add_series(axes[0], "alpha", temp, multiplier=100)
    add_series(axes[1], "hbonds", temp)
axes[0].set_ylabel("α-Helix Content (%)", fontweight="bold", fontsize=10.5)
axes[0].set_title("Wild-Type α-Helical Content (STRIDE)", fontweight="bold", fontsize=12.2)
axes[1].set_ylabel("Intra-Protein H-Bonds", fontweight="bold", fontsize=10.5)
axes[1].set_title("Wild-Type Hydrogen-Bond Network", fontweight="bold", fontsize=12.2)
for ax in axes:
    finish_time_axes(ax)
fig.tight_layout()
fig.savefig(OUT / "WT_Alpha_Hbonds.png", dpi=260, bbox_inches="tight", transparent=True)
plt.close(fig)

# FIGURE 3: region-resolved contact retention
fig, axes = plt.subplots(2, 1, figsize=(10, 7.6), sharex=True, sharey=True)
region_specs = [
    (4, "N-terminal (1–27)", "#a8dadc"),
    (5, "Ankyrin Repeat 1 (28–60)", "#e63946"),
    (6, "Ankyrin Repeat 2 (61–93)", "#457b9d"),
    (7, "C-terminal (94–118)", "#1d3557"),
]
for ax, temp in zip(axes, ("300K", "400K")):
    a = np.loadtxt(DATA / f"q_time_{temp}.dat")
    t = a[:, 0] * DT_NS
    for column, name, col in region_specs:
        ax.plot(t, a[:, column], color=col, linewidth=1.8, label=name)
    ax.set_title(f"Regional Native Contact Retention — {temp}", fontweight="bold", fontsize=12.2)
    ax.set_ylabel("Native Contact Fraction Q", fontweight="bold", fontsize=10.5)
    ax.set_ylim(0.55, 1.03)
    ax.grid(color="#a8dadc", linestyle=":", alpha=0.55)
    ax.legend(ncol=2, fontsize=9.0, frameon=True)
axes[-1].set_xlabel("Simulation Time (ns)", fontweight="bold", fontsize=10.5)
fig.tight_layout()
fig.savefig(OUT / "WT_Q_regions.png", dpi=260, bbox_inches="tight", transparent=True)
plt.close(fig)
