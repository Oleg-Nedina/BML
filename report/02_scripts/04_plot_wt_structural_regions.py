from pathlib import Path
import csv
import numpy as np
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "02_wt_baseline"
OUT = ROOT / "report" / "02_utilities"
OUT.mkdir(parents=True, exist_ok=True)

r300 = np.loadtxt(DATA / "rmsf_300K.dat")
r400 = np.loadtxt(DATA / "rmsf_400K.dat")
q = np.genfromtxt(DATA / "q_per_residue_400K.dat", dtype=None, comments="#", encoding="utf-8")
res = np.array([r[0] for r in q], dtype=int)
name = np.array([r[1] for r in q])
contacts = np.array([r[2] for r in q], dtype=int)
qi = np.array([r[3] for r in q], dtype=float)
masked = np.array([r[4] for r in q], dtype=int)
assert np.array_equal(res, r300[:, 0].astype(int)) and np.array_equal(res, r400[:, 0].astype(int))

regions = [
    ("N-terminal", 1, 27),
    ("Ankyrin repeat 1", 28, 60),
    ("Ankyrin repeat 2", 61, 93),
    ("C-terminal", 94, 118),
]

plt.rcParams.update({
    "text.color": "#1d3557", "axes.labelcolor": "#1d3557", "axes.titlecolor": "#1d3557",
    "axes.edgecolor": "#1d3557", "xtick.color": "#1d3557", "ytick.color": "#1d3557",
    "legend.facecolor": "#f1faee", "legend.edgecolor": "#a8dadc",
    "figure.facecolor": "none", "axes.facecolor": "none",
})

fig, axes = plt.subplots(2, 1, figsize=(13.5, 8.6), sharex=True)
for ax in axes:
    for k, (label, lo, hi) in enumerate(regions):
        ax.axvspan(lo-0.5, hi+0.5, color=("#f1faee" if k % 2 == 0 else "#a8dadc"), alpha=0.35, zorder=0)
    for sep in (27.5, 60.5, 93.5):
        ax.axvline(sep, color="#457b9d", ls=":", lw=1.0, alpha=0.8)
    ax.grid(axis="y", color="#a8dadc", ls=":", alpha=0.55)
    ax.set_xlim(0.5, 118.5)

axes[0].plot(res, r300[:,1], lw=1.7, color="#457b9d", label="WT 300 K (1.5 ns)")
axes[0].plot(res, r400[:,1], lw=2.0, color="#e63946", label="WT 400 K (2.5 ns)")
axes[0].set_ylabel("Cα RMSF (Å)", fontweight="bold", fontsize=10.8)
axes[0].set_ylim(bottom=0)
axes[0].legend(loc="upper right", frameon=True, fontsize=9.5)
fig.suptitle("Wild-Type Myotrophin — Flexibility & Native Contact Retention", fontsize=14, fontweight="bold", y=0.985)

axes[1].plot(res, qi, lw=1.8, color="#457b9d", marker=".", ms=3.5,
             label="⟨Qᵢ⟩, final 30% at 400 K")
axes[1].scatter(res[masked == 1], qi[masked == 1], color="#1d3557", s=38, marker="x", lw=1.6,
                label="Functional Mask 3AAA (protected)", zorder=4)
axes[1].axhline(0.60, color="#e63946", ls="--", lw=1.4,
                label="Critical threshold Qᵢ = 0.60")
axes[1].set_ylim(0.25, 1.02)
axes[1].set_ylabel("Mean Native Contact Fraction ⟨Qᵢ⟩", fontweight="bold", fontsize=10.8)
axes[1].set_xlabel("Residue Number (1–118)", fontweight="bold", fontsize=10.8)
axes[1].legend(loc="lower right", fontsize=9.4, frameon=True)

for j, (label, lo, hi) in enumerate(regions):
    axes[0].text((lo + hi) / 2, 1.015, label, transform=axes[0].get_xaxis_transform(),
                 ha="center", va="bottom", fontsize=10.0, fontweight="bold", color="#1d3557")

for site, label in [(37, "K37"), (68, "H68"), (103, "T103")]:
    i = int(np.flatnonzero(res == site)[0])
    axes[0].scatter([site], [r400[i,1]], color="#e63946", edgecolor="#1d3557", s=45, zorder=6)
    axes[0].annotate(label, (site, r400[i,1]), xytext=(site + 2, r400[i,1] + 0.32),
                     arrowprops={"arrowstyle":"-", "color":"#1d3557"}, fontsize=9.2, fontweight="bold", color="#1d3557")
    axes[1].scatter([site], [qi[i]], color="#e63946", edgecolor="#1d3557", s=45, zorder=6)

fig.text(.5, .012,
         "RMSF windows differ (300 K: 1.5 ns; 400 K: 2.5 ns). ⟨Qᵢ⟩ uses the final 30% of 400 K.",
         ha="center", fontsize=9.0, color="#457b9d")
fig.tight_layout(rect=(0, .04, 1, .90))
fig.savefig(OUT / "WT_structural_regions_corrected.png", dpi=260, bbox_inches="tight", transparent=True)
plt.close(fig)

rows = []
for label, lo, hi in regions:
    in_reg = (res >= lo) & (res <= hi)
    eligible = in_reg & (masked == 0) & (res >= 4) & (res <= 115) & (contacts >= 30)
    low = eligible & (qi < 0.60)
    vals = {
        "Region": label,
        "Residues": f"{lo}-{hi}",
        "Mean_Qi_400K_final30": round(float(qi[in_reg].mean()), 4),
        "Contact_weighted_Qi_400K_final30": round(float(np.average(qi[in_reg], weights=contacts[in_reg])), 4),
        "RMSF_300K_mean_A": round(float(r300[in_reg, 1].mean()), 4),
        "RMSF_400K_mean_A": round(float(r400[in_reg, 1].mean()), 4),
        "Eligible_residues": int(eligible.sum()),
        "Eligible_Qi_under_0.60": int(low.sum()),
    }
    rows.append(vals)

with (OUT / "WT_structural_region_summary.csv").open("w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(f, fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
for row in rows:
    print(row)
print("Saved to:", OUT)
