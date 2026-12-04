
from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt

# ===============================================
# 2MYO - Relative Solvent Accessibility Analysis
# ===============================================

REPORT = Path(__file__).resolve().parent.parent

INPUT = REPORT / "01_utilities" / "06_sasa_2myo_per_residue.csv"
OUTPUT = REPORT / "01_utilities" / "07_sasa_2myo_rsa.csv"
FIGURE = REPORT / "01_utilities" / "08_rsa_distribution.png"

FIGURE.parent.mkdir(parents=True, exist_ok=True)

# Theoretical maximum ASA values (Tien et al., 2013)
MAX_ASA = {
    "ALA": 129, "ARG": 274, "ASN": 195,
    "ASP": 193, "CYS": 167, "GLN": 225,
    "GLU": 223, "GLY": 104, "HIS": 224,
    "ILE": 197, "LEU": 201, "LYS": 236,
    "MET": 224, "PHE": 240, "PRO": 159,
    "SER": 155, "THR": 172, "TRP": 285,
    "TYR": 263, "VAL": 174,
}

# Ankyrin-like structural regions (Figma palette)
REGIONS = [
    ("N-terminal (1–27)", 1, 27, "#f1faee"),
    ("Repeat 1 (28–60)", 28, 60, "#a8dadc"),
    ("Repeat 2 (61–93)", 61, 93, "#f1faee"),
    ("C-terminal (94–118)", 94, 118, "#a8dadc"),
]

def get_region(resid):
    for name, start, end, _ in REGIONS:
        if start <= resid <= end:
            return name
    raise ValueError(f"Unexpected residue number: {resid}")

# Load original SASA data
df = pd.read_csv(INPUT)
df = df.sort_values("Residue").reset_index(drop=True)

assert len(df) == 118, "Expected 118 residues."
assert df["Residue"].tolist() == list(range(1, 119)), \
    "Residue numbering is incomplete or duplicated."

# Calculate RSA
df["MaxASA_A2"] = df["ResName"].map(MAX_ASA)

if df["MaxASA_A2"].isna().any():
    raise ValueError("Unknown amino acid in CSV.")

df["RSA"] = df["SASA_A2"] / df["MaxASA_A2"]

df["Region"] = df["Residue"].apply(get_region)

def classify(rsa):
    if rsa < 0.05:
        return "Buried"
    if rsa < 0.25:
        return "Partially exposed"
    return "Exposed"

df["Exposure"] = df["RSA"].apply(classify)

# Save annotated CSV
df.to_csv(OUTPUT, index=False, float_format="%.4f")

# Print results
print(f"Residues analyzed: {len(df)}")
print(f"Total SASA: {df['SASA_A2'].sum():.2f} A^2")

print("\nExposure categories:")
print(df["Exposure"].value_counts())

print("\nMean RSA by region:")
print(df.groupby("Region", sort=False)["RSA"].mean().round(3))

if (df["RSA"] > 1).any():
    print("\nWarning: Some RSA values exceed 1.")
    print("Check differences in SASA calculation conventions.")

# ===============================================
# Plot RSA along the protein sequence
# ===============================================

plt.rcParams.update({
    "text.color": "#1d3557", "axes.labelcolor": "#1d3557", "axes.titlecolor": "#1d3557",
    "axes.edgecolor": "#1d3557", "xtick.color": "#1d3557", "ytick.color": "#1d3557",
    "legend.facecolor": "#f1faee", "legend.edgecolor": "#a8dadc",
    "figure.facecolor": "none", "axes.facecolor": "none",
})

fig, ax = plt.subplots(figsize=(12, 4.6))

# Shade ankyrin-like regions
for name, start, end, color in REGIONS:
    ax.axvspan(start - 0.5, end + 0.5, color=color, alpha=0.35, zorder=0)
    if end < 118:
        ax.axvline(end + 0.5, color="#457b9d", linestyle=":", linewidth=0.9, alpha=0.7)
    ax.text((start + end) / 2.0, max(1.0, df["RSA"].max() * 1.07), name,
            ha="center", va="top", fontsize=9.2, fontweight="bold", color="#1d3557")

# Plot RSA
ax.plot(
    df["Residue"],
    df["RSA"],
    color="#457b9d",
    linewidth=1.6,
    marker="o",
    markersize=2.8,
    markerfacecolor="#1d3557",
    markeredgecolor="#1d3557",
    label="Per-residue RSA",
)

# Reference thresholds
ax.axhline(0.25, color="#e63946", linestyle="--", linewidth=1.3, label="Exposed threshold (RSA = 0.25)")
ax.axhline(0.05, color="#1d3557", linestyle=":", linewidth=1.2, label="Buried core threshold (RSA = 0.05)")

ax.set_xlabel("Residue Position (1–118)", fontweight="bold", fontsize=10.5)
ax.set_ylabel("Relative Solvent Accessibility (RSA)", fontweight="bold", fontsize=10.5)
ax.set_title("Myotrophin (2MYO) — Relative Solvent Accessibility", fontweight="bold", fontsize=12.5, pad=10)

ax.set_xlim(1, 118)
ax.set_ylim(0, max(1.08, df["RSA"].max() * 1.12))

ax.legend(fontsize=9.0, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.17), frameon=True)
ax.grid(axis="y", color="#a8dadc", linestyle=":", alpha=0.6)

fig.tight_layout()
fig.savefig(FIGURE, dpi=300, bbox_inches="tight", transparent=True)
plt.close(fig)

print(f"\nCSV saved: {OUTPUT}")
print(f"Figure saved: {FIGURE}")