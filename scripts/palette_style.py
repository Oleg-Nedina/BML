"""
palette_style.py — Shared Figma Presentation Palette & Clean Matplotlib Theme
Team #10 (Myotrophin 2MYO)

Palette:
  - #e63946 : Red         (WT / 400 K / thermal stress / thresholds / losses)
  - #f1faee : Off-white   (legend cards / subtle tint)
  - #a8dadc : Light blue  (final 30% window / K37L / soft accents)
  - #457b9d : Medium blue (300 K / Double / primary cool accent)
  - #1d3557 : Dark blue   (titles, axes, Triple Mutant winner!)
"""

import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

RED       = "#e63946"
OFFWHITE  = "#f1faee"
LIGHTBLUE = "#a8dadc"
SKYBLUE   = "#6fa3bc"   # intermediate tint between LIGHTBLUE & MIDBLUE (for 5-series clarity)
MIDBLUE   = "#457b9d"
DARKBLUE  = "#1d3557"
SLATE     = "#8d99ae"

VARIANT_COLORS = {
    "WT":              RED,
    "K37L":            LIGHTBLUE,
    "T103L":           SKYBLUE,
    "K37L_T103L":      MIDBLUE,
    "K37L_H68G_T103L": DARKBLUE,
    "H68G":            SLATE,
}

REGION_FILLS = [
    ("N-term (1–27)",    1,  27, OFFWHITE),
    ("Repeat 1 (28–60)", 28, 60, LIGHTBLUE),
    ("Repeat 2 (61–93)", 61, 93, OFFWHITE),
    ("C-term (94–118)",  94, 118, LIGHTBLUE),
]

REGION_COLORS = {
    "N-term": LIGHTBLUE,
    "Rep1":   RED,
    "Rep2":   MIDBLUE,
    "C-term": DARKBLUE,
}

HELIX_CMAP = LinearSegmentedColormap.from_list(
    "figma_helix", [OFFWHITE, LIGHTBLUE, MIDBLUE, DARKBLUE]
)


def apply_figma_style():
    plt.rcParams.update({
        "font.family":         "sans-serif",
        "font.sans-serif":     ["Inter", "DejaVu Sans", "Liberation Sans", "Arial"],
        "text.color":          DARKBLUE,
        "axes.labelcolor":     DARKBLUE,
        "axes.titlecolor":     DARKBLUE,
        "axes.edgecolor":      DARKBLUE,
        "axes.linewidth":      0.95,
        "xtick.color":         DARKBLUE,
        "ytick.color":         DARKBLUE,
        "grid.color":          LIGHTBLUE,
        "grid.alpha":          0.55,
        "grid.linestyle":      ":",
        "legend.facecolor":    OFFWHITE,
        "legend.edgecolor":    LIGHTBLUE,
        "legend.framealpha":   1.0,
        "figure.facecolor":    "none",
        "axes.facecolor":      "none",
        "savefig.transparent": True,
    })


def save_pdf_png(fig, pdf_path, png_path=None, dpi_png=260):
    fig.savefig(pdf_path, dpi=300, bbox_inches="tight", transparent=True)
    if png_path is None:
        png_path = str(pdf_path).replace(".pdf", ".png")
    fig.savefig(png_path, dpi=dpi_png, bbox_inches="tight", transparent=True)
    plt.close(fig)
