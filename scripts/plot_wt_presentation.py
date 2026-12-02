#!/usr/bin/env python3
"""Replot only the four retained WT pilot figures; run from BML/.

Sources: scripts/03_analyze_wt_baseline.tcl (observable definitions/windows),
scripts/VMDextensions.tcl:391-408 (native contacts), and
02_wt_baseline/wt_{300,400}K.conf (time conversion).
Regions: Yang et al. (1998), doi:10.1016/S0969-2126(98)00063-X;
report/01_protein_characterization.md, "Ankyrin-repeat architecture".
Plot/export API: https://matplotlib.org/stable/api/_as_gen/matplotlib.pyplot.savefig.html

No smoothing, resampling, extrapolation, uncertainty bands, or multi-seed inputs.
Regional Q is explicitly excluded; no trajectory recovery or new analysis is run.
"""

from __future__ import annotations

import argparse
import csv
import json
import platform
import re
import zlib
from datetime import datetime, timezone
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


DATA = Path("02_wt_baseline")
OUT = Path("PRESENTAZIONE/immagini/02_wt_baseline/regenerated")
PDF = Path("06_presentation/regenerated_wt_baseline")
TEMPS = ("300K", "400K")
COLORS = {"300K": "#1f77b4", "400K": "#d62728"}
# VMD defaultColor, ColorIDs 0 (blue), 1 (red), 7 (green), 11 (purple).
# Source: https://www.ks.uiuc.edu/Research/vmd/doxygen/Scene_8C-source.html
# Scene.C lines 219–225. Mapping matches notes/01_images/04_ankyrin_modules.png
# and notes/01_protein_analysis.md:50–55; no saved custom RGB definitions found.
# Keep this regional palette separate from the temperature-curve colors above.
REGIONS = (
    ("N-terminal region", 1, 27, (0.0, 0.0, 1.0)),
    ("Ankyrin repeat 1", 28, 60, (1.0, 0.0, 0.0)),
    ("Ankyrin repeat 2", 61, 93, (0.0, 1.0, 0.0)),
    ("C-terminal region", 94, 118, (0.65, 0.0, 0.65)),
)
REGION_ALPHA = 0.12
SITES = {37: ("K37", "LYS"), 68: ("H68", "HIS"), 103: ("T103", "THR")}
RESIDS = np.arange(1, 119)
SINGLE_SIZE = (11.5, 5.8)
PAIR_SIZE = (14.5, 5.8)
WIDTH = 0.85
PANEL_COLOR = "#f2f2f2"
GRID_COLOR = "#c7c7c7"
FIGURE_STEMS = (
    "WT_RMSD_time", "WT_Q_time", "WT_Rg_SASA", "WT_structural_regions_corrected",
)
SOURCES: set[Path] = set()
FINGERPRINTS: dict[Path, tuple[tuple[int, int], str]] = {}
OUTPUTS: list[str] = []
LIMITATIONS = [
    "Saved pilot tables, not the later multi-seed simulations.",
    "Legacy tables have no embedded run hashes. Their association with the current "
    "analysis script is supported by headers, zero-frame values and the residue report, "
    "not an independently certified historical execution.",
    "Time is relative to DCD frame 0. Configurations specify 2 fs x 1000 steps = "
    "0.002 ns/frame; saved indices span 0..750 and 0..1250. Without the original "
    "pilot DCD/logs, absolute first-frame timing and coordinate provenance are unverified.",
    "Each temperature uses its own DCD frame-0 reference, not a shared experimental PDB.",
    "Contacts: VMD measure contacts, protein heavy atoms, 4.5 A; no explicit "
    "sequence-separation filter. VMD excludes directly bonded atom pairs.",
    "Rg uses measure rgyr on protein without an explicit weight argument. "
    "Do not describe the saved Rg as independently verified mass-weighted Rg.",
    "SASA uses the whole protein selection and a 1.4 A probe.",
    "The final 30% window is not evidence of equilibration; these are single pilot runs.",
    "WT_Q_regions is excluded: saved regional Q boundaries are not verifiable. "
    "No reconstruction, approximation or recovery is attempted.",
]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def text(path):
    SOURCES.add(path)
    return path.read_text(encoding="utf-8-sig")


def table(path, columns):
    SOURCES.add(path)
    values = np.loadtxt(path, comments="#", ndmin=2, encoding="utf-8-sig")
    require(values.shape[1] == columns and np.isfinite(values).all(),
            f"{path}: expected {columns} finite columns.")
    return values


def crc32(path):
    """Streaming fingerprint, also available in Tcl 8.6; not a security signature."""
    stat = path.stat()
    identity = (stat.st_size, stat.st_mtime_ns)
    if path in FINGERPRINTS and FINGERPRINTS[path][0] == identity:
        return FINGERPRINTS[path][1]
    value = 0
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            value = zlib.crc32(block, value)
    digest = f"{value & 0xffffffff:08x}"
    FINGERPRINTS[path] = (identity, digest)
    return digest


def config(temp):
    path = DATA / f"wt_{temp}.conf"
    rows = [line.split("#", 1)[0].replace(";", " ").split()
            for line in text(path).splitlines()]
    rows = [row for row in rows if row]
    variables = {row[1]: row[2] for row in rows if len(row) == 3 and row[0] == "set"}

    def scalar(key):
        matches = [row for row in rows if row[0].lower() == key.lower()]
        require(len(matches) == 1 and len(matches[0]) == 2,
                f"{path}: ambiguous/missing {key}.")
        token = matches[0][1]
        value = float(variables[token[1:]] if token.startswith("$") else token)
        require(np.isfinite(value), f"{path}: invalid {key}.")
        return value

    dt, stride, steps = scalar("timestep"), scalar("dcdfreq"), scalar("run")
    require(dt > 0 and stride > 0 and steps > 0
            and stride == int(stride) and steps == int(steps) and steps % stride == 0,
            f"{path}: unsupported sampling.")
    require(scalar("firsttimestep") == 0 and scalar("temperature") == int(temp[:-1]),
            f"{path}: unexpected initial timestep/temperature.")
    duration = steps * dt * 1e-6
    require(np.isclose(duration, {"300K": 1.5, "400K": 2.5}[temp]),
            f"{path}: changed pilot duration; review before plotting.")
    return {"path": path.as_posix(), "timestep_fs": dt, "dcdfreq_steps": int(stride),
            "frame_dt_ns": dt * stride * 1e-6, "duration_ns": duration,
            "nframes": int(steps / stride) + 1}


def check_frames(values, cfg, path):
    require(np.array_equal(values[:, 0], np.arange(cfg["nframes"])),
            f"{path}: expected every original frame, 0..{cfg['nframes'] - 1}.")


def validate_residues(values, path):
    require(np.array_equal(values[:, 0], RESIDS),
            f"{path}: expected ordered residues 1..118.")


def load_inputs():
    require(Path("AGENTS.md").is_file() and DATA.is_dir(), "Run from the BML/ root.")
    records, configurations = {}, {}
    for temp in TEMPS:
        cfg = configurations[temp] = config(temp)
        record = records[temp] = {}
        for metric, columns in (("rmsd", 2), ("q_time", 8), ("rgyr", 2), ("sasa", 2)):
            path = DATA / f"{metric}_{temp}.dat"
            record[metric] = values = table(path, columns)
            check_frames(values, cfg, path)
            require(np.all(values[:, 1:] >= 0), f"{path}: negative observable.")
        q = record["q_time"]
        require(text(DATA / f"q_time_{temp}.dat").splitlines()[0].strip() ==
                "# Frame Q_all Q_phil_all Q_phob_small Q_ANK1 Q_ANK2 Q_ANK3 Q_ANK4",
                f"{temp}: unexpected Q column definitions.")
        require(np.all(q[:, 1:] <= 1) and np.all(q[0, 1:] == 1),
                f"{temp}: Q must be in [0,1], including original Q(0)=1.")
        require(record["rmsd"][0, 1] == 0, f"{temp}: RMSD(0) must be zero.")
        path = DATA / f"rmsf_{temp}.dat"
        record["rmsf"] = table(path, 2)
        validate_residues(record["rmsf"], path)
        require(np.all(record["rmsf"][:, 1] >= 0), f"{path}: negative RMSF.")
        record["time"] = q[:, 0] * cfg["frame_dt_ns"]

    path = DATA / "q_per_residue_400K.dat"
    rows = [line.split() for line in text(path).splitlines()
            if line.strip() and not line.startswith("#")]
    require(all(len(row) == 5 for row in rows), f"{path}: expected five columns.")
    qi = np.array([[float(row[0]), float(row[2]), float(row[3]), float(row[4])]
                   for row in rows])
    validate_residues(qi, path)
    require(np.isfinite(qi).all() and np.all(qi[:, 1] >= 0)
            and np.all(qi[:, 1] == qi[:, 1].astype(int))
            and np.all((qi[:, 2] >= 0) & (qi[:, 2] <= 1))
            and np.isin(qi[:, 3], [0, 1]).all(), f"{path}: invalid residue data.")
    names = {int(row[0]): row[1] for row in rows}

    # Verify mask against the actual Tcl list, not a second hand-maintained list.
    analysis = text(Path("scripts/03_analyze_wt_baseline.tcl"))
    match = re.search(r"set functional_mask \{([\d\s]+)\}", analysis)
    require(match is not None, "Cannot identify the analysis functional mask.")
    mask = {int(value) for value in match[1].split()}
    require(set(qi[qi[:, 3] == 1, 0].astype(int)) == mask, "Functional-mask mismatch.")
    # Cross-check all saved residue rows and the documented final-30% frame interval.
    report = text(DATA / "unstable_residues_report.txt")
    window = re.search(r"Frame (\d+) - (\d+) \(su (\d+)\)", report)
    nf = configurations["400K"]["nframes"]
    first = max(1, int(nf * 0.70))
    require(window is not None and tuple(map(int, window.groups())) == (first, nf - 1, nf),
            "Residue-report window does not match the saved 400 K frame grid.")
    report_rows = {int(p[0]): p for line in report.splitlines()
                   if (p := line.split()) and p[0].isdigit()}
    require(set(report_rows) == set(RESIDS), "Incomplete saved residue report.")
    for row, source_row in zip(qi, rows):
        entry = report_rows[int(row[0])]
        require(entry[1] == source_row[1] and int(entry[3]) == row[1]
                and float(entry[4]) == row[2], "Residue table/report mismatch.")

    # Verify WT names directly against deposited ATOM records (CHARMM HSD -> HIS).
    deposited = {}
    for line in text(Path("01_structures/raw/2MYO.pdb")).splitlines():
        if line.startswith("ATOM  ") and line[12:16].strip() == "CA" and line[21] == "A":
            deposited[int(line[22:26])] = line[17:20]
    for site, (_, name) in SITES.items():
        saved_name = {"HSD": "HIS", "HSE": "HIS", "HSP": "HIS"}.get(names[site], names[site])
        require(deposited.get(site) == name == saved_name, f"Wrong WT identity at {site}.")

    region_path = Path("report/01_utilities/02_ankyrin_region_summary.csv")
    region_rows = list(csv.DictReader(text(region_path).splitlines()))
    require([(int(row["Start"]), int(row["End"])) for row in region_rows] ==
            [(lo, hi) for _, lo, hi, _ in REGIONS], "Characterization region boundaries differ.")
    for path in (Path("scripts/VMDextensions.tcl"), Path("scripts/plot_wt_presentation.py"),
                 Path("report/01_protein_characterization.md")):
        text(path)
    return records, configurations, qi, (first, nf - 1)


def style():
    # Match the older scientific plots' visible solid grid and boxed panels,
    # with the light-grey panel tone requested for this presentation revision.
    plt.style.use("default")
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 13, "axes.titlesize": 17,
        "axes.labelsize": 14, "legend.fontsize": 11, "xtick.labelsize": 12,
        "ytick.labelsize": 12, "axes.spines.top": True, "axes.spines.right": True,
        "axes.facecolor": PANEL_COLOR, "figure.facecolor": "white", "savefig.facecolor": "white",
        "axes.edgecolor": "#444444", "axes.linewidth": 0.8,
        "axes.grid": True, "axes.grid.axis": "both", "grid.color": GRID_COLOR,
        "grid.linewidth": 0.8, "grid.linestyle": "-", "grid.alpha": 0.8,
        "axes.axisbelow": True, "pdf.fonttype": 42,
        "legend.frameon": True, "legend.facecolor": "white", "legend.edgecolor": "#bdbdbd",
        "legend.framealpha": 0.95, "legend.borderpad": 0.45,
        # Keep every original observation, also in the vector export.
        "path.simplify": False,
    })


def time_axis(ax, end_line=True):
    ax.set(xlim=(0, 2.5), xlabel="Simulation time (ns)")
    ax.set_xticks(np.arange(0, 2.51, 0.5))
    ax.grid(True)
    if end_line:
        ax.axvline(1.5, color="#888888", ls="--", lw=1.0, alpha=0.7,
                   label="End of 300 K simulation (1.5 ns)", zorder=1)


def temperature_curves(ax, records, metric):
    for temp in TEMPS:
        ax.plot(records[temp]["time"], records[temp][metric][:, 1],
                color=COLORS[temp], lw=WIDTH, label=f"WT {temp[:-1]} K", zorder=2)


def export(fig, stem, *, png_only=False):
    require(stem in FIGURE_STEMS, f"Figure excluded from this export: {stem}")
    # No tight bounding box: RMSD and global-Q exports have identical pixel dimensions.
    png, pdf = OUT / f"{stem}.png", PDF / f"{stem}.pdf"
    metadata = ({"Description": "Y-axis displayed from 0.70 to 1.00 for presentation readability. "
                 "Original Q values are unchanged; frame-0 Q=1 is at the upper axis limit."}
                if stem == "WT_Q_time" else None)
    if stem == "WT_structural_regions_corrected":
        metadata = {
            "Description": "Regional titles and shading use VMD default blue, red, green and purple "
                           "(ColorIDs 0, 1, 7, 11); shading opacity is 12%. "
                           "Yang region boundaries and all numerical data are unchanged.",
            "Region color source": "https://www.ks.uiuc.edu/Research/vmd/doxygen/Scene_8C-source.html",
        }
    fig.savefig(png, dpi=300, metadata=metadata)
    OUTPUTS.append(png.as_posix())
    if not png_only:
        fig.savefig(pdf, format="pdf")
        OUTPUTS.append(pdf.as_posix())
    plt.close(fig)


def global_figure(records, metric, title, ylabel, stem, *, png_only=False):
    fig, ax = plt.subplots(figsize=SINGLE_SIZE)
    fig.subplots_adjust(left=0.11, right=0.975, bottom=0.15, top=0.90)
    temperature_curves(ax, records, metric)
    time_axis(ax)
    ax.set(title=title, ylabel=ylabel)
    if metric == "q_time":
        # Display-only zoom: retain all observations, including Q(0)=1.
        ax.set_ylim(0.70, 1.00)
        ax.set_yticks(np.arange(70, 101, 5) / 100)
    else:
        ax.set_ylim(0, max(records[t][metric][:, 1].max() for t in TEMPS) * 1.05)
    # Keep the legend inside the upper-left corner of the axes.
    ax.legend(loc="upper left", fontsize=10.5)
    export(fig, stem, png_only=png_only)


def rg_sasa(records):
    fig, axes = plt.subplots(1, 2, figsize=PAIR_SIZE)
    fig.subplots_adjust(left=0.075, right=0.98, bottom=0.21, top=0.90, wspace=0.27)
    for ax, metric, title, ylabel in zip(
            axes, ("rgyr", "sasa"), ("A. Radius of gyration", "B. Solvent-accessible surface area"),
            ("Radius of gyration (Å)", "SASA (Å²)")):
        temperature_curves(ax, records, metric)
        time_axis(ax)
        ax.set(title=title, ylabel=ylabel)
        if metric == "sasa":
            ax.ticklabel_format(axis="y", style="plain", useOffset=False)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.53, 0.015),
               ncol=3, fontsize=10.5)
    export(fig, "WT_Rg_SASA")


def residue_figure(records, qi, window, *, png_only=False):
    fig, axes = plt.subplots(2, 1, figsize=(14.5, 9), sharex=True)
    fig.subplots_adjust(left=0.08, right=0.98, bottom=0.145, top=0.875, hspace=0.12)
    fig.suptitle("Wild-Type Flexibility and Native Contact Retention", y=0.985, fontsize=19)
    for ax in axes:
        for name, lo, hi, color in REGIONS:
            ax.axvspan(lo - 0.5, hi + 0.5, color=color, alpha=REGION_ALPHA, zorder=0)
        for boundary in (27.5, 60.5, 93.5):
            ax.axvline(boundary, color="#999999", ls=":", lw=0.7)
        for site in SITES:
            ax.axvline(site, color="#333333", ls="--", lw=0.8, alpha=0.65)
        ax.set_xlim(0.5, 118.5)
        ax.grid(True, axis="both")
    for name, lo, hi, color in REGIONS:
        axes[0].text((lo + hi) / 2, 1.02, f"{name}\n{lo}–{hi}",
                     transform=axes[0].get_xaxis_transform(), ha="center", va="bottom",
                     fontsize=11, color=color, fontweight="bold")

    upper = axes[0]
    rmsf = {}
    for temp in TEMPS:
        rmsf[temp] = records[temp]["rmsf"]
        duration = {"300K": "1.5", "400K": "2.5"}[temp]
        upper.plot(RESIDS, rmsf[temp][:, 1], color=COLORS[temp], lw=1.1,
                   label=f"WT {temp[:-1]} K (0–{duration} ns)")
    upper.set_ylabel("Cα RMSF (Å)")
    upper.set_ylim(0, max(rmsf[t][:, 1].max() for t in TEMPS) * 1.22)
    upper.legend(loc="upper right", ncol=2, fontsize=10.5)

    lower = axes[1]
    lower.plot(RESIDS, qi[:, 2], color="#303030", lw=1.1,
               label="Mean Qᵢ at 400 K (final 30%)", zorder=2)
    masked = qi[:, 3] == 1
    lower.scatter(RESIDS[masked], qi[masked, 2], marker="x", s=32,
                  color="#725087", linewidths=1.5, label="Functional mask", zorder=4)
    lower.axhline(0.60, color="#777777", ls="--", lw=1,
                  label="Exploratory Qᵢ = 0.60", zorder=1)
    lower.set(ylabel="Mean per-residue Qᵢ", xlabel="Residue number", ylim=(0, 1.06))
    lower.set_xticks([1, 20, 40, 60, 80, 100, 118])

    for site, (label, _) in SITES.items():
        idx = site - 1
        # Mark BOTH temperature values in the upper panel, plus Q_i in the lower.
        for temp in TEMPS:
            upper.scatter(site, rmsf[temp][idx, 1], s=42, marker="o",
                          facecolor="white", edgecolor="#222222", linewidth=1.2, zorder=6)
        for ax, value in ((upper, rmsf["400K"][idx, 1]), (lower, qi[idx, 2])):
            if ax is lower:
                ax.scatter(site, value, s=42, facecolor="white", edgecolor="#222222",
                           linewidth=1.2, zorder=6)
            # T103's lower-panel callout goes below the curve, clear of the
            # neighbouring C-terminal contact-retention peaks.
            below = ax is lower and site == 103
            ax.annotate(label, (site, value), xytext=(9, -22) if below else (9, 14),
                        textcoords="offset points", va="top" if below else "baseline",
                        fontsize=11, fontweight="bold", color="#222222",
                        arrowprops={"arrowstyle": "-", "color": "#333333", "lw": 0.8},
                        bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.8,
                              "pad": 1.5}, zorder=7)

    handles, labels = lower.get_legend_handles_labels()
    handles.append(Line2D([], [], color="#333333", ls="--", lw=0.8, marker="o",
                          markerfacecolor="white", markeredgecolor="#222222"))
    labels.append("Selected mutation sites")
    lower.legend(handles, labels, loc="lower left", ncol=2, fontsize=10.5)
    rmsf_note = "RMSF: full trajectories; unequal windows (300 K: 1.5 ns; 400 K: 2.5 ns)."
    fig.text(0.5, 0.025, rmsf_note + "\n" +
             f"   Qᵢ: frames {window[0]}–{window[1]} (1.75–2.50 ns).",
             ha="center", fontsize=10.5, color="#444444")
    export(fig, "WT_structural_regions_corrected", png_only=png_only)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only", action="store_true", help="Validate without writing outputs.")
    single_figure = parser.add_mutually_exclusive_group()
    single_figure.add_argument("--q-time-only", action="store_true",
                               help="Overwrite only regenerated/WT_Q_time.png; leave all other outputs untouched.")
    single_figure.add_argument("--structural-only", action="store_true",
                               help="Overwrite only regenerated/WT_structural_regions_corrected.png.")
    args = parser.parse_args()
    records, configurations, qi, window = load_inputs()
    print("[EXCLUDED] WT_Q_regions: not reconstructed or exported.")
    for temp in TEMPS:
        cfg = configurations[temp]
        print(f"[OK] {temp}: {cfg['nframes']} frames, {cfg['frame_dt_ns']:.3f} ns/frame, "
              f"0–{cfg['duration_ns']:.1f} ns.")
    print("[OK] Yang boundaries, residues, WT sites, functional mask and Q_i report/window agree.")
    if args.check_only:
        print("[CHECK ONLY] No figures written; rendering/visual validation not performed.")
        return
    OUT.mkdir(parents=True, exist_ok=True)
    style()
    if args.q_time_only:
        global_figure(records, "q_time", "Wild-Type Native Contact Retention",
                      "Fraction of native contacts (Q)", "WT_Q_time", png_only=True)
        print(f"[EXPORTED] Only {OUT / 'WT_Q_time.png'}; y-axis 0.70–1.00, ticks every 0.05.")
        print("[UNCHANGED] All other figures, PDFs and provenance.json.")
        return
    if args.structural_only:
        residue_figure(records, qi, window, png_only=True)
        print(f"[EXPORTED] Only {OUT / 'WT_structural_regions_corrected.png'}; "
              "VMD regional colors, 12% shading.")
        print("[UNCHANGED] All other figures, PDFs, numerical data and provenance.json.")
        return
    PDF.mkdir(parents=True, exist_ok=True)
    global_figure(records, "rmsd", "Wild-Type Backbone RMSD", "Backbone RMSD (Å)",
                  "WT_RMSD_time")
    global_figure(records, "q_time", "Wild-Type Native Contact Retention",
                  "Fraction of native contacts (Q)", "WT_Q_time")
    rg_sasa(records)
    residue_figure(records, qi, window)
    require(len(OUTPUTS) == 2 * len(FIGURE_STEMS), "Incomplete four-figure export.")
    manifest = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "status": "four_figures_exported",
        "excluded_figures": ["WT_Q_regions.png", "WT_Alpha_Hbonds.png",
                             "fig5_wt_baseline_plots.png", "fig5b_wt_analysisMD_observables.png"],
        "plot_style": {"panel_color": PANEL_COLOR, "grid_color": GRID_COLOR,
                       "grid_linewidth": 0.8, "grid_alpha": 0.8, "grid_linestyle": "-"},
        "runtime": {"python": platform.python_version(), "numpy": np.__version__,
                    "matplotlib": matplotlib.__version__},
        "configurations": configurations,
        "native_contacts": {"cutoff_A": 4.5, "selection": "protein and noh",
                            "reference": "DCD frame 0, separately for each temperature",
                            "explicit_sequence_neighbor_exclusion": False},
        "qi_window": {"first_frame": window[0], "last_frame": window[1], "fraction": 0.30},
        "selected_sites": {label: {"qi": float(qi[site - 1, 2]),
                                  "initial_contacts": int(qi[site - 1, 1])}
                           for site, (label, _) in SITES.items()},
        "rmsf": "full_unequal_pilot_durations",
        "numerical_recomputation_used": False,
        "inputs_crc32": {p.as_posix(): crc32(p) for p in sorted(SOURCES)},
        "outputs": OUTPUTS,
        "limitations": LIMITATIONS,
        "visual_validation": "pending user inspection",
    }
    (OUT / "provenance.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"[EXPORTED] {len(OUTPUTS) // 2}/4 PNG figures in {OUT}; vector copies in {PDF}.")
    print("[PENDING] Inspect images for clipping, legend placement and all three site annotations.")


if __name__ == "__main__":
    main()
