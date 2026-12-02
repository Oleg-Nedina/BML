#!/usr/bin/env python3
"""Six matched-MD presentation figures, using only existing tables; run from BML/.

Methods/columns: scripts/09_analyze_matched_validation.tcl:77-105,126-218.
Screen: scripts/10_plot_final_validation_bekker.py:120,124-129.
Shared loading/statistics: scripts/ale_multiseed/multiseed_common.py.
Style: scripts/plot_wt_presentation.py (importing it does not run its main).
Regions: Yang et al. (1998), doi:10.1016/S0969-2126(98)00063-X.
Statistics: https://numpy.org/doc/stable/reference/generated/numpy.std.html

Only the requested five systems, exactly three seeds each. No MD/VMD execution,
temporal smoothing, frame interpolation, p-values, epistasis or WT/triple plots.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
import platform
import re
from datetime import datetime, timezone
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
import numpy as np

from ale_multiseed import multiseed_common as shared
import plot_wt_presentation as baseline


OUT = Path("PRESENTAZIONE/immagini/04_confronto_tutti_mutanti_3seeds/regenerated")
PDF = Path("06_presentation/regenerated_matched_comparison")
ORDER = ("WT", "K37L", "T103L", "K37L_T103L", "K37L_H68G_T103L")
LABELS = dict(zip(ORDER, ("WT", "K37L", "T103L", "Double", "Triple")))
COLORS = dict(zip(ORDER, ("#d62728", "#1f77b4", "#ff7f0e", "#2ca02c", "#6a3d9a")))
WINDOW_STARTS = (0.00, 0.50, 1.00, 1.25, 1.50, 1.75, 2.00)
FINAL_START, END = 1.75, 2.50
FINAL_NOTE = "Final 30% (1.75–2.50 ns), n = 3 per system"
IDENTITIES = "Double: K37L + T103L; Triple: K37L + H68G + T103L"
UNCERTAINTY = "Sample SD across seeds (ddof=1), not a confidence interval."
METRICS = ("RMSD_BB", "Q_all", "Q_phil_all", "Q_phob_small")
REGION_KEYS = shared.Q_KEYS[3:7]
METRIC_LABELS = {
    "RMSD_BB": "Backbone RMSD", "Q_all": "Q all-all",
    "Q_phil_all": "Q hydrophilic-all", "Q_phob_small": "Q hydrophobic-small",
}
STEMS = (
    "01_all_variants_Q_time", "02_all_variants_Q_seeds",
    "03_all_variants_RMSD_time", "04_all_variants_RMSD_seeds",
    "05_all_variants_Q_regions", "06_all_variants_critical_residues",
)
Q_HEADER = "# Frame Q_all Q_phil_all Q_phob_small Q_ANK1 Q_ANK2 Q_ANK3 Q_ANK4 Q_int12 Q_int23 Q_int34"
OBS_HEADER = "# Frame RMSD_BB(A) RMSD_Mask3AAA(A) Rgyr(A) SASA(A^2) AlphaPerc AlphaRes"
ANALYSIS = Path("scripts/09_analyze_matched_validation.tcl")
SCREEN = Path("scripts/10_plot_final_validation_bekker.py")
REPORTS = (
    Path("PRESENTAZIONE/supporto_tabelle/01_bekker_table2_e_varianza_5_sistemi.txt"),
    Path("05_analysis/bekker_table2_and_epistasis_report.txt"),
)
# Checkpoints only, NEVER substituted for computed plot/summary values.
EXPECTED = {
    "WT": ((0.7563, 0.0036), (4.70, 0.88)),
    "K37L": ((0.7753, 0.0092), (4.44, 0.87)),
    "T103L": ((0.7675, 0.0044), (4.12, 0.54)),
    "K37L_T103L": ((0.7828, 0.0152), (4.30, 1.92)),
    "K37L_H68G_T103L": ((0.7777, 0.0011), (3.84, 0.47)),
}
SOURCES: set[Path] = set()
ARTIFACTS: list[Path] = []
WARNINGS: list[str] = []
REFERENCE_NOTE = (
    "Q uses each trajectory's own frame-0 heavy-atom native-contact network "
    "(4.5 A), not a shared WT reference. No explicit sequence-separation filter."
)
METHOD_NOTES = (
    REFERENCE_NOTE,
    "RMSD: protein backbone fitted to its own DCD frame 0, after the analysis "
    "script's PBC wrapping. This plotter does not reprocess coordinates.",
    "Regional Q: region-to-whole-protein contact retention from Q_ANK1..4; "
    "not an arithmetic average of individual residue Q_i.",
    "Main window: all saved frames from 1.75 through 2.50 ns inclusive "
    "(875..1250, 376 frames at 0.002 ns/frame).",
    "Temporal bands: frame-wise mean +/- sample SD across three seeds.",
    "Summary error bars: temporal mean for each seed first, then mean +/- "
    "sample SD across those three seed means. Frames are not independent replicas.",
    "Critical counts: calculated separately per seed from saved final-window "
    "Q_i; Q_i<0.60, initial contacts>=30, mask=0, residues 4..115.",
    "Sensitivity windows were specified in advance; none is chosen based on "
    "which variant performs best. No significance tests or rankings are added.",
    "Headers/cache tags and analysis source support reference/region provenance; "
    "no independent coordinate-level recalculation or DCD-header audit was performed.",
    "A final-30% window does not by itself establish equilibration or experimental "
    "thermostability. The comparison remains descriptive with n=3.",
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_text(path):
    SOURCES.add(path)
    return path.read_text(encoding="utf-8-sig")


def unit(metric):
    return "angstrom" if metric == "RMSD_BB" else "dimensionless"


def warn(message):
    if message not in WARNINGS:
        WARNINGS.append(message)
        print(f"[WARNING] {message}")


def load_inputs():
    """Reuse shared validators, reading only Q, observables and residue-Q tables."""
    shared.check_root()
    analysis = read_text(ANALYSIS)
    expected_bounds = [(lo, hi) for _, lo, hi, _ in baseline.REGIONS]
    matches = re.findall(
        r'set sel_ank[1-4]\s+\[atomselect top "protein and noh and resid (\d+) to (\d+)"\]',
        analysis,
    )
    require([tuple(map(int, pair)) for pair in matches] == expected_bounds,
            "Analysis regional selections no longer match the Yang boundaries.")
    require("prepareNativeContacts 4.5 $sel_ank1 $sel_all" in analysis
            and "mol addfile $dcd_file waitfor all" in analysis,
            "Review changed reference/contact implementation before plotting.")
    match = re.search(r"set functional_mask \{([\d\s]+)\}", analysis)
    require(match is not None, "Cannot identify the analysis functional mask.")
    expected_mask = {int(value) for value in match[1].split()}
    screen = read_text(SCREEN)
    require("(n_cont >= 30) & (qi_vals < 0.60)" in screen
            and "(is_mask == 0) & (res_ids > 3) & (res_ids < 116)" in screen,
            "The original critical-residue screen changed; review its criteria.")
    for path in (Path("scripts/plot_matched_presentation.py"),
                 Path("scripts/ale_multiseed/multiseed_common.py"),
                 Path("scripts/plot_wt_presentation.py"), Path("scripts/VMDextensions.tcl")):
        read_text(path)

    groups = {}
    reference_time = None
    cells = []
    for name in ORDER:
        indices = shared.discover_indices(shared.INPUT, name)
        require(indices == [1, 2, 3], f"{name}: require exactly seeds 1, 2, 3, found {indices}.")
        replicas = []
        for index in indices:
            cfg = shared.read_config(name, index)
            configuration = read_text(cfg["path"])
            require(re.search(r"(?m)^firsttimestep\s+0\s*(?:#.*)?$", configuration) is not None,
                    f"{cfg['path']}: review nonzero/ambiguous firsttimestep.")
            frames = np.arange(cfg["nframes"])
            times = frames * cfg["frame_dt_ns"]
            require(len(frames) == 1251 and np.isclose(cfg["frame_dt_ns"], 0.002)
                    and np.isclose(times[-1], END), f"{name} s{index}: unexpected matched-run coverage.")
            if reference_time is None:
                reference_time = times
            require(np.array_equal(times, reference_time), "Frame/time grids differ; no interpolation allowed.")
            prefix = shared.INPUT / f"{name}_s{index}"
            q_path, obs_path, qi_path = (Path(f"{prefix}_{suffix}") for suffix in
                                       ("q_time.dat", "observables.dat", "q_per_residue.dat"))
            require(read_text(q_path).splitlines()[0].strip() == Q_HEADER, f"{q_path}: unexpected columns.")
            require(read_text(obs_path).splitlines()[0].strip() == OBS_HEADER, f"{obs_path}: unexpected columns.")
            q, obs = shared.read_table(q_path, 11), shared.read_table(obs_path, 7)
            shared.validate_frames(q, frames, q_path)
            shared.validate_frames(obs, frames, obs_path)
            require(np.all((q[:, 1:] >= 0) & (q[:, 1:] <= 1)) and np.all(q[0, 1:] == 1),
                    f"{q_path}: invalid Q range or missing initial Q=1.")
            require(np.all(obs[:, 1] >= 0) and obs[0, 1] == 0, f"{obs_path}: invalid backbone RMSD.")
            SOURCES.add(qi_path)
            ids, names, contacts, qi, mask = shared.read_qi(qi_path)
            require(set(ids[mask == 1]) == expected_mask, f"{qi_path}: functional-mask mismatch.")
            # Exact strict/inclusive inequalities from original plotter, line 120.
            eligible = (mask == 0) & (ids > 3) & (ids < 116) & (contacts >= 30)
            count = int(np.sum(eligible & (qi < 0.60)))
            series = {key: q[:, col] for col, key in enumerate(shared.Q_KEYS[:7], start=1)}
            series["RMSD_BB"] = obs[:, 1]
            replicas.append({"index": index, "config": cfg, "time": times,
                             "series": series, "critical": count, "res_names": names})
            cells.append(np.asarray(cfg["cell_vectors"]))
        require(len({rep["config"]["random_seed"] for rep in replicas}) == 3,
                f"{name}: duplicated velocity seeds.")
        require(all(rep["res_names"] == replicas[0]["res_names"] for rep in replicas),
                f"{name}: residue identities differ between seeds.")
        groups[name] = replicas
        seeds = [rep["config"]["random_seed"] for rep in replicas]
        print(f"[OK] {name}: s1/s2/s3 RNG {seeds}; frames 0..1250; 0.002 ns/frame; 0..2.50 ns.")
    if any(not np.allclose(cell, cells[0], atol=1e-9, rtol=0) for cell in cells[1:]):
        warn("Initial cell vectors differ between configurations (WT versus mutants). "
             "This existing setup limitation is documented, not corrected or quantified here.")
    return groups


def interval_values(replicas, metric, start):
    values = []
    info = None
    for rep in replicas:
        indices = np.flatnonzero((rep["time"] >= start - 1e-10) & (rep["time"] <= END + 1e-10))
        require(len(indices) > 0 and np.isclose(rep["time"][indices[0]], start)
                and np.isclose(rep["time"][indices[-1]], END), "Window endpoint is not a saved frame.")
        if start == FINAL_START:
            require(indices[0] == shared.window_start(len(rep["time"])),
                    "Main window differs from the original final-30% convention.")
        current = (int(indices[0]), int(indices[-1]), len(indices))
        require(info is None or info == current, "Window frame counts differ across seeds.")
        info = current
        values.append(float(np.mean(rep["series"][metric][indices])))
    return np.asarray(values), info


def calculate(groups):
    windows = {}
    for start in WINDOW_STARTS:
        windows[start] = {}
        for name in ORDER:
            windows[start][name] = {
                key: interval_values(groups[name], key, start)[0]
                for key in (*METRICS, *REGION_KEYS)
                if start == FINAL_START or key in METRICS
            }
    counts = {name: np.asarray([rep["critical"] for rep in groups[name]]) for name in ORDER}
    return windows, counts


def comparison_checks(windows, counts):
    """Compare rounded historical results; discrepancies warn, never replace data."""
    checks = []
    final = windows[FINAL_START]

    def check(source, name, metric, statistic, actual, expected, tolerance, seed=""):
        delta = float(actual) - float(expected)
        status = "within_rounding" if abs(delta) <= tolerance else "DISCREPANCY"
        checks.append([source, name, seed, metric, statistic, float(actual),
                       float(expected), tolerance, delta, status])
        if status != "within_rounding":
            warn(f"{source}: {name} {seed} {metric} {statistic}: computed {actual:.8g}, "
                 f"reference {expected:.8g}, delta {delta:+.8g} (tolerance {tolerance:g}). "
                 "Check source freshness, reference tag, window and seed coverage; do not force a match.")

    def group_check(source, name, metric, expected_pair, tolerance):
        stat = shared.summarize(counts[name] if metric == "critical_scaffold" else final[name][metric])
        for key, expected in zip(("mean", "sd"), expected_pair):
            check(source, name, metric, key, stat[key], expected, tolerance)

    for name, pairs in EXPECTED.items():
        group_check("user_approximate_checkpoint", name, "Q_all", pairs[0], 0.000051)
        group_check("user_approximate_checkpoint", name, "RMSD_BB", pairs[1], 0.005001)
    pair_pattern = r"([+-]?\d+(?:\.\d+)?)\s*±\s*([+-]?\d+(?:\.\d+)?)"
    for path in REPORTS:
        main_seen, regional_seen, seed_seen = set(), set(), set()
        for line in read_text(path).splitlines():
            parts = line.split()
            if not parts or parts[0] not in ORDER:
                continue
            name = parts[0]
            replica_match = re.match(r"^\S+\s+\[s([123])\]\s+(.+)$", line)
            if replica_match:
                index = int(replica_match[1])
                fields = replica_match[2].split()
                require(len(fields) == 9, f"{path}: unexpected seed-summary columns.")
                for metric, column, tol in (("Q_all", 0, 0.000051), ("Q_phil_all", 1, 0.000051),
                                            ("Q_Rep1", 2, 0.000051), ("Q_Cterm", 3, 0.000051),
                                            ("RMSD_BB", 4, 0.005001)):
                    check(path.as_posix(), name, metric, "seed_mean", final[name][metric][index - 1],
                          float(fields[column]), tol, index)
                check(path.as_posix(), name, "critical_scaffold", "seed_count",
                      counts[name][index - 1], int(fields[-1]), 0, index)
                seed_seen.add((name, index))
                continue
            pairs = [tuple(map(float, pair)) for pair in re.findall(pair_pattern, line)]
            if len(parts) > 1 and parts[1] == "3" and len(pairs) == 7:
                for metric, pair, tol in (
                    ("Q_phil_all", pairs[1], 0.000051), ("Q_all", pairs[2], 0.000051),
                    ("Q_phob_small", pairs[3], 0.000051), ("RMSD_BB", pairs[4], 0.005001),
                    ("critical_scaffold", pairs[6], 0.050001),
                ):
                    group_check(path.as_posix(), name, metric, pair, tol)
                main_seen.add(name)
            elif re.match(r"^\S+\s+\d+\.\d+±", line) and len(pairs) >= 4:
                for metric, pair in zip(REGION_KEYS, pairs[:4]):
                    group_check(path.as_posix(), name, metric, pair, 0.000501)
                regional_seen.add(name)
        require(main_seen == set(ORDER) and regional_seen == set(ORDER)
                and seed_seen == {(name, i) for name in ORDER for i in (1, 2, 3)},
                f"{path}: missing/changed summary sections; review before claiming consistency.")
    mismatches = sum(row[-1] == "DISCREPANCY" for row in checks)
    print(f"[CHECK] {len(checks)} comparisons with supplied checkpoints and saved reports; "
          f"{mismatches} discrepancies beyond printed rounding.")
    return checks


def stats_extent(arrays, preferred, padding=0.005, step=0.02):
    lower, upper = preferred
    for values in arrays:
        stat = shared.summarize(values)
        lower = min(lower, float(np.min(values)), float(stat["mean"] - stat["sd"]) - padding)
        upper = max(upper, float(np.max(values)), float(stat["mean"] + stat["sd"]) + padding)
    return math.floor(lower / step + 1e-9) * step, math.ceil(upper / step - 1e-9) * step


def plot_style():
    baseline.style()
    # Exact shared panel/grid/font settings; no changes to the WT plotter itself.
    plt.rcParams["lines.linewidth"] = baseline.WIDTH


def export(fig, stem):
    require(stem in STEMS, f"Unexpected figure: {stem}")
    metadata = {"Description": REFERENCE_NOTE + " " + UNCERTAINTY}
    png, pdf = OUT / f"{stem}.png", PDF / f"{stem}.pdf"
    fig.savefig(png, dpi=300, metadata=metadata)
    fig.savefig(pdf, format="pdf")
    ARTIFACTS.extend((png, pdf))
    plt.close(fig)


def single_figure(title, bottom=0.18):
    fig, ax = plt.subplots(figsize=baseline.SINGLE_SIZE)
    fig.subplots_adjust(left=0.11, right=0.975, bottom=bottom, top=0.90)
    ax.set_title(title)
    return fig, ax


def identities(fig, y=0.015):
    fig.text(0.5, y, IDENTITIES, ha="center", fontsize=9.5, color="#444444")


def temporal(groups, key, title, ylabel, stem):
    fig, ax = single_figure(title)
    ax.axvspan(FINAL_START, END, color="#d7bd68", alpha=0.12, zorder=0)
    bounds = []
    for name in ORDER:
        reps = groups[name]
        matrix = np.asarray([rep["series"][key] for rep in reps])
        stat = shared.summarize(matrix)
        lower, upper = stat["mean"] - stat["sd"], stat["mean"] + stat["sd"]
        bounds.append((matrix, lower, upper))
        ax.fill_between(reps[0]["time"], lower, upper, color=COLORS[name],
                        alpha=0.13, linewidth=0, zorder=2)
        ax.plot(reps[0]["time"], stat["mean"], color=COLORS[name],
                lw=baseline.WIDTH, label=LABELS[name], zorder=3)
    ax.set(xlabel="Simulation time (ns)", ylabel=ylabel, xlim=(0, END))
    ax.set_xticks(np.arange(0, END + 0.01, 0.5))
    if key == "Q_all":
        lowest = min(min(float(x.min()), float(lo.min())) for x, lo, _ in bounds)
        highest = max(max(float(x.max()), float(hi.max())) for x, _, hi in bounds)
        ymin = min(0.70, math.floor((lowest - 0.005) / 0.05) * 0.05)
        ymax = max(1.02, highest + 0.01)
        ax.set_ylim(ymin, ymax)
        ax.set_yticks(np.arange(round(ymin * 100), math.floor(ymax * 100) + 1, 5) / 100)
        require(all(np.allclose(rep["series"][key][0], 1, atol=0, rtol=0)
                    for reps in groups.values() for rep in reps), "Q(0) was not preserved.")
    else:
        highest = max(max(float(x.max()), float(hi.max())) for x, _, hi in bounds)
        ax.set_ylim(0, math.ceil(highest * 1.18 / 0.5) * 0.5)
        if any(np.any(lo < -1e-10) for _, lo, _ in bounds):
            warn("A symmetric RMSD mean-SD band extends below zero; the requested zero axis "
                 "clips that mathematical tail. The SD is not transformed or capped.")
    handles, labels = ax.get_legend_handles_labels()
    handles.append(Patch(facecolor="#d7bd68", alpha=0.12, edgecolor="none"))
    labels.append("Final 30% (1.75–2.50 ns)")
    ax.legend(handles, labels, loc="upper right" if key == "Q_all" else "upper left",
              ncol=3, fontsize=9.5, title="400 K · mean ± sample SD · n = 3", title_fontsize=10)
    ax.grid(True)
    identities(fig)
    export(fig, stem)


def seed_handles():
    return (
        Line2D([], [], marker="o", color="#555555", markerfacecolor="none", ls="none",
               markersize=5, label="Individual seed"),
        Line2D([], [], marker="D", color="#555555", markeredgecolor="#222222", ls="none",
               markersize=6, label="Mean ± SD"),
    )


def seed_points(ax, arrays, count=False):
    for x, name in enumerate(ORDER):
        values = np.asarray(arrays[name])
        stat = shared.summarize(values)
        ax.scatter(x + np.array([-0.20, -0.08, 0.04]), values, marker="o", s=34,
                   facecolors="none", edgecolors=COLORS[name], linewidths=1.25, zorder=4)
        ax.errorbar(x + 0.22, stat["mean"], yerr=stat["sd"], fmt="D", linestyle="none",
                    markersize=6, color=COLORS[name], ecolor=COLORS[name],
                    markeredgecolor="#333333", markeredgewidth=0.6, elinewidth=1.1,
                    capsize=4, zorder=5)
    ax.set_xticks(np.arange(len(ORDER)))
    ax.set_xticklabels([LABELS[name] for name in ORDER])
    ax.set_xlim(-0.55, len(ORDER) - 0.45)
    ax.grid(True)
    if count:
        ax.yaxis.set_major_locator(MaxNLocator(integer=True, nbins=6))


def q_seed_figure(final):
    fig, axes = plt.subplots(1, 2, figsize=baseline.PAIR_SIZE, sharey=True)
    fig.subplots_adjust(left=0.075, right=0.98, bottom=0.23, top=0.83, wspace=0.12)
    fig.suptitle("Native Contact Retention Across Replicas", fontsize=17, y=0.98)
    limits = stats_extent([final[name][key] for name in ORDER for key in ("Q_all", "Q_phil_all")],
                          (0.70, 0.82))
    for ax, key, title in zip(axes, ("Q_all", "Q_phil_all"),
                              ("A. Q all-all", "B. Q hydrophilic-all")):
        seed_points(ax, {name: final[name][key] for name in ORDER})
        ax.set(title=title, ylim=limits)
        ax.set_yticks(np.arange(round(limits[0] * 100), round(limits[1] * 100) + 1, 2) / 100)
        ax.legend(handles=seed_handles(), loc="lower left", ncol=2, fontsize=9.5)
    axes[0].set_ylabel("Fraction of native contacts (Q)")
    fig.text(0.5, 0.095, FINAL_NOTE, ha="center", fontsize=11)
    fig.text(0.5, 0.055, UNCERTAINTY, ha="center", fontsize=10)
    identities(fig)
    export(fig, "02_all_variants_Q_seeds")


def single_seed_figure(arrays, title, ylabel, stem, critical=False):
    fig, ax = single_figure(title, bottom=0.23)
    seed_points(ax, arrays, count=critical)
    highest = max(max(float(np.max(values)),
                      float(shared.summarize(values)["mean"] + shared.summarize(values)["sd"]))
                  for values in arrays.values())
    step = 2 if critical else 0.5
    ax.set(ylabel=ylabel, ylim=(0, math.ceil(highest * 1.25 / step) * step))
    ax.legend(handles=seed_handles(), loc="upper right", ncol=2, fontsize=10)
    fig.text(0.5, 0.11, FINAL_NOTE, ha="center", fontsize=11)
    if critical:
        fig.text(0.5, 0.065, "Qᵢ < 0.60; ≥30 initial contacts; functional mask and terminal residues excluded.",
                 ha="center", fontsize=10)
    else:
        fig.text(0.5, 0.065, UNCERTAINTY, ha="center", fontsize=10)
    identities(fig)
    export(fig, stem)


def regional_figure(final):
    fig, ax = single_figure("Regional Native Contact Retention", bottom=0.25)
    arrays = [final[name][key] for name in ORDER for key in REGION_KEYS]
    limits = stats_extent(arrays, (0.60, 0.90), padding=0.025, step=0.05)
    for i, name in enumerate(ORDER):
        values = np.column_stack([final[name][key] for key in REGION_KEYS])
        stat = shared.summarize(values)
        positions = np.arange(4) + (i - 2) * 0.14
        ax.errorbar(positions, stat["mean"], yerr=stat["sd"], fmt="o", linestyle="none",
                    color=COLORS[name], ecolor=COLORS[name], markersize=5.5,
                    capsize=3, elinewidth=1.1, label=LABELS[name], zorder=3)
    ax.set_xticks(np.arange(4))
    ax.set_xticklabels([f"{name}\n{lo}–{hi}" for name, lo, hi, _ in baseline.REGIONS], fontsize=11)
    for tick, (_, _, _, color) in zip(ax.get_xticklabels(), baseline.REGIONS):
        tick.set_color(color)
    ax.set(xlim=(-0.55, 3.55), ylim=limits, ylabel="Fraction of native contacts (Q)")
    ax.legend(loc="upper center", ncol=5, fontsize=10, title="Mean ± sample SD across three seeds",
              title_fontsize=10)
    fig.text(0.5, 0.105, FINAL_NOTE, ha="center", fontsize=11)
    fig.text(0.5, 0.06, "Region-to-whole-protein contact retention, not an average of residue Qᵢ.",
             ha="center", fontsize=10)
    identities(fig)
    export(fig, "05_all_variants_Q_regions")


def write_csv(name, header, rows):
    path = OUT / name
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)
    ARTIFACTS.append(path)


def summary_row(name, key, values, units):
    stat = shared.summarize(values)
    return [name, LABELS[name], key, units, *[f"{v:.10g}" for v in values],
            f"{float(stat['mean']):.10g}", f"{float(stat['sd']):.10g}", 3]


def write_summaries(groups, windows, counts, checks):
    final = windows[FINAL_START]
    header = ["system", "label", "metric", "unit", "s1_mean", "s2_mean", "s3_mean",
              "mean", "sample_sd_ddof1", "n_seeds"]
    write_csv("final_window_summary.csv", header,
              [summary_row(name, key, final[name][key], unit(key))
               for name in ORDER for key in METRICS])
    write_csv("regional_q_summary.csv", header,
              [summary_row(name, key, final[name][key], "dimensionless")
               for name in ORDER for key in REGION_KEYS])
    write_csv("critical_residue_counts.csv",
              ["system", "label", "s1_count", "s2_count", "s3_count", "mean", "sample_sd_ddof1", "n_seeds"],
              [[name, LABELS[name], *counts[name],
                f"{float(shared.summarize(counts[name])['mean']):.10g}",
                f"{float(shared.summarize(counts[name])['sd']):.10g}", 3] for name in ORDER])
    sensitivity_rows = []
    for start in WINDOW_STARTS:
        for name in ORDER:
            for key in METRICS:
                _, (first, last, nf) = interval_values(groups[name], key, start)
                sensitivity_rows.append(
                    [start, END, first, last, nf, *summary_row(name, key, windows[start][name][key], unit(key))])
    write_csv("window_sensitivity.csv",
              ["start_ns", "end_ns", "first_frame", "last_frame", "frames_per_seed", *header],
              sensitivity_rows)
    write_csv("consistency_checks.csv",
              ["source", "system", "seed", "metric", "statistic", "computed", "reference",
               "rounding_tolerance", "difference", "status"], checks)
    lines = ["MATCHED MD PRESENTATION SUMMARY — 400 K", FINAL_NOTE, UNCERTAINTY, IDENTITIES, ""]
    lines.extend(METHOD_NOTES)
    for name in ORDER:
        lines.extend(["", f"{LABELS[name]} [{name}]"])
        for key in METRICS:
            values = final[name][key]
            digits = 2 if key == "RMSD_BB" else 4
            stat = shared.summarize(values)
            seed_text = ", ".join(f"s{i}={value:.{digits}f}" for i, value in enumerate(values, 1))
            lines.append(f"  {METRIC_LABELS[key]}: {seed_text}; "
                         f"{float(stat['mean']):.{digits}f} ± {float(stat['sd']):.{digits}f} [{unit(key)}]")
        lines.append(f"  Critical scaffold residues: seeds {counts[name].tolist()}; "
                     f"{float(shared.summarize(counts[name])['mean']):.3f} ± "
                     f"{float(shared.summarize(counts[name])['sd']):.3f}")
    lines.extend(["", "INPUT CONFIGURATIONS"])
    for name in ORDER:
        for rep in groups[name]:
            cfg = rep["config"]
            lines.append(f"{name} s{rep['index']}: RNG={cfg['random_seed']}; {cfg['path']}; "
                         f"dt={cfg['dt_fs']} fs; dcdfreq={cfg['dcdfreq']}; "
                         f"cell vectors={cfg['cell_vectors']}")
    mismatches = [row for row in checks if row[-1] == "DISCREPANCY"]
    lines.extend(["", f"CONSISTENCY CHECKS: {len(checks)}; discrepancies: {len(mismatches)}"])
    if mismatches:
        lines.append("Computed values remain unchanged. See consistency_checks.csv for deltas/source.")
        for row in mismatches:
            lines.append(f"  {row[0]} {row[1]} seed={row[2]} {row[3]} {row[4]}: "
                         f"computed={row[5]:.10g}; reference={row[6]:.10g}; delta={row[8]:+.10g}")
    else:
        lines.append("Recalculated aggregates agree with both saved reports and the user's checkpoints "
                     "within their printed rounding precision.")
    lines.extend(["", "WARNINGS / LIMITATIONS", *WARNINGS,
                  "", "Sensitivity results: window_sensitivity.csv (all seven prespecified intervals).",
                  "Visual rendering/overlap/clipping inspection remains pending user review."])
    path = OUT / "numerical_summary.txt"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    ARTIFACTS.append(path)


def provenance(groups, checks):
    cfgs = {
        name: [{"seed_index": rep["index"],
                **{key: value.as_posix() if isinstance(value, Path) else value
                   for key, value in rep["config"].items()}}
               for rep in groups[name]] for name in ORDER
    }
    payload = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "python": platform.python_version(), "numpy": np.__version__, "matplotlib": matplotlib.__version__,
        "source_sha256": {path.as_posix(): hashlib.sha256(path.read_bytes()).hexdigest()
                          for path in sorted(SOURCES)},
        "configurations": cfgs, "system_order": ORDER, "system_colors": COLORS,
        "main_window_ns_inclusive": [FINAL_START, END], "sensitivity_start_ns": WINDOW_STARTS,
        "sample_sd_ddof": 1, "Q_reference": REFERENCE_NOTE, "method_notes": METHOD_NOTES,
        "warnings": WARNINGS, "discrepancies": sum(row[-1] == "DISCREPANCY" for row in checks),
        "plot_style": {"panel": baseline.PANEL_COLOR, "grid": baseline.GRID_COLOR,
                       "time_figure_inches": baseline.SINGLE_SIZE, "mean_linewidth": baseline.WIDTH,
                       "PNG_dpi": 300},
        "outputs": [path.as_posix() for path in ARTIFACTS],
        "visual_validation": "pending user inspection",
    }
    path = OUT / "provenance.json"
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    ARTIFACTS.append(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only", action="store_true",
                        help="Validate inputs, windows and numerical consistency without writing outputs.")
    args = parser.parse_args()
    groups = load_inputs()
    windows, counts = calculate(groups)
    checks = comparison_checks(windows, counts)
    for name in ORDER:
        q = shared.summarize(windows[FINAL_START][name]["Q_all"])
        rmsd = shared.summarize(windows[FINAL_START][name]["RMSD_BB"])
        print(f"[FINAL] {name}: Q_all={q['mean']:.6f} ± {q['sd']:.6f}; "
              f"RMSD={rmsd['mean']:.4f} ± {rmsd['sd']:.4f} Å; critical={counts[name].tolist()}")
    if args.check_only:
        print("[CHECK ONLY] Seven windows evaluated; no output files or figures written.")
        return
    OUT.mkdir(parents=True, exist_ok=True)
    PDF.mkdir(parents=True, exist_ok=True)
    status_path = OUT / "run_status.json"
    status_path.write_text(json.dumps({"status": "in_progress"}, indent=2) + "\n", encoding="utf-8")
    try:
        plot_style()
        final = windows[FINAL_START]
        temporal(groups, "Q_all", "Native Contact Retention Across Variants",
                 "Fraction of native contacts (Q)", STEMS[0])
        q_seed_figure(final)
        temporal(groups, "RMSD_BB", "Backbone RMSD Across Variants", "Backbone RMSD (Å)", STEMS[2])
        single_seed_figure({name: final[name]["RMSD_BB"] for name in ORDER},
                          "Backbone RMSD Across Replicas", "Backbone RMSD (Å)", STEMS[3])
        regional_figure(final)
        single_seed_figure(counts, "Critical Scaffold Residues Across Variants",
                          "Number of critical scaffold residues", STEMS[5], critical=True)
        require(sum(path.suffix == ".png" for path in ARTIFACTS) == 6, "Incomplete figure set.")
        write_summaries(groups, windows, counts, checks)
        provenance(groups, checks)
    except Exception as exc:
        status_path.write_text(json.dumps({"status": "error", "error": str(exc)}, indent=2) + "\n",
                               encoding="utf-8")
        raise
    status_path.write_text(json.dumps({
        "status": "six_figures_exported_visual_review_pending",
        "files": [path.as_posix() for path in ARTIFACTS],
    }, indent=2) + "\n", encoding="utf-8")
    print(f"[EXPORTED] Six PNGs and numerical summaries: {OUT}")
    print(f"[EXPORTED] Six vector copies: {PDF}")
    print("[PENDING] Inspect all figures for legend overlap, clipping and readability.")


if __name__ == "__main__":
    main()
