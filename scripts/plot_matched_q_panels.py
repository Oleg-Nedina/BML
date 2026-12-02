#!/usr/bin/env python3
"""Replot original matched-Q panels A/B/C; default export never overwrites.

Run from BML/: python3 scripts/plot_matched_q_panels.py [--check-only]
Use --chemical-only to revise ONLY the existing chemical-class PNG/vector PDF.
Sources:
  scripts/10_plot_final_validation_bekker.py:124-127,165-181,200-206,346-409
  scripts/09_analyze_matched_validation.tcl:126-180 (saved Q definitions)
  scripts/plot_wt_presentation.py:234-251,291-305 (reference style/layout)
  scripts/ale_multiseed/multiseed_common.py (configuration/table/statistics API)
  https://numpy.org/doc/stable/reference/generated/numpy.std.html
  https://matplotlib.org/stable/api/_as_gen/matplotlib.axes.Axes.errorbar.html
  https://github.com/matplotlib/matplotlib/blob/v3.10.8/lib/matplotlib/axes/_axes.py#L3771-L3786
  https://matplotlib.org/stable/api/_as_gen/matplotlib.pyplot.savefig.html

Only existing Q tables are numerical inputs. No smoothing, interpolation,
coordinate analysis, new windows, significance testing or image cropping.
"""

from __future__ import annotations

import argparse
import ast
import csv
import hashlib
import io
import json
import math
import platform
from datetime import datetime, timezone
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.ticker import FormatStrFormatter
import numpy as np

from ale_multiseed import multiseed_common as shared
import plot_matched_presentation as matched
import plot_wt_presentation as baseline


OUT, PDF = matched.OUT, matched.PDF
ORDER, LABELS, COLORS = matched.ORDER, matched.LABELS, matched.COLORS
ORIGINAL = Path("scripts/10_plot_final_validation_bekker.py")
REPORT = Path("05_analysis/bekker_table2_and_epistasis_report.txt")
REFERENCE = baseline.OUT / "WT_Q_time.png"
COMPOSITE = OUT.parent / "fig9_matched_q_time_and_repeats.png"
STEMS = (
    "Matched_Q_hydrophilic_all_time",
    "Matched_Q_all_all_time",
    "Matched_Q_chemical_classes",
)
# Key, original table column (frame is column 0), class label, literature r.
CLASSES = (
    ("Q_phil_all", 2, "Hydrophilic–all", 0.84),
    ("Q_all", 1, "All–all", 0.79),
    ("Q_phob_small", 3, "Hydrophobic–small", 0.76),
)
FIRST, LAST = 875, 1250
START_NS, END_NS = 1.75, 2.50
BAND_ALPHA = 0.13
WINDOW_COLOR, WINDOW_ALPHA = "#d7bd68", 0.12
ERROR_WIDTH, ERROR_CAPSIZE = 1.2, 3
ERROR_CAPTION = (
    "Error bars represent ± sample SD across seed means (n = 3), not confidence intervals."
)
SIDECARS = (
    "matched_q_panels_checks.csv",
    "matched_q_panels_final_window.csv",
    "matched_q_panels_provenance.json",
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def compare(checks, system, panel, quantity, actual, expected, tolerance=0.0):
    actual, expected = np.asarray(actual, dtype=float), np.asarray(expected, dtype=float)
    require(actual.shape == expected.shape, f"{system} {panel} {quantity}: shape mismatch.")
    require(np.isfinite(actual).all() and np.isfinite(expected).all(),
            f"{system} {panel} {quantity}: nonfinite value.")
    delta = float(np.max(np.abs(actual - expected)))
    checks.append([system, panel, quantity, actual.size, delta, tolerance,
                   "PASS" if delta <= tolerance else "FAIL"])
    require(delta <= tolerance,
            f"{system} {panel} {quantity}: difference {delta:g} exceeds {tolerance:g}.")


def original_helpers():
    """Load ONLY three inspected pure functions, never run the original plotter.

    Importing that script would overwrite the original report/figures. AST
    extraction deliberately excludes every import, global statement and plot.
    """
    tree = ast.parse(ORIGINAL.read_text(encoding="utf-8-sig"), filename=str(ORIGINAL))
    names = {"stack_ts", "get_seed_vals", "get_stat"}
    functions = [node for node in tree.body
                 if isinstance(node, ast.FunctionDef) and node.name in names]
    require({node.name for node in functions} == names, "Original numerical helpers changed.")
    namespace = {"np": np}
    exec(compile(ast.Module(body=functions, type_ignores=[]), str(ORIGINAL), "exec"), namespace)
    for key in ("VARIANT_ORDER", "VARIANT_COLORS"):
        nodes = [node for node in tree.body if isinstance(node, ast.Assign)
                 and any(isinstance(target, ast.Name) and target.id == key
                         for target in node.targets)]
        require(len(nodes) == 1, f"Original {key} is missing/ambiguous.")
        namespace[key] = ast.literal_eval(nodes[0].value)
    active = tuple(name for name in namespace["VARIANT_ORDER"]
                   if list(shared.INPUT.glob(f"{name}_s*_q_time.dat")))
    require(active == ORDER, f"Original active systems changed: {active}; review before plotting.")
    require(all(COLORS[name] == namespace["VARIANT_COLORS"][name] for name in ORDER),
            "The original simulation-to-colour mapping changed.")
    return namespace


def load_inputs():
    shared.check_root()
    require(OUT.is_dir() and REFERENCE.is_file() and COMPOSITE.is_file(),
            "Missing existing regenerated directory, WT style reference or original composite.")
    sources = {
        ORIGINAL, REPORT, REFERENCE, COMPOSITE, Path("scripts/plot_matched_q_panels.py"),
        Path("scripts/plot_matched_presentation.py"), Path("scripts/plot_wt_presentation.py"),
        Path("scripts/ale_multiseed/multiseed_common.py"),
        Path("scripts/09_analyze_matched_validation.tcl"), Path("scripts/VMDextensions.tcl"),
    }
    groups, cells = {}, []
    for name in ORDER:
        paths = list(shared.INPUT.glob(f"{name}_s*_q_time.dat"))
        require({path.name for path in paths} ==
                {f"{name}_s{i}_q_time.dat" for i in (1, 2, 3)},
                f"{name}: require exactly the original seeds s1, s2, s3.")
        reps = groups[name] = []
        for index in (1, 2, 3):
            path = shared.INPUT / f"{name}_s{index}_q_time.dat"
            cfg = shared.read_config(name, index)  # Also verifies 400 K.
            sources.update((path, cfg["path"]))
            require(path.read_text(encoding="utf-8-sig").splitlines()[0].strip() == matched.Q_HEADER,
                    f"{path}: changed Q columns.")
            q = shared.read_table(path, 11)
            shared.validate_frames(q, np.arange(cfg["nframes"]), path)
            time = q[:, 0] * cfg["frame_dt_ns"]
            require(q.shape[0] == LAST + 1 and np.isclose(cfg["frame_dt_ns"], 0.002)
                    and np.isclose(time[-1], END_NS), f"{path}: changed sampling/coverage.")
            require(np.all((q[:, 1:] >= 0) & (q[:, 1:] <= 1)) and np.all(q[0, 1:] == 1),
                    f"{path}: invalid Q range or missing Q(0)=1.")
            first = shared.window_start(len(q))
            require(first == FIRST and np.isclose(time[first], START_NS),
                    f"{path}: changed final-30% window.")
            # EXACT operation and slicing used by the original panel-C loader.
            reps.append({
                "index": index, "config": cfg, "q_arr": q, "time": time,
                "q_win": np.mean(q[first:, 1:], axis=0),
                "q_win_std": np.std(q[first:, 1:], axis=0),
            })
            cells.append(np.asarray(cfg["cell_vectors"]))
        require(len({rep["config"]["random_seed"] for rep in reps}) == 3,
                f"{name}: duplicate velocity seeds.")
        print(f"[INPUT] {name}: s1/s2/s3, 1251 frames, 400 K, final frames 875–1250.")
    if any(not np.allclose(cell, cells[0], atol=1e-9, rtol=0) for cell in cells[1:]):
        print("[NOTE] Existing WT/mutant initial cells differ; this replot does not alter setups.")
    return groups, sources


def calculate(groups, legacy, checks):
    """Original helper outputs are the plotting arrays; independently check them."""
    temporal, final = {}, {}
    for name, reps in groups.items():
        temporal[name], final[name] = {}, {}
        for key, column, _, _ in CLASSES:
            mean, sd = legacy["get_stat"](reps, "q_win", column - 1)
            seed_means = np.array([rep["q_win"][column - 1] for rep in reps])
            independent = shared.summarize(seed_means)
            compare(checks, name, "C", f"{key} independent mean/SD",
                    [mean, sd], [independent["mean"], independent["sd"]], 1e-14)
            final[name][key] = {"mean": mean, "sd": sd, "seed_means": seed_means}
            if key == "Q_phob_small":
                continue
            time, mean, sd, matrix = legacy["stack_ts"](reps, "q_arr", column)
            independent = shared.summarize([rep["q_arr"][:, column] for rep in reps])
            compare(checks, name, key, "independent mean", mean, independent["mean"], 1e-14)
            compare(checks, name, key, "independent sample SD", sd, independent["sd"], 1e-14)
            for rep in reps:
                # The original uses linspace(0, 2.50, nframes). Check it against
                # configurations, then retain it verbatim, including float roundoff.
                compare(checks, name, key, f"s{rep['index']} original/config time",
                        time, rep["time"], 1e-14)
            require(matrix.shape == (3, LAST + 1), "Original helper would truncate seed data.")
            temporal[name][key] = {"time": time, "mean": mean, "sd": sd}
    return temporal, final


def report_checks(final, checks):
    """Compare every panel-C mean/SD with the independently saved original report."""
    import re

    seen = set()
    pattern = r"([+-]?\d+(?:\.\d+)?)\s*±\s*([+-]?\d+(?:\.\d+)?)"
    for line in REPORT.read_text(encoding="utf-8-sig").splitlines():
        parts = line.split()
        if not parts or parts[0] not in ORDER:
            continue
        pairs = re.findall(pattern, line)
        if len(parts) < 2 or parts[1] != "3" or len(pairs) != 7:
            continue
        name = parts[0]
        require(name not in seen, f"{REPORT}: duplicate main summary for {name}.")
        seen.add(name)
        for (key, _, _, _), pair in zip(CLASSES, pairs[1:4]):
            stat = final[name][key]
            compare(checks, name, "C", f"{key} saved-report mean/SD",
                    [stat["mean"], stat["sd"]], list(map(float, pair)), 0.0000500001)
    require(seen == set(ORDER), f"{REPORT}: missing/changed original main summary.")


def saved_chemical_checks(final, sources, checks):
    """Require exact equality to the full-precision data of the existing figure."""
    path = OUT / SIDECARS[1]
    sources.add(path)
    with path.open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    expected = {(name, key) for name in ORDER for key, _, _, _ in CLASSES}
    require(len(rows) == len(expected) and
            {(row["system"], row["metric"]) for row in rows} == expected,
            f"{path}: missing/duplicate original chemical-class statistics.")
    for row in rows:
        name, key = row["system"], row["metric"]
        require(row["label"] == LABELS[name] and int(row["n_seeds"]) == 3
                and int(row["first_frame"]) == FIRST and int(row["last_frame"]) == LAST
                and int(row["frames_per_seed"]) == LAST - FIRST + 1
                and float(row["start_ns"]) == START_NS and float(row["end_ns"]) == END_NS,
                f"{path}: changed label, seed count or analysis window for {name} {key}.")
        stat = final[name][key]
        compare(checks, name, "C", f"{key} exact original seed means",
                stat["seed_means"], [float(row[f"s{i}_mean"]) for i in (1, 2, 3)])
        compare(checks, name, "C", f"{key} exact original mean/SD",
                [stat["mean"], stat["sd"]], [float(row["mean"]), float(row["sample_sd_ddof1"])])
    print("[PASS] All 15 means/SDs and 45 seed means exactly match the existing figure CSV.")


def new_figure(title):
    fig, ax = plt.subplots(figsize=baseline.SINGLE_SIZE, dpi=300)
    # Exact WT single-figure margins; do not use bbox_inches='tight'.
    fig.subplots_adjust(left=0.11, right=0.975, bottom=0.15, top=0.90)
    ax.set_title(title)
    ax.yaxis.set_major_formatter(FormatStrFormatter("%.2f"))
    return fig, ax


def temporal_limits(temporal):
    stats = [temporal[name][key] for name in ORDER for key in ("Q_phil_all", "Q_all")]
    lower = min(float(np.min(stat["mean"] - stat["sd"])) for stat in stats)
    upper = max(float(np.max(stat["mean"] + stat["sd"])) for stat in stats)
    return min(0.70, math.floor((lower - 0.005) / 0.05) * 0.05), max(1.02, upper + 0.01)


def check_band(checks, name, key, band, expected):
    paths = band.get_paths()
    require(len(paths) == 1, f"{name} {key}: broken or missing SD polygon.")
    vertices = paths[0].vertices
    x, inverse = np.unique(vertices[:, 0], return_inverse=True)
    lower, upper = np.full(len(x), np.inf), np.full(len(x), -np.inf)
    np.minimum.at(lower, inverse, vertices[:, 1])
    np.maximum.at(upper, inverse, vertices[:, 1])
    compare(checks, name, key, "rendered band time", x, expected["time"])
    compare(checks, name, key, "rendered lower band", lower, expected["mean"] - expected["sd"])
    compare(checks, name, key, "rendered upper band", upper, expected["mean"] + expected["sd"])


def time_figure(temporal, final, key, title, limits, checks):
    fig, ax = new_figure(title)
    ax.axvspan(START_NS, END_NS, color=WINDOW_COLOR, alpha=WINDOW_ALPHA, zorder=0)
    for name in ORDER:
        stat, summary = temporal[name][key], final[name][key]
        time, mean, sd = (stat[item] for item in ("time", "mean", "sd"))
        band = ax.fill_between(time, mean - sd, mean + sd, color=COLORS[name],
                               alpha=BAND_ALPHA, linewidth=0, zorder=2)
        line, = ax.plot(time, mean, color=COLORS[name], lw=baseline.WIDTH, alpha=1,
                        label=f"{LABELS[name]} ({summary['mean']:.3f} ± {summary['sd']:.3f})",
                        zorder=3)
        compare(checks, name, key, "rendered mean time", line.get_xdata(), time)
        compare(checks, name, key, "rendered mean Q", line.get_ydata(), mean)
        check_band(checks, name, key, band, stat)
    ax.set(xlabel="Simulation time (ns)", ylabel="Fraction of native contacts (Q)",
           xlim=(0, END_NS), ylim=limits)
    ax.set_xticks(np.arange(0, END_NS + 0.01, 0.5))
    ax.xaxis.set_major_formatter(FormatStrFormatter("%.1f"))
    ax.set_yticks(np.arange(round(limits[0] * 100), math.floor(limits[1] * 100) + 1, 5) / 100)
    handles, labels = ax.get_legend_handles_labels()
    handles.append(Patch(facecolor=WINDOW_COLOR, alpha=WINDOW_ALPHA, edgecolor="none"))
    labels.append("Final 30% (1.75–2.50 ns)")
    ax.legend(handles, labels, loc="upper right", fontsize=10.5,
              title="400 K · n = 3 · mean ± sample SD\nLegend values: final-window mean ± SD",
              title_fontsize=10.5)
    literature_r = next(r for class_key, _, _, r in CLASSES if class_key == key)
    ax.text(0.012, 0.025, f"Literature r with Tₘ = {literature_r:.2f} (Bekker et al., 2019)",
            transform=ax.transAxes, ha="left", va="bottom", fontsize=9.5, color="#444444")
    matched.identities(fig)
    return fig


def chemical_figure(final, checks):
    fig, ax = new_figure("Native Contact Retention by Chemical Class")
    x, width = np.arange(len(CLASSES)), 0.80 / len(ORDER)
    tops, bottoms = [], []
    for i, name in enumerate(ORDER):
        mean = np.array([final[name][key]["mean"] for key, _, _, _ in CLASSES])
        sd = np.array([final[name][key]["sd"] for key, _, _, _ in CLASSES])
        positions = x + (i - (len(ORDER) - 1) / 2) * width
        bars = ax.bar(positions, mean, width=width * 0.90, color=COLORS[name],
                      edgecolor="#444444", linewidth=0.5, label=LABELS[name], zorder=2)
        # Bars end at the means; uncertainty is a separate black ±SD whisker.
        for bar, m, s in zip(bars, mean, sd):
            # A point-based gap stays legible when the y-axis starts at zero.
            ax.annotate(f"{m:.3f}", (bar.get_x() + bar.get_width() / 2, m + s),
                        xytext=(0, 5), textcoords="offset points",
                        ha="center", va="bottom", fontsize=10.5)
        errors = ax.errorbar(positions, mean, yerr=sd, fmt="none",
                            color="black", ecolor="black", elinewidth=ERROR_WIDTH,
                            capsize=ERROR_CAPSIZE, capthick=ERROR_WIDTH, zorder=4)
        segments = np.asarray(errors.lines[2][0].get_segments())
        compare(checks, name, "C", "rendered bar means", [bar.get_height() for bar in bars], mean)
        compare(checks, name, "C", "rendered bar bases", [bar.get_y() for bar in bars],
                np.zeros(len(CLASSES)))
        compare(checks, name, "C", "rendered whisker positions", segments[:, :, 0],
                np.column_stack((positions, positions)))
        compare(checks, name, "C", "rendered whisker limits", segments[:, :, 1],
                np.column_stack((mean - sd, mean + sd)))
        require(len(errors.lines[1]) == 2, "Require both horizontal error-bar caps.")
        for cap, endpoint in zip(errors.lines[1], (mean - sd, mean + sd)):
            compare(checks, name, "C", "rendered black cap endpoints", cap.get_ydata(), endpoint)
            compare(checks, name, "C", "rendered black cap positions", cap.get_xdata(), positions)
            # Caps are "_" markers, not connecting lines. Matplotlib 3.10
            # applies ecolor to markeredgecolor; get_color() may still be C0.
            # Source: _axes.py v3.10.8, lines 3771–3786.
            require(to_black(cap.get_markeredgecolor()) and cap.get_marker() == "_"
                    and np.isclose(cap.get_markersize(), 2 * ERROR_CAPSIZE, rtol=0, atol=1e-12)
                    and np.isclose(cap.get_markeredgewidth(), ERROR_WIDTH, rtol=0, atol=1e-12),
                    f"{name}: error-bar cap style mismatch: "
                    f"markeredgecolor={cap.get_markeredgecolor()!r}, "
                    f"marker={cap.get_marker()!r}, markersize={cap.get_markersize()!r}, "
                    f"markeredgewidth={cap.get_markeredgewidth()!r}.")
        require(all(to_black(colour) for colour in errors.lines[2][0].get_colors())
                and np.all(np.asarray(errors.lines[2][0].get_linewidths()) == ERROR_WIDTH),
                "Error bars must be consistently black and equally thick.")
        tops.extend(mean + sd)
        bottoms.extend(mean - sd)
    # Zero baseline; headroom keeps the unchanged legend clear of all mean labels.
    ax.set(ylim=(0, 1.05),
           ylabel="Mean fraction of native contacts (Q)")
    ax.set_yticks(np.arange(0, 1.01, 0.20))
    compare(checks, "all systems", "C", "rendered zero baseline", ax.get_ylim()[0], 0.0)
    require(ax.get_ylim()[0] <= min(bottoms) and ax.get_ylim()[1] >= max(tops),
            "Chemical-class SD intervals would be clipped.")
    require(len(ax.patches) == len(ORDER) * len(CLASSES),
            "Only the 15 mean-height bars may remain; no SD rectangles.")
    ax.set_xticks(x)
    ax.set_xticklabels([f"{label}\n(r = {r:.2f} with Tₘ)" for _, _, label, r in CLASSES])
    ax.legend(loc="upper center", ncol=3, fontsize=10.5,
              title="400 K · final 30% (1.75–2.50 ns) · n = 3", title_fontsize=10.5)
    fig.text(0.5, 0.033, ERROR_CAPTION,
              ha="center", fontsize=9.5, color="#444444")
    matched.identities(fig, y=0.008)
    check_chemical_layout(fig, ax)
    return fig


def to_black(colour):
    from matplotlib.colors import to_rgba

    return to_rgba(colour) == (0.0, 0.0, 0.0, 1.0)


def check_chemical_layout(fig, ax):
    """Check all 15 mean labels against each other, the legend and axes boundary."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    legend = ax.get_legend().get_window_extent(renderer)
    boxes = [text.get_window_extent(renderer) for text in ax.texts]
    require(len(boxes) == len(ORDER) * len(CLASSES), "Missing numeric mean label(s).")
    for i, box in enumerate(boxes):
        require(ax.bbox.contains(box.x0, box.y0) and ax.bbox.contains(box.x1, box.y1),
                "A mean label would be clipped.")
        require(not box.overlaps(legend), "A mean label overlaps the legend.")
        require(not any(box.overlaps(other) for other in boxes[:i]),
                "Numeric mean labels overlap.")


def chemical_outputs():
    return (OUT / f"{STEMS[2]}.png", PDF / f"{STEMS[2]}.pdf")


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def chemical_snapshot():
    """Protect temporal PNGs/PDFs AND the existing full-precision audit files."""
    targets = set(chemical_outputs())
    return {path: sha256(path) for path in output_paths() if path not in targets}


def export_chemical(fig, sources, checks, before):
    """User-authorised replacement of just the chemical PNG and its vector copy.

    Save the previous images and a new audit in a uniquely named revision folder.
    The historical CSVs/provenance and both temporal figures are read-only.
    """
    targets = chemical_outputs()
    require(all(path.is_file() for path in targets), "Chemical-only mode requires existing PNG/PDF.")
    require(chemical_snapshot() == before, "Protected temporal/audit files changed before export.")
    previous_hashes = {path.as_posix(): sha256(path) for path in targets}
    rendered = {}
    for path in targets:
        image_format = path.suffix[1:]
        metadata = ({"Description": ERROR_CAPTION + " 400 K; 1.75–2.50 ns; original statistics unchanged."}
                    if image_format == "png" else {"Subject": ERROR_CAPTION})
        with io.BytesIO() as stream:
            fig.savefig(stream, format=image_format, dpi=300, metadata=metadata, bbox_inches=None)
            rendered[path] = stream.getvalue()
    revision = OUT / "chemical_class_revisions" / datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S_%fZ")
    revision.mkdir(parents=True, exist_ok=False)
    # Render completely before replacing either target; preserve old image bytes.
    for path in targets:
        (revision / f"previous_{path.name}").write_bytes(path.read_bytes())
        staged = revision / f"new_{path.name}"
        staged.write_bytes(rendered[path])
    for path in targets:
        (revision / f"new_{path.name}").replace(path)
        print(f"[UPDATED] {path}")
    require(chemical_snapshot() == before, "A protected temporal/audit file changed during export.")
    write_csv(revision / "checks.csv",
              ["system", "panel_or_metric", "comparison", "n_values",
               "max_absolute_difference", "tolerance", "status"], checks)
    payload = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "status": "chemical_only_numerically_verified_visual_review_pending",
        "caption": ERROR_CAPTION, "errorbar_colour": "black",
        "errorbar_linewidth": ERROR_WIDTH, "errorbar_capsize": ERROR_CAPSIZE,
        "chemical_ylim": [0, 1.05], "unchanged_statistics_tolerance": 0.0,
        "temperature_K": 400, "window_ns": [START_NS, END_NS], "sample_sd_ddof": 1,
        "system_order": ORDER, "colours": COLORS,
        "literature_r": {key: r for key, _, _, r in CLASSES},
        "runtime": {"python": platform.python_version(), "numpy": np.__version__,
                    "matplotlib": matplotlib.__version__},
        "source_sha256": {path.as_posix(): sha256(path) for path in sorted(sources)},
        "previous_images_sha256": previous_hashes,
        "updated_images_sha256": {path.as_posix(): sha256(path) for path in targets},
        "unchanged_temporal_and_audit_sha256": {path.as_posix(): digest for path, digest in before.items()},
        "numerical_checks": len(checks), "failed_checks": 0,
        "previous_images_saved_in": revision.as_posix(),
    }
    with (revision / "provenance.json").open("x", encoding="utf-8") as stream:
        json.dump(payload, stream, indent=2, ensure_ascii=False)
        stream.write("\n")
    print(f"[PASS] Temporal PNGs/PDFs and original audit files are byte-for-byte unchanged.")
    print(f"[AUDIT] Previous chemical images and revision checks: {revision}")


def output_paths():
    return ([OUT / f"{stem}.png" for stem in STEMS]
            + [PDF / f"{stem}.pdf" for stem in STEMS]
            + [OUT / name for name in SIDECARS])


def write_csv(path, header, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)


def export(figures, groups, sources, final, checks, limits):
    # Preflight the WHOLE set, then exclusive-create every file: never overwrite.
    paths = output_paths()
    existing = [path.as_posix() for path in paths if path.exists()]
    require(not existing, "Refusing to overwrite existing output(s): " + ", ".join(existing))
    PDF.mkdir(parents=True, exist_ok=True)
    description = (
        "Original matched-Q panels A/B/C; all five systems at 400 K, s1/s2/s3. "
        "Temporal mean +/- sample SD across seeds; chemical-class mean +/- sample SD "
        "of seed means over frames 875..1250 inclusive (1.75..2.50 ns). "
        "Q definition and every saved frame unchanged; no temporal smoothing."
    )
    for fig, stem in zip(figures, STEMS):
        for directory, extension in ((OUT, "png"), (PDF, "pdf")):
            path = directory / f"{stem}.{extension}"
            metadata = ({"Description": description} if extension == "png"
                        else {"Subject": description})
            with path.open("xb") as stream:
                fig.savefig(stream, format=extension, dpi=300, metadata=metadata,
                            bbox_inches=None)
            print(f"[EXPORTED] {path}")
    write_csv(OUT / SIDECARS[0],
              ["system", "panel_or_metric", "comparison", "n_values",
               "max_absolute_difference", "tolerance", "status"], checks)
    write_csv(OUT / SIDECARS[1],
              ["system", "label", "metric", "s1_mean", "s2_mean", "s3_mean",
               "mean", "sample_sd_ddof1", "n_seeds", "first_frame", "last_frame",
               "frames_per_seed", "start_ns", "end_ns"],
              [[name, LABELS[name], key, *stat["seed_means"], stat["mean"], stat["sd"],
                3, FIRST, LAST, LAST - FIRST + 1, START_NS, END_NS]
               for name in ORDER for key, stat in final[name].items()])
    payload = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "status": "numerically_verified_exports_visual_review_pending",
        "runtime": {"python": platform.python_version(), "numpy": np.__version__,
                    "matplotlib": matplotlib.__version__},
        "source_sha256": {path.as_posix(): hashlib.sha256(path.read_bytes()).hexdigest()
                          for path in sorted(sources)},
        "numerical_inputs": [f"05_analysis/{name}_s{index}_q_time.dat"
                             for name in ORDER for index in (1, 2, 3)],
        "systems": ORDER, "colours": COLORS, "temperature_K": 400, "sample_sd_ddof": 1,
        "final_window": {"first_frame": FIRST, "last_frame": LAST,
                         "frames_per_seed": LAST - FIRST + 1,
                         "start_ns": START_NS, "end_ns": END_NS},
        "Q_definition": matched.REFERENCE_NOTE,
        "legacy_numerical_functions_reused": ["stack_ts", "get_seed_vals", "get_stat"],
        "original_plotter_main_executed": False, "smoothing": False,
        "numerical_checks": len(checks), "failed_checks": 0,
        "style": {"reference": REFERENCE.as_posix(), "figure_inches": baseline.SINGLE_SIZE,
                  "dpi": 300, "png_pixels": [round(v * 300) for v in baseline.SINGLE_SIZE],
                  "mean_linewidth": baseline.WIDTH, "band_alpha": BAND_ALPHA,
                  "temporal_ylim_shared": limits},
        "chemical_style": {"ylim": [0, 1.05], "errorbar_colour": "black",
                           "errorbar_linewidth": ERROR_WIDTH, "errorbar_capsize": ERROR_CAPSIZE,
                           "caption": ERROR_CAPTION},
        "random_seeds": {name: [rep["config"]["random_seed"] for rep in groups[name]]
                         for name in ORDER},
        "limitations": [
            "Numerical comparison uses original code and saved report, not pixel digitisation.",
            "No new coordinate analysis or DCD-header timing audit.",
            "The final 30% does not by itself establish equilibration or thermostability.",
            "Existing WT/mutant initial-box differences are not changed by replotting.",
            "Displayed r values are the original literature annotations, not new correlations.",
        ],
        "outputs": [path.as_posix() for path in paths],
    }
    with (OUT / SIDECARS[2]).open("x", encoding="utf-8") as stream:
        json.dump(payload, stream, indent=2, ensure_ascii=False)
        stream.write("\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only", action="store_true",
                        help="Check all numerical arrays/plot artists in memory; save no outputs.")
    parser.add_argument("--chemical-only", action="store_true",
                        help="Revise only existing chemical-class PNG/vector PDF; preserve temporal outputs.")
    args = parser.parse_args()
    legacy = original_helpers()
    groups, sources = load_inputs()
    checks = []
    temporal, final = calculate(groups, legacy, checks)
    report_checks(final, checks)
    matched.plot_style()  # Reuse WT grey/grid/fonts and disable path simplification.
    if args.chemical_only:
        require(all(path.is_file() for path in chemical_outputs()),
                "Chemical-only mode requires the existing chemical-class PNG and PDF.")
        saved_chemical_checks(final, sources, checks)
        before = chemical_snapshot()
        fig = chemical_figure(final, checks)
        try:
            print(f"[PASS] {len(checks)} numerical comparisons and chemical-label layout checks.")
            if args.check_only:
                require(chemical_snapshot() == before, "A protected temporal/audit file changed.")
                print("[CHECK ONLY] No outputs saved; temporal PNGs/PDFs unchanged.")
                return
            export_chemical(fig, sources, checks, before)
            print("[PENDING] Inspect revised chemical-class PNG/PDF; temporal bands were not rendered or changed.")
        finally:
            plt.close(fig)
        return
    limits = temporal_limits(temporal)
    figures = []
    try:
        for key, title in (
                ("Q_phil_all", "Hydrophilic–all Native Contact Retention"),
                ("Q_all", "All–all Native Contact Retention")):
            figures.append(time_figure(temporal, final, key, title, limits, checks))
        figures.append(chemical_figure(final, checks))
        # Force layout/text rendering in the check-only pass as well.
        for fig in figures:
            fig.canvas.draw()
        print(f"[PASS] {len(checks)} numerical comparisons: original helpers, saved report, "
              "every plotted mean/SD band, bar and whisker.")
        print(f"[STYLE] {baseline.SINGLE_SIZE} inches, 300 dpi; shared temporal y limits {limits}.")
        if args.check_only:
            print("[CHECK ONLY] No figures/reports saved; visual review remains pending.")
            return
        export(figures, groups, sources, final, checks, limits)
        print("[PENDING] Inspect all three PNGs for readable legends/labels and no overlaps.")
    finally:
        for fig in figures:
            plt.close(fig)


if __name__ == "__main__":
    main()
