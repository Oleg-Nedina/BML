#!/usr/bin/env python3
"""Three final WT/triple figures and a descriptive supporting table; run from BML/.

Sources: scripts/09_analyze_matched_validation.tcl (global fit, RMSF, Q_i),
scripts/12_analyze_hbonds_and_helices.tcl (3.5 A/30 deg H-bonds, STRIDE H fractions),
scripts/11_compare_wt_vs_triple_for_prof.py and scripts/12_plot_hbonds_and_helices.py
(historical aggregation definitions). Original executable plotters are NOT imported.
Reuse: shared readers/statistics, WT baseline palette/style, matched interval helper.
Statistics: https://numpy.org/doc/stable/reference/generated/numpy.std.html

No MD/VMD execution, smoothing, H-bond fallback, per-residue tests or new p-values.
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
import numpy as np

from ale_multiseed import multiseed_common as shared
import plot_wt_presentation as baseline
import plot_matched_presentation as matched


OUT = Path("PRESENTAZIONE/immagini/05_focus_WT_vs_Triplo_3seeds/regenerated")
PDF_ARCHIVE = Path("06_presentation/regenerated_wt_triple")
TRIPLE = "K37L_H68G_T103L"
ORDER = ("WT", TRIPLE)
LABELS = {"WT": "WT", TRIPLE: "Triple mutant"}
COLORS = {name: matched.COLORS[name] for name in ORDER}
HELICES = shared.HELICES
HELICAL_KEYS = tuple(f"{name}_alpha_pct" for name, _, _ in HELICES)
SITES = {37: "K37L", 68: "H68G", 103: "T103L"}
FINAL_START, END = matched.FINAL_START, matched.END
STEMS = (
    "01_WT_vs_triple_local_analysis", "02_WT_vs_triple_helical_persistence",
    "03_WT_vs_triple_functional_mask_RMSD",
)
GLOBAL_REPORT = Path("PRESENTAZIONE/supporto_tabelle/02_tabella_confronto_1vs1_WT_vs_Triplo.txt")
HELIX_REPORT = Path("PRESENTAZIONE/supporto_tabelle/03_tabella_hbonds_e_7_eliche_H1_H7.txt")
PREVIOUS_SUMMARY = matched.OUT / "final_window_summary.csv"
ANALYSIS = Path("scripts/09_analyze_matched_validation.tcl")
HELIX_ANALYSIS = Path("scripts/12_analyze_hbonds_and_helices.tcl")
LOCAL_NOTE = (
    "RMSF: full trajectories (0–2.50 ns). Qᵢ: final 30% (1.75–2.50 ns). "
    "Mean ± inter-seed SD, n = 3."
)
REFERENCE_NOTE = (
    "Qᵢ uses each trajectory's own initial contact network, not a shared WT network; "
    "ΔQᵢ compares retention fractions, not identical contact pairs."
)
FINAL_NOTE = "Final 30% (1.75–2.50 ns), n = 3 per system."
MASK_NOTE = (
    "After global backbone alignment, relative to each trajectory's own initial structure; "
    "no independent fit of the mask."
)
# key, English label, native unit, display decimals, quantity type
SPECS = (
    ("Q_all", "Global Q all-all", "fraction", 4, "fraction"),
    ("Q_phil_all", "Q hydrophilic-all", "fraction", 4, "fraction"),
    ("RMSD_BB", "Backbone RMSD", "Å", 2, "scalar"),
    ("RMSD_mask3AAA", "Functional mask RMSD", "Å", 2, "scalar"),
    ("Rgyr", "Radius of gyration", "Å", 2, "scalar"),
    ("SASA", "SASA", "Å²", 1, "scalar"),
    ("Alpha_pct", "Overall α-helical content", "%", 2, "percentage"),
    ("HBonds35_protein", "Total intraprotein H-bonds (3.5 Å / 30°)", "bonds", 1, "scalar"),
    ("HBonds35_backbone", "Backbone H-bonds (3.5 Å / 30°)", "bonds", 1, "scalar"),
    ("critical_scaffold", "Critical scaffold residues", "residues", 1, "scalar"),
    *[(f"{name}_alpha_pct", f"{name} persistence ({lo}–{hi})", "%", 1, "percentage")
      for name, lo, hi in HELICES],
)
SOURCES: set[Path] = set()
ARTIFACTS: list[Path] = []
WARNINGS: list[str] = []
METHODS = (
    LOCAL_NOTE,
    REFERENCE_NOTE,
    "Reference contacts: protein heavy atoms, cutoff 4.5 A, VMD measure contacts; "
    "no explicit sequence-separation filter in the wrappers.",
    MASK_NOTE,
    "Mask: original 24 residue positions from the analysis Tcl, checked against "
    "every saved residue-mask column. Structural preservation does not prove binding function.",
    "Helical persistence: for each seed, average the existing native-helix STRIDE-H "
    "residue fractions over frames 875..1250, then compute inter-seed mean and sample SD.",
    "Use all-frame helices_geom H fractions, not the every-two-frame STRIDE matrix "
    "as a substitute. Codes for G/I are not counted as alpha-helix.",
    "H-bonds: only *_hbonds35_prot.dat and *_hbonds35_bb.dat; "
    "-dist 3.5 -ang 30 -polar yes -type unique, as in analysis 12. "
    "The 30-degree cutoff is deviation from linearity.",
    "Backbone H-bonds use protein and backbone across the whole protein, not a "
    "selection restricted to the seven native helices.",
    "Critical scaffold count is calculated separately for each seed: mean Q_i<0.60, "
    "initial contacts>=30, mask=0, residues 4..115.",
    "Rg preserves the original VMD measure rgyr without mass weighting; "
    "SASA preserves the original protein selection and 1.4 A probe.",
    "All summary values use the final 1.75..2.50 ns window. Only the local RMSF "
    "profiles use full 0..2.50 ns trajectories.",
    "Error bars/bands are sample SD across three independent seed-derived values "
    "(ddof=1), not confidence intervals. No temporal or residue smoothing.",
    "All differences are descriptive. No per-residue hypothesis tests are performed. "
    "Historical unadjusted Welch p-values are not carried forward because this "
    "script does not independently reverify them; no significance claims are made.",
    "Relative percent change = 100*(Triple-WT)/WT. For fractions, percentage-point "
    "difference = 100*(Triple-WT); for values already in %, it equals Triple-WT. "
    "Percentage points are not relative percentage changes.",
    "Source/header/cache checks do not constitute an independent coordinate-level "
    "recalculation or a fresh DCD-header audit. The final window alone does not "
    "establish equilibration or experimental thermostability.",
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_text(path):
    SOURCES.add(path)
    return path.read_text(encoding="utf-8-sig")


def warn(message):
    if message not in WARNINGS:
        WARNINGS.append(message)
        print(f"[WARNING] {message}")


def load_inputs():
    shared.check_root()
    analysis, helices_source = read_text(ANALYSIS), read_text(HELIX_ANALYSIS)
    mask_match = re.search(r"set functional_mask \{([\d\s]+)\}", analysis)
    require(mask_match is not None, "Functional mask definition is missing.")
    mask_ids = {int(value) for value in mask_match[1].split()}
    require(len(mask_ids) == 24, "The original functional mask must contain 24 residue positions.")
    original_mask = re.search(
        r"set functional_mask \{([\d\s]+)\}",
        read_text(Path("scripts/03_analyze_wt_baseline.tcl")),
    )
    require(original_mask is not None
            and mask_ids == {int(value) for value in original_mask[1].split()},
            "Matched mask differs from the original baseline mask definition.")
    require(all(token in analysis for token in (
        "protein and backbone and resid $functional_mask", "measure fit $bb $bb0",
        "measure rmsd $mask_0 $mask_bb", "measure rmsf $ca first 0 last",
    )) and "measure fit $mask_bb" not in analysis,
        "Review changed RMSF or functional-mask alignment/reference definitions.")
    helix_block = re.search(r"set HELICES \{(.*?)\n\}", helices_source, re.S)
    require(helix_block is not None, "Native helix definitions are missing.")
    parsed_helices = [(name, int(lo), int(hi)) for name, lo, hi in
                     re.findall(r"\{(H[1-7])\s+(\d+)\s+(\d+)\}", helix_block[1])]
    require(tuple(parsed_helices) == HELICES, "Native helix definitions differ from H1–H7.")
    # Ignore documentation comments: the cutoff string also occurs in the header.
    helix_commands = "\n".join(line for line in helices_source.splitlines()
                               if not line.lstrip().startswith("#"))
    require(helix_commands.count("-dist 3.5 -ang 30 -type unique") == 2
            and helix_commands.count("-polar yes") == 2
            and 'atomselect top "protein and backbone"' in helix_commands
            and 'regexp -all -- H $sub_ss' in helix_commands,
            "Review changed H-bond geometry/selection or STRIDE-H definition.")
    for path in (Path("scripts/plot_wt_triple_presentation.py"),
                 Path("scripts/plot_matched_presentation.py"),
                 Path("scripts/plot_wt_presentation.py"),
                 Path("scripts/ale_multiseed/multiseed_common.py"),
                 Path("scripts/VMDextensions.tcl"), Path("scripts/10_plot_final_validation_bekker.py"),
                 Path("scripts/11_compare_wt_vs_triple_for_prof.py"),
                 Path("scripts/12_plot_hbonds_and_helices.py")):
        read_text(path)

    required = []
    for name in ORDER:
        require(shared.discover_indices(shared.INPUT, name) == [1, 2, 3],
                f"{name}: require exactly the three existing seeds 1, 2, 3.")
        for index in (1, 2, 3):
            required.extend(shared.INPUT / f"{name}_s{index}_{suffix}" for suffix in
                            ("q_time.dat", "observables.dat", "rmsf.dat", "q_per_residue.dat"))
            required.extend(shared.INPUT / "helices_hbonds" / f"{name}_s{index}_{suffix}" for suffix in
                            ("hbonds35_prot.dat", "hbonds35_bb.dat",
                             "helices_geom.dat", "stride_matrix.dat"))
    missing = [path.as_posix() for path in required if not path.is_file() or path.stat().st_size == 0]
    require(not missing, "Necessary existing data are missing/empty; no substitution is permitted:\n"
            + "\n".join(missing))

    geom_header = "# Frame " + " ".join(
        f"{name}_{suffix}" for name, _, _ in HELICES for suffix in ("frac", "rmsd", "end2end"))
    groups, reference_time, cells = {}, None, []
    for name in ORDER:
        replicas = []
        for index in (1, 2, 3):
            cfg = shared.read_config(name, index)
            cfg_text = read_text(cfg["path"])
            require(re.search(r"(?m)^firsttimestep\s+0\s*(?:#.*)?$", cfg_text) is not None,
                    f"{cfg['path']}: unexpected firsttimestep.")
            frames = np.arange(cfg["nframes"])
            times = frames * cfg["frame_dt_ns"]
            require(len(frames) == 1251 and np.isclose(cfg["frame_dt_ns"], 0.002)
                    and np.isclose(times[-1], END), f"{name} s{index}: unexpected coverage.")
            if reference_time is None:
                reference_time = times
            require(np.array_equal(reference_time, times), "Time grids differ; interpolation is not allowed.")
            prefix = shared.INPUT / f"{name}_s{index}"
            q_path, obs_path, rmsf_path, qi_path = (
                Path(f"{prefix}_{suffix}") for suffix in
                ("q_time.dat", "observables.dat", "rmsf.dat", "q_per_residue.dat"))
            require(read_text(q_path).splitlines()[0].strip() == matched.Q_HEADER,
                    f"{q_path}: unexpected columns.")
            require(read_text(obs_path).splitlines()[0].strip() == matched.OBS_HEADER,
                    f"{obs_path}: unexpected columns.")
            q, obs = shared.read_table(q_path, 11), shared.read_table(obs_path, 7)
            for table, path in ((q, q_path), (obs, obs_path)):
                shared.validate_frames(table, frames, path)
            require(np.all((q[:, 1:] >= 0) & (q[:, 1:] <= 1)) and np.all(q[0, 1:] == 1),
                    f"{q_path}: invalid Q range/reference.")
            require(np.all(obs[:, 1:] >= 0) and np.all(obs[0, 1:3] == 0)
                    and np.all(obs[:, 5] <= 1), f"{obs_path}: invalid observables/reference.")
            SOURCES.update((rmsf_path, qi_path))
            rmsf = shared.read_table(rmsf_path, 2)
            shared.validate_resids(rmsf[:, 0], rmsf_path)
            require(np.all(rmsf[:, 1] >= 0), f"{rmsf_path}: negative RMSF.")
            ids, names, contacts, qi, mask = shared.read_qi(qi_path)
            require(set(ids[mask == 1]) == mask_ids, f"{qi_path}: wrong functional mask.")
            eligible = (mask == 0) & (ids > 3) & (ids < 116) & (contacts >= 30)
            series = {"Q_all": q[:, 1], "Q_phil_all": q[:, 2]}
            series.update({key: obs[:, col] * scale for col, (key, scale) in
                           enumerate(zip(shared.OBS_KEYS, shared.OBS_SCALE), start=1)})

            helix_prefix = shared.INPUT / "helices_hbonds" / f"{name}_s{index}"
            geom_path = Path(f"{helix_prefix}_helices_geom.dat")
            stride_path = Path(f"{helix_prefix}_stride_matrix.dat")
            require(read_text(geom_path).splitlines()[0].strip() == geom_header,
                    f"{geom_path}: unexpected helix columns.")
            SOURCES.add(stride_path)
            geom, stride = shared.read_table(geom_path, 22), shared.read_table(stride_path, 119)
            shared.validate_frames(geom, frames, geom_path)
            shared.validate_stride(stride, frames, stride_path)
            require(np.all((geom[:, 1::3] >= 0) & (geom[:, 1::3] <= 1)),
                    f"{geom_path}: invalid helical fractions.")
            sampled_frames = stride[:, 0].astype(int)
            for hi, (helix, lo, stop) in enumerate(HELICES):
                fractions = geom[:, 1 + 3 * hi]
                stride_h = np.mean(stride[:, lo:stop + 1] == 2, axis=1)
                require(np.allclose(fractions[sampled_frames], stride_h, atol=0.000051, rtol=0),
                        f"{geom_path}: {helix} fractions disagree with saved STRIDE-H assignments.")
                series[f"{helix}_alpha_pct"] = fractions * 100
            sampled_alpha = np.mean(stride[:, 1:] == 2, axis=1) * 100
            mismatch = np.abs(series["Alpha_pct"][sampled_frames] - sampled_alpha) > 0.0051
            if np.any(mismatch):
                warn(f"{name} s{index}: overall alpha content (analysis 09) differs from analysis 12 "
                     f"STRIDE-H on {int(mismatch.sum())} sampled frames. The original source-09 "
                     "global metric is retained separately from source-12 helix persistence.")
            for suffix, key in (("hbonds35_prot.dat", "HBonds35_protein"),
                                ("hbonds35_bb.dat", "HBonds35_backbone")):
                path = Path(f"{helix_prefix}_{suffix}")
                SOURCES.add(path)
                hb = shared.read_table(path, 2)
                shared.validate_frames(hb, frames, path)
                require(np.all(hb[:, 1] >= 0) and np.all(hb[:, 1] == np.floor(hb[:, 1])),
                        f"{path}: invalid H-bond counts.")
                series[key] = hb[:, 1]
            require(np.all(series["HBonds35_backbone"] <= series["HBonds35_protein"]),
                    f"{name} s{index}: backbone H-bonds exceed total protein H-bonds.")
            replicas.append({"index": index, "config": cfg, "time": times, "series": series,
                             "rmsf": rmsf[:, 1], "qi": qi, "mask": mask, "res_names": names,
                             "critical": int(np.sum(eligible & (qi < 0.60)))})
            cells.append(np.asarray(cfg["cell_vectors"]))
        require(len({rep["config"]["random_seed"] for rep in replicas}) == 3,
                f"{name}: duplicated velocity seeds.")
        require(all(rep["res_names"] == replicas[0]["res_names"] for rep in replicas),
                f"{name}: residue identities differ between seeds.")
        groups[name] = replicas
        print(f"[OK] {name}: three seeds; 1251 frames at 0.002 ns; 118 residues; "
              "24 masked positions; 3.5 Å/30° H-bonds; seven STRIDE-H helices.")
    for site, wt, mutant in ((37, "LYS", "LEU"), (68, "HIS", "GLY"), (103, "THR", "LEU")):
        wt_name = groups["WT"][0]["res_names"][site - 1]
        wt_name = {"HSD": "HIS", "HSE": "HIS", "HSP": "HIS"}.get(wt_name, wt_name)
        require(wt_name == wt and groups[TRIPLE][0]["res_names"][site - 1] == mutant,
                f"Wrong molecular identity at mutation site {site}.")
    if any(not np.allclose(cell, cells[0], atol=1e-9, rtol=0) for cell in cells[1:]):
        warn("Existing WT/triple initial cell vectors differ; no setup change or new effect estimate is made.")
    return groups, sorted(mask_ids)


def calculate(groups):
    values = {}
    for name in ORDER:
        values[name] = {
            key: (np.asarray([rep["critical"] for rep in groups[name]]) if key == "critical_scaffold"
                  else matched.interval_values(groups[name], key, FINAL_START)[0])
            for key, *_ in SPECS
        }
    profiles = {
        name: {key: shared.summarize([rep[key] for rep in groups[name]]) for key in ("rmsf", "qi")}
        for name in ORDER
    }
    return values, profiles


def consistency_checks(values, profiles):
    checks = []

    def check(source, name, key, statistic, actual, reference, tolerance, seed=""):
        delta = float(actual) - float(reference)
        status = "within_rounding" if abs(delta) <= tolerance else "DISCREPANCY"
        checks.append([source, name, seed, key, statistic, float(actual), float(reference),
                       tolerance, delta, status])
        if status == "DISCREPANCY":
            warn(f"{source}: {name} {key} {statistic} seed={seed}: computed {actual:.9g}, "
                 f"reported {reference:.9g}, delta {delta:+.9g}. "
                 "Check window, seed coverage and source freshness; values are not forced to match.")

    def group_check(source, name, key, pair, tolerance):
        stat = shared.summarize(values[name][key])
        for field, reference in zip(("mean", "sd"), pair):
            check(source, name, key, field, stat[field], reference, tolerance)

    number_pair = r"([+-]?\d+(?:\.\d+)?)\s*±\s*([+-]?\d+(?:\.\d+)?)"
    prefixes = {
        "Q: all-all": ("Q_all", 0.000051),
        "Q: hydrophilic-all": ("Q_phil_all", 0.000051),
        "Backbone RMSD Globale": ("RMSD_BB", 0.005001),
        "Sito Funzionale 3AAA RMSD": ("RMSD_mask3AAA", 0.005001),
        "Raggio di Girazione Rgyr": ("Rgyr", 0.005001),
        "SASA Totale": ("SASA", 0.050001),
        "% Alpha-Helix": ("Alpha_pct", 0.005001),
        "H-Bonds Intra-Proteici (3.5 Å / 30°)": ("HBonds35_protein", 0.050001),
        "Residui Scaffold Critici": ("critical_scaffold", 0.050001),
    }
    found, profile_seen = set(), set()
    for line in read_text(GLOBAL_REPORT).splitlines():
        for prefix, (key, tol) in prefixes.items():
            if line.lstrip().startswith(prefix):
                pairs = [tuple(map(float, p)) for p in re.findall(number_pair, line)]
                require(len(pairs) == 2, f"{GLOBAL_REPORT}: changed table layout for {key}.")
                for name, pair in zip(ORDER, pairs):
                    group_check(GLOBAL_REPORT.as_posix(), name, key, pair, tol)
                found.add(key)
        site_match = re.match(r"^\s*-\s+Res\s+(\d+)\b", line)
        if site_match:
            site = int(site_match[1])
            pairs = [tuple(map(float, pair)) for pair in re.findall(number_pair, line)]
            require(len(pairs) == 4 and 1 <= site <= 118,
                    f"{GLOBAL_REPORT}: changed local RMSF/Q_i summary.")
            for key, key_pairs, tolerance in (("rmsf", pairs[:2], 0.005001),
                                               ("qi", pairs[2:], 0.000501)):
                for name, pair in zip(ORDER, key_pairs):
                    for field, reference in zip(("mean", "sd"), pair):
                        check(GLOBAL_REPORT.as_posix(), name, f"{key}_res{site}", field,
                              profiles[name][key][field][site - 1], reference, tolerance)
            profile_seen.add(site)
    require(found == {key for key, _ in prefixes.values()}, f"{GLOBAL_REPORT}: incomplete requested metrics.")
    require(profile_seen == {37, 60, 68, 102, 103},
            f"{GLOBAL_REPORT}: missing/changed local profile checkpoints.")

    global_seen, seed_seen = set(), set()
    helix_metrics = ("HBonds35_protein", "HBonds35_backbone", *HELICAL_KEYS)
    for line in read_text(HELIX_REPORT).splitlines():
        parts = line.split()
        if not parts or parts[0] not in ORDER:
            continue
        name = parts[0]
        seed_match = re.match(r"^\S+\s+\[s([123])\]\s+(.+)$", line)
        if seed_match:
            index = int(seed_match[1])
            fields = seed_match[2].split()
            require(len(fields) == len(helix_metrics), f"{HELIX_REPORT}: changed seed columns.")
            for key, field in zip(helix_metrics, fields):
                check(HELIX_REPORT.as_posix(), name, key, "seed_mean", values[name][key][index - 1],
                      float(field.rstrip("%")), 0.050001, index)
            seed_seen.add((name, index))
        elif len(parts) > 1 and parts[1] == "3":
            pairs = [tuple(map(float, pair)) for pair in re.findall(number_pair, line)]
            require(len(pairs) == len(helix_metrics), f"{HELIX_REPORT}: changed summary columns.")
            for key, pair in zip(helix_metrics, pairs):
                group_check(HELIX_REPORT.as_posix(), name, key, pair, 0.050001)
            global_seen.add(name)
    require(global_seen == set(ORDER)
            and seed_seen == {(name, i) for name in ORDER for i in (1, 2, 3)},
            f"{HELIX_REPORT}: missing WT/triple seed or summary rows.")
    if PREVIOUS_SUMMARY.is_file():
        previous = list(csv.DictReader(read_text(PREVIOUS_SUMMARY).splitlines()))
        seen = set()
        for row in previous:
            name, key = row["system"], row["metric"]
            if name in ORDER and key in ("Q_all", "Q_phil_all", "RMSD_BB"):
                for index in (1, 2, 3):
                    check(PREVIOUS_SUMMARY.as_posix(), name, key, "seed_mean",
                          values[name][key][index - 1], float(row[f"s{index}_mean"]), 1e-8, index)
                group_check(PREVIOUS_SUMMARY.as_posix(), name, key,
                            (float(row["mean"]), float(row["sample_sd_ddof1"])), 1e-8)
                seen.add((name, key))
        require(len(seen) == 6, "Previous all-variant summary lacks WT/triple comparison rows.")
    mismatches = sum(row[-1] == "DISCREPANCY" for row in checks)
    print(f"[CHECK] {len(checks)} numerical comparisons; {mismatches} discrepancies beyond printed rounding.")
    return checks


def export(fig, stem):
    require(stem in STEMS, f"Unexpected figure: {stem}")
    png, pdf, archive = OUT / f"{stem}.png", OUT / f"{stem}.pdf", PDF_ARCHIVE / f"{stem}.pdf"
    description = {
        STEMS[0]: LOCAL_NOTE + " " + REFERENCE_NOTE,
        STEMS[1]: "Persistence is the mean native-helix residue fraction assigned STRIDE H. " + FINAL_NOTE,
        STEMS[2]: MASK_NOTE + " " + FINAL_NOTE,
    }[stem]
    fig.savefig(png, dpi=300, metadata={"Description": description + " " + matched.UNCERTAINTY})
    fig.savefig(pdf, format="pdf")
    # Same figure, not another analysis: retain the project's required PDF archive.
    archive.write_bytes(pdf.read_bytes())
    ARTIFACTS.extend((png, pdf, archive))
    plt.close(fig)


def local_figure(groups, profiles):
    fig, axes = plt.subplots(3, 1, figsize=(14.5, 11.5), sharex=True)
    fig.subplots_adjust(left=0.09, right=0.98, bottom=0.13, top=0.89, hspace=0.18)
    fig.suptitle("Wild-Type vs Triple Mutant — Local Structural Analysis", y=0.985, fontsize=17)
    for ax in axes:
        for _, lo, hi, color in baseline.REGIONS:
            ax.axvspan(lo - 0.5, hi + 0.5, color=color, alpha=baseline.REGION_ALPHA, zorder=0)
        for boundary in (27.5, 60.5, 93.5):
            ax.axvline(boundary, color="#999999", ls=":", lw=0.7)
        for site in SITES:
            ax.axvline(site, color="#444444", ls="--", lw=0.8, alpha=0.65)
        ax.set_xlim(0.5, 118.5)
        ax.grid(True)
    for name, lo, hi, color in baseline.REGIONS:
        axes[0].text((lo + hi) / 2, 1.025, f"{name}\n{lo}–{hi}",
                     transform=axes[0].get_xaxis_transform(), ha="center", va="bottom",
                     fontsize=11, fontweight="bold", color=color)
    for ax, key, label, letter in (
        (axes[0], "rmsf", "Cα RMSF (Å)", "A"),
        (axes[1], "qi", "Mean per-residue Qᵢ", "B"),
    ):
        for name in ORDER:
            stat = profiles[name][key]
            ax.fill_between(shared.RESIDS, stat["mean"] - stat["sd"], stat["mean"] + stat["sd"],
                            color=COLORS[name], alpha=0.14, linewidth=0, zorder=2)
            ax.plot(shared.RESIDS, stat["mean"], color=COLORS[name], lw=1.1,
                    label=LABELS[name], zorder=3)
        ax.set_ylabel(label)
        ax.text(0.008, 0.97, letter, transform=ax.transAxes, ha="left", va="top",
                fontsize=12, fontweight="bold")
    # Include every band endpoint without capping negative symmetric-SD tails.
    rmsf_low = min(float(np.min(profiles[name]["rmsf"]["mean"] - profiles[name]["rmsf"]["sd"]))
                   for name in ORDER)
    rmsf_high = max(float(np.max(profiles[name]["rmsf"]["mean"] + profiles[name]["rmsf"]["sd"]))
                    for name in ORDER)
    axes[0].set_ylim(min(0, rmsf_low - 0.05) if rmsf_low < 0 else 0, rmsf_high * 1.25)
    axes[0].legend(loc="upper right", ncol=2, fontsize=10.5)
    for site, label in SITES.items():
        axes[0].text(site, 0.83, label, transform=axes[0].get_xaxis_transform(),
                     ha="center", va="top", fontsize=10.5, fontweight="bold", color="#333333",
                     bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.85, "pad": 1.5})
    q_low = min(float(np.min(profiles[name]["qi"]["mean"] - profiles[name]["qi"]["sd"])) for name in ORDER)
    q_high = max(float(np.max(profiles[name]["qi"]["mean"] + profiles[name]["qi"]["sd"])) for name in ORDER)
    axes[1].set_ylim(min(0, q_low - 0.02) if q_low < 0 else 0, max(1.15, q_high + 0.15))
    threshold = axes[1].axhline(0.60, color="#666666", ls="--", lw=1,
                               label="Exploratory Qᵢ = 0.60")
    masked = groups["WT"][0]["mask"] == 1
    axes[1].scatter(shared.RESIDS[masked], np.full(int(masked.sum()), 0.025), marker="|", s=55,
                    color="#555555", linewidths=1.2, transform=axes[1].get_xaxis_transform(),
                    zorder=4)
    mask_handle = Line2D([], [], color="#555555", marker="|", ls="none", markersize=8,
                         label="Functional mask (24 residues)")
    axes[1].legend(handles=[threshold, mask_handle], loc="upper right", ncol=2, fontsize=9.5)
    difference = profiles[TRIPLE]["qi"]["mean"] - profiles["WT"]["qi"]["mean"]
    axes[2].plot(shared.RESIDS, difference, color="#303030", lw=1.1)
    axes[2].axhline(0, color="#555555", lw=1)
    extent = max(0.10, float(np.max(np.abs(difference))) * 1.18)
    axes[2].set(ylim=(-extent, extent), ylabel="ΔQᵢ (Triple − WT)", xlabel="Residue number")
    axes[2].text(0.008, 0.97, "C", transform=axes[2].transAxes, ha="left", va="top",
                fontsize=12, fontweight="bold")
    axes[2].set_xticks([1, 20, 40, 60, 80, 100, 118])
    fig.text(0.5, 0.062, LOCAL_NOTE, ha="center", fontsize=10)
    fig.text(0.5, 0.033, "Qᵢ: each trajectory's own initial contact network. "
             "ΔQᵢ is descriptive, not a statistical-significance test.", ha="center",
             fontsize=10, color="#444444")
    export(fig, STEMS[0])


def helical_figure(values):
    fig, ax = plt.subplots(figsize=baseline.SINGLE_SIZE)
    fig.subplots_adjust(left=0.10, right=0.98, bottom=0.27, top=0.90)
    ax.set_title("Native α-Helical Persistence")
    for position in (2, 6):
        ax.axvspan(position - 0.43, position + 0.43, color="#777777", alpha=0.10, zorder=0)
    top = 100.0
    for name, offset in zip(ORDER, (-0.19, 0.19)):
        matrix = np.column_stack([values[name][key] for key in HELICAL_KEYS])
        stat = shared.summarize(matrix)
        x = np.arange(7) + offset
        for seed_index, shift in enumerate((-0.065, -0.015, 0.035)):
            ax.scatter(x + shift, matrix[seed_index], s=27, marker="o", facecolors="none",
                       edgecolors=COLORS[name], linewidths=1.1, zorder=4)
        ax.errorbar(x + 0.085, stat["mean"], yerr=stat["sd"], fmt="D", linestyle="none",
                    markersize=5, color=COLORS[name], ecolor=COLORS[name], capsize=3,
                    elinewidth=1.1, markeredgecolor="#333333", markeredgewidth=0.5,
                    label=f"{LABELS[name]} mean ± SD", zorder=5)
        top = max(top, float(np.max(stat["mean"] + stat["sd"])), float(matrix.max()))
    ax.set(xlim=(-0.6, 6.6), ylim=(0, math.ceil((top + 10) / 5) * 5),
           xlabel="Native α-helices", ylabel="Helical persistence (%)")
    ax.set_xticks(np.arange(7))
    ax.set_xticklabels([f"{name}\n{lo}–{hi}" for name, lo, hi in HELICES], fontsize=11)
    handles, labels = ax.get_legend_handles_labels()
    handles.append(matched.seed_handles()[0])
    labels.append("Individual seed")
    ax.legend(handles, labels, loc="lower left", ncol=3, fontsize=9.5)
    ax.grid(True)
    fig.text(0.5, 0.077, FINAL_NOTE, ha="center", fontsize=11)
    fig.text(0.5, 0.025, "Mean native-helix residue fraction assigned STRIDE H. "
             "H3/H7 highlighted; SD is not a confidence interval.", ha="center",
             fontsize=9.5, color="#444444")
    export(fig, STEMS[1])


def mask_figure(groups, values):
    fig, axes = plt.subplots(1, 2, figsize=baseline.PAIR_SIZE, sharey=True,
                             gridspec_kw={"width_ratios": [1.45, 1]})
    fig.subplots_adjust(left=0.075, right=0.98, bottom=0.25, top=0.83, wspace=0.18)
    fig.suptitle("Structural Preservation of the Functional Mask", y=0.98, fontsize=17)
    axes[0].axvspan(FINAL_START, END, color="#d7bd68", alpha=0.12, zorder=0)
    highest, lowest = 0.0, 0.0
    for name in ORDER:
        matrix = np.asarray([rep["series"]["RMSD_mask3AAA"] for rep in groups[name]])
        stat = shared.summarize(matrix)
        axes[0].fill_between(groups[name][0]["time"], stat["mean"] - stat["sd"],
                             stat["mean"] + stat["sd"], color=COLORS[name], alpha=0.13,
                             linewidth=0, zorder=2)
        axes[0].plot(groups[name][0]["time"], stat["mean"], color=COLORS[name],
                     lw=baseline.WIDTH, label=LABELS[name], zorder=3)
        highest = max(highest, float(np.max(stat["mean"] + stat["sd"])))
        lowest = min(lowest, float(np.min(stat["mean"] - stat["sd"])))
        points = values[name]["RMSD_mask3AAA"]
        group = shared.summarize(points)
        x = ORDER.index(name)
        axes[1].scatter(x + np.array([-0.20, -0.08, 0.04]), points, s=34, facecolors="none",
                        edgecolors=COLORS[name], linewidths=1.25, zorder=4)
        axes[1].errorbar(x + 0.22, group["mean"], yerr=group["sd"], fmt="D", linestyle="none",
                         markersize=6, color=COLORS[name], ecolor=COLORS[name], capsize=4,
                         elinewidth=1.1, markeredgecolor="#333333", markeredgewidth=0.6, zorder=5)
        highest = max(highest, float(points.max()), float(group["mean"] + group["sd"]))
        lowest = min(lowest, float(group["mean"] - group["sd"]))
    axes[0].set(title="A. Temporal evolution", xlim=(0, END), xlabel="Simulation time (ns)",
                ylabel="Functional mask RMSD (Å)",
                ylim=(lowest - 0.05 if lowest < 0 else 0, math.ceil(highest * 1.15 / 0.5) * 0.5))
    axes[0].set_xticks(np.arange(0, END + 0.01, 0.5))
    handles, labels = axes[0].get_legend_handles_labels()
    handles.append(Patch(facecolor="#d7bd68", alpha=0.12, edgecolor="none"))
    labels.append("Final 30%")
    axes[0].legend(handles, labels, loc="upper left", ncol=2, fontsize=9.5)
    axes[1].set(title="B. Replica means", xlim=(-0.55, 1.55))
    axes[1].set_xticks([0, 1])
    axes[1].set_xticklabels(["WT", "Triple"])
    axes[1].legend(handles=matched.seed_handles(), loc="upper right", fontsize=9.5)
    for ax in axes:
        ax.grid(True)
    fig.text(0.5, 0.11, FINAL_NOTE + " Mean ± inter-seed SD.", ha="center", fontsize=11)
    fig.text(0.5, 0.065, MASK_NOTE, ha="center", fontsize=9.5, color="#444444")
    fig.text(0.5, 0.025, "Triple: K37L + H68G + T103L. Descriptive comparison; "
             "no claim of a statistically significant difference.", ha="center", fontsize=9.5)
    export(fig, STEMS[2])


def changes(values, key, kind):
    wt = float(shared.summarize(values["WT"][key])["mean"])
    triple = float(shared.summarize(values[TRIPLE][key])["mean"])
    delta = triple - wt
    relative = None if abs(wt) < 1e-12 else 100 * delta / wt
    points = 100 * delta if kind == "fraction" else (delta if kind == "percentage" else None)
    return delta, relative, points


def save_tables(values, checks, mask_ids):
    rows = []
    markdown = [
        "# WT versus triple mutant — supporting summary",
        "",
        "400 K; three independent velocity seeds per system. Final window: "
        "**1.75–2.50 ns inclusive (frames 875–1250; 376 observations per seed)**.",
        "Triple = **K37L + H68G + T103L**. Values are mean ± **sample inter-seed SD "
        "(ddof=1)**, not confidence intervals. Seed values are ordered s1 / s2 / s3.",
        "",
        "## Final-window observables",
        "",
    ]
    table_header = [
        "| Metric | WT seeds | WT mean ± SD | Triple seeds | Triple mean ± SD | Δ (Triple − WT) | Relative Δ (%) |",
        "|---|---|---|---|---|---|---|",
    ]
    markdown.extend(table_header)
    for i, (key, label, units, digits, kind) in enumerate(SPECS):
        if i == 10:
            markdown.extend(["", "## Native α-helical persistence", "", *table_header])
        wt, triple = (shared.summarize(values[name][key]) for name in ORDER)
        delta, relative, points = changes(values, key, kind)
        delta_unit = "percentage_points" if kind == "percentage" else units
        rows.append([key, label, units, FINAL_START, END, 3,
                     *[f"{v:.10g}" for v in values["WT"][key]],
                     f"{float(wt['mean']):.10g}", f"{float(wt['sd']):.10g}",
                     *[f"{v:.10g}" for v in values[TRIPLE][key]],
                     f"{float(triple['mean']):.10g}", f"{float(triple['sd']):.10g}",
                     f"{delta:.10g}", delta_unit,
                     "" if relative is None else f"{relative:.10g}",
                     "" if points is None else f"{points:.10g}"])
        seed_w, seed_t = (" / ".join(f"{v:.{digits}f}" for v in values[name][key]) for name in ORDER)
        wt_text = f"{float(wt['mean']):.{digits}f} ± {float(wt['sd']):.{digits}f}"
        tr_text = f"{float(triple['mean']):.{digits}f} ± {float(triple['sd']):.{digits}f}"
        delta_text = (f"{delta:+.4f} ({points:+.2f} pp)" if kind == "fraction" else
                      f"{delta:+.2f} pp" if kind == "percentage" else f"{delta:+.{digits}f} {units}")
        relative_text = "N/A" if relative is None else f"{relative:+.2f}%"
        markdown.append(f"| {label} ({units}) | {seed_w} | {wt_text} | {seed_t} | "
                        f"{tr_text} | {delta_text} | {relative_text} |")
    markdown.extend([
        "",
        "**Δ is a signed difference in native units**, not its absolute magnitude. "
        "**pp = percentage points**. Relative Δ is 100 × (Triple − WT) / WT; "
        "for fraction-valued Q, the pp difference is 100 × ΔQ. "
        "A missing relative change means the WT denominator is zero.",
        "",
        "## Methods and interpretation",
        "",
        *[f"- {note}" for note in METHODS],
        f"- Functional-mask residues (PDB numbering): `{', '.join(map(str, mask_ids))}`.",
        "- H6 is included without selection or censoring. H3/H7 highlighting is "
        "presentational and is not a significance annotation.",
        "",
        "## Consistency checks and limitations",
        "",
        f"{len(checks)} comparisons with existing numerical tables; "
        f"**{sum(row[-1] == 'DISCREPANCY' for row in checks)} discrepancies** beyond printed rounding.",
        "See `consistency_checks.csv` for every source, tolerance and difference. "
        "Computed data are never replaced with expected or historical values.",
        *[f"- {message}" for message in WARNINGS],
        "",
        "No original p-values are retained, and no new inferential test is performed. "
        "In particular, local ΔQᵢ, helical differences and functional-mask RMSD "
        "differences must not be described as statistically significant from these plots.",
        "",
        "Source definitions: `scripts/09_analyze_matched_validation.tcl`, "
        "`scripts/12_analyze_hbonds_and_helices.tcl`; historical comparisons: "
        "`PRESENTAZIONE/supporto_tabelle/02_tabella_confronto_1vs1_WT_vs_Triplo.txt` "
        "and `03_tabella_hbonds_e_7_eliche_H1_H7.txt`. Original files are unchanged.",
        "",
        "Rendered output still requires visual inspection for overlap, clipping and readability.",
    ])
    header = ["metric", "label", "unit", "start_ns", "end_ns", "n_seeds",
              "wt_s1", "wt_s2", "wt_s3", "wt_mean", "wt_sample_sd_ddof1",
              "triple_s1", "triple_s2", "triple_s3", "triple_mean", "triple_sample_sd_ddof1",
              "delta_triple_minus_wt", "delta_unit", "relative_change_percent", "percentage_point_change"]
    path = OUT / "supporting_summary.csv"
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)
    ARTIFACTS.append(path)
    path = OUT / "supporting_summary.md"
    path.write_text("\n".join(markdown) + "\n", encoding="utf-8")
    ARTIFACTS.append(path)
    path = OUT / "consistency_checks.csv"
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["source", "system", "seed", "metric", "statistic", "computed", "reference",
                         "rounding_tolerance", "difference", "status"])
        writer.writerows(checks)
    ARTIFACTS.append(path)


def save_provenance(groups, checks, mask_ids):
    payload = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "python": platform.python_version(), "numpy": np.__version__, "matplotlib": matplotlib.__version__,
        "source_sha256": {path.as_posix(): hashlib.sha256(path.read_bytes()).hexdigest()
                          for path in sorted(SOURCES)},
        "configurations": {
            name: [{"seed_index": rep["index"],
                    **{key: value.as_posix() if isinstance(value, Path) else value
                       for key, value in rep["config"].items()}} for rep in groups[name]] for name in ORDER
        },
        "methods": METHODS, "functional_mask_residues": mask_ids,
        "regions": baseline.REGIONS, "region_alpha": baseline.REGION_ALPHA, "helices": HELICES,
        "system_colors": COLORS, "sample_sd_ddof": 1, "warnings": WARNINGS,
        "discrepancies": sum(row[-1] == "DISCREPANCY" for row in checks),
        "outputs": [path.as_posix() for path in ARTIFACTS], "pvalues_retained": False,
        "visual_validation": "pending user inspection",
    }
    path = OUT / "provenance.json"
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    ARTIFACTS.append(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check-only", action="store_true",
                        help="Check data, definitions and numerical agreement without writing outputs.")
    args = parser.parse_args()
    groups, mask_ids = load_inputs()
    values, profiles = calculate(groups)
    checks = consistency_checks(values, profiles)
    for name in ORDER:
        mask_stat = shared.summarize(values[name]["RMSD_mask3AAA"])
        print(f"[FINAL] {LABELS[name]} functional-mask RMSD: "
              f"{mask_stat['mean']:.6f} ± {mask_stat['sd']:.6f} Å.")
        print("[HELICES] " + LABELS[name] + ": " + "; ".join(
            f"{helix} {shared.summarize(values[name][key])['mean']:.3f} ± "
            f"{shared.summarize(values[name][key])['sd']:.3f}%"
            for (helix, _, _), key in zip(HELICES, HELICAL_KEYS)))
    if args.check_only:
        print("[CHECK ONLY] No figures, tables or metadata written.")
        return
    OUT.mkdir(parents=True, exist_ok=True)
    PDF_ARCHIVE.mkdir(parents=True, exist_ok=True)
    status_path = OUT / "run_status.json"
    status_path.write_text('{"status": "in_progress"}\n', encoding="utf-8")
    try:
        matched.plot_style()
        local_figure(groups, profiles)
        helical_figure(values)
        mask_figure(groups, values)
        require(sum(path.suffix == ".png" for path in ARTIFACTS) == 3, "Incomplete three-figure set.")
        save_tables(values, checks, mask_ids)
        save_provenance(groups, checks, mask_ids)
    except Exception as exc:
        status_path.write_text(json.dumps({"status": "error", "error": str(exc)}, indent=2) + "\n",
                               encoding="utf-8")
        raise
    status_path.write_text(json.dumps({
        "status": "three_figures_exported_visual_review_pending",
        "files": [path.as_posix() for path in ARTIFACTS],
    }, indent=2) + "\n", encoding="utf-8")
    print(f"[EXPORTED] Three PNG/PDF figures and CSV/Markdown summary: {OUT}")
    print(f"[ARCHIVE] Same three PDF figures: {PDF_ARCHIVE}")
    print("[PENDING] Visual inspection; no statistical-significance claims.")


if __name__ == "__main__":
    main()
