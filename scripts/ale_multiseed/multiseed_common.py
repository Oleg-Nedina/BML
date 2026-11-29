"""Lettura e plotting multi-seed, senza modificare gli script originali.

Fonti: scripts/09_analyze_matched_validation.tcl,
scripts/12_analyze_hbonds_and_helices.tcl e plotter originali 10/11/12.
Statistica: numpy.var/std con axis=0, ddof=1; ogni seed e' un campione.
Fonte: https://numpy.org/doc/stable/reference/generated/numpy.var.html
Riassunti: ultimo 30% per seed; RMSF: intera traiettoria. Con n=1 SD non stimabile.
Metodi e limiti del confronto descrittivo sono riportati anche nei report generati.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import platform
import re
import textwrap
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


INPUT = Path("05_analysis")
OUTPUT = Path("06_presentation/ale_multiseed")
FOLDX_REPORT = Path("03_mutations/buildmodel_epistasis_report.txt")
ORDER = ("WT", "K37L", "T103L", "K37L_T103L", "K37L_H68G_T103L", "H68G")
TRIPLE = "K37L_H68G_T103L"
LABELS = {
    "WT": "WT (2MYO)",
    "K37L": "K37L",
    "T103L": "T103L",
    "K37L_T103L": "Doppio K37L+T103L",
    TRIPLE: "Triplo K37L+H68G+T103L",
    "H68G": "H68G",
}
SHORT_LABELS = {
    "WT": "WT", "K37L": "K37L", "T103L": "T103L",
    "K37L_T103L": "Doppio", TRIPLE: "Triplo", "H68G": "H68G",
}
COLORS = {
    "WT": "#d62728", "K37L": "#1f77b4", "T103L": "#ff7f0e",
    "K37L_T103L": "#2ca02c", TRIPLE: "#9467bd", "H68G": "#17becf",
}
# Numerazione e regioni gia' usate nello script 09 e verificate nel progetto.
RESIDS = np.arange(1, 119)
REGIONS = (
    ("N-term (1–27)", 1, 27, "#e8f4f8"),
    ("Repeat 1 (28–60)", 28, 60, "#fff2e6"),
    ("Repeat 2 (61–93)", 61, 93, "#eef8e8"),
    ("C-term (94–118)", 94, 118, "#f5eef8"),
)
HELICES = (
    ("H1", 3, 12), ("H2", 15, 23), ("H3", 39, 44), ("H4", 49, 57),
    ("H5", 71, 77), ("H6", 82, 89), ("H7", 112, 117),
)
Q_KEYS = (
    "Q_all", "Q_phil_all", "Q_phob_small", "Q_Nterm", "Q_Rep1",
    "Q_Rep2", "Q_Cterm", "Q_int12", "Q_int23", "Q_int34",
)
OBS_KEYS = ("RMSD_BB", "RMSD_mask3AAA", "Rgyr", "SASA", "Alpha_pct", "Alpha_residues")
OBS_SCALE = (1, 1, 1, 1, 100, 1)
BASIC_UNITS = {
    **{key: "dimensionless" for key in Q_KEYS},
    "RMSD_BB": "angstrom", "RMSD_mask3AAA": "angstrom", "Rgyr": "angstrom",
    "SASA": "angstrom^2", "Alpha_pct": "percent", "Alpha_residues": "residues",
    "HBonds_09": "bonds", "weak_scaffold": "residues", "critical_scaffold": "residues",
}
HELIX_UNITS = {"HBonds35_protein": "bonds", "HBonds35_backbone": "bonds"}
for _helix, _, _ in HELICES:
    HELIX_UNITS.update({
        f"{_helix}_alpha_pct": "percent",
        f"{_helix}_RMSD": "angstrom",
        f"{_helix}_end_to_end": "angstrom",
    })
UNCERTAINTY_NOTE = (
    "Media ± SD campionaria fra seed (ddof=1), non intervallo di confidenza. "
    "n=1: SD/varianza fra seed non stimabili; nessuna banda o barra d'errore MD."
)
LIMIT_NOTE = (
    "Confronto descrittivo: la finestra finale non dimostra da sola equilibrazione; "
    "verificare la comparabilità dei setup WT–mutanti."
)
plt.rcParams.update({"font.size": 10, "pdf.fonttype": 42, "axes.titleweight": "bold"})


def arguments(description):
    parser = argparse.ArgumentParser(description=description)
    parser.add_argument("--check-only", action="store_true",
                        help="Valida gli input senza creare report o grafici.")
    return parser.parse_args()


def check_root():
    if not Path("AGENTS.md").is_file() or not INPUT.is_dir():
        raise ValueError("Eseguire dalla cartella principale BML/, non dalla cartella scripts/.")


def summarize(values):
    """Media, SD e varianza sull'asse dei seed, mai sull'asse dei frame."""
    values = np.asarray(values, dtype=float)
    if values.ndim == 0 or values.shape[0] == 0 or not np.isfinite(values).all():
        raise ValueError("Servono campioni finiti con il seed come primo asse.")
    mean = np.mean(values, axis=0)
    variance = (np.var(values, axis=0, ddof=1) if len(values) > 1
                else np.full_like(mean, np.nan, dtype=float))
    return {"n": len(values), "mean": mean, "sd": np.sqrt(variance), "variance": variance}


def window_start(nframes):
    if nframes < 5:
        raise ValueError("Traiettoria troppo corta: meno di 5 frame.")
    # Stessa convenzione di indicizzazione degli script originali 09/12.
    return max(1, int(nframes * 0.70))


def validate_frames(table, frames, source):
    if table.shape[0] != len(frames) or not np.array_equal(table[:, 0], frames):
        raise ValueError(f"{source}: frame mancanti, duplicati o non allineati; dati incompleti.")


def validate_resids(ids, source):
    if not np.array_equal(ids, RESIDS):
        raise ValueError(f"{source}: servono esattamente i residui ordinati 1..118.")


def read_table(path, columns):
    try:
        table = np.loadtxt(path, comments="#", ndmin=2, encoding="utf-8-sig")
    except (OSError, ValueError) as exc:
        raise ValueError(f"Impossibile leggere {path}: {exc}") from exc
    if table.shape[1] != columns or not np.isfinite(table).all():
        raise ValueError(f"{path}: attese {columns} colonne finite, senza righe troncate.")
    return table


def require_nonempty(path):
    if not path.is_file() or path.stat().st_size == 0:
        raise ValueError(f"File mancante o vuoto: {path}. Completare l'analisi VMD.")


def read_config(name, index):
    basename = "wt" if name == "WT" else name
    path = Path("04_md_simulations") / name / f"{basename}_400K_seed{index}.conf"
    try:
        text = path.read_text(encoding="utf-8-sig")
    except OSError as exc:
        raise ValueError(f"Configurazione necessaria per ricostruire il tempo: {path}") from exc
    tokens = [line.split("#", 1)[0].split() for line in text.splitlines()]

    def scalar(key):
        rows = [row for row in tokens if row and row[0].lower() == key.lower()]
        if len(rows) != 1 or len(rows[0]) != 2:
            raise ValueError(f"{path}: atteso un unico parametro numerico '{key}'.")
        value = float(rows[0][1])
        if not np.isfinite(value) or value <= 0:
            raise ValueError(f"{path}: valore non valido per '{key}'.")
        return value

    dt = scalar("timestep")
    stride = scalar("dcdfreq")
    steps = scalar("run")
    seed = scalar("seed")
    if any(value != int(value) for value in (stride, steps, seed)):
        raise ValueError(f"{path}: dcdfreq, run e seed devono essere interi.")
    if int(steps) % int(stride):
        raise ValueError(f"{path}: run non multiplo di dcdfreq; verificare il campionamento.")
    temperature = [row for row in tokens
                   if len(row) == 3 and row[:2] == ["set", "temperature"]]
    if len(temperature) != 1 or float(temperature[0][2]) != 400:
        raise ValueError(f"{path}: questa versione richiede il protocollo a 400 K del progetto.")
    vectors = []
    for axis in (1, 2, 3):
        rows = [row for row in tokens if row and row[0].lower() == f"cellbasisvector{axis}"]
        if len(rows) != 1 or len(rows[0]) != 4:
            raise ValueError(f"{path}: cellBasisVector{axis} mancante o ambiguo.")
        vectors.append([float(x) for x in rows[0][1:]])
    if not np.isfinite(vectors).all() or np.linalg.det(vectors) <= 0:
        raise ValueError(f"{path}: cella iniziale non valida.")
    return {
        "path": path, "dt_fs": dt, "dcdfreq": int(stride), "steps": int(steps),
        "random_seed": int(seed), "nframes": int(steps) // int(stride) + 1,
        "frame_dt_ns": dt * stride * 1e-6, "cell_vectors": vectors,
    }


def discover_indices(root, name):
    indices = set()
    for path in root.glob(f"{name}_s*_*"):
        match = re.fullmatch(rf"{re.escape(name)}_s([1-9][0-9]*)_.+", path.name)
        if path.is_file() and match:
            indices.add(int(match[1]))
    return sorted(indices)


def read_qi(path):
    rows = []
    with path.open(encoding="utf-8-sig") as handle:
        header = handle.readline()
        if "Yang1998_Frame0_DCD" not in header:
            raise ValueError(f"{path}: riferimento non riconosciuto; verificare lo script 09.")
        for number, line in enumerate(handle, start=2):
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            parts = line.split()
            if len(parts) != 5:
                raise ValueError(f"{path}:{number}: riga Q_i incompleta.")
            rows.append((int(parts[0]), parts[1], int(parts[2]), float(parts[3]), int(parts[4])))
    ids = np.array([row[0] for row in rows])
    validate_resids(ids, path)
    contacts = np.array([row[2] for row in rows])
    qi = np.array([row[3] for row in rows])
    mask = np.array([row[4] for row in rows])
    if (not np.isfinite(qi).all() or np.any((qi < 0) | (qi > 1))
            or np.any(contacts < 0) or not np.isin(mask, [0, 1]).all()):
        raise ValueError(f"{path}: valori Q_i, contatti o maschera non validi.")
    return ids, tuple(row[1] for row in rows), contacts, qi, mask


def _replica_metadata(name, index):
    config = read_config(name, index)
    frames = np.arange(config["nframes"])
    window_start(len(frames))
    return {
        "index": index, "config": config, "frames": frames,
        "time_ns": frames * config["frame_dt_ns"], "start": window_start(len(frames)),
    }


def _finish_groups(groups):
    if "WT" not in groups or not {1, 2, 3}.issubset(
            {rep["index"] for rep in groups["WT"]["replicas"]}):
        raise ValueError("Servono i tre seed WT 1, 2 e 3 completi; non aggrego un WT parziale.")
    reference = groups["WT"]["replicas"][0]
    for group in groups.values():
        reps = group["replicas"]
        seeds = [rep["config"]["random_seed"] for rep in reps]
        if len(set(seeds)) != len(seeds):
            raise ValueError(f"{group['name']}: seed casuali duplicati, non repliche indipendenti.")
        for rep in reps:
            if not np.array_equal(rep["time_ns"], reference["time_ns"]):
                raise ValueError(f"{group['name']}: durata/campionamento diversi dal WT.")
        if "res_names" in reps[0]:
            for rep in reps[1:]:
                if (rep["res_names"] != reps[0]["res_names"]
                        or not np.array_equal(rep["mask"], reps[0]["mask"])):
                    raise ValueError(f"{group['name']}: sequenza/maschera non coerenti fra seed.")
    return groups


def load_basic(names=ORDER):
    check_root()
    groups = {}
    for name in names:
        reps = []
        for index in discover_indices(INPUT, name):
            rep = _replica_metadata(name, index)
            prefix = INPUT / f"{name}_s{index}"
            files = {suffix: Path(f"{prefix}_{suffix}") for suffix in (
                "q_time.dat", "observables.dat", "rmsf.dat", "q_per_residue.dat",
                "hbonds.dat", "hbonds_details.txt")}
            for path in files.values():
                require_nonempty(path)
            q = read_table(files["q_time.dat"], 11)
            obs = read_table(files["observables.dat"], 7)
            hb = read_table(files["hbonds.dat"], 2)
            rmsf = read_table(files["rmsf.dat"], 2)
            for table, source in ((q, files["q_time.dat"]), (obs, files["observables.dat"]),
                                  (hb, files["hbonds.dat"])):
                validate_frames(table, rep["frames"], source)
            validate_resids(rmsf[:, 0], files["rmsf.dat"])
            if (np.any((q[:, 1:] < 0) | (q[:, 1:] > 1))
                    or not np.allclose(q[0, 1:], 1.0, atol=0.0001, rtol=0)):
                raise ValueError(f"{files['q_time.dat']}: Q fuori intervallo o Q(0) diverso da 1.")
            if (np.any(obs[:, 1:] < 0) or np.any(obs[:, 5] > 1)
                    or np.any(hb[:, 1] < 0) or np.any(rmsf[:, 1] < 0)):
                raise ValueError(f"{prefix}: osservabili non fisicamente ammissibili.")
            ids, names_res, contacts, qi, mask = read_qi(files["q_per_residue.dat"])
            scaffold = (mask == 0) & (ids > 3) & (ids < 116) & (contacts >= 30)
            series = {key: q[:, col] for col, key in enumerate(Q_KEYS, start=1)}
            series.update({key: obs[:, col] * scale
                           for col, (key, scale) in enumerate(zip(OBS_KEYS, OBS_SCALE), start=1)})
            series["HBonds_09"] = hb[:, 1]
            rep.update({
                "files": list(files.values()), "series": series,
                "profiles": {"Qi": qi, "RMSF": rmsf[:, 1]},
                "res_names": names_res, "mask": mask, "res_ids": ids,
                "counts": {
                    "weak_scaffold": int(np.sum(scaffold & (qi < 0.75))),
                    "critical_scaffold": int(np.sum(scaffold & (qi < 0.60))),
                },
            })
            reps.append(rep)
        if reps:
            groups[name] = {"name": name, "replicas": reps}
    return _finish_groups(groups)


def validate_stride(table, frames, source):
    validate_frames(table, frames[::2], source)
    if not np.isin(table[:, 1:], [0, 1, 2]).all():
        raise ValueError(f"{source}: codici STRIDE diversi da 0, 1, 2.")


def load_helices(names=ORDER):
    check_root()
    root = INPUT / "helices_hbonds"
    groups = {}
    for name in names:
        reps = []
        for index in discover_indices(root, name):
            rep = _replica_metadata(name, index)
            prefix = root / f"{name}_s{index}"
            files = {suffix: Path(f"{prefix}_{suffix}") for suffix in (
                "hbonds35_prot.dat", "hbonds35_bb.dat", "hbonds35_prot_details.txt",
                "helices_geom.dat", "stride_matrix.dat")}
            for path in files.values():
                require_nonempty(path)
            protein = read_table(files["hbonds35_prot.dat"], 2)
            backbone = read_table(files["hbonds35_bb.dat"], 2)
            geom = read_table(files["helices_geom.dat"], 22)
            stride = read_table(files["stride_matrix.dat"], 119)
            for table, suffix in ((protein, "hbonds35_prot.dat"), (backbone, "hbonds35_bb.dat"),
                                  (geom, "helices_geom.dat")):
                validate_frames(table, rep["frames"], files[suffix])
            validate_stride(stride, rep["frames"], files["stride_matrix.dat"])
            fractions = geom[:, 1::3]
            if (np.any((fractions < 0) | (fractions > 1)) or np.any(geom[:, 2::3] < 0)
                    or np.any(geom[:, 3::3] <= 0)
                    or np.any(protein[:, 1] < 0) or np.any(backbone[:, 1] < 0)):
                raise ValueError(f"{prefix}: geometrie o conteggi non validi.")
            series = {"HBonds35_protein": protein[:, 1], "HBonds35_backbone": backbone[:, 1]}
            for i, (helix, _, _) in enumerate(HELICES):
                series.update({
                    f"{helix}_alpha_pct": geom[:, 1 + i * 3] * 100,
                    f"{helix}_RMSD": geom[:, 2 + i * 3],
                    f"{helix}_end_to_end": geom[:, 3 + i * 3],
                })
            rep.update({"files": list(files.values()), "series": series, "counts": {},
                        "stride": stride[:, 1:], "stride_frames": stride[:, 0]})
            reps.append(rep)
        if reps:
            groups[name] = {"name": name, "replicas": reps}
    return _finish_groups(groups)


def label(group, short=False):
    names = SHORT_LABELS if short else LABELS
    separator = "\n" if short else " "
    return f"{names[group['name']]}{separator}(n={len(group['replicas'])})"


def window_values(group, key):
    return np.array([
        rep["counts"][key] if key in rep["counts"]
        else np.mean(rep["series"][key][rep["start"]:])
        for rep in group["replicas"]
    ])


def window_stats(group, key):
    return summarize(window_values(group, key))


def series_stats(group, key):
    return summarize([rep["series"][key] for rep in group["replicas"]])


def profile_stats(group, key):
    return summarize([rep["profiles"][key] for rep in group["replicas"]])


def alpha_occupancy(group):
    # Media di indicatori H, NON media dei codici categorici 0/1/2.
    return np.mean([rep["stride"] == 2 for rep in group["replicas"]], axis=0)


def describe(groups):
    for group in groups.values():
        reps = group["replicas"]
        seeds = ", ".join(f"s{rep['index']}={rep['config']['random_seed']}" for rep in reps)
        print(f"[OK INPUT] {label(group)}: {len(reps[0]['frames'])} frame; {seeds}")
    if any(len(group["replicas"]) == 1 for group in groups.values()):
        print("[NOTA] n=1: nessuna stima di SD/varianza fra seed.")


def safe_output_path(path):
    path = Path(path)
    if (path.is_absolute() or ".." in path.parts
            or path.parts[:len(OUTPUT.parts)] != OUTPUT.parts):
        raise ValueError(f"Output non consentito fuori dalla nuova cartella: {path}")
    return path


def write_text(path, text):
    path = safe_output_path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text, encoding="utf-8")
    return path


@contextmanager
def output_run(directory, name):
    status = safe_output_path(directory / f"stato_{name}.json")
    started = datetime.now(timezone.utc).isoformat()
    write_text(status, json.dumps({"stato": "in_corso", "avvio_UTC": started}, indent=2))
    artifacts = []
    try:
        yield artifacts
    except Exception as exc:
        write_text(status, json.dumps({"stato": "errore", "avvio_UTC": started,
                                      "errore": str(exc)}, ensure_ascii=False, indent=2))
        raise
    else:
        write_text(status, json.dumps({
            "stato": "completo", "avvio_UTC": started,
            "fine_UTC": datetime.now(timezone.utc).isoformat(),
            "file": [path.as_posix() for path in artifacts],
        }, ensure_ascii=False, indent=2))


def csv_number(value):
    return f"{float(value):.10g}" if np.isfinite(value) else ""


def write_csv(path, header, rows):
    path = safe_output_path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        writer.writerows(rows)
    return path


def formatted(stat, digits=3):
    mean = f"{float(stat['mean']):.{digits}f}"
    return (f"{mean} ± {float(stat['sd']):.{digits}f}" if stat["n"] > 1
            else f"{mean} (SD NA; n=1)")


def report_header(groups):
    lines = [
        "CONFRONTO DESCRITTIVO MD A 400 K — VERSIONE ALE MULTI-SEED",
        UNCERTAINTY_NOTE,
        "Varianza campionaria = SD²; disponibile nei CSV. Campo vuoto = non stimabile.",
        "Barre riassuntive: prima media temporale di ogni seed, poi statistica fra seed.",
        LIMIT_NOTE,
        "RMSF (se presente): intera traiettoria, come nello script 09; non solo ultimo 30%.",
        "H-bond 09 e H-bond 12 hanno criteri distinti: non confonderne i conteggi.",
        "",
    ]
    cells = []
    for group in groups.values():
        rep = group["replicas"][0]
        start, end = rep["time_ns"][rep["start"]], rep["time_ns"][-1]
        lines.append(f"{label(group)}: finestra finale {start:.6g}–{end:.6g} ns; "
                     f"seed {[r['index'] for r in group['replicas']]}")
        for item in group["replicas"]:
            cell = item["config"]["cell_vectors"]
            cells.append(np.asarray(cell))
            lines.append(f"  s{item['index']}, RNG {item['config']['random_seed']}: "
                         f"config {item['config']['path'].as_posix()}; vettori cella {cell}")
    if any(not np.allclose(cell, cells[0], rtol=0, atol=1e-9) for cell in cells[1:]):
        lines.append("ATTENZIONE: le configurazioni lette hanno celle iniziali diverse.")
    return "\n".join(lines) + "\n"


def write_tables(groups, directory, units, report_name):
    summary_rows, replica_rows = [], []
    text = [report_header(groups)]
    for group in groups.values():
        text.append(f"\n{label(group)}")
        for key, unit in units.items():
            values = window_values(group, key)
            stat = summarize(values)
            text.append(f"  {key:<25} {formatted(stat):<30} [{unit}]")
            summary_rows.append([
                group["name"], key, unit,
                "dimensionless" if unit == "dimensionless" else f"({unit})^2", len(values),
                csv_number(stat["mean"]), csv_number(stat["sd"]), csv_number(stat["variance"]),
            ])
            for rep, value in zip(group["replicas"], values):
                replica_rows.append([
                    group["name"], rep["index"], rep["config"]["random_seed"], key, unit,
                    csv_number(rep["time_ns"][rep["start"]]), csv_number(rep["time_ns"][-1]),
                    csv_number(value),
                ])
    return [
        write_text(directory / report_name, "\n".join(text) + "\n"),
        write_csv(directory / "statistiche_finestra.csv",
                  ["sistema", "metrica", "unita", "unita_varianza",
                   "n_seed", "media", "sd_seed", "varianza_seed"],
                  summary_rows),
        write_csv(directory / "medie_per_seed.csv",
                  ["sistema", "indice_seed", "seed_RNG", "metrica", "unita",
                   "inizio_finestra_ns", "fine_finestra_ns", "media_seed"], replica_rows),
    ]


def write_profiles(groups, directory):
    rows = []
    for group in groups.values():
        qi, rmsf = profile_stats(group, "Qi"), profile_stats(group, "RMSF")
        reference = group["replicas"][0]
        for i, resid in enumerate(RESIDS):
            rows.append([
                group["name"], len(group["replicas"]), int(resid), reference["res_names"][i],
                int(reference["mask"][i]),
                *[csv_number(stat[key][i]) for stat in (qi, rmsf)
                  for key in ("mean", "sd", "variance")],
            ])
    return write_csv(directory / "statistiche_per_residuo.csv", [
        "sistema", "n_seed", "resid", "resname", "functional_mask",
        "Qi_media", "Qi_sd_seed", "Qi_varianza_seed",
        "RMSF_intera_traj_media_A", "RMSF_sd_seed_A", "RMSF_varianza_seed_A2",
    ], rows)


def write_provenance(groups, directory, script_name, extra_files=()):
    paths = {Path("scripts/ale_multiseed/multiseed_common.py"),
             Path(f"scripts/ale_multiseed/{script_name}"), *extra_files}
    for group in groups.values():
        for rep in group["replicas"]:
            paths.update(rep["files"])
            paths.add(rep["config"]["path"])
    hashes = {path.as_posix(): hashlib.sha256(path.read_bytes()).hexdigest()
              for path in sorted(paths) if path.is_file()}
    payload = {
        "script": script_name, "data_UTC": datetime.now(timezone.utc).isoformat(),
        "python": platform.python_version(), "numpy": np.__version__,
        "matplotlib": matplotlib.__version__, "SD_ddof": 1,
        "n_1": "SD e varianza fra seed non stimabili; nessun fallback alla SD temporale",
        "fonti_SHA256": hashes,
    }
    return write_text(directory / "provenienza.json",
                      json.dumps(payload, ensure_ascii=False, indent=2) + "\n")


def read_foldx():
    if not FOLDX_REPORT.is_file():
        return {}
    values = {"WT": (0.0, 0.0)}  # Zero per definizione del riferimento ΔΔG, non misura MD.
    pattern = re.compile(
        r"^\s*\d+\s+(\S+)\s+(?:Single|Double|Triple)\s+"
        r"([+-]?\d+(?:\.\d+)?)\s+±\s+(\d+(?:\.\d+)?)"
    )
    for line in FOLDX_REPORT.read_text(encoding="utf-8-sig").splitlines():
        match = pattern.match(line)
        if match:
            values[match[1].replace("+", "_")] = (float(match[2]), float(match[3]))
    return values


def shade_final(ax, groups):
    rep = next(iter(groups.values()))["replicas"][0]
    ax.axvspan(rep["time_ns"][rep["start"]], rep["time_ns"][-1],
               color="#fff2cc", alpha=0.45, zorder=0)


def plot_band(ax, x, values, color, text, linestyle="-"):
    stat = summarize(values)
    ax.plot(x, stat["mean"], color=color, lw=1.6, ls=linestyle, label=text)
    if stat["n"] > 1:
        ax.fill_between(x, stat["mean"] - stat["sd"], stat["mean"] + stat["sd"],
                        color=color, alpha=0.18, linewidth=0)
    ax.grid(True, linestyle=":", alpha=0.4)
    ax.margins(x=0.01, y=0.08)
    return stat


def plot_time(ax, groups, key, ylabel, title):
    shade_final(ax, groups)
    for group in groups.values():
        plot_band(ax, group["replicas"][0]["time_ns"],
                  [rep["series"][key] for rep in group["replicas"]],
                  COLORS[group["name"]], label(group))
    ax.set(xlabel="Tempo dal primo frame DCD (ns)", ylabel=ylabel, title=title)
    ax.legend(fontsize=7.5)


def grouped_bars(ax, groups, keys, ticklabels, ylabel, title):
    x = np.arange(len(keys))
    width = 0.8 / len(groups)
    statistics = []
    for i, group in enumerate(groups.values()):
        stat = summarize(np.column_stack([window_values(group, key) for key in keys]))
        statistics.append(stat)
        offset = (i - (len(groups) - 1) / 2) * width
        ax.bar(x + offset, stat["mean"], width=width * 0.9,
               yerr=stat["sd"] if stat["n"] > 1 else None, capsize=3,
               color=COLORS[group["name"]], label=label(group), edgecolor="black", linewidth=0.4)
    ax.set_xticks(x)
    ax.set_xticklabels(ticklabels)
    ax.set(ylabel=ylabel, title=title)
    bar_limits(ax, statistics)
    ax.grid(True, axis="y", linestyle=":", alpha=0.4)
    ax.legend(fontsize=7.5)


def metric_bars(ax, groups, keys, metric_labels, ylabel, title):
    x = np.arange(len(groups))
    width = 0.8 / len(keys)
    metric_colors = ("#4c72b0", "#55a868", "#dd8452")
    statistics = []
    for i, group in enumerate(groups.values()):
        for j, (key, text) in enumerate(zip(keys, metric_labels)):
            stat = window_stats(group, key)
            statistics.append(stat)
            ax.bar(i + (j - (len(keys) - 1) / 2) * width, float(stat["mean"]),
                   width=width * 0.9, yerr=float(stat["sd"]) if stat["n"] > 1 else None,
                   capsize=3, color=metric_colors[j % len(metric_colors)],
                   edgecolor="black", linewidth=0.4, label=text if i == 0 else None)
    ax.set_xticks(x)
    ax.set_xticklabels([label(group, short=True) for group in groups.values()], fontsize=9)
    ax.set(ylabel=ylabel, title=title)
    bar_limits(ax, statistics)
    ax.grid(True, axis="y", linestyle=":", alpha=0.4)
    ax.legend(fontsize=8)


def bar_limits(ax, statistics):
    """Comprende barre e SD intere; non taglia i valori a un massimo prefissato."""
    lower, upper = 0.0, 0.0
    for stat in statistics:
        error = stat["sd"] if stat["n"] > 1 else np.zeros_like(stat["mean"])
        lower = min(lower, float(np.min(stat["mean"] - error)))
        upper = max(upper, float(np.max(stat["mean"] + error)))
    padding = (upper - lower) * 0.14 if upper > lower else 1.0
    ax.set_ylim(lower - padding if lower < 0 else 0, upper + padding)


def shade_regions(ax):
    for _, start, end, color in REGIONS:
        ax.axvspan(start - 0.5, end + 0.5, color=color, alpha=0.4, zorder=0)
        if end < RESIDS[-1]:
            ax.axvline(end + 0.5, color="gray", ls="--", lw=0.6)
    ax.set_xlim(0.5, RESIDS[-1] + 0.5)


def plot_profiles(ax, groups, key, title):
    shade_regions(ax)
    for group in groups.values():
        plot_band(ax, RESIDS, [rep["profiles"][key] for rep in group["replicas"]],
                  COLORS[group["name"]], label(group))
    ax.set(title=title, ylabel=r"$\langle Q_i\rangle$" if key == "Qi" else "RMSF Cα (Å)")
    if key == "Qi":
        ax.axhline(0.60, color="gray", ls=":", lw=1)
    ax.legend(fontsize=7.5, ncol=2)


def plot_delta(ax, wt, target):
    shade_regions(ax)
    delta = profile_stats(target, "Qi")["mean"] - profile_stats(wt, "Qi")["mean"]
    ax.bar(RESIDS, delta, color=np.where(delta >= 0, "#2ca02c", "#d62728"),
           width=0.85, label=f"{label(target)} − {label(wt)}")
    ax.axhline(0, color="black", lw=0.8)
    ax.set(title="Differenza descrittiva delle medie Qᵢ (nessun test di significatività)",
           ylabel=r"$\Delta\langle Q_i\rangle$")
    ax.grid(True, axis="y", linestyle=":", alpha=0.4)
    ax.margins(y=0.15)
    ax.legend(fontsize=7.5)


def save_pdf(fig, path, note=""):
    path = safe_output_path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    caption = UNCERTAINTY_NOTE + " " + note
    fig.text(0.01, -0.025, textwrap.fill(caption, 175), fontsize=8, va="top")
    fig.savefig(path, format="pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"[OK PDF] {path}")
    return path
