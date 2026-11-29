#!/usr/bin/env python3
"""Confronto WT–Triplo con tutti i seed disponibili, in una cartella nuova.

Fonti/metodi: multiseed_common.py e report generati.
Eseguire da BML/: python3 scripts/ale_multiseed/11_compare_wt_vs_triple_for_prof.py
"""

from multiseed_common import (
    BASIC_UNITS, FOLDX_REPORT, OUTPUT, Q_KEYS, RESIDS, TRIPLE, arguments,
    csv_number, describe, formatted, grouped_bars, label, load_basic, output_run,
    plot_delta, plot_profiles, plot_time, plt, profile_stats, read_foldx, report_header,
    save_pdf, window_stats, write_csv, write_profiles, write_provenance, write_tables,
    write_text,
)


def comparison_report(groups, directory):
    wt, triple = groups["WT"], groups[TRIPLE]
    lines = [
        report_header(groups),
        "\nWT VS TRIPLO — medie sui seed disponibili",
        "Delta = media Triplo − media WT, descrittivo: non test di significatività.",
        "Per Alpha_pct il delta e' espresso in punti percentuali.",
        f"{'Metrica [unita]':<40} {'WT':<29} {'Triplo':<29} Delta",
    ]
    rows = []
    for key, unit in BASIC_UNITS.items():
        left, right = window_stats(wt, key), window_stats(triple, key)
        delta = float(right["mean"] - left["mean"])
        lines.append(f"{key + ' [' + unit + ']':<40} "
                     f"{formatted(left):<29} {formatted(right):<29} {delta:+.4f}")
        rows.append([
            key, unit, "dimensionless" if unit == "dimensionless" else f"({unit})^2",
            left["n"], csv_number(left["mean"]), csv_number(left["sd"]),
            csv_number(left["variance"]), right["n"], csv_number(right["mean"]),
            csv_number(right["sd"]), csv_number(right["variance"]), csv_number(delta),
        ])
    lines.append("\nSiti chiave: Q_i della finestra finale e RMSF dell'intera traiettoria.")
    for key in ("Qi", "RMSF"):
        left, right = profile_stats(wt, key), profile_stats(triple, key)
        for resid in (37, 60, 68, 102, 103):
            i = int(resid - RESIDS[0])
            left_one = {name: value[i] if name != "n" else value for name, value in left.items()}
            right_one = {name: value[i] if name != "n" else value for name, value in right.items()}
            lines.append(f"  {key} resid {resid}: WT {formatted(left_one)}; "
                         f"Triplo {formatted(right_one)}")
    foldx = read_foldx()
    lines.append(f"\nFoldX: fonte separata {FOLDX_REPORT}; SD delle run BuildModel, non dei seed MD.")
    for name in groups:
        if name in foldx:
            mean, sd = foldx[name]
            lines.append(f"  {name}: ΔΔG {mean:.3f} ± {sd:.3f} kcal/mol"
                         + (" (zero di riferimento)" if name == "WT" else ""))
    return [
        write_text(directory / "00_TABELLA_CONFRONTO_WT_vs_TRIPLO.txt", "\n".join(lines) + "\n"),
        write_csv(directory / "confronto_medie.csv", [
            "metrica", "unita", "unita_varianza", "WT_n", "WT_media", "WT_sd_seed", "WT_varianza_seed",
            "Triplo_n", "Triplo_media", "Triplo_sd_seed", "Triplo_varianza_seed",
            "delta_medie_Triplo_meno_WT",
        ], rows),
    ]


def main():
    args = arguments("Confronto WT–Triplo multi-seed, con output separati.")
    directory = OUTPUT / "WT_vs_Triplo"

    def load():
        groups = load_basic(("WT", TRIPLE))
        if TRIPLE not in groups:
            raise ValueError("Nessuna analisi del Triplo disponibile: non sostituisco il Triplo con il WT.")
        return groups

    if args.check_only:
        describe(load())
        return

    with output_run(directory, "11") as artifacts:
        groups = load()
        describe(groups)
        artifacts.extend(write_tables(
            groups, directory, BASIC_UNITS, "statistiche_sistemi.txt"))
        artifacts.extend(comparison_report(groups, directory))
        artifacts.append(write_profiles(groups, directory))

        fig, axes = plt.subplots(2, 2, figsize=(15, 10), constrained_layout=True)
        fig.suptitle("WT vs Triplo — tutti i seed disponibili, media ± SD fra seed")
        plot_time(axes[0, 0], groups, "Q_all", "Q all–all", "A. Contatti nativi globali")
        plot_time(axes[0, 1], groups, "Q_phil_all", "Q hydrophilic–all", "B. Contatti nativi polari")
        grouped_bars(axes[1, 0], groups, ["Q_phil_all", "Q_all", "Q_phob_small"],
                     ["Hydrophilic–all", "All–all", "Hydrophobic–small"],
                     "Q medio nella finestra finale", "C. Classi chimiche")
        grouped_bars(axes[1, 1], groups, list(Q_KEYS[3:7]),
                     ["N-term\n1–27", "Repeat 1\n28–60", "Repeat 2\n61–93", "C-term\n94–118"],
                     "Q medio nella finestra finale", "D. Regioni strutturali")
        artifacts.append(save_pdf(
            fig, directory / "01_WT_vs_Triplo_Q_value_tempo_e_moduli.pdf",
            "Riferimento nativo: frame 0 del DCD, come nei dati dello script 09."))

        fig, axes = plt.subplots(2, 2, figsize=(15, 10), constrained_layout=True)
        fig.suptitle("WT vs Triplo — osservabili strutturali e dispersione fra seed")
        for ax, key, ylabel, title in (
            (axes[0, 0], "RMSD_BB", "RMSD backbone (Å)", "A. Backbone"),
            (axes[0, 1], "RMSD_mask3AAA", "RMSD maschera 3AAA (Å)", "B. Maschera funzionale"),
            (axes[1, 0], "Rgyr", "Raggio di girazione (Å)", "C. Compattezza"),
            (axes[1, 1], "SASA", "SASA (Å²)", "D. Esposizione al solvente"),
        ):
            plot_time(ax, groups, key, ylabel, title)
        artifacts.append(save_pdf(
            fig, directory / "02_WT_vs_Triplo_RMSD_Rgyr_SASA_3AAA.pdf",
            "Le bande descrivono la dispersione fra traiettorie, non la SD temporale dei frame."))

        fig, axes = plt.subplots(3, 1, figsize=(15, 12), sharex=True, constrained_layout=True)
        fig.suptitle("WT vs Triplo — profili per residuo e differenza descrittiva")
        plot_profiles(axes[0], groups, "Qi", "A. Qᵢ medio nella finestra finale")
        plot_delta(axes[1], groups["WT"], groups[TRIPLE])
        plot_profiles(axes[2], groups, "RMSF", "C. RMSF sull'intera traiettoria")
        axes[2].set_xlabel("Numero di residuo")
        artifacts.append(save_pdf(
            fig, directory / "03_WT_vs_Triplo_per_residuo_Qi_e_RMSF.pdf",
            "ΔQᵢ: differenza fra medie, senza inferenza statistica. "
            "RMSF: intera traiettoria, come calcolato nello script 09."))
        artifacts.append(write_provenance(
            groups, directory, "11_compare_wt_vs_triple_for_prof.py",
            extra_files=(FOLDX_REPORT,) if FOLDX_REPORT.is_file() else ()))
    print(f"[COMPLETO 11] Nuovo confronto in {directory}; pacchetto precedente invariato.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as exc:
        raise SystemExit(f"[ERRORE 11] {exc}") from exc
