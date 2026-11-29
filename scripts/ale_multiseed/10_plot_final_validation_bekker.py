#!/usr/bin/env python3
"""Versione separata del plotter 10: media ± SD fra seed, output nuovi.

Fonti/metodi: multiseed_common.py nella stessa cartella e report generati.
Eseguire da BML/: python3 scripts/ale_multiseed/10_plot_final_validation_bekker.py
"""

from multiseed_common import (
    BASIC_UNITS, COLORS, FOLDX_REPORT, LABELS, LIMIT_NOTE, OUTPUT, Q_KEYS, TRIPLE,
    arguments, describe, formatted, grouped_bars, label, load_basic, metric_bars,
    output_run, plot_delta, plot_profiles, plot_time, plt, read_foldx, save_pdf,
    window_stats, write_csv, write_profiles, write_provenance, write_tables, write_text,
)


def main():
    args = arguments("Confronto MD descrittivo multi-seed, senza sovrascrivere gli originali.")
    if args.check_only:
        describe(load_basic())
        return

    with output_run(OUTPUT, "10") as artifacts:
        groups = load_basic()
        describe(groups)
        artifacts.extend(write_tables(
            groups, OUTPUT, BASIC_UNITS, "bekker_table2_and_epistasis_report.txt"))
        artifacts.append(write_profiles(groups, OUTPUT))

        fig, axes = plt.subplots(2, 2, figsize=(16, 10), constrained_layout=True)
        fig.suptitle("Confronto descrittivo MD a 400 K — repliche disponibili e SD fra seed")
        plot_time(axes[0, 0], groups, "Q_phil_all", "Q hydrophilic–all",
                  "A. Contatti nativi polari: media ± SD")
        plot_time(axes[0, 1], groups, "Q_all", "Q all–all",
                  "B. Contatti nativi globali: media ± SD")
        grouped_bars(axes[1, 0], groups, ["Q_phil_all", "Q_all", "Q_phob_small"],
                     ["Hydrophilic–all", "All–all", "Hydrophobic–small"],
                     "Q medio nella finestra finale", "C. Classi chimiche")
        grouped_bars(axes[1, 1], groups, list(Q_KEYS[3:7]),
                     ["N-term\n1–27", "Repeat 1\n28–60", "Repeat 2\n61–93", "C-term\n94–118"],
                     "Q medio nella finestra finale", "D. Regioni strutturali")
        artifacts.append(save_pdf(
            fig, OUTPUT / "fig9_matched_q_time_and_repeats.pdf", LIMIT_NOTE))

        fig, axes = plt.subplots(3, 1, figsize=(16, 12), sharex=True, constrained_layout=True)
        fig.suptitle("Profili per residuo — medie e dispersione fra seed")
        plot_profiles(axes[0], groups, "Qi", "A. Qᵢ medio nella finestra finale")
        targets = [name for name in (TRIPLE, "K37L_T103L", "K37L", "T103L")
                   if name in groups]
        if targets:
            plot_delta(axes[1], groups["WT"], groups[targets[0]])
        else:
            axes[1].text(0.5, 0.5, "Nessun mutante disponibile per ΔQᵢ",
                         transform=axes[1].transAxes, ha="center")
            axes[1].set_title("B. Differenza rispetto al WT non disponibile")
        plot_profiles(axes[2], groups, "RMSF", "C. RMSF sull'intera traiettoria, non solo ultimo 30%")
        axes[2].set_xlabel("Numero di residuo")
        artifacts.append(save_pdf(
            fig, OUTPUT / "fig10_per_residue_delta_qi_and_rmsf.pdf",
            "ΔQᵢ è una differenza descrittiva fra medie, non una prova di stabilizzazione. "
            "RMSF ereditato dallo script 09: intera traiettoria."))

        foldx = read_foldx()
        fig, axes = plt.subplots(2, 2, figsize=(16, 10), constrained_layout=True)
        fig.suptitle("Sintesi MD — statistiche fra seed, senza conclusioni preimpostate")
        metric_bars(axes[0, 0], groups, ["RMSD_BB", "RMSD_mask3AAA"],
                    ["Backbone", "Maschera 3AAA"], "RMSD medio (Å)", "A. RMSD nella finestra finale")
        metric_bars(axes[0, 1], groups, ["SASA"], ["SASA"], "SASA media (Å²)",
                    "B. Esposizione al solvente nella finestra finale")
        # La metrica e' davvero Q_i < 0.60; nessun conteggio <0.75 sotto etichetta <0.60.
        metric_bars(axes[1, 0], groups, ["critical_scaffold"], ["Qᵢ < 0,60"],
                    "Numero medio di residui critici", "C. Scaffold: Qᵢ < 0,60")
        ax = axes[1, 1]
        foldx_rows = []
        for name, group in groups.items():
            if name not in foldx:
                continue
            ddg, ddg_sd = foldx[name]
            stat = window_stats(group, "Q_all")
            ax.errorbar(ddg, float(stat["mean"]), xerr=ddg_sd,
                        yerr=float(stat["sd"]) if stat["n"] > 1 else None,
                        fmt="o", ms=7, capsize=3, color=COLORS[name], label=label(group))
            foldx_rows.append([name, ddg, ddg_sd, FOLDX_REPORT.as_posix()])
        if not foldx_rows:
            ax.text(0.5, 0.5, "Report FoldX non disponibile", transform=ax.transAxes, ha="center")
        else:
            ax.legend(fontsize=7.5)
        ax.set(xlabel="ΔΔG FoldX (kcal/mol)", ylabel="Q all–all medio",
               title="D. FoldX e MD: confronto descrittivo")
        ax.grid(True, linestyle=":", alpha=0.4)
        ax.invert_xaxis()
        artifacts.append(save_pdf(
            fig, OUTPUT / "fig11_epistatic_cycle_and_observables.pdf",
            "Pannello D: barre orizzontali = SD FoldX dal report; verticali = SD fra seed MD "
            "solo se n≥2. WT ΔΔG=0 per definizione del riferimento. "
            "Il nome storico del PDF non implica un test di epistasi dinamica."))
        artifacts.append(write_csv(
            OUTPUT / "fonte_FoldX.csv",
            ["sistema", "ddG_kcal_mol", "sd_FoldX_kcal_mol", "fonte"], foldx_rows))
        # Nota numerica derivata dai dati, non una frase fissa 'da 41 a 23'.
        counts = ["Residui critici Q_i < 0.60, media ± SD fra seed:"]
        counts.extend(f"{LABELS[name]}: {formatted(window_stats(group, 'critical_scaffold'))}"
                      for name, group in groups.items())
        artifacts.append(write_text(OUTPUT / "conteggi_critici.txt", "\n".join(counts) + "\n"))
        artifacts.append(write_provenance(
            groups, OUTPUT, "10_plot_final_validation_bekker.py",
            extra_files=(FOLDX_REPORT,) if FOLDX_REPORT.is_file() else ()))
    print(f"[COMPLETO 10] Nuovi output in {OUTPUT}; originali invariati.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as exc:
        raise SystemExit(f"[ERRORE 10] {exc}") from exc
