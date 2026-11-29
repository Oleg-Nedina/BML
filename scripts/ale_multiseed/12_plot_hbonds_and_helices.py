#!/usr/bin/env python3
"""H-bond ed eliche: medie/SD fra seed e heatmap di occupazione alpha.

Fonti/metodi: multiseed_common.py e report generati.
Eseguire da BML/: python3 scripts/ale_multiseed/12_plot_hbonds_and_helices.py
"""

from multiseed_common import (
    COLORS, HELICES, HELIX_UNITS, OUTPUT, TRIPLE, alpha_occupancy, arguments,
    describe, grouped_bars, label, load_helices, metric_bars, output_run, plot_band,
    plot_time, plt, save_pdf, shade_final, write_provenance, write_tables,
)


def occupancy_panel(ax, group, title):
    rep = group["replicas"][0]
    times = rep["stride_frames"] * rep["config"]["frame_dt_ns"]
    step = times[1] - times[0]
    # Centri delle celle sui frame e sui residui effettivi, non medie dei codici 0/1/2.
    image = ax.imshow(
        alpha_occupancy(group).T, aspect="auto", origin="lower",
        interpolation="nearest", cmap="Purples", vmin=0, vmax=1,
        extent=(times[0] - step / 2, times[-1] + step / 2, 0.5, 118.5),
    )
    ax.set_xlim(times[0], times[-1])
    for boundary in (27.5, 60.5, 93.5):
        ax.axhline(boundary, color="gray", ls="--", lw=0.6)
    ax.set_yticks([(start + end) / 2 for _, start, end in HELICES])
    ax.set_yticklabels([f"{name} ({start}–{end})" for name, start, end in HELICES], fontsize=8)
    ax.set(xlabel="Tempo dal primo frame DCD (ns)", ylabel="Segmenti / residui",
           title=f"{title}\n{label(group)}")
    return image


def main():
    args = arguments("H-bond 3.5 Å / 30° ed eliche: media ± SD fra seed.")
    directory = OUTPUT / "helices_hbonds"
    if args.check_only:
        describe(load_helices())
        return

    with output_run(directory, "12") as artifacts:
        groups = load_helices()
        describe(groups)
        artifacts.extend(write_tables(
            groups, directory, HELIX_UNITS, "05_hbonds_and_helices_summary.txt"))

        fig, axes = plt.subplots(1, 3, figsize=(18, 6), constrained_layout=True)
        fig.suptitle("H-bond a 400 K — criterio 3,5 Å / 30°, media ± SD fra seed")
        plot_time(axes[0], groups, "HBonds35_protein", "H-bond proteici",
                  "A. Conteggio nel tempo")
        plot_time(axes[1], groups, "HBonds35_backbone", "H-bond backbone–backbone",
                  "B. Conteggio nel tempo")
        metric_bars(axes[2], groups, ["HBonds35_protein", "HBonds35_backbone"],
                    ["Proteina", "Backbone"], "H-bond medi", "C. Finestra finale")
        artifacts.append(save_pdf(
            fig, directory / "05_hbonds_comparison_WT_vs_Mutants.pdf",
            "Curve senza media mobile: la banda e' la SD fra seed allo stesso frame. "
            "H-bond backbone–backbone non significa esclusivamente H-bond elicoidali."))

        fig, axes = plt.subplots(2, 2, figsize=(18, 12), constrained_layout=True)
        fig.suptitle("Struttura secondaria ed eliche — aggregazione esplicita delle repliche")
        image = occupancy_panel(axes[0, 0], groups["WT"], "A. Occupazione α-elicoidale")
        if TRIPLE in groups:
            occupancy_panel(axes[0, 1], groups[TRIPLE], "B. Occupazione α-elicoidale")
        else:
            axes[0, 1].text(0.5, 0.5, "Dati del Triplo non disponibili",
                            transform=axes[0, 1].transAxes, ha="center")
            axes[0, 1].set_axis_off()
        fig.colorbar(image, ax=list(axes[0]), shrink=0.8,
                     label="Frazione dei seed in stato α (STRIDE H)",
                     ticks=[0, 0.25, 0.5, 0.75, 1])

        grouped_bars(
            axes[1, 0], groups, [f"{name}_alpha_pct" for name, _, _ in HELICES],
            [f"{name}\n{start}–{end}" for name, start, end in HELICES],
            "Residui α-elicoidali (%)", "C. Frazione α-elicoidale nella finestra finale")
        # Legenda sotto il pannello: non copre le barre e non collide con i nomi delle eliche.
        axes[1, 0].legend(loc="upper center", bbox_to_anchor=(0.5, -0.18),
                          fontsize=7.5, ncol=2)
        ax = axes[1, 1]
        shade_final(ax, groups)
        selected = ["WT"] + ([TRIPLE] if TRIPLE in groups else [])
        for name in selected:
            group = groups[name]
            for helix, linestyle in (("H6", "--"), ("H7", "-")):
                plot_band(ax, group["replicas"][0]["time_ns"],
                          [rep["series"][f"{helix}_end_to_end"] for rep in group["replicas"]],
                          COLORS[name], f"{label(group)} — {helix}", linestyle=linestyle)
        ax.set(xlabel="Tempo dal primo frame DCD (ns)", ylabel="Distanza Cα–Cα (Å)",
               title="D. Distanza end-to-end di H6 e H7")
        ax.legend(fontsize=7.5)
        artifacts.append(save_pdf(
            fig, directory / "06_alpha_helices_timeline_and_H1_H7_behavior.pdf",
            "Heatmap: media degli indicatori STRIDE H fra tutti i seed disponibili, "
            "non una traiettoria rappresentativa e non la media dei codici categorici. "
            "Una distanza end-to-end da sola non dimostra un meccanismo di unfolding."))
        artifacts.append(write_provenance(
            groups, directory, "12_plot_hbonds_and_helices.py"))
    print(f"[COMPLETO 12] Nuovi output in {directory}; originali invariati.")


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError) as exc:
        raise SystemExit(f"[ERRORE 12] {exc}") from exc
