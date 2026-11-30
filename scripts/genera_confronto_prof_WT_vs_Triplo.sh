#!/usr/bin/env bash
# ==============================================================================
# genera_confronto_prof_WT_vs_Triplo.sh
# Pipeline completa post-MD in UN SOLO COMANDO per generare TUTTE le analisi,
# tabelle (μ ± σ inter-seed + Welch p-value) e grafici (PDF + PNG) del triplicato!
#
# Esegue in ordine:
#   1. VMD: scripts/09_analyze_matched_validation.tcl  (Q Yang 1998, RMSD, RMSF — con cache)
#   2. VMD: scripts/12_analyze_hbonds_and_helices.tcl  (H-Bonds 3.5Å/30°, H1–H7 — con cache)
#   3. Python: scripts/10_plot_single_runs_400K.py     (05_analysis/single_runs/<VAR>/)
#   4. Python: scripts/10_plot_final_validation_bekker.py (Bekker Table II + fig9..11)
#   5. Python: scripts/11_compare_wt_vs_triple_for_prof.py (1-vs-1 WT vs Triplo μ ± σ)
#   6. Python: scripts/12_plot_hbonds_and_helices.py   (H-Bonds + 7 α-eliche H1–H7 μ ± σ)
#   7. Copia file di supporto nella cartella 06_presentation/presentazione_prof_WT_vs_Triplo/
#
# Uso dalla cartella BML/:
#   bash scripts/genera_confronto_prof_WT_vs_Triplo.sh
# ==============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BML_ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
cd "$BML_ROOT"

OUT_DIR="06_presentation/presentazione_prof_WT_vs_Triplo"
mkdir -p "$OUT_DIR"

echo "=========================================================================="
echo " 1/5 — Analisi VMD Multi-Seed (Q Yang 1998 + RMSD + RMSF, cache attiva)..."
echo "=========================================================================="
vmd -dispdev text -e scripts/09_analyze_matched_validation.tcl

echo "=========================================================================="
echo " 2/5 — Analisi VMD Multi-Seed (H-Bonds 3.5Å/30° + 7 Alfa-Eliche H1–H7)..."
echo "=========================================================================="
vmd -dispdev text -e scripts/12_analyze_hbonds_and_helices.tcl

echo "=========================================================================="
echo " 3/5 — Rigenerazione plot individuali multi-seed & Bekker Table II..."
echo "=========================================================================="
python3 scripts/10_plot_single_runs_400K.py
python3 scripts/10_plot_final_validation_bekker.py

echo "=========================================================================="
echo " 4/5 — Rigenerazione pacchetto 1-vs-1 WT vs Triplo + H-Bonds & Eliche..."
echo "=========================================================================="
python3 scripts/11_compare_wt_vs_triple_for_prof.py
python3 scripts/12_plot_hbonds_and_helices.py

echo "=========================================================================="
echo " 5/5 — Copia file di supporto in $OUT_DIR/"
echo "=========================================================================="
[[ -f "06_presentation/fig8b_buildmodel_singles_doubles_epistasis.pdf" ]] && \
    cp "06_presentation/fig8b_buildmodel_singles_doubles_epistasis.pdf" "$OUT_DIR/04_FoldX_BuildModel_singoli_doppi_triplo.pdf"
[[ -f "spiegazione_sintetica.md" ]] && \
    cp "spiegazione_sintetica.md" "$OUT_DIR/spiegazione_sintetica.md"

echo ""
cat "05_analysis/bekker_table2_and_epistasis_report.txt"
echo ""
cat "$OUT_DIR/00_TABELLA_CONFRONTO_WT_vs_TRIPLO.txt"
echo ""
cat "$OUT_DIR/05_hbonds_and_helices_summary.txt"
echo ""
echo ">>> PIPELINE COMPLETA MULTI-SEED TERMINATA! Controlla: $OUT_DIR/"
ls -lh "$OUT_DIR/"
