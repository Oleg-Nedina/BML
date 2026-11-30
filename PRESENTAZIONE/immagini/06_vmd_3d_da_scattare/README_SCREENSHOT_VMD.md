# 📸 Screenshot 3D VMD da scattare e salvare in questa cartella

Tutti gli script VMD sono già pronti e aggiornati ai confini **Yang et al. (1998)** (`1–27`, `28–60`, `61–93`, `94–118`).
Dopo aver aperto ogni scena in VMD, orienta bene la proteina e salva da menu:
`File -> Render -> Snapshot` (oppure `TachyonInternal` per qualità massima) direttamente in:
`PRESENTAZIONE/immagini/06_vmd_3d_da_scattare/`

| # | Nome file consigliato | Comando da lanciare (da `BML/`) | Cosa mostrare nella foto |
| :-: | :--- | :--- | :--- |
| **1** | `01_2MYO_regioni_e_mask3AAA.png` | `vmd -e scripts/viz_01_structure_and_mask.tcl` | Le 4 regioni Yang 1998 + Triade `TRP 8, ASP 44, GLU 78` (opzionale: accendi `Surf` Rep 5 per la nuvola rossa dei 24 residui della Functional Mask) |
| **2** | `02_box_solvatato_TIP3P_NaCl.png` | `vmd -e scripts/viz_02_solvated_box.tcl` | Scatola periodica PBC con acqua `TIP3P` e ioni `Na+ / Cl-` (`0.15 M`) |
| **3** | `03_WT_400K_mappa_instabilita_Qi.png` | `vmd -e scripts/viz_03_wt_instability.tcl` | Mappa di calore 3D `<Q_i>` del WT a `400 K` (Rosso = regioni deboli / Blue = stabili) |
| **4** | `04_zoom_mutazioni_K37L_H68G_T103L.png` | `vmd -e scripts/viz_04_mutations_zoom.tcl` | Sovrapposizione WT (Rosso) vs siti mutati `LEU 37`, `GLY 68`, `LEU 103` + ponte H protetto `HIS 40 – SER 74` |
| **5** | `05_confronto_3D_WT_vs_Triplo_400K.png` | `vmd -e scripts/viz_06_wt_vs_triple_400K.tcl` | **Foto clou per le slide finali!** `WT` (Rosso trasparente, aperto a `2.5 ns`) vs `Triplo` (Viola solido, compatto) — opzionale una seconda foto con Rep 1 accese per evidenziare `H6` e `H7`! |
