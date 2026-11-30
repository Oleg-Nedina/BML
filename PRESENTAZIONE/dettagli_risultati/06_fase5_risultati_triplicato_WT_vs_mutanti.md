# 06 — Fase 5 (Roadmap): Risultati Completi del Triplicato (`n = 3`) — 5 Sistemi & Focus `WT` vs `Triplo`

*(Materiale di dettaglio per il Blocco 7 di [`scaletta_presentazione.md`](file:///home/olly/UNI/BioMolEng2026/laboratorio/BML/PRESENTAZIONE/scaletta_presentazione.md))*

---

## 1. Confronto Unificato tra Tutti e 5 i Sistemi (`n = 3` seeds, `1.75–2.50 ns` a `400 K`)

| Sistema (`n = 3`) | $\Delta\Delta G_{\text{FoldX}}$ | **`Q: phil-all`** ($r=0.84$) | **`Q: all-all`** ($r=0.79$) | **`Q_Rep1`** (28–60) | **`RMSD_BB`** (Å) | **`3AAA Mask`** (Å) | **`% α-Helix`** | **Critici (`<0.60`)** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **WT (`2MYO`)** | `+0.00` | `0.7349 ± 0.0019` | `0.7563 ± 0.0036` | `0.665 ± 0.026` | `4.70 ± 0.88` | `5.28 ± 1.57` | `49.1 ± 1.4%` | `19.7 ± 0.6` |
| **`K37L`** (Rep1) | `-2.44` | `0.7506 ± 0.0068` (`p=0.049*`) | `0.7753 ± 0.0092` (`p=0.055†`) | **`0.724 ± 0.012`** (`p=0.041*`) | `4.44 ± 0.87` | `4.75 ± 0.74` | `53.2 ± 0.1%` | `14.3 ± 4.9` |
| **`T103L`** (C-term) | `-1.15` | `0.7432 ± 0.0043` (`p=0.063†`) | `0.7675 ± 0.0044` (`p=0.029*`) | `0.699 ± 0.011` | `4.12 ± 0.54` | `4.34 ± 1.14` | `51.8 ± 1.0%` | `16.7 ± 1.5` |
| **`K37L+T103L`** (Doppio) | `-3.65` | `0.7627 ± 0.0148` (`p=0.080†`) | `0.7828 ± 0.0152` (`p=0.087†`) | `0.721 ± 0.025` | `4.30 ± 1.92` | `4.30 ± 2.23` | `52.2 ± 6.8%` | `14.7 ± 4.2` |
| **`K37L+H68G+T103L`** (**Triplo**) | **`-5.03`** | **`0.7557 ± 0.0029` (`p=0.0011**`)** | **`0.7777 ± 0.0011` (`p=0.0059**`)** | **`0.713 ± 0.011` (`p=0.066†`)** | **`3.84 ± 0.47`** | **`4.02 ± 0.99`** | **`54.8 ± 3.9%`** | **`13.7 ± 2.5` (`p=0.048*`)** |

### Perché il **Triplo (`K37L+H68G+T103L`)** è chiaramente la Combo Migliore (ruolo dell'analisi di varianza!):
1. **`K37L` (singolo):** cura efficacemente Repeat 1 (`Q_Rep1`: `0.665 -> 0.724`, `p = 0.041*`) e aumenta gli H-bonds, ma lascia vulnerabile l'elica C-terminale `H7` (`59.1%`) e la cerniera `ASP 60` (`RMSF = 3.04 ± 1.78 Å`).
2. **`T103L` (singolo):** ancora bene il C-terminale (`H7 = 83.3 ± 8.9%`) e abbatte la varianza di SASA/RMSD, ma stabilizza meno Repeat 1.
3. **`K37L+T103L` (Doppio):** raggiunge picchi altissimi nel Seed 3 (`Q_all = 0.800`, `RMSD = 2.72 Å`), **ma soffre di un'enorme varianza inter-seed** (`Q_all ± 0.0152`, `RMSD 4.30 ± 1.92 Å`, nel Seed 1 esplode a `6.44 Å` con `3AAA = 6.74 Å` e crollo di `H3`/`H5`!). Per questo **non raggiunge la significatività statistica** (`p = 0.087`).
4. **`K37L+H68G+T103L` (Triplo — VINCITORE ASSOLUTO):** l'aggiunta di **`H68G`** sul $\beta$-turn `65–69` rimuove la tensione sterica tra Repeat 1 e Repeat 2 e **abbatte la deviazione standard su `Q_all` di 14 volte** (`σ = 0.0011`: nei 3 seed **`0.7786`, `0.7765`, `0.7780`**!). È l'**unico mutante** a ottenere:
   - **`p = 0.0011**`** su `Q: hydrophilic-all` (predittore #1 di $T_m$ di Bekker);
   - **`p = 0.0059**`** su `Q: all-all`;
   - **`p = 0.0478*`** sulla riduzione dei residui critici dello scaffold (`19.7 ± 0.6 -> 13.7 ± 2.5`);
   - **Miglior valore medio in assoluto** tra tutti e 5 i sistemi su: `Backbone RMSD` (`3.84 Å`), `Sito 3AAA RMSD` (`4.02 Å`), `SASA` (`7711 ± 151 Å²`), **`% Alpha-Helix` (`54.8%`)**, `Q_Cterm` (`0.777`) e **`H7` C-cap (`84.7 ± 2.7%`)**!

---

## 2. Nuove Metriche Chieste dal Prof.: Legami H (`3.5 Å / 30°`) & Comportamento delle 7 $\alpha$-Eliche (`H1–H7`)

| Metrica (`1.75–2.50 ns`, `n = 3`) | Wild-Type (`WT`) | **Triplo (`K37L+H68G+T103L`)** | Effetto Fisico |
| :--- | :---: | :---: | :--- |
| **H-Bonds Totali (`3.5 Å / 30°`)** | `44.5 ± 0.4` | **`47.6 ± 3.2`** (`+3.1`) | Rete polare intra-proteica più ricca |
| **H-Bonds Backbone (Eliche)** | `29.7 ± 2.2` | **`32.0 ± 0.9`** (`+2.3`) | Backbone elicoidale più regolare (varianza dimezzata) |
| **`% Alpha-Helix` globale (STRIDE)** | `49.1 ± 1.4%` | **`54.8 ± 3.9%`** (`+5.6%`) | Il sistema più elicoidale di tutti e 5! |
| **`H1 (3–12)`** (N-term) | `99.3 ± 0.4%` | **`99.7 ± 0.2%`** | Intatta |
| **`H2 (15–23)`** (N-term) | `85.7 ± 22.2%` | **`91.5 ± 9.9%`** (`+5.8%`) | Più stabile e varianza dimezzata |
| **`H3 (39–44)`** (**Repeat 1**) | `66.0 ± 29.3%` | **`89.2 ± 10.2%`** (**`+23.2%`**) | **Salvataggio di Repeat 1:** nel WT crolla a `48%`/`50%` in 2 seed su 3; nel Triplo tiene `78–97%`! (RMSD interno `0.72 -> 0.41 Å`) |
| **`H4 (49–57)`** (**Repeat 1**) | `97.2 ± 2.0%` | **`98.8 ± 0.6%`** | Core di Repeat 1 bloccato (RMSD interno `0.72 -> 0.55 Å`) |
| **`H5 (71–77)`** (Repeat 2) | `90.5 ± 16.3%` | **`97.1 ± 2.4%`** (`+6.6%`) | Varianza abbattuta di 7× |
| **`H6 (82–89)`** (Repeat 2) | `99.5 ± 0.4%` | `91.4 ± 14.4%` | `99.8%` in s2 e `99.6%` in s3; solo un fraying locale di 2 residui in s1 (`74.8%`) |
| **`H7 (112–117)`** (**Ultima elica C-cap!**) | `69.6 ± 25.7%` | **`84.7 ± 2.7%`** (**`+15.0%`**) | **Effetto spettacolare di `T103L` + `H68G`:** nel WT `H7` crolla al `40.0%` in s3; nel Triplo resta inchiodata tra **`81.6%` e `86.3%`** in tutti e 3 i seed (varianza abbattuta di **10×**!) |

---

## 3. Immagini & Tabelle Pronte da Usare
- **Confronto 5 sistemi (`n = 3`):**
  - `immagini/04_confronto_tutti_mutanti_3seeds/fig9_matched_q_time_and_repeats.png`
  - `immagini/04_confronto_tutti_mutanti_3seeds/fig10_per_residue_delta_qi_and_rmsf.png`
  - `immagini/04_confronto_tutti_mutanti_3seeds/fig11_epistatic_cycle_and_observables.png`
- **Focus 1-vs-1 `WT` vs `Triplo` + H-Bonds & 7 Eliche (`n = 3`):**
  - `immagini/05_focus_WT_vs_Triplo_3seeds/01_WT_vs_Triplo_Q_value_tempo_e_moduli.png`
  - `immagini/05_focus_WT_vs_Triplo_3seeds/02_WT_vs_Triplo_RMSD_Rgyr_SASA_3AAA.png`
  - `immagini/05_focus_WT_vs_Triplo_3seeds/03_WT_vs_Triplo_per_residuo_Qi_e_RMSF.png`
  - `immagini/05_focus_WT_vs_Triplo_3seeds/05_hbonds_comparison_WT_vs_Mutants.png`
  - `immagini/05_focus_WT_vs_Triplo_3seeds/06_alpha_helices_timeline_and_H1_H7_behavior.png`
- **Tabelle complete:** `supporto_tabelle/01_bekker_table2_e_varianza_5_sistemi.txt`, `02_tabella_confronto_1vs1_WT_vs_Triplo.txt`, `03_tabella_hbonds_e_7_eliche_H1_H7.txt`.
- *(Da scattare in VMD)* `05_confronto_3D_WT_vs_Triplo_400K.png` (`viz_06_wt_vs_triple_400K.tcl`)
