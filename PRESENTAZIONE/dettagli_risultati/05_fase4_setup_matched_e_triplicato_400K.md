# 05 — Fase 4 (Roadmap): Setup Topologico Matched & Triplicato Multi-Seed (`n = 3`)

*(Materiale di dettaglio per il Blocco 6 di [`scaletta_presentazione.md`](file:///home/olly/UNI/BioMolEng2026/laboratorio/BML/PRESENTAZIONE/scaletta_presentazione.md))*

---

## 1. Controllo Sperimentale *In Silico* (Matched Conditions — Gate 2)
Per confrontare correttamente Wild-Type e mutanti senza bias artificiali di box, forza ionica o parametri, tutte e 4 le varianti mutate (`K37L`, `T103L`, `K37L_T103L`, `K37L_H68G_T103L`) sono state costruite a partire dai modelli `FoldX BuildModel` con lo **stesso identico workflow** del WT:
- **Force field & Acqua:** `CHARMM36m` + `TIP3P` (`12 Å` padding, box PBC matched `~72.6 × 58.5 × 58.9 Å`).
- **Tautomeri Istidine identici:** `HIS 40 -> HSD`, `HIS 67 -> HSE`, `HIS 80 -> HSD` (e `HIS 68 -> HSD` nei sistemi dove non è mutata in `GLY 68`).
- **Compensazione elettrostatica esatta (`0.15 M NaCl`, $q_{\text{tot}} = 0.0000\text{ e}$):**
  - La mutazione `K37L` rimuove 1 carica positiva (`+1 -> 0`, portando la carica proteica da `-5 e` a `-6 e`);
  - `autoionize` compensa esattamente con **`26 Na+ / 20 Cl-`** nelle varianti con `K37L` (vs `25 Na+ / 20 Cl-` in `T103L`, `23 Na+ / 18 Cl-` nel WT).
- **Verifica integrità topologica (`matched_systems_qc_report.txt`):** `0` errori `psfgen`, `118` residui continui, carica netta `+0.0000 e` su tutti i sistemi.

---

## 2. Disegno Statistico: Triplicato Indipendente (`n = 3` Velocity Seeds) a `400 K`
Su indicazione del Prof. Gautieri, invece di fermarci a una singola traiettoria per sistema, abbiamo eseguito un **triplicato completo** su tutti e **5 i sistemi** a **`400 K` (`2.5 ns` ciascuna)**:
- **Velocity seeds identici per tutti i sistemi:**
  - `Seed 1`: `12345`
  - `Seed 2`: `23456`
  - `Seed 3`: `34567`
- **Totale simulato:** **`15` traiettorie indipendenti = `37.5 ns` di MD a `400 K`** (`WT` gestito da Alessia, 4 mutanti gestiti da Oleg; ogni singola run verificata con `End of program`, `0 FATAL ERROR`, `TEMPAVG = 398–401 K`, `POTENTIAL ≈ -66.450 kcal/mol`, `VOLUME ≈ 251.500 Å³`).
- **Pipeline di analisi statistica (unificata *Yang et al. 1998*):**
  - Riferimento $Q$-value: **`Frame 0` della traiettoria DCD** (`Q(0) = 1.0000`, `4.5 Å` heavy atoms);
  - Finestra di campionamento: **ultimi 30% (`1.75–2.50 ns`)**;
  - **Analisi di varianza:** media inter-seed **$\mu \pm \sigma$ (`ddof = 1`)** + **Welch's two-sided $t$-test ($p$-value vs WT)**;
  - **Metriche estese:** $Q$-value (classi Bekker + 4 regioni *Yang 1998*), `Backbone RMSD`, `Functional Mask 3AAA RMSD`, `Rgyr`, `SASA`, `RMSF`, **H-Bonds (`3.5 Å / 30°`, totali + backbone)** e **comportamento delle 7 $\alpha$-eliche native (`H1–H7`)** (persistenza STRIDE, RMSD interno e distanza end-to-end $d_{N\text{--}C}$).

---

## 3. File di Supporto
- `supporto_tabelle/05_matched_systems_qc_report.txt`
