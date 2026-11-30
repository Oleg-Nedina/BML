# 07 — Conclusioni Finali, Incertezza Statistica (LO4), Ponte Sperimentale & Contributi del Team

*(Materiale di dettaglio per il Blocco 8 di [`scaletta_presentazione.md`](file:///home/olly/UNI/BioMolEng2026/laboratorio/BML/PRESENTAZIONE/scaletta_presentazione.md))*

---

## 1. Sintesi Finale: Cosa Abbiamo Dimostrato
1. **Un approccio razionale multi-scala funziona:** combinando diagnosi dinamica del WT, vincolo funzionale oggettivo (`3AAA` Functional Mask) e convergenza di 5 pilastri (MD + FoldX + FireProt + ThermoMPNN + Consenso Ankyrin), siamo passati da $20^{118}$ varianti a **1 candidato prioritario (`K37L + H68G + T103L`)** con forte concordanza tra predizione statica ($\Delta\Delta G_{\text{FoldX}} = -5.03 \pm 0.21\text{ kcal/mol}$) e dinamica molecolare a `400 K`.
2. **Validazione statistica su triplicato (`n = 3` seeds, `15` simulazioni, `37.5 ns`):**
   - Il **Triplo Mutante (`K37L+H68G+T103L`)** migliora **significativamente** rispetto al WT su:
     - **`Q: hydrophilic-all`:** `0.7349 ± 0.0019` $\rightarrow$ **`0.7557 ± 0.0029`** (`+2.07%`, **`p = 0.0011**`**);
     - **`Q: all-all`:** `0.7563 ± 0.0036` $\rightarrow$ **`0.7777 ± 0.0011`** (`+2.14%`, **`p = 0.0059**`**);
     - **Residui critici scaffold (`<Q_i> < 0.60`):** `19.7 ± 0.6` $\rightarrow$ **`13.7 ± 2.5`** (`-6.0` residui, **`p = 0.0478*`**).
   - E supera tutte le altre varianti per **combinazione di prestazione e riproducibilità**: miglior `Backbone RMSD` (`3.84 ± 0.47 Å`, `-18.4%`), miglior protezione della **Functional Mask `3AAA`** (`4.02 ± 0.99 Å`, `-23.7%`), massima **`% Alpha-Helix`** (`54.8%` vs `49.1%`), più **H-Bonds (`47.6` vs `44.5`)** e stabilizzazione netta delle eliche fragili **`H3` (`66% -> 89%`)** e **`H7` C-cap (`69.6 ± 25.7% -> 84.7 ± 2.7%`)**.

---

## 2. Discussione Critica: Incertezza, Limiti Onesti e Risposte Pronte alle Domande del Prof. (LO4)
1. **Perché i valori assoluti di $Q$ (`~0.75–0.78`) sono inferiori agli `sdAb` di Bekker (`~0.85–0.90`)?**
   - Tre ragioni fisiche chiare: (i) `2MYO` è una piccola proteina $\alpha$-elicoidale **priva di ponti disolfuro** ($T_m \approx 52^\circ\text{C}$, vs `sdAb` con ponte S–S e $T_m \approx 65\text{--}85^\circ\text{C}$); (ii) la struttura iniziale è un modello NMR singolo con `35` outlier Ramachandran; (iii) usiamo il cutoff severo `4.5 Å` su tutti gli atomi pesanti (`|i-j| > 3`). Ciò che conta nel protocollo Bekker è il **$\Delta Q$ a condizioni matched** (`+2.1%`, `p = 0.0011**`).
2. **Perché il $p$-value è altissimo su $Q$ (`p = 0.0011**`) ma `> 0.05` su RMSD/SASA/H-bonds?**
   - $Q$ integra migliaia di contatti locali a corto raggio, quindi ha bassissima dispersione tra repliche (`σ ≈ 0.001–0.003`), permettendo già con `n = 3` un test di Welch potentissimo. Osservabili globali come `RMSD`, `SASA` e singole eliche risentono di fluttuazioni stocastiche dei loop a `400 K` (`n = 3` ha potenza limitata), ma **tutte** puntano in modo coerente a favore del Triplo e con varianza ridotta rispetto a WT e Doppio!
3. **Nota sul protocollo single-stage senza pre-equilibrazione restrained:**
   - Scelta esplicitamente documentata e mitigata campionando solo l'**ultimo 30% (`1.75–2.50 ns`)** ben oltre il rilassamento termodinamico del box (`< 0.2 ns`) e confrontando tutti i sistemi sotto condizioni 100% identiche.

---

## 3. Ponte verso la Validazione Sperimentale (LO4)
Lo screening computazionale **non sostituisce l'esperimento**, ma elimina il 99.99% dello spazio mutazionale indicando **esattamente cosa sintetizzare e testare *in vitro***:
- **Candidato #1 (prioritario):** `K37L + H68G + T103L` (massima stabilità e riproducibilità, $\Delta\Delta G = -5.03\text{ kcal/mol}$);
- **Candidato #2 (controllo/backup):** `K37L + T103L` (per verificare sperimentalmente il ruolo di `H68G` sulla cerniera `Rep1–Rep2`);
- **Saggi sperimentali suggeriti:**
  1. **Thermal Shift Assay (DSF / NanoDSF) o Circular Dichroism (CD) a 222 nm** per misurare $\Delta T_m$ sperimentale e confermare il guadagno elicoidale;
  2. **Saggio di binding ad Actin-Capping Protein (ITC / SPR / pull-down)** per confermare che la Functional Mask preservata mantiene intatta la $K_d$ biologica.

---

## 4. Ripartizione dei Contributi del Team #10 *(obbligatorio da Slide 4 di `Laboratory_Project_2026.pdf`)*
- **Alessia Rigoni:** caratterizzazione strutturale dettagliata di `2MYO` (architettura *Yang et al. 1998*, RSA *Tien 2013*, H-bonds/salt bridges statici, rendering 3D Fase 1), screening Cloud (`FireProt 2.0`, `ThermoMPNN` & `ThermoMPNN-D`), esecuzione e analisi del **triplicato MD Wild-Type (`WT`, `3` seeds a `400 K`)**, redazione report (`report/`) e progettazione della presentazione finale.
- **Oleg Nedina:** ispezione `3AAA` e costruzione della **Functional Mask** (`24` residui), setup topologico `CHARMM36m` (WT + 4 varianti matched), screening locale `FoldX 5` (`RepairPDB`, `PositionScan` 88/88, `BuildModel` $n=5$ con analisi epistatica), esecuzione del **triplicato MD delle 4 varianti mutate (`12` simulazioni a `400 K`)**, sviluppo della pipeline di analisi multi-seed (`Q-value`, H-bonds `3.5 Å / 30°`, 7 $\alpha$-eliche `H1–H7`, test di Welch) e grafici comparativi.
