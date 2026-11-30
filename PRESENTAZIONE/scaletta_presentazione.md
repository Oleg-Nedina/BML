# 🎤 Scaletta Presentazione Finale — Team #10 (`2MYO` Myotrophin)

**Corso:** Biomolecular Modelling Laboratory (2026) — Prof. Alfonso Gautieri  
**Team #10:** Alessia Rigoni & Oleg Nedina  
**Data & Durata:** Mercoledì 16 Dicembre — **Max 10 minuti** (~11–12 slide, ~45–55 s/slide)

> **Come usare questa cartella (`PRESENTAZIONE/`):**
> - Questa **scaletta** è intenzionalmente **scheletrica**: indica *cosa mettere in risalto* in ogni blocco senza sommergerti di numeri.
> - Per espandere ogni blocco con i numeri esatti, le tabelle e il ragionamento fisico, apri il file corrispondente in **`dettagli_risultati/`**.
> - Tutte le figure (già convertite in `.png` ad alta risoluzione!) sono pronte in **`immagini/`**; per sapere **cosa rappresenta ogni colore/curva e come leggerle**, consulta [`guida_immagini_e_colori.md`](file:///home/olly/UNI/BioMolEng2026/laboratorio/BML/PRESENTAZIONE/guida_immagini_e_colori.md).
> - Le tabelle numeriche complete sono in **`supporto_tabelle/`**; tutte le fonti citabili sono in **`reference.md`**.

---

## 🗂️ Struttura della Presentazione (10 minuti)

### 🔹 Blocco 0 — Titolo & Problema Biologico-Ingegneristico *(Slide 1, ~30 s)*
- **Messaggio da mettere in risalto:**
  - L'obiettivo del progetto: **aumentare la stabilità termica** della proteina assegnata (`2MYO`, Myotrophin) **senza alterarne la funzione biologica**.
  - La sfida combinatoriale: uno spazio di $20^{118}$ varianti è impossibile da esplorare per tentativi → serve una **pipeline computazionale razionale** che filtri fino a pochissimi candidati da validare in dinamica molecolare (e poi *in vitro*).
- **Dettagli:** [`dettagli_risultati/01_introduzione_proteina_e_tradeoff.md`](file:///home/olly/UNI/BioMolEng2026/laboratorio/BML/PRESENTAZIONE/dettagli_risultati/01_introduzione_proteina_e_tradeoff.md)

---

### 🔹 Blocco 1 — Introduzione alla Proteina Assegnata: Myotrophin (`2MYO`) *(Slide 2, ~1 min)*
- **Messaggio da mettere in risalto:**
  - Chi è `2MYO`: proteina monomerica **Ankyrin-repeat** da 118 aa (*Rattus norvegicus*, `7 α-eliche H1–H7`, 2 loop $\beta$-hairpin sporgenti, $T_m \approx 52^\circ\text{C}$, `0` ponti disolfuro).
  - **Funzione biologica:** lega e inibisce stericamente l'**Actin-Capping Protein (CP)** tramite la faccia concava dei loop (`TRP 8`, `ASP 44`, `GLU 78`).
  - **Architettura modulare (*Yang et al., 1998*):** 4 regioni strutturali (`N-terminal 1–27`, `Ankyrin Repeat 1: 28–60`, `Ankyrin Repeat 2: 61–93`, `C-terminal 94–118`) → base comune di tutte le nostre analisi.
- **Dettagli:** [`dettagli_risultati/01_introduzione_proteina_e_tradeoff.md`](file:///home/olly/UNI/BioMolEng2026/laboratorio/BML/PRESENTAZIONE/dettagli_risultati/01_introduzione_proteina_e_tradeoff.md)
- **Immagini pronte:** `immagini/01_struttura_2myo/` (`01_overall_protein_fold.png`, `03_ankyrin_modules.png`, `05_hairpin_loops.png`) + screenshot 3D VMD (`viz_01`).

---

### 🔹 Blocco 2 — Strategia, Vincoli Hardware & Trade-off: Approccio Razionale vs "Forza Bruta" *(Slide 3, ~1 min)*
- **Messaggio da mettere in risalto:**
  - **Vincolo hardware reale & costi proibitivi della "forza bruta" (Slide 21 del corso — *benchmark first*):**
    - Abbiamo lavorato su **laptop consumer CPU-only** (`NAMD 3.0.3 +p8`, 8 core fisici, senza GPU dedicata): velocità reale **`11–12.7 ns/day` $\rightarrow$ `~5.2 ore` per 1 run da `2.5 ns`** (`~15.5 h` per 1 sistema in triplicato).
    - **Numeri proibitivi:** simulare in MD tutte le `1.672` mutazioni singole dello scaffold richiederebbe **`~1 anno` continuo di CPU** (`~3 anni` in triplicato!); le doppie **`> 800 anni`**!
  - **Trade-off metodologico:** la MD a forza bruta è impossibile, mentre 1 solo predittore statico rischia falsi positivi (es. residui idrofobici in superficie o danni al sito attivo).
  - **La nostra scelta (*theory-driven* & *hypothesis-driven*):**
    1. **Vincolo funzionale oggettivo prima di tutto** (*Functional Mask* da `3AAA`);
    2. **Diagnosi dinamica sul WT** per localizzare *dove* cede la proteina;
    3. **Imbuto ortogonale a 5 pilastri** (`< 1 h` di screening statico/ML) per tagliare lo spazio da `1.760` mutazioni a soli **4 candidati finalisti**, investendo il budget reale (**`~78 ore` CPU divise su 2 PC = `15` run, `37.5 ns`**) in un **triplicato statistico (`n = 3` seeds)** rigoroso!
- **Dettagli:** [`dettagli_risultati/01_introduzione_proteina_e_tradeoff.md`](file:///home/olly/UNI/BioMolEng2026/laboratorio/BML/PRESENTAZIONE/dettagli_risultati/01_introduzione_proteina_e_tradeoff.md)

---

### 🔹 Blocco 3 — Fase 1 (Roadmap): Cleaning, Preparazione & Functional Mask *(Slide 4, ~1 min)*
- **Messaggio da mettere in risalto:**
  - **Controllo qualità sperimentale (`2MYO` NMR):** `118/118` residui continui (`0` residui/atomi mancanti), `3` cisteine ridotte (nessun ponte S–S), ma `35` outlier Ramachandran (`REMARK 500`, inclusi `HIS 68` e `THR 103`) → già primo indizio strutturale!
  - **Functional Mask oggettiva (`3AAA`):** allineamento `2MYO` su complesso `3AAA` $\rightarrow$ **24 residui a `< 4.5 Å` da CP resi intoccabili** (garantisce funzione preservata).
  - **Cleaning & Setup `CHARMM36m`:** protonazione geometrica motivata delle 4 istidine (`HIS 40, 68, 80 -> HSD`; `HIS 67 -> HSE`), solvatazione `TIP3P` (`12 Å`), neutralizzazione `0.15 M NaCl` ($q_{\text{tot}} = 0.0000\text{ e}$).
- **Dettagli:** [`dettagli_risultati/02_fase1_cleaning_struttura_e_functional_mask.md`](file:///home/olly/UNI/BioMolEng2026/laboratorio/BML/PRESENTAZIONE/dettagli_risultati/02_fase1_cleaning_struttura_e_functional_mask.md)
- **Immagini pronte:** `immagini/01_struttura_2myo/08_rsa_distribution.png`, `09_hydrophobic_packing.png` + screenshot VMD (`viz_01`, `viz_02`).

---

### 🔹 Blocco 4 — Fase 2 (Roadmap): Caratterizzazione WT & Baseline (`300 K` vs `400 K`) *(Slide 5, ~1 min)*
- **Messaggio da mettere in risalto:**
  - **Benchmark hardware & budget:** `namd3 +p8` (`12.7 ns/day`, `+40%` su `+p16` SMT) → pianificazione del budget totale (`15 run × 2.5 ns = 37.5 ns` di MD a `400 K`).
  - **Perché `400 K` e metrica $Q$-value (*Bekker et al., 2019*):** `300 K` resta stabile; `400 K` accelera la perdita di contatti nativi senza denaturazione istantanea, massimizzando la correlazione con $T_m$ (`Q: hydrophilic-all`, $r = 0.84$).
  - **Nota metodologica onesta:** NPT diretto post-minimizzazione (`1.000` step) + campionamento sulla **finestra finale 30% (`1.75–2.50 ns`)** con riferimento **`Frame 0` DCD (`Q(0) = 1.00`)**.
  - **Diagnosi WT → 4 Candidate Regions:** incrociando `RMSF`, `<Q_i>` e perdita di H-bonds emerge che il punto debole principale è **Ankyrin Repeat 1 (`28–60`)**, insieme alla giunzione `Rep1–Rep2` (`60–69`) e al `C-terminal` (`94–118`).
- **Dettagli:** [`dettagli_risultati/03_fase2_wt_baseline_300K_vs_400K.md`](file:///home/olly/UNI/BioMolEng2026/laboratorio/BML/PRESENTAZIONE/dettagli_risultati/03_fase2_wt_baseline_300K_vs_400K.md)
- **Immagini pronte:** `immagini/02_wt_baseline/` (`fig5_wt_baseline_plots.png`, `WT_structural_regions_corrected.png`, `WT_RMSD_time.png`, `WT_Q_time.png`) + screenshot VMD (`viz_03`).

---

### 🔹 Blocco 5 — Fase 3 (Roadmap): Ipotesi Mutazionali, Screening & Scarti *(Slide 6–7, ~1.5 min)*
- **Messaggio da mettere in risalto:**
  - **Imbuto di screening:** `118` residui $\rightarrow$ `-24` Functional Mask $\rightarrow$ `-6` terminali $\rightarrow$ `88` posizioni (`1.760` varianti FoldX `PositionScan` dopo `RepairPDB`) $\rightarrow$ incrocio con **FireProt 2.0**, **ThermoMPNN/D** e **Consenso Ankyrin (*Mosavi 2002*)** $\rightarrow$ `13` varianti in `FoldX BuildModel` ($n = 5$, matched WT) $\rightarrow$ **4 finalisti MD**.
  - **Cosa abbiamo SCARTATO (punto forte di rigore!):**
    - Tutte le posizioni della Functional Mask `3AAA`;
    - Falsi positivi idrofobici esposti (es. **`D60L`**: buon FoldX, ma scartato da FireProt per rischio aggregazione superficiale);
    - Combinazioni sub-additive in `BuildModel` (es. `K37L+H68G`, coupling `+1.28 kcal/mol`, scartata come doppia a favore della coppia additiva `K37L+T103L`).
  - **La Shortlist finale (3 mutazioni *Back-to-Consensus*, 1 per regione target):**
    - **`K37L`** (*Repeat 1*: rimuove carica sepolta e chiude il core idrofobico);
    - **`T103L`** (*C-terminal*: riempie la cavità C-terminale e ancora `H7`);
    - **`H68G`** (*Repeat 2*: elimina outlier Ramachandran sul $\beta$-turn `65–69`, #1 FireProt & #1 ThermoMPNN);
    - Testate come **2 Singole (`K37L`, `T103L`)**, **1 Doppio (`K37L+T103L`)** e **1 Triplo (`K37L+H68G+T103L`, $\Delta\Delta G = -5.03\text{ kcal/mol}$)**.
- **Dettagli:** [`dettagli_risultati/04_fase3_screening_mutazioni_e_scarti.md`](file:///home/olly/UNI/BioMolEng2026/laboratorio/BML/PRESENTAZIONE/dettagli_risultati/04_fase3_screening_mutazioni_e_scarti.md)
- **Immagini pronte:** `immagini/03_screening_mutazioni/` (`fig6_ankyrin_consensus_alignment.png`, `fig7_foldx_position_scan_heatmap.png`, `fig8_consensus_energy_breakdown.png`, `fig8b_buildmodel_singles_doubles_epistasis.png`) + screenshot VMD (`viz_04`).

---

### 🔹 Blocco 6 — Fase 4 (Roadmap): Protocollo Matched & Triplicato Multi-Seed *(Slide 8, ~45 s)*
- **Messaggio da mettere in risalto:**
  - **Controllo sperimentale *in silico* (Matched MD):** tutti e 5 i sistemi (`WT`, `K37L`, `T103L`, `Doppio`, `Triplo`) costruiti con stesso force field (`CHARMM36m`), stessa box PBC, carica netta `0.0000 e` (compensando la perdita di carica di `K37L` con ioni $\text{Na}^+/\text{Cl}^-$).
  - **Rigore statistico (analisi di varianza):** **triplicato indipendente (`n = 3` velocity seeds: `12345, 23456, 34567`)** a `400 K` (`15` simulazioni complete = `37.5 ns`), valutando **media $\pm \sigma$ inter-seed** e **Welch's two-sided $t$-test**.
- **Dettagli:** [`dettagli_risultati/05_fase4_setup_matched_e_triplicato_400K.md`](file:///home/olly/UNI/BioMolEng2026/laboratorio/BML/PRESENTAZIONE/dettagli_risultati/05_fase4_setup_matched_e_triplicato_400K.md)

---

### 🔹 Blocco 7 — Fase 5 (Roadmap): Risultati del Triplicato — Confronto 5 Sistemi $\rightarrow$ Focus `WT` vs `Triplo` *(Slide 9–10, ~2.5 min)*
- **Messaggio da mettere in risalto (Parte 7.1 — Perché vince il Triplo su tutte le altre varianti):**
  - Tutte le mutazioni migliorano rispetto al `WT`, **ma il Triplo (`K37L+H68G+T103L`) è l'UNICO a combinare alta stabilità E bassissima varianza tra i 3 seed!**
  - Confronto chiave col Doppio (`K37L+T103L`): il Doppio ha varianza altissima tra repliche (`p = 0.087`, non significativo); aggiungere **`H68G`** abbatte la varianza di **14×**, rendendo il guadagno **altamente significativo (`p = 0.0011**` su `Q_phil`, `p = 0.0059**` su `Q_all`)**!
- **Messaggio da mettere in risalto (Parte 7.2 — Focus 1-vs-1 `WT` vs `Triplo` + H-Bonds & 7 $\alpha$-eliche):**
  - **Contatti nativi $Q$:** separazione netta e riproducibile su tutti e 3 i seed; guarigione di **Repeat 1 (`+4.8%`)** e **C-terminal (`+2.9%`)** e taglio significativo dei residui critici (`p = 0.048*`).
  - **Integrità strutturale e funzionale:** miglior `Backbone RMSD`, miglior tenuta della **Functional Mask `3AAA` (`-23.7%`)**, SASA minima.
  - **Legami H (`3.5 Å / 30°`) & 7 $\alpha$-eliche (`H1–H7`):** più H-bonds totali e backbone, contenuto elicoidale massimo di tutti i sistemi (**`54.8%` vs `49.1%` WT**), e **salvataggio spettacolare dell'elica `H3` (Repeat 1: `66% -> 89%`) e dell'ultima elica C-terminale `H7` (`69.6 ± 25.7% -> 84.7 ± 2.7%`, varianza abbattuta di 10×!)**.
- **Dettagli:** [`dettagli_risultati/06_fase5_risultati_triplicato_WT_vs_mutanti.md`](file:///home/olly/UNI/BioMolEng2026/laboratorio/BML/PRESENTAZIONE/dettagli_risultati/06_fase5_risultati_triplicato_WT_vs_mutanti.md)
- **Immagini pronte:**
  - Confronto 5 sistemi: `immagini/04_confronto_tutti_mutanti_3seeds/` (`fig9`, `fig10`, `fig11`)
  - Focus 1-vs-1 + Eliche/H-Bonds: `immagini/05_focus_WT_vs_Triplo_3seeds/` (`01`, `02`, `03`, `05`, `06`) + screenshot VMD (`viz_06`).

---

### 🔹 Blocco 8 — Conclusioni, Incertezza Statistica, Ponte Sperimentale & Contributi *(Slide 11–12, ~1 min)*
- **Messaggio da mettere in risalto:**
  - **Tabella sintetica finale `WT` vs `Triplo`** (con $\mu \pm \sigma$ e $p$-value).
  - **Discussione onesta di incertezza e limiti (LO4):** perché $Q$ assoluto (`~0.75–0.78`) è coerente con una proteina senza ponti disolfuro a `400 K`; perché con $n = 3$ la significatività emerge fortissima su $Q$ (`p = 0.0011**`) e sui residui critici (`p = 0.048*`), mentre su RMSD/SASA la direzione è coerente ma la varianza termica intrinseca a `400 K` è maggiore.
  - **Ponte verso il laboratorio *wet*:** come questo screening ha ridotto $20^{118}$ varianti a **1 candidato prioritario (`K37L+H68G+T103L`)** (e 1 backup `K37L+T103L`) pronto per verifica sperimentale (*CD/DSF* per $\Delta T_m$ + *binding assay* con Actin-Capping Protein).
  - **Contributi del Team #10** (obbligatorio da Slide 4 di `Laboratory_Project_2026.pdf`).
- **Dettagli:** [`dettagli_risultati/07_conclusioni_incertezza_e_contributi.md`](file:///home/olly/UNI/BioMolEng2026/laboratorio/BML/PRESENTAZIONE/dettagli_risultati/07_conclusioni_incertezza_e_contributi.md)
