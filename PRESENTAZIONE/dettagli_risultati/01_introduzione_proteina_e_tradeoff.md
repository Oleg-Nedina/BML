# 01 — Introduzione al Problema, Proteina `2MYO` & Scelta Metodologica (Trade-off)

*(Materiale di dettaglio per i Blocchi 0, 1 e 2 di [`scaletta_presentazione.md`](file:///home/olly/UNI/BioMolEng2026/laboratorio/BML/PRESENTAZIONE/scaletta_presentazione.md))*

---

## 1. Il Problema Biologico-Ingegneristico
- **Obiettivo:** progettare varianti ingegnerizzate della proteina assegnata (**Myotrophin**, PDB `2MYO`) che **aumentino la termostabilità strutturale senza compromettere la funzione biologica**.
- **Perché è un problema non banale:**
  1. **Spazio combinatoriale astronomico:** una proteina di 118 residui ammette $20^{118} \approx 3.3 \times 10^{153}$ sequenze possibili (e già $118 \times 19 = 2.242$ singole mutazioni, oltre `2.5 milioni` di doppie).
  2. **Trade-off stabilità–funzione:** le posizioni più reattive o flessibili spesso coincidono con il sito di legame; irrigidire o mutare il sito attivo può stabilizzare il fold ma **distruggere l'attività biologica**.

---

## 2. Identità e Architettura della Proteina Assegnata: Myotrophin (`2MYO`)
- **Organismo & Dimensioni:** *Rattus norvegicus*, proteina citosolica monomerica (`Chain A`), **118 amminoacidi**, massa molecolare **~12.9 kDa**.
- **Struttura sperimentale (`2MYO`):** determinata via **Solution NMR** (*minimized average*, `297 K`, `pH 6.2`, *Yang et al., Structure 1998*), $T_m$ sperimentale moderata ($\approx 52^\circ\text{C}$, *Lowe & Itzhaki, PNAS 2007*), **0 ponti disolfuro** (`3` cisteine tutte ridotte).
- **Famiglia Ankyrin-Repeat:** solenoide $\alpha$-elicoidale formato da **7 $\alpha$-eliche native (`H1–H7`, 46.6% contenuto elicoidale STRIDE statico)** organizzate in motivi *helix–turn–helix* impilati e collegati da **2 loop $\beta$-hairpin sporgenti** (`32–36` e `65–69`).
- **Suddivisione strutturale unificata (*Yang et al., 1998*):**

| Regione strutturale | Intervallo residui | Lunghezza | Segmenti elicoidali & loop |
| :--- | :---: | :---: | :--- |
| **N-terminal region** | `1–27` | 27 aa | `H1 (3–12)`, `H2 (15–23)` |
| **Ankyrin Repeat 1** | `28–60` | 33 aa | loop `32–36`, `H3 (39–44)`, `H4 (49–57)` |
| **Ankyrin Repeat 2** | `61–93` | 33 aa | loop `65–69`, `H5 (71–77)`, `H6 (82–89)` |
| **C-terminal region** | `94–118` | 25 aa | `H7 (112–117)` (C-cap) |

- **Funzione biologica:**
  - **Inibitore sterico dell'Actin-Capping Protein (CP):** lega CP tramite la superficie concava dei loop $\beta$-hairpin e delle eliche interne (*Takeda et al., PLoS Biol. 2010*, complesso cristallografico `3AAA`), bloccando il capping dei filamenti di actina. La triade funzionale critica include **`TRP 8`**, **`ASP 44`** e **`GLU 78`**.
  - **Signaling intracellulare:** coinvolta nella regolazione di NF-κB e nella risposta ipertrofica cardiaca (*Gupta et al. 2002*; *Knuefermann et al. 2002*).

---

## 3. Vincoli Hardware, Costi Proibitivi della "Forza Bruta" & Trade-off Metodologici

### A. Il Nostro Hardware Reale & Benchmark (`Laboratory_Project_2026.pdf`, Slide 21)
- **Setup hardware del team:** 2 laptop consumer **CPU-only** (es. ThinkPad **AMD Ryzen, 8 core fisici**, nessuna GPU CUDA dedicata), eseguendo **`NAMD 3.0.3` Linux-x86_64-multicore (`+p8`)**.
- **Prestazione reale misurata:**
  - Benchmark su WT (`21.461` atomi): **`12.68 ns/day`** (`+40%` più veloce di `+p16` con hyperthreading/SMT);
  - Produzioni matched (`~23.000` atomi, `2.5 ns` = `1.250.000` step): **`10.8–12.4 ns/day` $\rightarrow$ `5.0–5.8 ore` per singola run** (`~15.5–17 ore` per 1 sistema in triplicato `n = 3`).

### B. Perché la "Forza Bruta" in MD è Computazionalmente Proibitiva (Numeri Reali!)

| Scenario di esplorazione | N° varianti / run (`2.5 ns` ciascuna) | Tempo CPU sul nostro hardware (`~5.2 h/run`) | Fattibilità |
| :--- | :---: | :---: | :---: |
| **Spazio teorico totale (`20^118`)** | $\approx 3.3 \times 10^{153}$ | Oltre l'età dell'universo | ❌ Impossibile |
| **Tutte le doppie dello scaffold (`88` pos.)** | `~1.38 milioni` (1 seed) | **`> 800 anni` di CPU continua** | ❌ Proibitivo |
| **Tutte le singole dello scaffold (`88 × 19`)** | `1.672` (1 seed) / `5.016` (3 seeds) | **`~1 anno` (1 seed) / `~3 anni` (3 seeds)** | ❌ Proibitivo |
| **Tutte le `13` varianti `BuildModel` (3 seeds)** | `39` run (`97.5 ns`) | **`~203 ore` (`~8.5 giorni` h24)** | ❌ Troppo costoso |
| **Nostro Imbuto Razionale (Screening + 5 sistemi × 3 seeds)** | Screening `< 1 h` + **`15` run MD (`37.5 ns`)** | **`~78 ore` totali divise tra i 2 PC (`1 weekend`!)** | ✅ **Ottimale & Statisticamente Robusto** |

### C. Confronto dei Trade-off tra Strategie

| Approccio | Pro | Contro / Limite | Perché l'abbiamo scartato / integrato |
| :--- | :--- | :--- | :--- |
| **Forza bruta in MD** (simulare decine di mutanti casuali) | Dinamica atomistica esplicita con solvente | Costo proibitivo (`~1 anno` per le sole singole dello scaffold; spreca budget su mutanti inutili senza repliche) | **Scartato:** meglio poche varianti ad altissima confidenza ma in **triplicato (`n = 3`)** |
| **Solo 1 predittore statico** (es. solo FoldX) | Velocissimo (`minuti`) | Rischia falsi positivi (mutazioni idrofobiche esposte pro-aggregazione come `D60L`, nessuna dinamica) | **Insufficiente da solo:** usato solo come uno dei pilastri dell'imbuto |
| **Nostra Strategia Razionale (Imbuto *Theory & Hypothesis-Driven*)** | 1) Protegge la funzione *a priori* (`3AAA`)<br>2) Mira solo ai veri punti deboli diagnosticati da MD WT<br>3) Convergenza di **5 fonti ortogonali** (`< 1 h`)<br>4) Investe il budget CPU su un **triplicato statistico (`n = 3` seeds)** rigoroso | Richiede progettazione accurata a monte | **SCELTO:** riduce lo spazio da `20^118` $\rightarrow$ `1.760` $\rightarrow$ `13` $\rightarrow$ **4 candidati MD** con `15` simulazioni totali (`37.5 ns`) e significatività statistica piena (`p = 0.0011**`)! |

---

## 4. Immagini Pronte da Usare
- `immagini/01_struttura_2myo/01_overall_protein_fold.png`
- `immagini/01_struttura_2myo/03_ankyrin_modules.png`
- `immagini/01_struttura_2myo/04_helix_turn_helix.png`
- `immagini/01_struttura_2myo/05_hairpin_loops.png`
- *(Da scattare in VMD)* `01_2MYO_regioni_e_mask3AAA.png` (`viz_01_structure_and_mask.tcl`)
