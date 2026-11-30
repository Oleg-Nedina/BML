# 04 — Fase 3 (Roadmap): Ipotesi Mutazionali, Imbuto Multi-Strumento & Scarti

*(Materiale di dettaglio per il Blocco 5 di [`scaletta_presentazione.md`](file:///home/olly/UNI/BioMolEng2026/laboratorio/BML/PRESENTAZIONE/scaletta_presentazione.md))*

---

## 1. L'Imbuto di Screening (Risparmio Computazionale Estremo)
Partendo da `118` residui:
1. **`-24` residui** protetti dalla **Functional Mask `3AAA`** (inibizione CP);
2. **`-6` residui** terminali liberi (`1–3`, `116–118`, troppo mobili per stabilizzare il core);
3. $\rightarrow$ **`88` posizioni modificabili dello scaffold** $\rightarrow$ scansione completa `88 × 20 = 1.760` mutazioni singole con **FoldX 5 `PositionScan`** (dopo **`RepairPDB`**, che ha abbattuto i clash NMR da `69.1` a `13.5 kcal/mol`);
4. $\rightarrow$ Incrocio di **5 pilastri ortogonali**:
   - **Pilastro 1 (Dinamica WT 400 K):** localizzazione su `<Q_i>` deboli e H-bonds persi;
   - **Pilastro 2 (FoldX 5 — Fisica empirica):** `PositionScan` (88/88) + **`BuildModel` (`n = 5` repliche con *matched WT references*)**;
   - **Pilastro 3 (FireProt 2.0 — Ibrido Rosetta/FoldX + Evolutivo *Back-to-Consensus*)**;
   - **Pilastro 4 (ThermoMPNN & ThermoMPNN-D — Deep Learning GNN)** per singole e coppie epistatiche;
   - **Pilastro 5 (Consenso Ankyrin, *Mosavi et al., PNAS 2002*)** per validazione strutturale sul motivo canonico `TPLH`.
5. $\rightarrow$ **`13` varianti** (singole, doppie, tripla) raffinate in **`FoldX BuildModel` (`n = 5`)** $\rightarrow$ **`4` varianti finaliste** inviate alla validazione MD Matched (`3` seeds ciascuna).

---

## 2. Focus Critico: COSA ABBIAMO SCARTATO e Perché (Rigore Scientifico!)
Mostrare ciò che si è scartato dimostra che la scelta non è arbitraria:
1. **Qualsiasi mutazione nella Functional Mask `3AAA` (24 residui):** es. posizioni attorno a `TRP 8`, `ASP 44`, `GLU 78`, `HIS 67` — scartate *a priori* anche se energeticamente favorevoli, per garantire integrità funzionale.
2. **Falsi positivi idrofobici di superficie — caso emblematico `D60L`:**
   - `FoldX` le assegnava un ottimo $\Delta\Delta G = -2.28\text{ kcal/mol}$;
   - **Scartata** perché `FireProt 2.0` e l'ispezione 3D mostrano che sostituisce un Aspartato carico ed esposto al solvente sul loop con una Leucina idrofobica (*patch* idrofobica esposta $\rightarrow$ alto rischio di **aggregazione proteica**!).
3. **Combinazioni sub-additive / antagoniste in `FoldX BuildModel`:**
   - La coppia `K37L + H68G` mostra un accoppiamento epistatico sfavorevole ($\Delta\Delta\Delta G_{\text{coupling}} = +1.28\text{ kcal/mol}$) $\rightarrow$ **scartata come doppio mutante** a favore della coppia quasi 100% additiva **`K37L + T103L`** ($\Delta\Delta\Delta G = -0.06\text{ kcal/mol}$).

---

## 3. La Shortlist Finale (3 Mutazioni *Back-to-Consensus*, 1 per Regione Target)

| Mutazione | Regione (*Yang 1998*) | Razionale Fisico-Strutturale | Consenso Multi-Strumento | $\Delta\Delta G_{\text{BuildModel}}$ (`n = 5`) |
| :--- | :--- | :--- | :--- | :---: |
| **`K37L`** | **Repeat 1** (`28–60`) | Sostituisce una Lisina carica parzialmente sepolta con una Leucina canonica Ankyrin: **sigilla il core idrofobico di Repeat 1** (`ILE 50, LEU 51, PHE 53`) | #1 FoldX, FireProt BTC, Consenso Mosavi | **`-2.44 ± 0.87 kcal/mol`** |
| **`T103L`** | **C-terminal** (`94–118`) | Elimina un outlier Ramachandran (`REMARK 500`) e **riempie la cavità idrofobica C-terminale**, ancorando l'elica finale `H7` | FoldX, FireProt BTC, Consenso Mosavi | **`-1.15 ± 0.14 kcal/mol`** |
| **`H68G`** | **Repeat 2** (`61–93`) | Elimina un forte outlier Ramachandran sul $\beta$-turn `65–69`, **rilassando la tensione sterica della cerniera `Rep1–Rep2`** (`ASP 60`) senza toccare `HIS 67` | **#1 FireProt BTC (`78%` conservazione) & #1 ThermoMPNN** | **`-1.73 ± 0.01 kcal/mol`** |
| **`K37L + T103L`** *(Doppio)* | Rep1 + C-term | Coppia completamente additiva ($\Delta\Delta\Delta G = -0.06\text{ kcal/mol}$) | Top coppia `BuildModel` + `ThermoMPNN-D` | **`-3.65 ± 0.66 kcal/mol`** |
| **`K37L + H68G + T103L`** *(Triplo)* | Rep1 + Rep2 + C-term | Stabilizza **simultaneamente tutte e 3 le regioni critiche** (core Rep1 + turn Rep2 + cap C-term) | **Miglior $\Delta\Delta G$ assoluto (`5/5` run concordi)** | **`-5.03 ± 0.21 kcal/mol`** |

---

## 4. Immagini & Tabelle Pronte da Usare
- `immagini/03_screening_mutazioni/fig6_ankyrin_consensus_alignment.png`
- `immagini/03_screening_mutazioni/fig7_foldx_position_scan_heatmap.png`
- `immagini/03_screening_mutazioni/fig8_consensus_energy_breakdown.png`
- `immagini/03_screening_mutazioni/fig8b_buildmodel_singles_doubles_epistasis.png`
- Tabella: `supporto_tabelle/04_foldx_buildmodel_epistasis.txt`
- *(Da scattare in VMD)* `04_zoom_mutazioni_K37L_H68G_T103L.png` (`viz_04_mutations_zoom.tcl`)
