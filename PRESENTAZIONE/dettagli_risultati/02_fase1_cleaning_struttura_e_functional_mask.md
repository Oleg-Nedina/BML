# 02 — Fase 1 (Roadmap): Cleaning, Ispezione Strutturale `2MYO` & Functional Mask `3AAA`

*(Materiale di dettaglio per il Blocco 3 di [`scaletta_presentazione.md`](file:///home/olly/UNI/BioMolEng2026/laboratorio/BML/PRESENTAZIONE/scaletta_presentazione.md))*

---

## 1. Ispezione Chimico-Fisica e Qualità del PDB `2MYO`
- **Completezza della catena:** `Chain A`, **118/118 residui continui**, `902` atomi pesanti (`1.815` atomi totali con gli idrogeni NMR), **0 residui mancanti**, **0 atomi mancanti**, nessun eteroatomo/ligando da rimuovere.
- **Cisteine e ponti disolfuro:** `3` cisteine (`CYS 2`, `CYS 45`, `CYS 83`) con distanze minime $S_\gamma\text{--}S_\gamma \ge 9.43\text{ Å}$ (`21.88 Å`, `27.01 Å`, `9.43 Å`) $\rightarrow$ **0 ponti disolfuro** (tutte ridotte). Questo spiega intrinsecamente la $T_m$ moderata della proteina rispetto a proteine cross-linkate come gli `sdAb` di Bekker.
- **Analisi statica SASA/RSA (*Tien et al., 2013*), H-bonds e ponti salini:**
  - `19` residui fortemente sepolti (`RSA < 0.05`) formano il core idrofobico (in particolare `ALA 42`, `ILE 50`, `LEU 51`, `LEU 54` in Repeat 1);
  - `21` H-bonds statici e `2` ponti salini statici (`ASP 27 – ARG 30` e `ASP 65 – LYS 97`).
- **Indizi strutturali da `REMARK 500`:** il modello NMR minimizzato presenta **`35` outlier torsionali Ramachandran** (tra cui **`HIS 68`** sul $\beta$-turn `65–69`, `ASP 93` e **`THR 103`** nel C-terminal) e un *close contact* locale (`HIS 80 O – SER 82 N = 2.14 Å`) $\rightarrow$ conferma l'esistenza di tensione geometrica locale e la necessità di minimizzazione energetica + `FoldX RepairPDB`.

---

## 2. Costruzione Oggettiva della Functional Mask (`3AAA`)
- Per rispettare il vincolo fondamentale del progetto (*non compromettere la funzione biologica*), abbiamo allineato `2MYO` sulla struttura cristallografica del complesso **Myotrophin / Actin-Capping Protein** (**PDB: `3AAA`**, identità di sequenza `99.2%`, $\text{RMSD} = 2.365\text{ Å}$).
- Sono stati estratti automaticamente tutti i residui di Myotrophin entro **`4.5 Å`** da qualsiasi atomo pesante della Capping Protein:
  - **24 residui intoccabili (Functional Mask):** `4, 5, 7, 8, 9, 11, 12, 14, 16, 17, 34, 36, 41, 44, 45, 47, 66, 67, 69, 77, 78, 80, 99, 100`.
  - Include integralmente la triade di legame **`TRP 8`, `ASP 44`, `GLU 78`** e la rete interfacciale di **`HIS 67`**.
- **Effetto diretto sul design:** qualsiasi mutazione su questi 24 residui è stata **esclusa a priori** da tutto lo screening; inoltre l'RMSD dei 24 residui della Functional Mask è stato monitorato in tutte le MD a `400 K` come proxy di conservazione del sito funzionale!

---

## 3. Cleaning & Preparazione del Sistema `CHARMM36m` (WT)
1. **Rimozione idrogeni NMR** (`protein and noh`) per ricostruire geometrie coerenti con il force field `CHARMM36m`.
2. **Assegnazione motivata dei tautomeri delle 4 Istidine a pH neutro (geometria H-bond `< 3.5 Å`):**
   - `HIS 40 -> HSD` (`ND1` a `2.44 Å` da `SER 74 OG`, ponte H inter-repeat strutturale cruciale);
   - `HIS 67 -> HSE` (`ND1` a `3.24 Å` da `LYS 37 NZ` e `NE2` a `2.40 Å` da `GLY 35 O`, preservato in Functional Mask);
   - `HIS 68 -> HSD` e `HIS 80 -> HSD`.
3. **Generazione topologia (`psfgen`):** `1.815` atomi proteici, deviazione atomi pesanti $\Delta C_\alpha = 0.0000\text{ Å}$, carica proteica netta `-5.00 e`.
4. **Solvatazione e Ionizzazione:**
   - Box ortorombico di acqua esplicita **`TIP3P`** con padding minimo **`12 Å`** (`6.535` molecole d'acqua, box `71.84 × 58.97 × 54.84 Å`);
   - Aggiunta di **`23 Na+` e `18 Cl-`** (`0.15 M NaCl` fisiologico) $\rightarrow$ **`21.461` atomi totali**, carica netta **`0.0000 e`** (verifica passata al 100%).

---

## 4. Immagini Pronte da Usare
- `immagini/01_struttura_2myo/08_rsa_distribution.png`
- `immagini/01_struttura_2myo/09_hydrophobic_packing.png`
- *(Da scattare in VMD)* `01_2MYO_regioni_e_mask3AAA.png` (`viz_01`) e `02_box_solvatato_TIP3P_NaCl.png` (`viz_02`)
