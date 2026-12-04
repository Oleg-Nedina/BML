# Slide 10 — Rational Screening Funnel & Complementary Tools (~30 s)

## 🎯 Filo Logico
Spiega **come abbiamo tagliato lo spazio combinatoriale** e **perché abbiamo combinato strumenti di famiglie diverse** (fisica empirica + evoluzione + deep learning) invece di fidarci di un solo score.

## 🧠 Come Abbiamo Ragionato (Focus da dire a voce)
- **Riduzione razionale dello spazio:** da `118` residui togliamo i **`24` della Functional Mask `3AAA`** e i **`6` terminali liberi (`1–3, 116–118`)** $\rightarrow$ restano **`88` posizioni mutabili (`1,760` varianti)**.
- **Perché 3 famiglie di strumenti indipendenti (invece di 1 solo):** ogni metodo ha i suoi punti ciechi!
  1. **FoldX 5** (*Fisica empirica*): `RepairPDB` + `PositionScan` completo su tutte le `88` posizioni ($\Delta\Delta G < 0$); velocissimo, ma da solo può proporre falsi positivi idrofobici in superficie.
  2. **FireProt 2.0** (*Energia + Evoluzione*): filtra i falsi positivi e sfrutta il *back-to-consensus* evolutivo.
  3. **ThermoMPNN / -D** (*Deep Learning GNN*): cattura pattern strutturali appresi da dati sperimentali, inclusi effetti a coppie (`-D`).
- *(Nota `<aside>` DynaMut):* menziona in mezza frase che **abbiamo testato anche DynaMut2** come check esplorativo, mantenendo però i 3 strumenti principali per copertura completa e riproducibilità.

## 🖼️ Cosa Mettere su Figma
- **Sinistra — Imbuto grafico (disegnato in Figma):** `118 aa` → `-24 Functional Mask` → `-6 Termini` → **`88 mutable positions (1,760 variants)`** → 3 box strumenti (`FoldX 5` · `FireProt 2.0` · `ThermoMPNN/-D` + nota *DynaMut2 exploratory*).
- **Destra — Immagine TOP (ora in inglese!):** `PRESENTAZIONE/immagini/03_screening_mutazioni/fig7_foldx_position_scan_heatmap.png`

## 🗣️ Traccia Parlata Breve (EN)
> *"Excluding our 24 masked residues and 6 terminal residues left 88 mutable positions—still 1,760 single variants, far too many for MD. Instead of trusting a single predictor, we combined three orthogonal approaches: FoldX for full-sequence empirical energies after RepairPDB, FireProt for evolutionary back-to-consensus filtering, and ThermoMPNN—plus its double-mutant extension—for deep-learning stability predictions. We also ran DynaMut2 as an exploratory check."*

## ⚡ Importante
- Metti l'accento sul **perché combinare strumenti diversi** (evitare i punti ciechi di ciascun predittore) — è il cuore del ragionamento ingegneristico!
