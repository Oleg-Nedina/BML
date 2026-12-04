# Slide 02 — Target Protein: Myotrophin (`2MYO`) & Modular Architecture (~25 s)

## 🎯 Filo Logico
Presenta l'oggetto del progetto e soprattutto **perché l'abbiamo divisa in 4 regioni** (*scelta metodologica condivisa che ci guiderà fino all'ultima slide*).

## 🧠 Come Abbiamo Ragionato (Focus da dire a voce)
- Prima di lanciare qualsiasi software, siamo partiti dalla letteratura sperimentale (*Yang et al., 1998*): Myotrophin è una proteina **Ankyrin-repeat** modulare (118 aa, monomero, NMR `2MYO`).
- **Scelta di lavoro fondamentale:** abbiamo diviso la proteina in **4 regioni funzionalmente coerenti** (`N-term 1–27`, `Repeat 1: 28–60`, `Repeat 2: 61–93`, `C-term 94–118`) e abbiamo mantenuto questa stessa suddivisione in **tutto il progetto** (caratterizzazione, diagnosi WT, scelta mutazioni e validazione finale) per capire *quale modulo* cede e *dove* intervenire.

## 🖼️ Cosa Mettere su Figma
- **4 badge sintetici:** `Rattus norvegicus` · `PDB: 2MYO (NMR)` · `118 aa · Monomer` · `Ankyrin-Repeat (7 α-helices)`
- **Mini-tabella 4 righe (*Yang et al., 1998*):**
  - `N-terminal (1–27)` → `H1, H2`
  - `Ankyrin Repeat 1 (28–60)` → `H3, H4`
  - `Ankyrin Repeat 2 (61–93)` → `H5, H6`
  - `C-terminal (94–118)` → `H7`
- **Immagine TOP:** `PRESENTAZIONE/immagini/01_struttura_2myo/03_ankyrin_modules.png` *(oppure `06_vmd_3d_da_scattare/Struttura_2MY0.png`)*

## 🗣️ Traccia Parlata Breve (EN)
> *"Our target is Myotrophin, a monomeric 118-residue ankyrin-repeat protein solved by NMR as PDB 2MYO. Following Yang et al., we divided it into four structural regions—two central ankyrin repeats flanked by terminal regions—and kept this exact framework across the whole project to track local stability module by module."*

## ⚡ Importante
- Qui inserisci il mini-riferimento a **"come abbiamo lavorato"**: architettura condivisa dal giorno 1 fino alla validazione finale.
