# Slide 04 — Biological Function & Objective Functional Mask (`3AAA`) (~30 s)

## 🎯 Filo Logico
Spiega **come abbiamo tradotto il vincolo biologico ("preserve function") in una regola oggettiva e misurabile** prima ancora di cercare una singola mutazione.

## 🧠 Come Abbiamo Ragionato (Focus da dire a voce)
- Myotrophin lega e inibisce l'**Actin-Capping Protein (CP)** tramite la faccia concava dei loop $\beta$-hairpin (`TRP 8`, `ASP 44`, `GLU 78`).
- **Come evitare decisioni arbitrarie:** invece di "tirare a indovinare" quali residui non toccare, abbiamo scaricato il complesso cristallografico **`3AAA`** (*Myotrophin + CP*), l'abbiamo allineato su `2MYO` e abbiamo definito una **Functional Mask oggettiva**: tutti i **24 residui entro `4.5 Å` da CP** sono stati bloccati *a priori*.
- **Doppio vantaggio:** (1) protegge la funzione, (2) **taglia subito il 20% dello spazio mutazionale** risparmiando calcolo!

## 🖼️ Cosa Mettere su Figma
- **Callout in evidenza:** `PDB 3AAA (Myotrophin–CP complex)` → **24 protected residues (`< 4.5 Å`)** = **Functional Mask** (excluded *a priori*).
- **Immagini TOP:**
  - `PRESENTAZIONE/immagini/06_vmd_3d_da_scattare/Struttura_2MY0.png` *(mostra la triade funzionale rossa + regioni)*
  - `PRESENTAZIONE/immagini/01_struttura_2myo/05_hairpin_loops.png` *(zoom sui loop di legame)*

## 🗣️ Traccia Parlata Breve (EN)
> *"Stability must not come at the expense of function. Myotrophin inhibits actin-capping protein through its concave loop interface. Rather than guessing which residues to protect, we analyzed the crystal complex PDB 3AAA and defined an objective functional mask of 24 residues within 4.5 angstroms of the partner. Blocking them upfront both protects binding and shrinks our search space."*

## ⚡ Importante
- Questa è una delle slide che fa più bella figura col Prof.: mostra **rigore progettuale** prima di lanciare qualsiasi tool.
