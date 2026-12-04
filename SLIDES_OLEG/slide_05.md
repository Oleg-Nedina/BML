# Slide 05 — Wild-Type Preparation (`CHARMM36m` Explicit Solvent) (~25 s)

## 🎯 Filo Logico
Racconta con precisione ingegneristica **come abbiamo costruito un sistema MD fisicamente realistico e replicabile**, sottolineando la cura chimica (protonazione istidine) e il controllo qualità finale.

## 🧠 Come Abbiamo Ragionato (Focus da dire a voce)
- **Cura chimica prima della topologia:** non abbiamo lasciato i default automatici sulle 4 istidine — abbiamo ispezionato l'intorno H-bond a pH neutro per assegnare il tautomero corretto (`HIS 40, 68, 80 → HSD`; `HIS 67 → HSE`, cruciale nell'interfaccia).
- **Coerenza force field (`CHARMM36m`):** rimossi gli idrogeni NMR e ricostruiti con `psfgen`, verificando `ΔCα = 0.000 Å` (nessuna distorsione della struttura sperimentale).
- **Ambiente fisiologico realistico:** solvatazione `TIP3P` (`12 Å` padding per evitare auto-interazioni PBC) + `0.15 M NaCl` per neutralizzare la carica `-5` della proteina + `PBC/PME`.

## 🖼️ Cosa Mettere su Figma
- **Sinistra — Workflow in 4 bullet + Box composizione (`21,461` atoms, net charge `0.00 e`):**
  - `1,815` protein atoms (`118` residues, `CHARMM36m`)
  - `19,605` water atoms (`6,535` `TIP3P` molecules, `12 Å` pad)
  - `41` ions (`23 Na+`, `18 Cl-` → `0.15 M NaCl`)
  - Histidines: `H40/H68/H80 = HSD`, `H67 = HSE`
- **Destra — Immagine TOP:** `PRESENTAZIONE/immagini/06_vmd_3d_da_scattare/box_periodico_solvato_TIP3P+Ioni.png`

## 🗣️ Traccia Parlata Breve (EN)
> *"To build a realistic wild-type system in CHARMM36m, we first assigned the protonation state of all four histidines based on their local hydrogen-bond environment at neutral pH. We rebuilt hydrogens with psfgen while verifying zero C-alpha deviation, solvated the protein in explicit TIP3P water with 12-angstrom padding, and neutralized it at 0.15 M NaCl, reaching 21,461 atoms under PBC and PME."*

## ⚡ Importante
- La composizione esatta dei `21,461` atomi risponde direttamente alla vostra nota `<aside>` su Slide 5!
