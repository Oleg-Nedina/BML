# Slide 09 — Residue-Level Diagnosis & Defining Candidate Regions (~35 s)

## 🎯 Filo Logico
**Cuore della fase diagnostica:** spiega **come** siamo passati dal comportamento globale a individuare le posizioni bersaglio — evitando la trappola di guardare solo la flessibilità (`RMSF`).

## 🧠 Come Abbiamo Ragionato (Focus da dire a voce)
- **Perché `RMSF` da solo inganna:** un residuo può oscillare molto (`RMSF` alto, come nel C-terminale) ma restare comunque ben impacchettato coi suoi vicini (`<Q_i>` alto). Viceversa, un residuo può perdere contatti nativi critici (`<Q_i> < 0.60`) pur muovendosi meno!
- **La nostra regola di diagnosi:** incrociare **`RMSF`** + **`<Q_i>` a 400 K** + **perdita di H-bonds** sulle 4 regioni *Yang 1998*, sovrapponendo la **Functional Mask `3AAA`** (croci viola = vietate).
- **Le 3 zone / 4 candidate regions emerse in modo oggettivo:**
  1. **Repeat 1 (`28–37` loop & `46–55` core):** massimo crollo di contatti nativi (`<Q_i> < 0.60`, es. `K37`);
  2. **Giunzione Repeat 1 – Repeat 2 (`60–69`):** cerniera mobile `ASP 60` + turn teso `HIS 68`;
  3. **Ingresso C-terminal (`94–103`):** alta flessibilità `RMSF` e perdita di H-bonds verso `H7` (`T103`).

## 🖼️ Cosa Mettere su Figma
- **Accoppiata 2D + 3D ad altissimo impatto:**
  - Sinistra (~65%): `PRESENTAZIONE/immagini/02_wt_baseline/WT_structural_regions_corrected.png`
  - Destra (~35%): `PRESENTAZIONE/immagini/06_vmd_3d_da_scattare/mappa_calore_WT.png` *(Rosso = basso `<Q_i>`, Blu = stabile)*
- **In basso (3 tag sintetici):** `Target 1: Repeat 1 (28–37, 46–55)` · `Target 2: Rep1–Rep2 junction (60–69)` · `Target 3: C-term entry (94–103)` · `× Purple = Protected 3AAA Mask`

## 🗣️ Traccia Parlata Breve (EN)
> *"To pinpoint where to mutate, we avoided relying on RMSF alone, because high flexibility does not always mean contact loss. Pairing RMSF with per-residue Q-values at 400 K revealed a clear asymmetry: Repeat 1 loses the most native contacts, the Repeat 1–2 junction acts as a mobile hinge, and the C-terminal entry shows high flexibility. Overlaying our 3AAA functional mask left us with clean, well-defined candidate regions—now we needed to decide which specific substitutions to introduce."*

## ⚡ Importante
- Risolve definitivamente la nota `<aside>` su Slide 9 (*sistemare le regioni candidate*) e crea il ponte naturale verso Slide 10!
