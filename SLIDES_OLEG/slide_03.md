# Slide 03 — Structural Quality Audit & Hydrophobic Packing (~25 s)

## 🎯 Filo Logico
Mostra al Prof. che **non abbiamo buttato il PDB dentro NAMD alla cieca**, ma abbiamo verificato completezza, stabilizzatori intrinseci e distribuzione core/superficie.

## 🧠 Come Abbiamo Ragionato (Focus da dire a voce)
- **Step 1 (Data hygiene):** controllato che tutti i `118` residui e tutti i `902` atomi pesanti fossero presenti (`0` gap/missing atoms $\rightarrow$ nessun loop da ricostruire artificialmente).
- **Step 2 (Capire cosa tiene in piedi la proteina):** nessuna delle 3 cisteine forma ponti disolfuro (`0` S–S) $\rightarrow$ la stabilità dipende quasi tutta dal **packing idrofobico del core** e dalla rete di H-bond/ponti salini.
- **Step 3 (RSA):** separare i residui sepolti (`core` centrale nei 2 repeat) da quelli esposti in superficie ci servirà dopo per **scartare mutazioni idrofobiche esposte** (rischio aggregazione!).

## 🖼️ Cosa Mettere su Figma
- **Box sinistra (Check strutturale):** `118/118 residues · 902/902 heavy atoms (0 missing)` · `0 disulfide bonds (3 reduced Cys)` · `21 H-bonds · 2 salt bridges`
- **Immagini TOP (affiancate):**
  - `PRESENTAZIONE/immagini/01_struttura_2myo/08_rsa_distribution.png`
  - `PRESENTAZIONE/immagini/01_struttura_2myo/09_hydrophobic_packing.png`

## 🗣️ Traccia Parlata Breve (EN)
> *"Before simulating, we audited the PDB structure: all 118 residues and 902 heavy atoms are complete, and the three cysteines form no disulfide bonds. Relative solvent accessibility showed that the two central repeats form buried hydrophobic cores—meaning stability mainly relies on local packing, and guiding us later to avoid exposing hydrophobic mutations on the surface."*

## ⚡ Importante
- Non elencare i nomi dei 19 residui sepolti: sottolinea il **perché** ci serve questa analisi (capire *su cosa* si regge il fold).
