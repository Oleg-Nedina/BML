# 🎨 Guida Completa alle Immagini, ai Colori e a Come Leggerle (`guida_immagini_e_colori.md`)

Questa guida spiega **ogni singola immagine** presente in `PRESENTAZIONE/immagini/` (sia i **26 grafici `.png` già pronti**, sia i **5 screenshot 3D da scattare in VMD**): **cosa rappresenta ogni colore, linea, banda ombreggiata o barra d'errore** e **cosa far notare a voce** durante la presentazione.

---

## 🎯 Convenzione Colori Unificata (Palette Figma — Sfondo Trasparente PNG)

Tutti i grafici sono esportati in **inglese** con **sfondo trasparente (`transparent=True`)** sulla palette coordinata delle slide:

| Elemento | Colore fisso (Hex) | Dove appare |
| :--- | :--- | :--- |
| **Wild-Type (`WT`, `2MYO`) / `400 K` / Soglie** | 🔴 **Red** (`#e63946`) | Curve WT, stress `400 K`, soglia `0.60`, perdite `Δ<Q_i> < 0`, struttura ghost in VMD `viz_06` |
| **`K37L`** (Singolo — Repeat 1) | 🩵 **Light blue** (`#a8dadc`) | Grafici comparativi 5 sistemi (`fig9–11`, `05`, `06`), singoli `BuildModel` |
| **`T103L`** (Singolo — C-terminal) | 💠 **Sky blue** (`#6fa3bc`) | Grafici comparativi 5 sistemi (tinta intermedia tra `#a8dadc` e `#457b9d`) |
| **`K37L+T103L`** (Doppio) / **`300 K`** | 🔵 **Medium blue** (`#457b9d`) | Controllo `300 K`, Doppio mutante, guadagni `Δ<Q_i> > 0`, Backbone RMSD / H-Bonds |
| **`K37L+H68G+T103L`** (**Triplo vincitore**) | 🟦 **Dark blue** (`#1d3557`) | Titoli/assi, **Triplo mutante vincitore**, Sito `3AAA` RMSD, Total H-Bonds |
| **Finestra finale 30% (`1.75–2.50 ns`)** | 🩵 **Light blue tenue** (`#a8dadc`, `alpha=0.25`) | Tutti i grafici temporali — zona su cui sono calcolate le medie |
| **Card legende / sfondi alternati** | 🤍 **Off-white** (`#f1faee`) | Legende e bande alternate delle 4 regioni *Yang et al. (1998)* (`#f1faee` / `#a8dadc`) |
| **Bande ombreggiate / Barre d'errore** | **Colore della curva (trasparente)** | **Deviazione standard inter-seed `± σ` (`ddof=1`, `n = 3`)** |
| **Linee sottilissime trasparenti** | **Colore della curva (`alpha=0.22`)** | Singole traiettorie individuali (`Seed 1`, `Seed 2`, `Seed 3`) |

---

## 📁 Cartella 1 — `immagini/01_struttura_2myo/` *(Slide 2 & 4 — Struttura statica `2MYO`)*

| File `.png` | Cosa rappresenta & Legenda colori | Cosa dire in 10 secondi |
| :--- | :--- | :--- |
| **`01_overall_protein_fold.png`** | Fold globale di `2MYO` in VMD (solenoide $\alpha$-elicoidale a 7 eliche `H1–H7`). | Presenta l'architettura compatta e modulare della Myotrophin (118 aa, monomero). |
| **`03_ankyrin_modules.png`** | Proteina colorata nelle **4 regioni *Yang et al. (1998)***: `N-term (1–27)`, `Repeat 1 (28–60)`, `Repeat 2 (61–93)`, `C-term (94–118)`. | Spiega la suddivisione comune usata per tutta l'analisi dinamica e il design. |
| **`04_helix_turn_helix.png`** | Zoom sul motivo canonico *helix–turn–helix* di un Ankyrin repeat. | Mostra come le coppie di $\alpha$-eliche antiparallele si impilano tra loro. |
| **`05_hairpin_loops.png`** | Zoom sui 2 loop $\beta$-hairpin sporgenti (`32–36` e `65–69`), faccia concava di legame ad Actin-Capping Protein. | Collega la struttura alla funzione biologica (dove **non** dobbiamo mutare!). |
| **`08_rsa_distribution.png`** | Accessibilità relativa al solvente (**RSA**, *Tien et al. 2013*) per residuo (`1–118`). Barra bassa (`< 0.05`) = residuo sepolto nel core; barra alta = esposto in superficie. | Dimostra che `19` residui formano il core idrofobico sepolto (`ALA42, ILE50, LEU51, LEU54`). |
| **`09_hydrophobic_packing.png`** | Vista 3D del core idrofobico sepolto tra le eliche. | Introduce perché riempire le cavità idrofobiche del core (es. `K37L`, `T103L`) stabilizza il fold. |

---

## 📁 Cartella 2 — `immagini/02_wt_baseline/` *(Slide 5 — Baseline WT `300 K` vs `400 K`)*

| File `.png` | Cosa rappresenta & Legenda colori | Cosa dire in 10 secondi |
| :--- | :--- | :--- |
| **`fig5_wt_baseline_plots.png`** | **4 pannelli master del WT:** **(A)** RMSD (`300 K` Blu vs `400 K` Rosso); **(B)** $Q(t)$ (`all-all` e `hydrophilic-all`); **(C)** RMSF per residuo con bande regioni *Yang 1998*; **(D)** `<Q_i>` a `400 K` (pallini blu = Functional Mask `3AAA`, pallini rossi = top residui instabili dello scaffold, tratteggiata rossa = soglia `0.60`). | Mostra in una sola figura perché `400 K` rivela i punti deboli del WT senza denaturarlo subito e individua i target. |
| **`fig5b_wt_analysisMD_observables.png`** | **4 osservabili `analysisMD.tcl` del WT (`300 K` vs `400 K`):** `% α-Helix`, `H-Bonds`, `Rgyr`, e `$Q(t)$` separato per le 4 regioni *Yang 1998*. | Evidenzia il crollo di **Ankyrin Repeat 1 (`28–60`)** rispetto alle altre 3 regioni. |
| **`WT_RMSD_time.png`**, **`WT_Q_time.png`**, **`WT_Rg_SASA.png`**, **`WT_Alpha_Hbonds.png`**, **`WT_Q_regions.png`**, **`WT_structural_regions_corrected.png`** | Versioni singole/ingrandite di ciascun pannello del WT (`300 K` Blu vs `400 K` Rosso), ideali se vuoi mettere un singolo grafico molto grande per slide. | Scegli questi se preferisci slide ariose con 1 grafico grande invece di 4 quadranti. |

---

## 📁 Cartella 3 — `immagini/03_screening_mutazioni/` *(Slide 6–7 — Screening Multi-Strumento & Scarti)*

| File `.png` | Cosa rappresenta & Legenda colori | Cosa dire in 10 secondi |
| :--- | :--- | :--- |
| **`fig6_ankyrin_consensus_alignment.png`** | Matrice di allineamento dei moduli di `2MYO` contro il consenso *Mosavi et al. (2002)*. **Light blue** (`#a8dadc`) = residuo già consenso; **Medium blue** (`#457b9d`) = hotspot candidato da mutare; **Rosso** (`#e63946`) = Functional Mask `3AAA` vietata. | Mostra graficamente come abbiamo unito biologia evolutiva e vincolo funzionale prima ancora di lanciare FoldX. |
| **`fig7_foldx_position_scan_heatmap.png`** | Barplot orizzontale delle Top 20 mutazioni stabilizzanti da FoldX `PositionScan` (`88/88` posizioni, $\Delta\Delta G < 0$), colorate per regione *Yang 1998* (`Light blue` N-term, `Red` Repeat 1, `Medium blue` Repeat 2, `Dark blue` C-term). | Visualizza l'imbuto da `1.760` mutazioni fino ai migliori candidati energetici. |
| **`fig8_consensus_energy_breakdown.png`** | Decomposizione energetica e confronto incrociato dei 5 pilastri (MD + FoldX + FireProt + ThermoMPNN + Consenso) sui candidati shortlistati in scala blu Figma (`Dark/Medium/Light/Sky blue`). | Dimostra che non ci siamo fidati di un solo software ma della convergenza di strumenti indipendenti. |
| **`fig8b_buildmodel_singles_doubles_epistasis.png`** | **Grafico chiave di Fase 3:** $\Delta\Delta G$ `FoldX BuildModel` ($n = 5$, matched WT) di singole (`Light blue`), doppie (`Medium blue`) e triplo (`Dark blue = -5.03 kcal/mol`) + accoppiamento epistatico ($\Delta\Delta\Delta G$: `Dark blue` additivo vs `Red` sub-additivo). | Spiega *perché* abbiamo portato in MD esattamente `K37L`, `T103L`, il Doppio additivo e il Triplo. |

---

## 📁 Cartella 4 — `immagini/04_confronto_tutti_mutanti_3seeds/` *(Slide 9 — Confronto 5 Sistemi, Triplicato `n = 3`)*

| File `.png` | Cosa rappresenta & Legenda colori | Cosa dire in 10 secondi |
| :--- | :--- | :--- |
| **`fig9_matched_q_time_and_repeats.png`** | **4 pannelli su tutti e 5 i sistemi (`n = 3`, $\mu \pm \sigma$):** **(A)** `Q: hydrophilic-all(t)` con bande `± σ`; **(B)** `Q: all-all(t)` con bande `± σ`; **(C)** Barplot delle 3 classi Bekker con barre d'errore; **(D)** Barplot delle 4 regioni *Yang 1998* (linea rossa `Q = 0.60`). | Mostra che tutti i mutanti (scala Blu) battono il WT (Rosso), ma il **Triplo (Dark Blue `#1d3557`)** unisce alto $Q$ e **varianza minuscola** (`p = 0.0011**`!), a differenza del Doppio molto più disperso. |
| **`fig10_per_residue_delta_qi_and_rmsf.png`** | **3 pannelli residuo-per-residuo (`1–118`, `n = 3`):** **(A)** `<Q_i>` con bande `± σ` su WT e Triplo; **(B)** $\Delta\langle Q_i \rangle$ (Triplo − WT): barre **Medium Blue** = residui guariti/stabilizzati (`+`), **Rosse** = ridotti (`-`), linee tratteggiate Dark Blue = siti mutati `37, 68, 103`, linea Dark Blue = Doppio; **(C)** `RMSF(Cα)` sovrapposto. | Dimostra *dove* agiscono le 3 mutazioni lungo la sequenza: guarigione netta in **Repeat 1** (`28–60`) e **C-terminal** (`94–118`). |
| **`fig11_epistatic_cycle_and_observables.png`** | **Sintesi multi-metrica 5 sistemi (`n = 3`, $\mu \pm \sigma$):** **(A)** Backbone RMSD (`Medium blue`) vs Sito Funzionale `3AAA` RMSD (`Dark blue`); **(B)** SASA totale + `Rgyr`; **(C)** Conteggio residui critici dello scaffold (`<Q_i> < 0.60`); **(D)** Scatter correlazione $\Delta\Delta G_{\text{FoldX}}$ (asse X invertito) vs `Q_all` in MD. | **Slide di sintesi potentissima:** dimostra la concordanza tra predizione statica (FoldX) e dinamica MD, e che il **Triplo (Dark Blue)** è #1 su RMSD, Sito `3AAA`, SASA e taglio dei residui critici (`p = 0.048*`)! |

---

## 📁 Cartella 5 — `immagini/05_focus_WT_vs_Triplo_3seeds/` *(Slide 10–11 — Focus 1-vs-1 `WT` vs `Triplo`, `n = 3`)*

| File `.png` | Cosa rappresenta & Legenda colori | Cosa dire in 10 secondi |
| :--- | :--- | :--- |
| **`01_WT_vs_Triplo_Q_value_tempo_e_moduli.png`** | Confronto pulito 1-vs-1 **WT (Red `#e63946`)** vs **Triplo (Dark Blue `#1d3557`)** (`n = 3`): curve dei 3 singoli seed (sottili) + media (spessa) + banda `± σ`, più barplot classi Bekker e 4 regioni *Yang 1998*. | Impatto visivo immediato: le bande `± σ` di WT e Triplo su `Q_all` e `Q_phil` **non si sovrappongono** (`p = 0.0011**` e `p = 0.0059**`)! |
| **`02_WT_vs_Triplo_RMSD_Rgyr_SASA_3AAA.png`** | **4 curve temporali 1-vs-1 (`n = 3`):** **(A)** Backbone RMSD; **(B)** Sito Funzionale `3AAA` RMSD; **(C)** `Rgyr`; **(D)** `SASA`. Linee sottili = 3 seed; spesse = media; bande = `± σ`. | Il Triplo (Dark Blue) resta molto più vicino alla struttura nativa e protegge la **Functional Mask `3AAA`** (`4.02 Å` vs `5.28 Å` del WT, `-23.7%`). |
| **`03_WT_vs_Triplo_per_residuo_Qi_e_RMSF.png`** | Versione 1-vs-1 pulita di `<Q_i>`, $\Delta\langle Q_i \rangle$ (`Medium blue` `+` / `Red` `-`) e `RMSF` con bande `± σ`. | Mostra senza distrazioni il guadagno locale di `K37L`, `H68G`, `T103L`. |
| **`05_hbonds_comparison_WT_vs_Mutants.png`** | **Nuova metrica Prof. — H-Bonds (`3.5 Å / 30°`, `n = 3`):** **(A)** H-bonds totali nel tempo; **(B)** H-bonds backbone (eliche) nel tempo; **(C)** Barplot medie finali ± σ (`Dark blue` = Totali, `Medium blue` = Backbone). | Tutti i mutanti aumentano la rete di H-bonds; il Triplo sale da `44.5` a **`47.6`** totali e da `29.7` a **`32.0 ± 0.9`** backbone (varianza dimezzata!). |
| **`06_alpha_helices_timeline_and_H1_H7_behavior.png`** | **Nuova metrica Prof. — 7 $\alpha$-Eliche (`H1–H7`, `n = 3`):**<br>**(A & B)** Heatmap STRIDE d'ensemble (`WT` vs `Triplo`) in gradiente Figma: **Off-white (`0.0`)** = Coil/Turn in tutti i seed, **Light/Medium blue (`0.33–0.67`)** = $\alpha$-elica solo in 1–2 seed, **Dark blue (`1.0`)** = $\alpha$-elica conservata in **3/3 seed**; linee rosse orizzontali = confini *Yang 1998*.<br>**(C)** Barplot persistenza (%) di ciascuna delle 7 eliche (`H1–H7`) con barre `± σ`.<br>**(D)** Distanza end-to-end $d(C_{\alpha,N}\text{--}C_{\alpha,C})$ delle ultime eliche `H6` (tratteggiata) e `H7` (continua) con bande `± σ`. | **Figura da 30 e lode:** guarda le bande Dark Blue più piene nel Triplo su **`H3` (`66% -> 89%`, Repeat 1)** e sull'ultima elica **`H7` C-cap (`69.6 ± 25.7% -> 84.7 ± 2.7%`, varianza tagliata di 10×!)**! |

---

## 📁 Cartella 6 — `immagini/06_vmd_3d_da_scattare/` *(8 Screenshot 3D VMD già scattati e pronti!)*

| File `.png` pronto & Script VMD | Legenda esatta dei colori 3D in VMD | Dove usarla |
| :--- | :--- | :--- |
| **`Struttura_2MY0.png`**<br>(`viz_01_structure_and_mask.tcl`) | **Blu** = N-term (`1–27`); **Ciano** = Repeat 1 (`28–60`); **Arancione** = Repeat 2 (`61–93`); **Verde** = C-term (`94–118`). **Bastoncini Rossi** = triade funzionale (`TRP 8, ASP 44, GLU 78`). **Bastoncini colorati per atomo** = rete H-bond `HIS 40 – SER 74` e `LYS 37 – HIS 67 – GLY 35`. *(Nuvola Rossa = 24 residui Functional Mask `3AAA`.)* | Slide 2 / Slide 4 |
| **`box_periodico_solvato_TIP3P+Ioni.png`**<br>(`viz_02_solvated_box.tcl`) | **Proteina al centro** = gradiente arcobaleno N-term $\to$ C-term (`Index`); **Sfere Blu (`23`)** = ioni $\text{Na}^+$; **Sfere Arancioni (`18`)** = ioni $\text{Cl}^-$; **Reticolo Ciano trasparente** = `6.535` acque `TIP3P`; **Bordo Nero** = cella periodica PBC (`71.8 × 59.0 × 54.8 Å`). | Slide 4 (Setup MD) |
| **`mappa_calore_WT.png`**<br>(`viz_03_wt_instability.tcl`) | **Ombra Grigia trasparente** = struttura iniziale nativa (`Frame 0`). **Struttura opaca in scala Rosso–Bianco–Blu (`<Q_i>`)**: **Blu** = core stabile (`~0.95`), **Bianco/Rosa** = flessibile (`~0.70`), **Rosso acceso (+ bastoncini Licorice)** = punti deboli dello scaffold (`<Q_i> < 0.65`) su cui abbiamo mirato le mutazioni! | Slide 5 (Diagnosi WT) |
| **`3_muta.png`** + zoom singoli:<br>**`focus_K37L.png`**, **`focus_H68G.png`**, **`focus_T103L.png`**<br>(`viz_04_mutations_zoom.tcl`) | **Cartoon semitrasparente** colorato per regioni *Yang 1998*. **Bastoncini ROSSI brillanti** = residui WT originali (`LYS 37, HIS 68, THR 103`). **Bastoncini VERDI brillanti** = residui mutati (`LEU 37, LEU 103`) + **sfera VERDE sul $C_\alpha$ di `GLY 68`** (la Glicina non ha catena laterale!). **Bastoncini grigi sottili** (negli zoom singoli) = tasca locale vicina. **Bastoncini Viola** (`3_muta.png`) = ponte H protetto `HIS 40 – SER 74`. | Slide 7 (Design 3D) |
| **`WT_VS_3MUT_AFTER_SIM.png`**<br>(`viz_06_wt_vs_triple_400K.tcl`) | **Rosso trasparente** = Wild-Type a `2.5 ns / 400 K` (espanso/deformato). **Viola solido** = Triplo Mutante `K37L+H68G+T103L` allineato sul Frame 0 (compatto!). **Bastoncini a colori atomici** = `LEU 37, GLY 68, LEU 103`. **Sfera Gialla** = cerniera `ASP 60`. *(Eventuale superficie Ciano trasparente = Functional Mask `3AAA` intatta!)* | Slide 10 (Risultato Clou!) |
