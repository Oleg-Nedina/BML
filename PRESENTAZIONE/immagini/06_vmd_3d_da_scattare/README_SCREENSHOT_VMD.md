# 📸 Screenshot 3D VMD da scattare e salvare in questa cartella

Tutti gli script VMD sono già pronti e aggiornati ai confini **Yang et al. (1998)** (`1–27`, `28–60`, `61–93`, `94–118`).
Dopo aver aperto ogni scena in VMD, orienta bene la proteina e salva da menu:
`File -> Render -> Snapshot` (oppure `TachyonInternal` per qualità massima) direttamente in:
`PRESENTAZIONE/immagini/06_vmd_3d_da_scattare/`

| # | Nome file consigliato | Comando da lanciare (da `BML/`) | Cosa mostrare nella foto |
| :-: | :--- | :--- | :--- |
| **1** | `01_2MYO_regioni_e_mask3AAA.png` | `vmd -e scripts/viz_01_structure_and_mask.tcl` | Le 4 regioni Yang 1998 + Triade `TRP 8, ASP 44, GLU 78` (opzionale: accendi `Surf` Rep 5 per la nuvola rossa dei 24 residui della Functional Mask) |
| **2** | `box_periodico_solvato_TIP3P_Ioni_consistent.png` | `vmd -e scripts/viz_02_solvated_box.tcl` | Box iniziale WT; quattro regioni come `viz_01`, Na+ viola, Cl- giallo, acqua azzurro-grigio molto trasparente. Rendering HQ: istruzioni sotto. |
| **3** | `03_WT_400K_mappa_instabilita_Qi.png` | `vmd -e scripts/viz_03_wt_instability.tcl` | Mappa di calore 3D `<Q_i>` del WT a `400 K` (Rosso = regioni deboli / Blue = stabili) |
| **4** | `04_zoom_mutazioni_K37L_H68G_T103L.png` | `vmd -e scripts/viz_04_mutations_zoom.tcl` | Sovrapposizione WT (Rosso) vs siti mutati `LEU 37`, `GLY 68`, `LEU 103` + ponte H protetto `HIS 40 – SER 74` |
| **5** | `05_confronto_3D_WT_vs_Triplo_400K.png` | `vmd -e scripts/viz_06_wt_vs_triple_400K.tcl` | **Foto clou per le slide finali!** `WT` (Rosso trasparente, aperto a `2.5 ns`) vs `Triplo` (Viola solido, compatto) — opzionale una seconda foto con Rep 1 accese per evidenziare `H6` e `H7`! |

## 📸 MOMENTO FOTO PER LE SLIDE (VMD) — box WT con colori coerenti

Lo script prepara soltanto la scena: **esecuzione e rendering a cura dell'utente**.
Non modifica coordinate, PSF/PDB o input NAMD e non sovrascrive
`box_periodico_solvato_TIP3P+Ioni.png`.

### Rendering HQ, Linux e Windows

Aprire una nuova sessione VMD con directory di lavoro `BML/`. In
`Extensions -> Tk Console` eseguire il blocco seguente. Se la scena è già stata
caricata con `vmd -e scripts/viz_02_solvated_box.tcl`, saltare la prima riga:

```tcl
source scripts/viz_02_solvated_box.tcl
render format Tachyon TGA
render aasamples Tachyon 12
render aosamples Tachyon 24
render Tachyon "${solvated_box_output}.dat" "[render options Tachyon] -res 3200 2400"
exec magick "${solvated_box_output}.dat.tga" "${solvated_box_output}.png"
```

- `source`: carica gli input WT e imposta la scena e il percorso di output.
- `render format`: seleziona TGA anche su Windows, dove il default può essere BMP.
- `aasamples`: 12 campioni antialiasing; `aosamples`: 24 campioni per l'AO.
  Sono impostazioni grafiche, non parametri della simulazione.
- `render Tachyon`: usa il comando del renderer configurato in VMD e impone
  **3200 × 2400 pixel**, indipendentemente dalla risoluzione del monitor.
  Il rapporto 4:3 corrisponde alla finestra interattiva impostata dallo script.
  Con il comando standard VMD, l'immagine intermedia è
  `${solvated_box_output}.dat.tga`.
- `exec magick`: converte realmente il TGA in PNG, senza ridimensionarlo.
  Richiede **ImageMagick 7** disponibile nel `PATH` di VMD; il percorso finale è
  `PRESENTAZIONE/immagini/06_vmd_3d_da_scattare/box_periodico_solvato_TIP3P_Ioni_consistent.png`.
  Se ImageMagick manca, conservare il TGA e convertirlo con un editor compatibile:
  rinominare semplicemente `.tga` in `.png` **non** converte il formato.

Il renderer **Tachyon esterno** deve essere disponibile nella propria installazione
VMD. Per verificare i metodi e il comando configurato usare `render list` e
`render options Tachyon`. Se il comando Tachyon è stato personalizzato, controllare
il nome dell'output intermedio prima della conversione.

**Fallback con il renderer incorporato** (risoluzione effettiva legata alla
dimensione della finestra accettata dal sistema):

```tcl
display resize 3200 2400
display update ui
puts "Dimensione effettiva: [display get size]"
render format TachyonInternal TGA
render aasamples TachyonInternal 12
render aosamples TachyonInternal 24
render TachyonInternal "${solvated_box_output}.tga"
exec magick "${solvated_box_output}.tga" "${solvated_box_output}.png"
```

Non usare Snapshot per l'immagine finale con AO: l'ambient occlusion è una
proprietà del ray tracing, non della schermata OpenGL.

### Quality control prima di usare la figura

- Quattro NewCartoon `0.30 20.0 4.1 0`, materiale `AOChalky`, come `viz_01`:
  1–27 blu (0), 28–60 ciano (10), 61–93 arancione (3), 94–118 verde (7).
  Controllare anche la continuità visiva alle tre giunzioni.
- Tutti i 23 SOD viola (11) e 18 CLA gialli (4) sono selezionati in VDW;
  la sovrapposizione prospettica può nascondere alcuni ioni, non li elimina.
  Lo script interrompe l'allestimento se i conteggi caricati non corrispondono.
- Tutte le 6535 acque restano selezionate in `Lines 1.0`, ColorID 32 riservato
  (RGB 0.78/0.85/0.90), materiale dedicato con opacità 0.10.
  Il colore dell'acqua non ridefinisce nessuno dei quattro colori proteici.
- Tutti gli spigoli del box sono nell'inquadratura; proteina e ioni sono leggibili
  attraverso l'acqua. La vista iniziale è obliqua ma la proiezione è ortografica.
  Se necessario, orientare la **scena** con il mouse prima del rendering.
- Cella iniziale WT: **71.840 × 58.972 × 54.840 Å**; centro
  **(7.735, −8.087, 86.003) Å**, come nei `.conf` WT.
  Non è una misura del box NPT a fine traiettoria.
- Nota di provenienza: il `CRYST1` del PDB riporta
  71.843 × 58.976 × 54.879 Å e `01_structures/pbc_box_params.txt` riporta il centro
  (7.713, −8.094, 86.015) Å. La figura segue esplicitamente i `.conf` WT richiesti;
  questi file non vengono corretti né riscritti.
- Confermare PNG reale a 3200 × 2400 pixel per il percorso HQ, sfondo bianco,
  assi assenti e figura originale ancora presente.

**Fonti:** `scripts/viz_01_structure_and_mask.tcl`;
`04_md_simulations/WT/wt_400K_seed1.conf` (vettori e centro);
`01_structures/2myo_wb_ionized.psf` (composizione);
[VMD, colori](https://www.ks.uiuc.edu/Research/vmd/current/ug/node83.html),
[materiali](https://www.ks.uiuc.edu/Research/vmd/current/ug/node136.html),
[display](https://www.ks.uiuc.edu/Research/vmd/current/ug/node126.html),
[render](https://www.ks.uiuc.edu/Research/vmd/current/ug/node147.html),
[rendering di alta qualità e conversione](https://www.ks.uiuc.edu/Research/vmd/current/ug/node112.html);
[PBCTools, sezioni 3 e 9](https://www.ks.uiuc.edu/Research/vmd/plugins/pbctools/).
