# Slide 07 — WT Global Response: Why We Combine RMSD and $Q$-Value (~25 s)

## 🎯 Filo Logico
Non limitarti a dire "l'RMSD sale e il Q scende": spiega **perché da solo l'RMSD non basta** e perché incrociarlo col $Q$-value ci dà un'informazione fisica diversa!

## 🧠 Come Abbiamo Ragionato (Focus da dire a voce)
- **Perché non ci siamo fermati all'RMSD:** a `400 K` il backbone RMSD supera `7 Å` (contro `~2.6 Å` a `300 K`). Se guardassimo *solo* l'RMSD, penseremmo che la proteina si sia completamente denaturata.
- **Perché abbiamo aggiunto il $Q$-value:** il $Q$-value misura la conservazione dei **contatti locali nativi** (indipendentemente da rotazioni rigide dei moduli). Vedere che **~75% dei contatti nativi resta intatto** pur con `RMSD > 7 Å` ci ha subito acceso una lampadina: la proteina si sta **riarrangiando/aprendo tra moduli**, non sciogliendo completamente!

## 🖼️ Cosa Mettere su Figma
- **2 grafici grandi affiancati:**
  - Sinistra: `PRESENTAZIONE/immagini/02_wt_baseline/WT_RMSD_time.png`
  - Destra: `PRESENTAZIONE/immagini/02_wt_baseline/WT_Q_time.png`
- **1 frase di sintesi in fondo (in grassetto):** *High RMSD (`> 7 Å`) + preserved native contacts (`Q ≈ 0.75`) → conformational rearrangement, not full unfolding.*

## 🗣️ Traccia Parlata Breve (EN)
> *"To diagnose the wild-type response, we intentionally paired two complementary metrics. While backbone RMSD climbs above 7 angstroms at 400 K, RMSD alone cannot tell whether local interactions are actually broken. Adding the Q-value showed that about 75% of native contacts survive—indicating large conformational rearrangements rather than complete unfolding."*

## ⚡ Importante
- Non spiegare la definizione matematica di RMSD o $Q$ (il Prof. la sa già!): usa quei 10 secondi per spiegare **perché li hai usati insieme**.
