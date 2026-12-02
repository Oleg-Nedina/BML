# 📸 Figure delle mutazioni — stile del report originale

Script: `scripts/viz_04_mutations_like_report.tcl`.

Questa versione torna alle figure in `report/03_utilities/`: **proteina intera
grigia, target evidenziato e vicini ciano**. Niente tavole SVG, miniature o
etichette sopra le strutture. Nessun comando di ridimensionamento e nessun
confronto bloccante con una viewport memorizzata.

## Esecuzione semplice

Con directory corrente `BML/`, anche nella sessione VMD già aperta:

```tcl
source scripts/viz_04_mutations_like_report.tcl
```

Le molecole già caricate vengono **nascoste, non cancellate**. Lo script
carica copie nuove delle tre coppie singole matched e apre K37L WT.
Non esegue altri script né parte automaticamente con il rendering.

Se il tentativo precedente ha stampato tutte e tre le coppie pronte e poi
`domain error`, ricaricare **lo stesso comando `source` nella stessa sessione**:
la versione corretta riutilizza le sei molecole già allineate e reinizializza
solo le viste. Non ripete il fit e non crea altre copie.

Per vedere la sostituzione:

```tcl
mutview K37L WT
mutview K37L MUT
```

Se vuoi, ruota/ingrandisci il WT con il mouse **prima** di chiamare la seconda
riga: `mutview` memorizza automaticamente la vista e la trasferisce al mutante.
Non serve un comando `save_view`. Valgono anche `T103L` e `H68G`.

Per salvare **tutti e sei i PNG**:

```tcl
mutrender
```

Aspetta il completamento senza ridimensionare o ruotare la finestra durante
l'export. Lo script non blocca un resize, ma avverte se le dimensioni effettive
dei due PNG non coincidono: in quel caso ripeti `mutrender` a finestra ferma.

Su Linux, in alternativa al primo `source`, si può avviare dalla cartella `BML/`:

```bash
vmd -e scripts/viz_04_mutations_like_report.tcl
```

Richiede VMD grafico, Tk ≥8.6 e TachyonInternal/PPM. Non richiede ImageMagick
o Python e non usa `render imagesize`.

## Output

Ogni `mutrender` crea una cartella nuova, senza sovrascrivere nulla:

```text
PRESENTAZIONE/immagini/regenerated/mutations_like_report/run_<data_ora>/
    K37L_WT.png       K37L_MUT.png
    T103L_WT.png      T103L_MUT.png
    H68G_WT.png       H68G_MUT.png
    render_info.txt
    INSERT_IN_REPORT.md
```

Apri i sei PNG per il controllo. Copia poi i blocchi di `INSERT_IN_REPORT.md`
nel report: contengono le coppie affiancate e i collegamenti relativi corretti
per un file Markdown nella cartella `report/`. Il report originale non viene
modificato automaticamente.

## Colori e contenuto

- Cartoon grigio chiaro, sfondo bianco, assi assenti.
- Carbonio del target: **K37L rosso, T103L blu, H68G arancione**, come nelle
  tue vecchie figure. N blu e O rosso permettono di riconoscere NZ e OG1.
- Per K37L/T103L, target = side chain + CA, senza N/C/O peptidici.
  Per HIS68/GLY68, backbone esplicito in entrambi: nessuna falsa side chain
  per la glicina e nessun H aggiunto.
- Contesto ciano sottile: side chain + CA dei residui con almeno un atomo
  pesante entro **5 Å dal target in almeno uno dei modelli**, usando lo stesso
  elenco nei due pannelli. È un contesto grafico, non una prova di interazione.
  ILE50/LEU51/PHE53 non sono forzati artificialmente nel contesto di K37.
- Modelli FoldX singoli e matched WT verificati; fit del mutante su 115 CA
  omologhi esclusi 37/68/103; una sola differenza di sequenza.
- Elementi mancanti X assegnati solo al target, dopo verifica dei nomi
  standard e senza cambiare coordinate. Nessuna carica assegnata.
- La vista iniziale è quella standard di VMD (`display resetview`), senza
  calcoli angolari automatici. **Non ricostruisce esattamente i vecchi JPG**,
  che non contengono le matrici della camera. Ruotare/zoomare il WT con il mouse
  se necessario: `mutview` conserva l'orientazione per il mutante. Le matrici
  degli altri modelli vengono preservate durante l'inizializzazione della vista.

## Collegamento con il discorso

Il discorso proposto è coerente se mantiene **could / potentially / hypotheses**:
le immagini illustrano la sostituzione della catena laterale.

- K37L: ammina terminale della lisina → catena ramificata della leucina.
- T103L: ossigeno dell'OH della treonina → catena alifatica della leucina.
- H68G: anello imidazolico → assenza di side chain carboniosa.

La limitata esposizione va sostenuta dai dati SASA citati nel report, non dal
solo cartoon. Questi modelli statici non dimostrano packing più favorevole
o rilassamento dello strain del turn. Non viene visualizzato un H della
glicina che non è presente nei PDB.

## QC prima dell'inserimento

Confermare identità, leggibilità dei target, medesima camera e dimensioni
PNG nella coppia, assenza di occlusioni importanti e immagini non tagliate.
Input, fit, vicini, elementi e camera sono registrati in `render_info.txt`.
Gli script precedenti, PDB/PSF e parametri MD non vengono riscritti.

**Fonti:** figure 2–4 di `report/03_mutation_hypothesis_and_screening.md`;
PDB in `03_mutations/final_models_pdb/`; esportazione in
`scripts/07_run_foldx_buildmodel.py`, righe 129–167; documentazione ufficiale
VMD e Tk citata nel nuovo script.

**Stato:** codice revisionato staticamente; nuovo rendering da eseguire
e validare dall'utente.
