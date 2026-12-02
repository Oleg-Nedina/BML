# SESSION7 — Viste locali WT/mutante separate per K37L, H68G e T103L

**Data:** 1 dicembre 2026.
L'assistente ha letto sorgenti/PDB/documentazione e preparato nuovi file.
Nessun comando terminale, script Tcl/VMD/Python o simulazione eseguito
dall'assistente; nessun rendering prodotto, nessun commit/push.

## Richiesta e analisi

- Creare sei immagini distinte, con camera condivisa per ciascuna coppia,
  senza modificare `scripts/viz_04_mutations_zoom.tcl`.
- Il vecchio script sovrappone matched WT del triplo e triplo mutante,
  non applica un fit esplicito, usa target rosso/verde e sfera su GLY68.
  Le sue frasi di output attribuiscono meccanismi di stabilizzazione senza
  verificarli nella procedura di visualizzazione.
- Presenti tutte le coppie singole e i rispettivi matched WT in
  `03_mutations/final_models_pdb/`: K37L, H68G, T103L.
  Letta anche la procedura di esportazione in `07_run_foldx_buildmodel.py`,
  righe 129–167; nessuna nuova selezione energetica effettuata.
- Record ATOM letti: LYS37 con NZ nel WT, LEU37 nel singolo; HIS68 con anello
  e GLY68 con soli N/CA/C/O; THR103 con OG1 e LEU103 con CG/CD1/CD2.
  ILE50, LEU51 e PHE53 presenti nelle coordinate effettive.
  Le loro distanze da 37 non sono state ancora misurate in VMD.

## Scelte esplicite

- Il nuovo ordine cromatico richiesto blu/rosso/verde/viola corrisponde a
  ColorID 0/1/7/11 sui confini 1–27/28–60/61–93/94–118.
  È diverso da blu/ciano/arancione/verde del vecchio script e di `viz_01`;
  nessun file precedente o valore RGB è stato modificato.
- PDB FoldX dei target senza H: nessuna aggiunta di atomi, nessuna posizione
  dell'H dell'OH inventata. L'ammina positiva LYS è annotata come stato standard
  CHARMM (`top_all36_prot.rtf`, RESI LYS, righe 726–760), non come carica atomica
  NZ +1 né come protonazione/carica misurata nei PDB FoldX.
- Contesto C-terminale 112–117 rappresentato senza imporre un'assegnazione «H7».
  I record HELIX del PDB NMR grezzo non certificano la struttura secondaria
  delle copie FoldX.
- Il problema precedente di `magick` non raggiungibile viene evitato nel nuovo
  flusso: TachyonInternal -> PPM -> PNG tramite Tk ≥8.6. Questo percorso è
  documentato nelle API VMD/Tk, ma resta da provare nell'ambiente dell'utente.

## File nuovi

- `scripts/viz_04_mutations_matched_pairs.tcl`:
  - controlli su catena/CA/sequenza/identità/atomi/elementi;
  - fit rigido del mutante al proprio WT su CA, escludendo 37/68/103;
  - target Licorice per elemento, contesto grigio sottile e cartoon locale;
  - unione del contesto geometrico WT/mutante entro 4.5 Å, più i residui
    richiesti esplicitamente; il cutoff è grafico, non una prova d'interazione;
  - distanze minime atomi pesanti e catene laterali, con coppie atomiche,
    esportabili nei CSV; avvisi K37L per residui richiesti fuori cutoff;
  - camera calcolata dall'ingombro unito e orientata con riferimenti WT,
    quattro matrici identiche nei due membri, verifica runtime dell'uguaglianza;
  - comandi `show`, `save_view`, `render_pair`, `render_all`;
  - fallback esplicito alla coppia del triplo soltanto se manca una coppia singola;
  - sei PNG separati, protezione da sovrascrittura, provenienza e camera salvate.
- `PRESENTAZIONE/immagini/regenerated/mutations_matched_pairs/README.md`:
  analisi del vecchio script, fonti, istruzioni Linux/Windows, momento foto,
  QC e criteri di accettazione.

## Validazione pendente

Revisione soltanto statica. L'utente deve eseguire il nuovo script in una sessione
VMD grafica vuota da `BML/`, inviare il QC e controllare le viste prima del batch.
Restano da verificare compatibilità runtime, distanze effettive, leggibilità
e assenza di collisioni nelle etichette, inquadratura e dimensioni reali dei PNG.
Nessun nuovo valore RMSD/distanza o meccanismo di stabilizzazione è stato
dichiarato come risultato ottenuto.

Il renderer tenta una larghezza di 2400 pixel se supportata; altrimenti dichiara
il fallback alla finestra. Le dimensioni effettive devono essere lette dal PNG,
non dedotte dall'estensione del file o dalla richiesta al renderer.

## Primo tentativo dell'utente e correzione degli elementi mancanti

- L'utente ha avviato il nuovo script. La sua build VMD non supporta
  `render imagesize`; lo script ha correttamente dichiarato il fallback alla
  viewport effettiva **1194 × 883**. Non è un errore bloccante del renderer.
- L'allestimento si è invece fermato su `LYS37/N = X`: nei record FoldX letti
  mancano le colonne elemento. Il controllo iniziale rifiutava anche il caso
  recuperabile di elemento sconosciuto. Nessuna misura o immagine completata.
- Modificato soltanto il nuovo script: dopo controllo esatto di residuo e
  nomi atomici, i soli elementi mancanti X/vuoti del target vengono assegnati
  da una tabella esplicita C/N/O di nomenclatura proteica standard.
  Gli elementi noti in conflitto restano errori.
- L'assegnazione è annunciata, registrata in `element_repairs` nel CSV e
  verificata confrontando le coordinate prima/dopo. Nessun PDB o PSF riscritto,
  nessun atomo aggiunto, nessuna carica o topologia di simulazione modificata.
- L'utente deve ripartire da una sessione VMD vuota, perché il tentativo
  interrotto ha già creato parte delle molecole e il namespace.
  La correzione resta da verificare a runtime; rendering ancora pendente.
