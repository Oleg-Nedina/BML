# SESSION8 — Tavole semplici delle mutazioni per il report

**Data:** 2 dicembre 2026.
L'utente esegue VMD. L'assistente ha letto file/immagini e scritto un nuovo script
e le istruzioni; nessun comando terminale, Tcl/VMD/Python o rendering eseguito
dall'assistente, nessun commit/push.

## Richiesta e riferimento visivo

- L'utente preferisce uno stile simile alle figure di
  `report/03_mutation_hypothesis_and_screening.md`, meno affollato dell'ultima
  vista K37L, con WT/mutante ben abbinati e spiegazioni comprensibili.
- Esaminate le immagini in `report/03_utilities/`: cartoon neutro, target e
  contesto selezionato. Il problema della nuova vista precedente è anche
  tipografico: troppe etichette tecniche sopra il modello.
- Nuovo obiettivo: sei PNG locali puliti e tre tavole coordinate con miniatura
  di localizzazione, pannelli A/B e testi esterni, in inglese per il report.

## Evidenze lette negli output già prodotti dall'utente

- Ora presenti i sei record di `model_provenance.csv` della versione
  `mutations_matched_pairs`: tutte coppie `single`, riparazioni X->C/N/O
  registrate e fit_CA_RMSD_A riportato pari a 0.0.
  È ispezione di risultati salvati dall'utente, non un nuovo fit indipendente.
- In `local_environment.csv`, distanze minime fra tutti gli atomi pesanti:

  | Residuo rispetto a 37 | WT (Å) | K37L (Å) |
  |---|---:|---:|
  | ILE50 | 9.316 | 9.316 |
  | LEU51 | 9.338 | 8.106 |
  | PHE53 | 11.593 | 11.459 |

  Valori arrotondati dai file letti: nessuno dei tre è un vicino entro 5 Å
  nei due modelli ispezionati. Non forzarli nelle nuove viste locali.
  Il confronto non riguarda contatti dinamici o energie.
- Il CSV precedente include vicinanze al backbone e legami peptidici adiacenti:
  non tutti i residui selezionati sono informativi per illustrare una side chain.

## Implementazione separata

- `scripts/viz_04_mutations_report_simple.tcl` è autonomo; gli script precedenti
  e il report esistente non sono modificati.
- Coppie singole matched, controllo di CA/identità/sequenza/atomi ed elementi,
  riparazione esplicita dei soli elementi mancanti in memoria.
- WT nello stesso riferimento, poi mutanti sul proprio WT, usando 115 CA
  omologhi esclusi 37/68/103. Nessuna coordinata salvata su disco.
- Dettagli locali: cartoon molto chiaro, target con C scuro/N blu/O rosso.
  Per K37L/T103L mostra side chain+CA senza N/C/O peptidici, per distinguere NZ
  e OG1 senza altre etichette. Per HIS68 e GLY68 mostra il backbone in entrambi;
  niente falsa side chain/sfera nel pannello GLY.
- Al massimo due side chain di contesto per K37L/T103L, selezionate fra residui
  non adiacenti per minima distanza side-chain heavy-atom <=5 Å in almeno un
  membro. Stesso elenco nei pannelli; nessun contatto/interazione dedotto.
  H68G senza ulteriori bastoncini. Ritagli grafici non sono confini di eliche.
- Camera locale condivisa, verificata sulle quattro matrici, centro sul CA
  e scala calcolata dall'ingombro unito. Miniatura separata con palette
  blu/rosso/verde/viola e marcatore sul CA reale.
- Rendering incorporato TachyonInternal -> PPM -> PNG Tk >=8.6.
  Niente ImageMagick, Python o `render imagesize` non supportato dall'utente.
  Risoluzione effettiva letta dal PNG; nessun ingrandimento fittizio.
- Tre SVG auto-contenuti con rendering PNG incorporati, titoli/legende
  vettoriali esterni e freccia di sostituzione fra pannelli, non nella molecola.
  Sei PNG locali separati, tre PNG di localizzazione, metadati e galleria HTML.
- Generazione di blocchi Markdown per il report, con alternativa PNG se il
  visualizzatore non gestisce SVG incorporati. Nessuna sostituzione automatica
  di figure o didascalie originali.

## Output e prossimi passi

- Nuova cartella: `PRESENTAZIONE/immagini/regenerated/mutations_report_simple/`.
- Creato soltanto `README.md` con istruzioni, momento foto e criteri QC;
  non sono state generate immagini o nuove tabelle dall'assistente.
- Eseguire `source scripts/viz_04_mutations_report_simple.tcl` in una nuova
  sessione VMD grafica vuota da `BML/`, inviare il QC e controllare i dettagli.
- Dopo il controllo: `::mutreport::render_all`, oppure provare una coppia con
  `render_pair` e completare le altre singolarmente, poi `finish`.
- Verificare resa reale dei PNG/SVG, ritagli, identificabilità dei gruppi,
  leggibilità a dimensione report e compatibilità del visualizzatore.

**Stato:** revisione statica, non prova runtime né validazione visiva del nuovo
layout. Tutte le conseguenze energetiche/dinamiche restano ipotesi distinte
da queste rappresentazioni chimico-strutturali.

## Steering successivo: ritorno allo stile originale e rimozione del blocco viewport

- Il tentativo dell'utente di `render_pair K37L` della versione report_simple
  si ferma sul confronto della viewport anche dopo `display resize 1600 1200`
  e `display update ui`. Il controllo era troppo rigido; il log non identifica
  il motivo del cambiamento di dimensioni effettive. Non è un errore delle
  coordinate o della simulazione.
- L'utente richiede ora figure come quelle originali del report, da usare
  accanto a un discorso sulle ipotesi di stabilizzazione K37L/T103L/H68G.
- Creato un altro script indipendente, più essenziale:
  `scripts/viz_04_mutations_like_report.tcl`. Nessuna modifica ai precedenti.
- Proteina intera grigia, carbonio target rosso/blu/arancio secondo il report,
  N blu/O rosso e contesto ciano entro 5 Å, comune nella coppia.
  Niente miniature, SVG o etichette sovrapposte.
- Nessun resize programmato o vincolo rigido sulla viewport. `mutview` conserva
  automaticamente la camera quando si passa WT/MUT; `mutrender` congela la
  camera nella coppia. Le dimensioni PNG vengono riportate, con avviso non
  bloccante se differiscono.
- Può essere caricato nella sessione attuale: conserva e nasconde le molecole
  precedenti, senza cancellarle. Carica copie nuove dei PDB matched singoli.
- Ogni export crea una cartella `run_<data_ora>` nuova in
  `PRESENTAZIONE/immagini/regenerated/mutations_like_report/`, con sei PNG,
  metadati e blocchi Markdown per il report. Niente ImageMagick/Python.
- Il discorso resta formulato come ipotesi; esposizione SASA, packing e strain
  non vengono dichiarati dimostrati dal rendering.
- Creato README dedicato con momento foto, comandi Linux/Windows e QC.
  Esecuzione e resa di quest'ultima versione ancora da validare dall'utente.

## Correzione nello stesso script dopo errore della camera

- L'utente riferisce tre coppie singole caricate con RMSD CA di fit stampato
  `0.000000 A`, poi `domain error: argument not in valid range`; l'export
  viene correttamente fermato perché l'inizializzazione non è terminata.
- La sequenza del log colloca il problema dopo i fit, nell'avvio della vista.
  Senza stack completo non è identificata la singola operazione matematica.
  Eliminata la camera angolare personalizzata: ora si usa `display resetview`
  nativo, con successivo trasferimento della stessa vista ai due modelli.
- Salvate/ripristinate le matrici degli altri modelli durante il reset;
  registrata anche l'altezza del display per conservarla nella coppia.
- Modificato **lo stesso** `viz_04_mutations_like_report.tcl`, non creato un
  altro visualizzatore. Il nuovo caricamento riconosce le tre coppie già
  complete, riusa i loro ID e non ripete il fit o il caricamento dei PDB.
- Nuovo `source` nella sessione attuale da eseguire dall'utente; rendering
  ancora non prodotto/validato dall'assistente.
