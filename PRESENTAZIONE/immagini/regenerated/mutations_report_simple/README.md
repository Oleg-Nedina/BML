# 📸 MOMENTO FOTO PER LE SLIDE / REPORT — versione semplice

Nuovo script indipendente:
`scripts/viz_04_mutations_report_simple.tcl`.

**Stato:** preparato e revisionato staticamente; da eseguire e controllare
in VMD dall'utente. Gli script precedenti, le immagini del report e il testo
di `report/03_mutation_hypothesis_and_screening.md` non vengono modificati.

## Come appariranno le figure

Una tavola coordinata per K37L, T103L e H68G:

1. **Miniatura a sinistra:** proteina intera, quattro regioni blu/rosso/verde/viola,
   con un marcatore nero sul **vero CA del sito**. Serve solo a localizzare il sito.
2. **Pannello A:** ingrandimento del matched WT.
3. **Pannello B:** stesso ingrandimento del singolo mutante FoldX.
4. Titoli e brevi spiegazioni chimiche in inglese **fuori** dalle strutture,
   con caratteri normali; nessuna etichetta VMD sovrapposta ai bastoncini.

I pannelli locali usano cartoon grigio chiaro e target ben contrastato:
**C grigio scuro, N blu, O rosso**. Il target comprende catena laterale e CA;
così l'unico N di LYS37 è NZ e l'unico O di THR103 è OG1. Per **entrambi**
HIS68 e GLY68 si mostrano invece anche gli atomi pesanti del backbone:
non viene inventata una catena laterale o una sfera sostitutiva per la glicina.
I ritagli iniziali del backbone sono 32–45, 99–107 e 64–71 rispettivamente,
più brevi ancoraggi attorno agli eventuali residui di contesto: sono scelte
grafiche, non nuovi confini di eliche o repeat.

## Esecuzione — Windows e Linux

Aprire una **nuova sessione VMD grafica vuota**, con directory corrente `BML/`.
Da Tk Console:

```tcl
source scripts/viz_04_mutations_report_simple.tcl
```

In alternativa, dal terminale Linux nella cartella `BML/`:

```bash
vmd -e scripts/viz_04_mutations_report_simple.tcl
```

`source` controlla e allinea le coppie, prepara le viste e apre K37L WT.
**Non avvia rendering e non crea risultati numerici su disco.**

Controllare una vista per volta:

```tcl
::mutreport::show K37L WT
::mutreport::show K37L MUT
::mutreport::show T103L WT
::mutreport::show T103L MUT
::mutreport::show H68G WT
::mutreport::show H68G MUT
::mutreport::locate K37L
```

Se si ruota o ingrandisce manualmente una vista, memorizzarla **prima**
di passare all'altro stato:

```tcl
::mutreport::save_view
```

La camera locale viene condivisa esattamente nella coppia. La camera della
miniatura è separata. Non ridimensionare la finestra fra preparazione ed export.

Dopo il controllo:

```tcl
::mutreport::render_all
```

Per provare prima una sola tavola:

```tcl
::mutreport::render_pair K37L
```

Poi esportare le altre con `render_pair T103L` e `render_pair H68G`,
e creare la galleria con `::mutreport::finish`. **Non** usare `render_all`
se una coppia è già esportata: la protezione da sovrascrittura bloccherà il batch.

## Output e inserimento nel report

Tutti i nuovi file sono in questa cartella:

- `K37L_pair.svg`, `T103L_pair.svg`, `H68G_pair.svg`: tre tavole complete,
  con PNG incorporati, titoli e legende vettoriali.
- `panels/*_WT.png`, `panels/*_MUT.png`: i sei ingrandimenti separati, senza testi.
- `panels/*_location.png`: tre miniature della proteina intera.
- `index.html`: galleria da aprire nel browser per controllare le tre tavole.
- `report_figures.md`: blocchi Markdown da copiare nel report dopo la verifica.
- `*_provenance.csv`, `*_geometry.csv`, `*_camera.dat`: input, riparazioni dei
  metadati elemento, distanze statiche, selezioni, matrici e dimensioni effettive.

Esempio di collegamento **da un file Markdown nella cartella `report/`**:

```markdown
![K37L: matched WT and single mutant](../PRESENTAZIONE/immagini/regenerated/mutations_report_simple/K37L_pair.svg)
```

Gli SVG sono auto-contenuti: le immagini molecolari sono incorporate, non
collegate a percorsi esterni. **Non sono strutture molecolari vettoriali**:
sono rendering PNG con impaginazione vettoriale.
Se il visualizzatore del report non supporta SVG con immagini incorporate,
i blocchi generati offrono anche una tabella con i due PNG affiancati.
Per una versione PDF si può aprire la tavola nel browser e usare Stampa/Salva
come PDF; nessun convertitore esterno viene installato o eseguito dallo script.

## Regole scientifiche e tecniche

- Usa esclusivamente le tre coppie singole matched in
  `03_mutations/final_models_pdb/`. Se manca un file, si ferma:
  nessun passaggio implicito al triplo.
- Verifica CA ordinati A:1–118, identità WT dei siti 37/68/103, singola
  differenza di sequenza e insieme esatto degli atomi del target.
- Per gli elementi mancanti `X` nei FoldX assegna C/N/O da nomi atomici
  standard verificati, solo in memoria, controllando che le coordinate
  non cambino. Gli elementi noti in conflitto restano errori.
- Fit su 115 CA omologhi, esclusi 37/68/103. Prima porta i WT nel riferimento
  comune K37L WT; poi ciascun mutante sul proprio WT. Si registrano separatamente
  queste trasformazioni. Non vengono riscritti PDB, PSF o input MD.
- Per K37L/T103L mostra al massimo **due** catene laterali di contesto in ciano:
  non adiacenti in sequenza, ordinate per distanza minima fra atomi pesanti
  di catena laterale (CA escluso), entro **5 Å in almeno uno dei due modelli**.
  L'elenco mostrato è identico nei due pannelli; le posizioni restano quelle
  effettive. Il contesto visualizzato include anche il CA come ancoraggio.
- Per H68G omette deliberatamente le altre catene laterali. Il CSV delle distanze
  contiene solo l'intestazione: non è un'analisi di contatti incompleta.
- Non forza ILE50/LEU51/PHE53 nel contesto di K37. I precedenti CSV hanno già
  mostrato che non sono vicini entro 5 Å nelle coppie ispezionate.
- La selezione del contesto **non definisce** H-bond, contatti favorevoli,
  ponti salini o stabilizzazione. Nessuna linea d'interazione viene aggiunta.
- AA e AO sono attivi. Export con **TachyonInternal + Tk ≥8.6**, senza
  `magick`, Python o Tachyon esterno. Usa la risoluzione nativa effettiva della
  finestra, stampata in console e verificata sui PNG; non chiama `render imagesize`,
  non disponibile nella build VMD dell'utente, né ingrandisce artificialmente.
- I file esistenti non vengono sovrascritti. Per una nuova versione cambiare
  `outdir` nel nuovo script; per un aspetto ancora più essenziale impostare
  `max_neighbors 0` nel blocco iniziale dello script, prima di caricarlo
  in una sessione nuova.

## Quality control / criteri di accettazione

- Controlli di identità ed elementi superati; tutte e tre le coppie sono singole.
- Un solo modello alla volta; identiche quattro matrici camera WT/MUT.
- NZ, anello HIS68 e OG1 sono riconoscibili; GLY68 mostra solo atomi realmente
  presenti. In K37L/T103L il backbone del target non è colorato come side chain.
- Contesto molto limitato; carbonio scuro leggibile contro il cartoon chiaro.
- Stesse dimensioni PNG nella coppia; nessuna parte importante tagliata.
- SVG aperti nel browser: titoli e note leggibili, immagini presenti, nessuna
  sovrapposizione tipografica. Valutare la resa finale prima di sostituire le
  figure nel report, aggiornando anche le didascalie: il contesto non è più
  l'insieme completo dei residui entro 5 Å usato nelle vecchie figure.

**Fonti:** report citato; PDB singoli matched; `scripts/07_run_foldx_buildmodel.py`
righe 129–167; documentazione ufficiale VMD e Tcl/Tk citata nel nuovo script.
