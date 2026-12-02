# 📸 MOMENTO FOTO PER LE SLIDE (VMD) — mutazioni in coppie separate

## Obiettivo e stato

Generare **sei PNG**, senza sovrapporre WT e mutante nello stesso pannello:
una coppia per K37L, H68G e T103L. Lo script originale
`scripts/viz_04_mutations_zoom.tcl` e le immagini precedenti restano invariati.

Nuovo script: `scripts/viz_04_mutations_matched_pairs.tcl`.
È preparato per l'esecuzione **da parte dell'utente**; rendering e misure
geometriche non sono stati eseguiti dall'assistente.

## Analisi dello script precedente

- Usa il matched WT del **triplo** e il triplo mutante, visualizzati insieme.
  Non esegue un `measure fit` esplicito prima della visualizzazione.
- I bastoncini rossi WT e verdi mutanti si sovrappongono, senza distinguere
  gli elementi; una sfera verde sul CA di GLY68 può nascondere la perdita
  della catena laterale.
- Il contesto è definito con elenchi manuali o sulla sola struttura mutante.
  Le frasi «sigilla il core», «rilassa il turn», «riempie la cavità» descrivono
  meccanismi come conclusioni, non come ipotesi da verificare.
- Imposta il centro prima di `display resetview`, che ricalcola la vista;
  non congela una camera condivisa per due immagini separate.

Il nuovo script non corregge o sostituisce quel file: offre un confronto
statico aggiuntivo, più controllato.

## Input effettivi e scelta dei modelli

Tutte le coppie singole sono presenti in `03_mutations/final_models_pdb/`:

| Sito | Matched WT | Mutante FoldX |
|---|---|---|
| K37L | `2myo_matched_WT_for_K37L.pdb` | `2myo_mut_K37L.pdb` |
| H68G | `2myo_matched_WT_for_H68G.pdb` | `2myo_mut_H68G.pdb` |
| T103L | `2myo_matched_WT_for_T103L.pdb` | `2myo_mut_T103L.pdb` |

Il sorgente `scripts/07_run_foldx_buildmodel.py`, righe 129–167, documenta
l'esportazione delle coppie selezionate in questa cartella. Non viene eseguita
una nuova selezione energetica o un nuovo BuildModel.

Il nuovo script verifica CA univoci A:1–118, identità/completezza del target e
differenze dell'intera sequenza. Una coppia singola deve differire **solo** al sito
richiesto. Il mutante viene allineato al suo WT con `measure fit` sui **115 CA**
escludendo 37, 68 e 103, dopo verifica della corrispondenza ordinata.
La trasformazione è rigida e solo in memoria; nessun PDB viene riscritto.

**Elementi mancanti nei PDB FoldX:** nella prima esecuzione dell'utente VMD 2 ha
letto `LYS37/N` come elemento `X`. Il nuovo controllo verifica prima identità
del residuo e insieme esatto dei nomi atomici; solo dopo assegna C/N/O agli
elementi mancanti (`X` o vuoti) tramite una tabella esplicita di nomenclatura
standard. Per questi residui proteici `CA` è il carbonio alfa, non calcio.
Un elemento noto in conflitto resta un errore, non viene sostituito.
Le assegnazioni sono soltanto metadati in memoria, vengono annunciate in console
e registrate nella colonna `element_repairs` della provenienza. Il controllo
verifica che le coordinate del target non cambino durante questa operazione.

Se in un altro checkout una coppia singola manca, il fallback usa **entrambi**
i membri della coppia del triplo, non un WT singolo abbinato al triplo.
Titolo, nomi dei PNG e provenienza dichiarano `TRIPLE_FALLBACK`.
Per vietare il fallback impostare `allow_triple_fallback 0` nel nuovo script.

## Palette e rappresentazioni

**Discrepanza resa esplicita:** lo script precedente e `viz_01` usano
blu/ciano/arancione/verde. Per questa nuova versione si applica la richiesta
blu/rosso/verde/viola, nell'ordine delle regioni, senza modificare gli altri script
o ridefinire i valori RGB globali:

| Regione | Residui | Colore | VMD ColorID |
|---|---|---|---|
| N-terminal | 1–27 | blu | 0 |
| Ankyrin Repeat 1 | 28–60 | rosso | 1 |
| Ankyrin Repeat 2 | 61–93 | verde | 7 |
| C-terminal | 94–118 | viola | 11 |

- Solo brevi segmenti di contesto in NewCartoon sottile e trasparente:
  K37L: 34–41 e 49–56; H68G: 64–70; T103L: 100–106 e 112–117.
- Target in **Licorice 0.26**, colorato per **Element**:
  carbonio tan, azoto blu, ossigeno rosso. Contesto in **Licorice 0.10 grigio**.
- Sfondo bianco, proiezione ortografica, assi assenti, antialiasing e AO.
- Le etichette sono primitive `graphics text`, incluse nel ray tracing.
  Nessuna linea fra residui viene disegnata.

## Contesto: misure, non interazioni inventate

Il contesto automatico è l'**unione** dei residui con almeno un atomo pesante
entro **4.5 Å** dal target nel WT **o** nel mutante. Esattamente lo stesso elenco
è rappresentato in entrambi i pannelli. È un cutoff **grafico**, non una
definizione di H-bond o una prova di contatto favorevole.

In aggiunta:

- **K37L:** ILE50, LEU51 e PHE53 sono verificati per identità e mostrati nelle
  loro posizioni reali, anche se esterni al cutoff. Il CSV riporta distanze
  minime fra atomi pesanti e, separatamente, fra atomi pesanti delle catene
  laterali, con i nomi degli atomi più vicini. La console avverte quando un
  residuo richiesto **non è vicino** entro il cutoff. Non chiamarli «contatti
  idrofobici con 37» se le misure non lo supportano.
  La vista comprende anche l'ambiente geometricamente vicino effettivo.
- **H68G:** conserva il contesto 65–69, mostra l'anello imidazolico HIS68
  di faccia nella camera iniziale e tutti i quattro atomi pesanti di GLY68.
  Non introduce un CB né una sfera che rappresenti una catena laterale inesistente.
  La figura non dimostra rilassamento del turn o aumento di flessibilità.
- **T103L:** OG1 è visibile in rosso nel WT; il mutante mostra CG/CD1/CD2.
  Tre etichette di contesto non adiacente in sequenza sono scelte in base alle
  distanze effettive. Il segmento C-terminale 112–117 resta come orientamento,
  ma non viene forzata una struttura secondaria né assegnato un confine «H7».
  I record HELIX di `01_structures/raw/2MYO.pdb` non sono una definizione
  automatica dell'elicità dei modelli FoldX.

I target FoldX ispezionati contengono solo atomi pesanti: non vengono aggiunti
H. `OG1 (OH)` identifica l'ossigeno del gruppo ossidrilico, senza inventare la
posizione dell'idrogeno. Per LYS37 l'etichetta dell'ammina positiva richiama
esplicitamente lo stato standard `RESI LYS +1` della topologia CHARMM del progetto:
**non significa che NZ abbia carica atomica +1**, né che il PDB FoldX contenga
cariche/protonazione misurate. Nessun campo di carica viene assegnato dallo script.

## Esecuzione passo-passo — Linux e Windows

Aprire una **nuova sessione VMD grafica**, senza altre molecole, con directory
di lavoro `BML/`. Non usare `mol delete all` per liberare una sessione di lavoro.

Su Linux, dal terminale:

```bash
vmd -e scripts/viz_04_mutations_matched_pairs.tcl
```

In alternativa, anche su Windows, dalla Tk Console con directory corrente `BML/`:

```tcl
source scripts/viz_04_mutations_matched_pairs.tcl
```

Questa riga carica, controlla e allinea i modelli, scrive i due CSV e apre
**solo K37L WT**. Non avvia sei rendering senza prima consentire il controllo.

Per ispezionare, **una riga per volta**:

```tcl
::mutpairs::show K37L WT
::mutpairs::show K37L MUT
::mutpairs::show H68G WT
::mutpairs::show H68G MUT
::mutpairs::show T103L WT
::mutpairs::show T103L MUT
```

`show` cambia solo il modello visibile e riapplica le **stesse quattro matrici**
di centro, rotazione, scala e trasformazione globale ai due membri della coppia.
Verifica anche che le matrici lette da VMD siano identiche.
Non usa `display resetview` fra WT e mutante. Ogni mutazione ha una propria
camera iniziale, calcolata dalla geometria WT e dall'ingombro unito WT/mutante.

Se occorre migliorare l'orientazione, ruotare/zoomare **la scena** con il mouse,
poi eseguire:

```tcl
::mutpairs::save_view
```

La vista corrente viene memorizzata per **entrambi** i modelli della coppia.
Ricontrollare etichette e margini dopo la rotazione. Non ridimensionare la finestra
durante la preparazione/esportazione: lo script blocca il confronto se cambia
la viewport, per non alterare il rapporto d'aspetto.

Solo dopo il controllo, generare i sei PNG:

```tcl
::mutpairs::render_all
```

Oppure esportare una sola coppia:

```tcl
::mutpairs::render_pair H68G
```

### Rendering senza `magick`

Richiede VMD grafico con **Tk ≥8.6** e **TachyonInternal con formato PPM**.
Il renderer è incorporato: non serve configurare Tachyon esterno.
Il PNG viene scritto realmente tramite `image create photo` / `write -format png`
di Tk, non rinominando il PPM.

Se un tentativo precedente si è fermato durante il caricamento, riaprire VMD
in una nuova sessione vuota prima di ricaricare lo script aggiornato: possono
essere già presenti molecole parzialmente caricate e il namespace `mutpairs`.

Lo script imposta 12 campioni AA e 24 AO, e tenta di configurare una larghezza
di 2400 pixel con rapporto d'aspetto della viewport. Se `render imagesize` non
è supportato dalla versione VMD, dichiara il fallback alla risoluzione della
finestra. **Le dimensioni reali** sono lette dal rendering e stampate in console;
WT e mutante devono avere la stessa risoluzione. Non ingrandisce artificialmente
un'immagine più piccola per dichiararla ad alta risoluzione.

Se la conversione riesce, elimina soltanto il PPM temporaneo appena creato.
Se fallisce, conserva l'intermedio in `_render_intermediate/` per il recupero.
Nessun file già esistente viene sovrascritto. Per una nuova versione cambiare
`outdir` nel nuovo script o archiviare prima gli output precedenti.

## Output attesi in questa cartella

```text
K37L_WT_matched.png
K37L_MUT_single.png
H68G_WT_matched.png
H68G_MUT_single.png
T103L_WT_matched.png
T103L_MUT_single.png
model_provenance.csv
local_environment.csv
K37L_camera.dat
H68G_camera.dat
T103L_camera.dat
```

I CSV sono misure di **modelli statici**, non dati di stabilità, occupazioni
di interazione, statistiche MD o repliche indipendenti.

## Quality control / criteri di accettazione

1. Nessun errore su identità, atomi, elementi, corrispondenza CA o sequenze.
2. Controllare i percorsi effettivi in `model_provenance.csv`: atteso `single`.
3. Leggere le distanze K37–50/51/53 in `local_environment.csv`; non trasformare
   residui di contesto distanti in contatti nelle didascalie.
4. WT/mutante non compaiono mai sovrapposti; stesse dimensioni del PNG e stesse
   matrici camera registrate per ciascuna coppia.
5. NZ della lisina, anello HIS68 e OG1 della treonina sono leggibili; nel mutante
   GLY68 mancano davvero CB e anello; i due LEU mostrano le ramificazioni.
6. Etichette non tagliate/sovrapposte, target non nascosto dal cartoon,
   contesto sottile e limitato. La leggibilità finale va controllata sui PNG.
7. Sei PNG reali nella nuova cartella, originali e input non modificati.
8. Didascalia suggerita: **«Confronto di modelli statici FoldX BuildModel:
   sostituzione chimica e contesto strutturale; ipotesi di stabilizzazione,
   non dimostrazione del meccanismo.»**

## Fonti tecniche

- Input PDB e `scripts/07_run_foldx_buildmodel.py`, come sopra.
- `common/charmm36/top_all36_prot.rtf`, righe 726–760: stato standard LYS.
- [VMD: Tcl Text Commands](https://www.ks.uiuc.edu/Research/vmd/current/ug/node120.html),
  [measure](https://www.ks.uiuc.edu/Research/vmd/current/ug/node138.html),
  [molinfo](https://www.ks.uiuc.edu/Research/vmd/current/ug/node142.html),
  [graphics](https://www.ks.uiuc.edu/Research/vmd/current/ug/node129.html),
  [colori](https://www.ks.uiuc.edu/Research/vmd/current/ug/node83.html),
  [render](https://www.ks.uiuc.edu/Research/vmd/current/ug/node147.html).
- [Tk 8.6: photo, formati PPM/PNG](https://www.tcl-lang.org/man/tcl8.6/TkCmd/photo.htm).
