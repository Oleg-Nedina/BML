# SESSION9 — Tre pannelli Q matched indipendenti per le slide

**Data:** 2 dicembre 2026.

## Richiesta e ispezione

- Separare A (hydrophilic–all), B (all–all) e C (classi chimiche) della
  `fig9_matched_q_time_and_repeats`, senza crop, smoothing o modifiche ai dati.
- Letti il composito PNG/PDF, `WT_Q_time.png`, i plotter originali `10` e
  `ale_multiseed/10`, i plotter di presentazione WT/matched e gli helper.
- Ispezionate le intestazioni e le prime righe di tutte le 15 tabelle Q,
  righe iniziali della finestra finale e termine del WT s1, configurazione
  WT s1, report originale e implementazione Tcl dei contatti.
- Il composito originale mostra cinque sistemi, tutti a 400 K, tre seed
  ciascuno; H68G singolo e WT 300 K non sono inclusi.

## Nuova implementazione

- Creato `scripts/plot_matched_q_panels.py`, senza modificare i plotter esistenti.
- Riusa stile WT, palette/etichette/path matched, lettura configurazioni/tabelle
  e statistiche indipendenti condivise.
- Le funzioni pure `stack_ts`, `get_seed_vals`, `get_stat` sono estratte via AST
  dal plotter originale, senza eseguirne import/main/report/export.
- Conserva tutti i frame e il metodo originale: media ± SD campionaria
  frame-wise per A/B; medie temporali dei tre seed e relativa media ± SD per C.
  Finestra: frame 875–1250 inclusi, 1.75–2.50 ns, 376 frame/seed.
- Controlli predisposti sugli aggregati indipendenti, report salvato,
  curve/poligoni SD, altezze barre, intervalli di errore effettivamente disegnati.
- Stile: grigio/grid/font WT, 11.5×5.8 in, 300 dpi, stessi limiti per A/B,
  colori coerenti, bande/cappucci SD più chiari; nessuna lettera A/B/C.
- Sei export previsti: tre PNG nella cartella matched `regenerated/`,
  tre PDF vettoriali in `06_presentation/regenerated_matched_comparison/`.
- Preflight di tutti gli output e apertura esclusiva: nessuna sovrascrittura,
  neppure dei sidecar CSV/JSON; nessuna opzione force.
- Aggiunto README operativo dedicato nella cartella di destinazione con fonti,
  comandi Linux/Windows e criteri QC, senza cambiare il README precedente.

## Stato e prossima azione

**Preparazione e revisione statica soltanto.** In conformità ad `AGENTS.md`
l'assistente non ha eseguito terminale/Python, non ha generato le immagini
e non dichiara numericamente o visivamente validati i nuovi export.

1. L'utente esegue `scripts/plot_matched_q_panels.py --check-only` dalla root BML.
2. Condivide l'output per validare i controlli; dopo PASS esegue senza flag.
3. Si verificano CSV/provenienza e resa PNG/PDF, in particolare legende e
   confronti delle tre classi, prima di inserire le immagini nelle slide.

Nessun nuovo risultato energetico o dinamico viene inferito dal replot.

## Revisione richiesta: barre d'errore nere e asse da zero

- Ora presenti i tre PNG/PDF, CSV full-precision e provenienza della prima
  esportazione, prodotta dall'utente. Il CSV dei controlli riporta 160 PASS;
  la figura C ispezionata mostra effettivamente i cappucci/rettangoli SD chiari.
  Questo è un controllo di output salvati, non una nuova esecuzione.
- Modificato **lo stesso** `scripts/plot_matched_q_panels.py`: eliminate le
  forme SD chiare e le linee aggiuntive sulla media; le barre finiscono alle
  medie originali. Error bar nere media ± SD campionaria, spessore 1.2 pt,
  cap 3 pt alle due estremità; asse y da 0 a 1.05 con spazio per legenda.
- Medie numeriche a tre decimali, font invariato, orizzontali con offset 5 pt
  sopra l'errore; controlli predisposti contro sovrapposizioni e clipping.
- Didascalia esatta richiesta dall'utente, classi/coefficienti `r`,
  ordine/palette e finestra 1.75–2.50 ns a 400 K conservati.
- Nuovo flag `--chemical-only`: confronta esattamente i 15 mean/SD e 45 valori
  per seed con il CSV già associato alla figura; sostituisce solo il PNG C e
  il PDF vettoriale corrispondente. Non renderizza i pannelli temporali.
- Hash pre/post sui PNG/PDF temporali e sui sidecar originali; salvataggio
  delle vecchie immagini C e audit della revisione in
  `regenerated/chemical_class_revisions/<timestamp_UTC>/`.
- Aggiornato README con check-only ed export mirato Linux/Windows.

**Stato della revisione:** solo modifica del codice e ispezione statica.
Eseguire prima `--chemical-only --check-only`, condividere l'output, poi
esportare con `--chemical-only` e controllare il rendering. Nessun Python
o rendering eseguito dall'assistente; i PNG/PDF esistenti non sono stati
modificati dall'assistente.

## Correzione del falso errore sui cap Matplotlib

- L'utente esegue il comando senza flag e riporta il blocco in `chemical_figure`
  sul controllo «Error-bar cap colour, size or thickness changed».
  L'eccezione precede ogni export: quel tentativo non modifica i grafici.
- Consultato direttamente il sorgente ufficiale Matplotlib **v3.10.8**
  (`lib/matplotlib/axes/_axes.py`, righe 3733–3786 e 3840–3849).
  Con `fmt="none"` il colore della linea può restare `C0`; i cappucci sono
  marker `_` e il colore visibile è assegnato a **`markeredgecolor`**.
  Il controllo precedente verificava erroneamente `get_color()`.
- Corretto lo stesso script: controllo con `get_markeredgecolor()`, più
  `color="black"` ed `ecolor="black"` espliciti. Eventuali nuovi errori
  riportano nome del sistema e proprietà effettive del cap.
- Solo i confronti delle dimensioni grafiche usano tolleranza `1e-12`:
  l'uguaglianza esatta di medie/SD e valori per seed non viene allentata.
- Per la revisione usare `--chemical-only --check-only`, poi
  `--chemical-only`; senza quest'ultimo flag l'export completo continua
  correttamente a rifiutare la sovrascrittura degli output esistenti.
- Nessun comando/Python eseguito dall'assistente. Correzione controllata
  staticamente sul sorgente ufficiale; nuovo runtime e rendering da validare
  con l'output dell'utente.
