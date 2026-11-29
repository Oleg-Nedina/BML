# 💡 discovery.md — Registro delle Scoperte Scientifiche, Strutturali e HPC

**Progetto:** Biomolecular Modelling Laboratory (2026) — Team #10 (Oleg Nedina & Alessia Rigoni)  
**Target:** Myotrophin (*Rattus norvegicus*, PDB ID: `2MYO`)  

Questo file raccoglie tutte le **"chicche" scientifiche, biofisiche e computazionali (HPC)** scoperte e verificate sperimentalmente durante lo svolgimento del progetto. Ogni punto qui documentato è materiale prezioso da valorizzare nelle **Slide della Presentazione Finale (16 Dicembre)** per distinguere il nostro lavoro.

---

## 🧬 1. Scoperte Strutturali e Chimico-Fisiche (Fase 1)

### 1.1 La Rete di Legami a Idrogeno Inter-Repeat di `HIS 40` (`HSD`) e `HIS 67` (`HSE`)
- **Il problema standard:** Nei tutorial base di Dinamica Molecolare (es. `Tutorials/charmm36/psfgen.tcl`), tutte le istidine (`HIS`) vengono rinominate alla cieca con un'unica istruzione globale (`pdbalias residue HIS HSE` oppure `HSD`).
- **Cosa abbiamo scoperto misurando le distanze in `2MYO.pdb` (`scripts/01_inspect_2myo.tcl`):**
  1. **`HIS 40` (Istidina conservata del motivo firma `TPLH` nel Repeat 2):**
     - L'azoto imidazolico **`ND1`** si trova a soli **`2.44 Å`** dall'ossigeno idrossilico **`OG` di `SER 74`** (situata nel Repeat 3 adiacente).
     - Assegnando **`HSD`** (protone `HD1` legato a `ND1`), `HIS 40` dona un fortissimo legame a idrogeno inter-repeat che tiene cuciti insieme `ANK2` e `ANK3`. Se avessimo usato `HSE`, questo ponte idrogeno chiave sarebbe andato perso!
  2. **`HIS 67` (Situata nel $\beta$-hairpin loop tra Repeat 2 e Repeat 3):**
     - Nel modello NMR originale `2MYO.pdb`, X-PLOR aveva posizionato di default il protone su `ND1` (`HD1`) su tutte le istidine.
     - Tuttavia, la nostra ispezione geometrica entro $3.5\text{ Å}$ ha rivelato che:
       - A **`3.24 Å` da `ND1`** si trova il gruppo ammonico carico positivamente **`NZ` ($-\text{NH}_3^+$) di `LYS 37`**, che può **solo donare** legami a idrogeno (avere un protone anche su `ND1` genererebbe una repulsione elettrostatica/sterica diretta `+` contro `+`!).
       - A **`2.40 Å` da `NE2`** si trova l'ossigeno carbonilico del backbone **`O` (`C=O`) di `GLY 35`**, che è un **puro accettore** di legami a idrogeno!
     - Assegnando **`HSE`** (protone `HE2` su `NE2` e doppietto libero su `ND1`), `HIS 67` forma un **doppio ponte a idrogeno cooperativo**: accetta su `ND1` da `LYS 37` e dona da `NE2-HE2` a `GLY 35`, cucendo il loop tra `ANK1`, `ANK2` e `ANK3`!
- **Valore per le Slide (Slide 3):** Dimostra un'attenzione chimico-fisica di livello da ricerca (*Zero Ipotesi*), evitando di introdurre instabilità artificiali nel Wild-Type prima ancora di iniziare la MD.

---

### 1.2 Confronto Evoluzionistico Ratto (`2MYO`) vs Uomo (`3AAA`): 99.2% di Identità (Differisce solo `L105F`!)
- Confrontando riga per riga il record `SEQRES` della Myotrophin di Ratto (`2MYO`, `Chain A`, 118 aa, NMR in soluzione) con la Myotrophin Umana nel complesso cristallografico con l'Actin-Capping Protein (`3AAA`, `Chain C`, Raggi X a $2.20\text{ Å}$):
  - **117 amminoacidi su 118 sono identici ($99.2\%$ di identità di sequenza)!**
  - L'**unica sostituzione naturale** tra Ratto e Uomo su tutta la proteina si trova nel C-cap (`ANK4`), al residuo **`105`**: **`LEU 105`** nel Ratto (`2MYO`) contro **`PHE 105`** nell'Uomo (`3AAA`).
  - L'**RMSD globale sui $C_\alpha$ (`resid 2–118`)** tra la struttura NMR libera in soluzione (`2MYO`) e la struttura cristallografica legata al suo target biologico (`3AAA`) è di appena **`2.365 Å`**, dimostrando che la Myotrophin agisce come uno scaffold rigido pre-organizzato!

---

### 1.3 Mappatura Oggettiva della "Functional Mask" (24 Residui Intoccabili)
- Sovrapponendo `2MYO` a `3AAA` e selezionando tutti i residui di Myotrophin con atomi pesanti a distanza **$< 4.5\text{ Å}$** dalle subunità $\alpha$ e $\beta$ dell'Actin-Capping Protein (`Chain A` e `Chain B`), abbiamo identificato esattamente **24 residui funzionali "read-only"**:
  - **`ANK1`:** `LYS 4, GLU 5, MET 7, TRP 8, ALA 9, LYS 11, ASN 12, ASP 14, ASP 16, GLU 17, GLY 34, ARG 36`
  - **`ANK2`:** `TYR 41, ASP 44, CYS 45, GLN 47, LYS 66, HIS 67, ILE 69`
  - **`ANK3`:** `TYR 77, GLU 78, HIS 80, PRO 99, ASP 100`
- Questa maschera include al 100% la triade calda nota in letteratura (**`TRP 8, ASP 44, GLU 78`**, *Takeda et al., PLoS Biology 2010*) e lascia esattamente **94 residui di "telaio" (scaffold)** su cui progettare le mutazioni termostabilizzanti senza compromettere la funzione biologica.

---

### 1.4 "Frustrazioni Esecutive" di `2MYO` rispetto al Consenso Universale degli Ankyrin Repeats
- Allineando i 4 moduli (`ANK1–ANK4`) di `2MYO` contro il consenso termostabile universale degli Ankyrin Repeats di 33 aa (`G-X-TPLHLAA-X-X-G-H-L-E-I-V-E-V-L-L-K-X-G-A-D-V-N-A-X-D`, *Mosavi et al., PNAS 2002*), abbiamo scoperto 3 anomalie strutturali naturali nella Myotrophin:
  1. **Nel Repeat 3 (`ANK3`, pos. 73):** Il motivo firma `TPLH` è mutato in **`T70 - P71 - L72 - L73`** — manca l'Istidina conservata in posizione 73, sostituita da una Leucina apolare (`LEU 73`), privando l'interfaccia `ANK3–ANK4` del classico ponte idrogeno inter-repeat!
  2. **Nel Repeat 3 (`ANK3`, pos. 94–95):** Il motivo conservato `GADVNA` (presente quasi intatto in `ANK1` come `GEDVNR` e in `ANK2` come `GADINA`) in `ANK3` diventa **`G91 - A92 - D93 - K94 - T95 - V96`**: in posizione **`94`**, dove il consenso richiede una Valina/Isoleucina idrofobica (`V`/`I`), c'è una **Lisina carica positivamente (`LYS 94`)** (segnalata anche tra i torsionali anomali nel `REMARK 500` di `2MYO.pdb`!).
  3. **Nel Repeat 2 (`ANK2`, pos. 64):** Nel loop `GADINAPD` è presente **`PRO 64`**, che nel `REMARK 500` di `2MYO.pdb` presenta angoli di Ramachandran fortemente anomali ($\psi = +121.45^\circ, \phi = -27.74^\circ$).

---

## ⚡ 2. Scoperte Computazionali e di Performance HPC (Fase 2)

### 2.1 Contesa delle Unità Vettoriali AVX-512 in SMT: `+p8` (Core Fisici) batte `+p16` (SMT) del **+40%**!
- **Hardware di test:** CPU AMD 8 Core Fisici / 16 Thread Logici (2-way SMT) con supporto **AVX-512** (`AVX512F`, `AVX512CD`) e GPU integrata AMD Radeon 860M, 24 GB RAM.
- **Risultato sperimentale sul sistema `2myo_wb_ionized` (`21.461` atomi, PME, $\Delta t = 2\text{ fs}$):**
  - Con **`namd3 +p16`** (usando tutti i 16 thread logici in HyperThreading/SMT):
    - Tempo medio per step: **`0.0184 - 0.0191 s/step`**
    - Throughput: **`9.01 - 9.38 ns/day`** (`0.111 days/ns`)
  - Con **`namd3 +p8`** (usando esclusivamente gli **8 core fisici**):
    - Tempo medio per step: **`0.0133 - 0.0136 s/step`**
    - Throughput: **`12.51 - 12.68 ns/day`** (`0.077 days/ns`)
- **Spiegazione Architetturale HPC (da portare nella Slide 3 del Computational Budget!):**
  - Nei kernel compute-bound e fortemente vettorizzati di NAMD 3 (calcolo delle forze non-bonded di Lennard-Jones in **AVX-512** + FFT 3D per il **Particle Mesh Ewald** su una scatola compatta di `21.461` atomi divisa in 36 patch), lanciare 2 thread SMT sullo stesso core fisico provoca **contesa sulle pipeline vettoriali FMA/AVX-512, aumento del thrashing della cache L1/L2 e raddoppio dell'overhead di sincronizzazione/migrazione del Load Balancer Charm++** (`800 compute objects` su 16 PE invece di 8 PE).
  - Fissare il numero di worker agli **8 core fisici (`+p8`)** regala uno **speedup netto del $+40\%$** (`da 9.0 a 12.7 ns/day`) e riduce il tempo della campagna notturna di ben 3 ore!

---

## 🔥 3. Scoperte Dinamiche dalla Simulazione MD Vera del Wild-Type (300 K vs 400 K, Fase 2)

### 3.1 Il Meccanismo Atomistico di Cedimento di `ANK2` (`LYS 37`) e del C-Cap `ANK4` (`THR 103`) a `400 K`
Confrontando le occupancy dei legami a idrogeno della run reale a **`300 K` (`1.5 ns`, [`hbonds_details_300K.txt`](file:///home/olly/UNI/BioMolEng2026/laboratorio/BML/02_wt_baseline/hbonds_details_300K.txt))** con quella a **`400 K` (`2.5 ns`, [`hbonds_details_400K.txt`](file:///home/olly/UNI/BioMolEng2026/laboratorio/BML/02_wt_baseline/hbonds_details_400K.txt))** e con il report dei contatti nativi ([`unstable_residues_report.txt`](file:///home/olly/UNI/BioMolEng2026/laboratorio/BML/02_wt_baseline/unstable_residues_report.txt)):
1. **Perché `ANK2` è il modulo che cede di più a 400 K ($Q_{\text{ANK2}} = 0.5856$)?**
   - In `ANK3`, la posizione 3 del motivo firma `TPLH` ha la Treonina canonica (`THR 70`), che a `300 K` forma il legame a idrogeno inter-repeat `THR70-Side-OG1 -> ILE61-Main-O` (`24.60%` occupancy).
   - In `ANK2` (`G35-R36-K37-P38-L39-H40`), la posizione 3 è occupata da **`LYS 37`**, che soffre di repulsione elettrostatica con `ARG 36` e ripiega la propria catena laterale formando un ponte salino parassita con **`ASP 60`** (`LYS37-NZ -> ASP60-OD2` `26.20%` + `OD1` `21.41%` a `300 K`).
   - A `400 K`, questa tensione fa collassare l'interfaccia `ANK1–ANK2` (`LEU32-Main-N -> ARG36-Main-O` crolla dal `43.62%` allo `0.08%`), l'elica interna di `ANK2` (`ALA43 -> LEU39` crolla dal `32.58%` al `5.03%`) e il loop `GADVNA` (`LYS 37`: $\langle Q_{37} \rangle = 0.4845$; `ASP 60`: $\langle Q_{60} \rangle = 0.4645$; `PRO 64`: $\langle Q_{64} \rangle = 0.4406$).
2. **Perché cede l'ingresso del C-cap `ANK4` (`LEU 102 – THR 103`, nucleo di folding primario secondo *Lowe & Itzhaki, PNAS 2007*)?**
   - A `400 K`, il legame a idrogeno di N-capping `THR103-Side-OG1 -> ASP100-Main-O` scende dal `15.56%` (`300 K`) a `0.00%` (`400 K`) e il legame elicoidale `ALA107-Main-N -> LEU102-Main-O` crolla dal `18.48%` allo `0.16%`, facendo scendere `LEU 102` ($\langle Q_{102} \rangle = 0.4942$) e `THR 103` ($\langle Q_{103} \rangle = 0.5075$) sotto la soglia di stabilità di Bekker ($0.60$).

---

## 🎯 4. Scoperte dallo Screening Multi-Tool (FireProt 2.0 + ThermoMPNN-D + FoldX 88/88, Fase 3)

### 4.1 La "Trappola Biofisica" di `S74A` Evitata Grazie all'Ispezione di `HIS 40 (HSD)` in Fase 1
- Sia **FireProt 2.0** (`isBTC = true`, `majority = true`, `isHighCombined = true`, $\Delta\Delta G = -0.55\text{ kcal/mol}$), sia **FoldX 5** ($\Delta\Delta G = -2.395\text{ kcal/mol}$), sia **ThermoMPNN-D** ($\Delta\Delta G = -0.166\text{ kcal/mol}$) suggeriscono la mutazione **`S74A`** in `ANK3` (perché nel consenso generico `TPLHLAA` la posizione 7/8 è Alanina).
- Tuttavia, grazie alla nostra scoperta 1.1 della Fase 1, sappiamo che nella Myotrophin l'ossigeno **`OG` di `SER 74`** è l'accettore del ponte a idrogeno inter-repeat ($2.44\text{ Å}$) donato da **`HIS 40 (HSD)`**! Mutare `SER 74 -> ALA` eliminerebbe il gruppo `-OH`, rompendo la cucitura tra `ANK2` e `ANK3`.
- **Valore per le Slide (Slide 5):** Esempio perfetto di come la conoscenza biofisica strutturale prevenga un falso positivo dei predittori automatici ([`03_mutations/ANALISI_MUTAZIONI_FIREPROT_E_CONSENSO.md`](file:///home/olly/UNI/BioMolEng2026/laboratorio/BML/03_mutations/ANALISI_MUTAZIONI_FIREPROT_E_CONSENSO.md)).

### 4.2 Convergenza "5 Pilastri su 5" su `K37L` (`ANK2`), `T103L` (`ANK4`) e `H68G` (`ANK3`, #1 BTC FireProt)
- **`K37L` (`ANK2`):** **5/5 pilastri concordi** ($\langle Q_{37} \rangle_{400\text{K}} = 0.4845$, $\Delta\Delta G_{\text{FoldX}} = -2.876$, $\Delta\Delta G_{\text{MPNN}} = -0.359$, $\Delta\Delta G_{\text{FireProt}} = -0.89$).
- **`T103L` (`ANK4`):** **5/5 pilastri concordi** ($\langle Q_{103} \rangle_{400\text{K}} = 0.5075$, $\Delta\Delta G_{\text{FoldX}} = -1.670$ con $\Delta E_{\text{VdW+SolvH}} = -3.476$, $\Delta\Delta G_{\text{MPNN}} = -0.116$, $\Delta\Delta G_{\text{FireProt}} = -1.18$, consenso `TPLHLAA`).
- **`H68G` (`ANK3`):** **#1 *Back-to-Consensus* di FireProt 2.0** (`isBTC = true, majority = true, ratio = true, isHighCombined = true`, $\Delta\Delta G_{\text{FireProt}} = -2.33$, $\Delta\Delta G_{\text{FoldX}} = -1.736$, risolve l'outlier di Ramachandran nel quadrante sinistrorso $\phi = +38.3^\circ$ in pos. 1 del $\beta$-turn `ANK2–ANK3`).

### 4.3 Validazione Pre-MD in `FoldX BuildModel` (`n=5` Run con *Matched WT References*, Slide 19): Additività Perfetta di `K37L + T103L` e Sinergia Epistatica di `A59G + D60L`
Dall'esecuzione di [`scripts/07_run_foldx_buildmodel.py`](file:///home/olly/UNI/BioMolEng2026/laboratorio/BML/scripts/07_run_foldx_buildmodel.py) ([`03_mutations/buildmodel_epistasis_report.txt`](file:///home/olly/UNI/BioMolEng2026/laboratorio/BML/03_mutations/buildmodel_epistasis_report.txt) e [`06_presentation/fig8b_buildmodel_singles_doubles_epistasis.pdf`](file:///home/olly/UNI/BioMolEng2026/laboratorio/BML/06_presentation/fig8b_buildmodel_singles_doubles_epistasis.pdf)):
1. **Additività al 100% di `K37L + T103L` (`ANK2 + ANK4`):** La somma delle due mutazioni singole a 5/5 pilastri è `-2.438 + (-1.150) = -3.588 kcal/mol`, mentre il Doppio Mutante `K37L + T103L` raggiunge **`-3.652 ± 0.656 kcal/mol`** (`Best = -4.766 kcal/mol`) con accoppiamento epistatico **$\Delta\Delta\Delta G_{\text{coupling}} = -0.064\text{ kcal/mol}$** (zero interferenza sterica!).
2. **Sub-additività di `K37L + H68G` (`+1.278 kcal/mol`):** Poiché `LYS 37` e `HIS 68` si trovano entrambi adiacenti a `HIS 67 (HSE)`, i loro gusci di rilassamento locale si sovrappongono parzialmente, dimostrando perché è essenziale eseguire `BuildModel` prima della MD.
3. **Conferma fisica dell'epistasi AI su `A59G + D60L` (`-0.563 kcal/mol` di sinergia):** `D60L` da sola è frenata dallo scontro con `ALA 59` (`-0.430 ± 1.743 kcal/mol`), ma combinata con `A59G` (`-2.555 kcal/mol`) scende a **`-3.548 ± 0.676 kcal/mol`**, confermando con il force field di FoldX l'epistasi predetta dalla Graph Neural Network ThermoMPNN-D!
4. **Record assoluto del Triplo Mutante `K37L + H68G + T103L` (`ANK2 + ANK3 + ANK4`):** **`-5.032 ± 0.210 kcal/mol`** (`Best = -5.392 kcal/mol`).

---

## 🔎 5. Audit Pre/Post-MD di Alessia (28–29 Novembre 2026)

### 5.1 WT caricato correttamente; differenza delle box iniziali WT–mutanti da chiarire
- **Misure fornite da Alessia**, eseguendo in VMD su Windows `report/02_scripts/01_validate_wt_preparation.tcl`: `21461` atomi, `118` CA, carica proteica `-5.0000 e`, carica totale `0.0000 e`, `6535` acque, `23 Na+ / 18 Cl-`; corrispondenza dei residui CA e spostamento massimo dei CA `0.0000 Å`.
- **Criticità geometrica da ricontrollare dopo minimizzazione:** contatto `N82–O80 = 2.143 Å`. Lo screening non rileva coppie proteina–ossigeno dell'acqua o proteina–ioni sotto `2.0 Å`; non costituisce una validazione energetica completa.
- **Evidenza dai file di configurazione:** `04_md_simulations/WT/wt_400K_seed1.conf` imposta una cella iniziale `71.840 × 58.972 × 54.840 Å`, mentre `04_md_simulations/K37L_H68G_T103L/K37L_H68G_T103L_400K_seed1.conf` imposta `72.589 × 58.517 × 58.883 Å`.
- **Conferma documentale:** `04_md_simulations/matched_systems_qc_report.txt`, righe 6–11, riporta anch'esso dimensioni diverse per WT e mutanti. La dichiarazione di box identiche in `COMANDI_ALE.md`, Parte B, punto 4, non corrisponde a questi file.
- **Verifica estesa su richiesta di Alessia:** controllati tutti i 18 `.conf` in `04_md_simulations/` (3 seed per WT, K37L, T103L, K37L_T103L, H68G e K37L_H68G_T103L). Tutti e 3 i WT specificano `71.840 × 58.972 × 54.840 Å`; tutti e 15 i `.conf` mutanti specificano `72.589 × 58.517 × 58.883 Å`. I tre WT leggono la stessa coppia `01_structures/2myo_wb_ionized.psf` e `.pdb`. Alla verifica pre-lancio del 28 novembre non erano stati trovati `.log`, `.xsc` o `.xst` in `04_md_simulations/`: quel confronto riguardava gli input iniziali, non certificava le celle effettive di precedenti esecuzioni.
- **Interpretazione limitata all'evidenza:** questa differenza non dimostra da sola che il confronto sia inutilizzabile e non quantifica un effetto sulle metriche. Impedisce però di dichiarare box iniziali identiche. Prima della campagna finale va concordato se uniformare la preparazione o documentare e giustificare esplicitamente la differenza.
- **Non correggere soltanto i vettori della cella nei `.conf`:** eventuali modifiche devono essere coerenti con coordinate, solvatazione, ioni e protocollo comune. In questo audit non sono stati modificati input di simulazione né eseguite run dall'assistente.

### 5.2 Triplicato WT completato; controllo di esecuzione positivo (29 Novembre 2026)
- **Esecuzione di Alessia in WSL:** primo avvio interrotto con Ctrl+C; successivo lancio del launcher con argomento `8`, dal 28 novembre alle 20:47:21 al 29 novembre alle 09:37:16 CET, completato secondo l'output fornito dall'utente.
- **Verifica diretta dei tre log**, ora presenti in `04_md_simulations/WT/`: ciascuno riporta timestep `2 fs`, termostato Langevin a `400 K`, minimizzazione di `1000` step, dinamica di `1250000` step e `End of program`. Seed effettivamente riportati nei log: `12345`, `23456`, `34567`.
- **Nessun `FATAL ERROR` rilevato nei tre log.** Sono presenti messaggi di scrittura finale DCD, coordinate, velocità e cella al passo `1251000`, confermato anche nei tre `.xsc`. Il contatore include i `1000` step di minimizzazione: la dinamica richiesta resta di `2.5 ns` per replica, `7.5 ns` complessivi.
- **Limite del controllo:** completamento numerico e presenza dei file non dimostrano equilibrazione, correttezza di tutte le metriche o validità del confronto con i mutanti. Analisi delle traiettorie, controllo del contatto corto iniziale e questione delle box restano aperti.

### 5.3 Chiusura di VMD non equivalente ad analisi completata (29 Novembre 2026)
- Dopo la chiusura di VMD segnalata da Alessia, sono presenti i sei output `05_analysis/WT_s1_*`, inclusi i 118 residui di `WT_s1_q_per_residue.dat`. Osservabili e Q temporale del seed 1 arrivano al frame 1250.
- Il seed 2 ha soltanto `WT_s2_observables.dat`: l'ultima riga completa è il frame 1090, seguita da una riga troncata `10`. Gli output `WT_s3_*` sono assenti. Quindi il triplicato non è completamente analizzato, anche se le tre run NAMD risultano terminate.
- Dai soli file non si identifica la causa della chiusura. Non attribuirla senza diagnostica a RAM, STRIDE, driver o corruzione delle traiettorie; non usare i dati parziali per medie del triplicato. La ripetizione proposta riguarda soltanto lo script di analisi `09`, non la MD.
- **Controllo successivo:** il seed 2 ha ora i sei output attesi, con osservabili, Q temporale e H-bond fino al frame 1250 e tabella Q per tutti i 118 residui. Per il seed 3, al momento della lettura, è presente soltanto il file degli osservabili fino al frame 728. Senza conferma che VMD si sia chiuso, questo indica incompletezza al momento dell'ispezione, non dimostra un nuovo arresto.

### 5.4 Output dell'analisi `09` completi per il triplicato WT (29 Novembre 2026)
- Dopo la conferma di Alessia che VMD era ancora aperto, è stato osservato un avanzamento dei file del seed 3. Al successivo controllo sono presenti tutti i 18 output WT attesi in `05_analysis/`: per ciascuno dei seed 1–3, `observables`, `q_time`, `rmsf`, `q_per_residue`, `hbonds` e `hbonds_details`.
- Verificati nei tre seed: osservabili, Q temporale e H-bond con frame iniziale 0 e finale 1250; RMSF fino al residuo 118; tabelle Q per tutti i 118 residui; report di dettaglio H-bond non vuoti. La nuova tabella `WT_s3_q_per_residue.dat` contiene 119 righe, inclusa l'intestazione.
- Questa è una verifica di completezza degli output, non una dimostrazione di equilibrazione, significatività statistica o piena comparabilità WT–mutanti. Prima dei grafici finali restano l'analisi specifica `12` (H-bond 3.5 Å / 30° ed eliche) e le verifiche scientifiche già annotate.

### 5.5 Output dell'analisi `12` completi per il triplicato WT (29 Novembre 2026)
- Verificati in `05_analysis/helices_hbonds/` tutti i 15 output WT attesi: per ogni seed 1–3, H-bond proteici, loro dettaglio, H-bond del backbone, geometrie delle sette eliche e matrice STRIDE.
- Per ciascun seed, i file H-bond arrivano al frame 1250 alla riga 1251; i file delle geometrie arrivano al frame 1250 alla riga 1252, inclusa l'intestazione. Le matrici STRIDE arrivano al frame 1250 alla riga 626: il numero ridotto di righe è previsto dal campionamento ogni due frame in `scripts/12_analyze_hbonds_and_helices.tcl`, non indica un'interruzione.
- I tre report di dettaglio sono presenti e non vuoti. Non sono stati rilevati marcatori NaN/Inf nei `.dat` WT della cartella. I dati di analisi VMD `09` e `12` sono quindi completi per le tre repliche; la rigenerazione dei report e PDF Python e la valutazione scientifica restano passaggi successivi.

### 5.6 Blocco del plotting Python in WSL: SciPy mancante (29 Novembre 2026)
- Nel controllo degli import eseguito da Alessia, `/usr/bin/python3` non trova SciPy (`ModuleNotFoundError`). Il comando si interrompe prima di importare Matplotlib: non dedurne la disponibilità o l'assenza da questo output.
- È un problema dell'ambiente di plotting, non una prova di errore o perdita dei dati MD/VMD. Proposto un ambiente virtuale esterno al repository nel filesystem Linux per le tre dipendenze dei plot (NumPy, SciPy, Matplotlib). Installazione ed esecuzione restano a carico dell'utente; esito ancora da confermare.

### 5.7 Audit pre-commit: plotting completato, ma figura dei residui instabili incoerente
- Sono ora presenti e leggibili i cinque PDF e i due report attesi dai plotter `10`/`12`. I report aggiornati riconoscono WT con tre seed, mentre i quattro mutanti disponibili hanno un solo seed; non equiparare la SD fra repliche WT alla SD temporale delle singole run mutanti.
- `scripts/10_plot_final_validation_bekker.py`, righe 490–503: il pannello C di `fig11` mostra il conteggio sotto 0.75 ma dichiara 0.60; il limite superiore 49 taglia barre con valori circa 59–67 e il titolo fisso «da 41 a 23!» non descrive i dati correnti. È un errore di presentazione/selezione della metrica da correggere nel generatore, non una prova di errore nelle traiettorie.
- La tabella precedente `00_TABELLA_CONFRONTO_WT_vs_TRIPLO.txt` e i PDF `01`–`03` non rappresentano il nuovo aggregato WT n=3. Il loro generatore `11` legge soltanto il seed 1: non basta rilanciarlo per ottenere il triplicato.
- Ulteriori limiti verificati nel codice: `ddof=1` nello script `10` contro `ddof=0` per gli H-bond nello script `12`; heatmap STRIDE del primo seed, non medie del triplicato; RMSF calcolato sull'intera traiettoria. Documentare/uniformare le definizioni prima delle conclusioni finali.
- Evidenze, fonti e checklist di versionamento in `STATUS/AUDIT_WT_2026-11-29.md`. Nessun commit/staging o ricalcolo eseguito dall'assistente; stato Git esatto ancora da acquisire dall'utente.

### 5.8 Versione aggiuntiva dei plotter, preservando gli originali di Oleg
- Su autorizzazione dell'utente creata `scripts/ale_multiseed/`; gli script originali e i PDF precedenti non sono stati sostituiti. I nuovi output, quando generati dall'utente, andranno soltanto in `06_presentation/ale_multiseed/`.
- La nuova implementazione distingue SD/varianza fra seed da fluttuazioni temporali e usa `ddof=1`; per n=1 lascia l'incertezza non stimabile. Include bande/whisker, conteggio critico realmente sotto Q_i=0.60, confronto WT–Triplo multi-seed e heatmap della frazione di seed in stato STRIDE H.
- Inizialmente aggiunti controlli di completezza, test sintetici e README. Questa voce documenta una modifica software, non nuovi risultati scientifici validati; per l'esecuzione successiva dei plotter e la semplificazione del pacchetto vedere sotto.

### 5.9 Nuovi plotter eseguiti dall'utente e otto PDF verificati
- I tre file di stato della nuova cartella riportano `completo` per le esecuzioni del 29 novembre 2026 alle 16:36 UTC. Aperti tutti gli otto PDF: sono presenti bande/barre ±SD del WT n=3, mutanti n=1 espliciti e heatmap di occupazione fra seed; il conteggio critico di `fig11` è ora coerente con Q_i < 0.60 e non è tagliato.
- `conteggi_critici.txt` riporta WT 19.667 ± 0.577, mentre i mutanti n=1 hanno SD NA. Il CSV H-bond riporta WT 44.48404255, SD campionaria 0.3565913173 e varianza 0.1271573676; i campi SD/varianza dei mutanti n=1 sono vuoti. Sono valori letti dagli output, non un ricalcolo indipendente.
- Versioni effettive registrate nella provenienza: Python 3.12.3, NumPy 2.5.5, Matplotlib 3.11.2. Stato Git esatto ancora pendente. Nessuna inferenza definitiva WT–mutanti o certificazione di equilibrazione derivata da questo controllo.
- Su richiesta di Alessia, test e README aggiuntivo esclusi dal pacchetto operativo: il sorgente dei test risulta già assente e il README è stato rimosso. Conservati script, controlli degli input e tutti i risultati; solo le intestazioni del codice sono state aggiornate per togliere i rimandi al README. Il riferimento per le slide è `06_presentation/ale_multiseed/`, senza necessità di rigenerare i PDF per questa pulizia.
