# 03 — Fase 2 (Roadmap): Benchmark, Caratterizzazione WT & Baseline (`300 K` vs `400 K`)

*(Materiale di dettaglio per il Blocco 4 di [`scaletta_presentazione.md`](file:///home/olly/UNI/BioMolEng2026/laboratorio/BML/PRESENTAZIONE/scaletta_presentazione.md))*

---

## 1. Benchmark Hardware & Budget Computazionale
- **Hardware & Motore MD:** `NAMD 3.0.3` multicore su CPU (8 core fisici).
- **Test di scalabilità (prima di lanciare le produzioni):**
  - `namd3 +p8` (8 core fisici): **`12.68 ns/day`** (`+40%` più veloce rispetto a `+p16` con hyperthreading/SMT!).
  - Su sistemi mutati matched (~`23.000` atomi) in regime stazionario: `10.8–12.4 ns/day` $\rightarrow$ **`~5.0–5.5 ore` per run da `2.5 ns`**.
- **Budget totale pianificato ed eseguito:**
  - Pilot WT: `1.5 ns` a `300 K` + `2.5 ns` a `400 K`;
  - Validazione finale matched (triplicato): **`5 sistemi × 1 temperatura (400 K) × 3 velocity seeds × 2.5 ns = 37.5 ns` totali** (divisi tra Alessia `WT` e Oleg `4 mutanti`).

---

## 2. Protocollo di Simulazione e Perché `400 K` + $Q$-value (*Bekker et al., 2019*)
- **Parametri MD:** ensemble NPT (`1 atm`, Langevin piston), timestep `2 fs` (`rigidBonds all`), elettrostatica `PME`, cutoff non-bonded `12 Å` (switching `10 Å`), `1.000` step di minimizzazione conjugate gradient seguiti da produzione NPT (`dcdfreq = 1000`, `1.251` frame).
- **Nota metodologica esplicita (approvata dal Prof.):** abbiamo adottato un protocollo single-stage post-minimizzazione senza pre-equilibrazione restrained separata a 300 K, **giustificato e compensato** da:
  1. Scarto del primo **70%** della traiettoria (`0–1.75 ns`, eliminando il transiente di riscaldamento e assestamento);
  2. Valutazione di tutte le medie nella **finestra finale 30% (`1.75–2.50 ns`)**;
  3. Uso del **`Frame 0` del `.dcd` minimizzato** come riferimento nativo per il $Q$-value (`Q(0) = 1.0000`, identico ad `analysisMD.tcl`), con cutoff nativo `4.5 Å` su atomi pesanti (esclusi vicini $|i-j| \le 3$).
- **Perché `400 K`:**
  - A **`300 K`** (`1.5 ns`), il WT rimane strutturalmente stabile ($\text{RMSD} \approx 2.6\text{ Å}$, $R_g \approx 14.5\text{ Å}$, $Q_{\text{all}} \approx 0.85$): troppo lento per discriminare mutanti in pochi nanosecondi.
  - A **`400 K`** (`2.5 ns`), lo stress termico accelera la perdita dei contatti nativi più fragili **senza distruggere istantaneamente la proteina**, replicando il protocollo di *Bekker et al. (2019)* dove **`Q: hydrophilic-all`** correla fortemente con la $T_m$ sperimentale ($r = 0.84$, e `Q: all-all` $r = 0.79$).

---

## 3. Diagnosi sul Wild-Type a `400 K` → 4 Candidate Regions
Incrociando i profili per-residuo di **`<Q_i>_400K`**, **`RMSF(Cα)`** e la **perdita di legami a idrogeno** (`300 K` $\to$ `400 K`), emerge una gerarchia chiarissima tra le 4 regioni di *Yang et al. (1998)*:
- **Ankyrin Repeat 1 (`28–60`) è il tallone d'Achille assoluto del WT** (`Q_Rep1 = 0.665 ± 0.026` sul triplicato WT, molto sotto `N-term = 0.772`, `C-term = 0.749` e `Repeat 2 = 0.713`), e la sua elica `H3 (39–44)` scende fino al `66.0%` di persistenza media!
- **4 Candidate Regions identificate oggettivamente per il design:**
  1. **`28–37` (ingresso Repeat 1):** crollo di `LEU 32 – ARG 36` (`43.6% -> 0.08%`) e altissima instabilità di **`LYS 37`** (`<Q_i> = 0.455`, catena laterale carica parzialmente esposta vicino al core idrofobico).
  2. **`46–55` (core interno Repeat 1):** esposizione parziale dei residui sepolti `ILE 50, LEU 51, PHE 53` quando Repeat 1 si apre.
  3. **`60–69` (giunzione Repeat 1 – Repeat 2 & $\beta$-turn):** cerniera **`ASP 60`** (`<Q_i> = 0.413`) + outlier Ramachandran **`HIS 68`** (`RMSF = 2.99 Å`) + rottura di `THR 70 – ILE 61` e `LYS 97 – ASP 65`.
  4. **`94–103` (ingresso C-terminal):** crollo di `THR 103 – ASP 100` (`15.6% -> 0.32%`), alta flessibilità di `LEU 102 / THR 103` (`RMSF > 3.0 Å`) che innesca lo sfilacciamento dell'elica finale **`H7 (112–117)`** (`69.6 ± 25.7%` nel WT).

---

## 4. Immagini Pronte da Usare
- `immagini/02_wt_baseline/fig5_wt_baseline_plots.png`
- `immagini/02_wt_baseline/fig5b_wt_analysisMD_observables.png`
- `immagini/02_wt_baseline/WT_structural_regions_corrected.png`
- `immagini/02_wt_baseline/WT_RMSD_time.png`, `WT_Q_time.png`, `WT_Rg_SASA.png`
- *(Da scattare in VMD)* `03_WT_400K_mappa_instabilita_Qi.png` (`viz_03_wt_instability.tcl`)
