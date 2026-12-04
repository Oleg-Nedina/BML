# Slide 06 — Hardware Benchmark, Trade-offs & MD Protocol (`300 K` vs `400 K`) (~30 s)

## 🎯 Filo Logico
**Slide cruciale sul metodo:** spiega **perché** il nostro protocollo è costruito così (hardware reale $\to$ costi proibitivi della forza bruta $\to$ scelta `400 K` stile Bekker $\to$ finestra finale 30%).

## 🧠 Come Abbiamo Ragionato (Focus da dire a voce)
- **Benchmark first (regola del corso!):** prima di pianificare le run abbiamo testato `NAMD 3` sul nostro laptop AMD CPU-only (senza GPU dedicata). Il picco è a **8 core fisici: `12.7 ns/day`** (`~2 h/ns`, quindi `~5 h` per una run da `2.5 ns`).
- **Il trade-off che guida tutto il progetto:** con `~5 h` a simulazione, fare MD a "forza bruta" sulle `1,672` singole mutazioni dello scaffold richiederebbe **`~1 anno` continuo di CPU**! Per questo abbiamo scelto:
  1. Simulazioni corte ma accelerate a **`400 K` (`2.5 ns`)** (*Bekker et al., 2019*) affiancate a un controllo fisiologico a **`300 K` (`1.5 ns`)**;
  2. **Investire il budget CPU** su pochi candidati selezionati razionalmente, ma in **triplicato statistico (`n = 3`)**.
- **Scelta onesta sulla pre-equilibrazione:** dopo `1,000` step di minimizzazione siamo entrati direttamente in NPT (protocollo semplificato) e abbiamo calcolato tutte le medie sulla **finestra finale del 30% (`1.75–2.50 ns`)** per scartare il transiente iniziale di rilassamento.

## 🖼️ Cosa Mettere su Figma
- **Box 1 (Hardware & Costo):** `AMD CPU-only · NAMD 3 (+p8)` → **`12.7 ns/day`** (~`5 h` / `2.5 ns` run) · *Brute-force MD (1,672 singles) ≈ **1 year CPU** → Rational funnel needed!*
- **Box 2 (Timeline grafica disegnata in Figma):**
  `Minimization (1,000 steps)` → `0–1.75 ns Relaxation (70%, discarded)` → **`1.75–2.50 ns Analysis Window (final 30%)`** *(evidenziata in giallo!)*
- **Box 3 (Due temperature):** `300 K (1.5 ns)` = physiological control · `400 K (2.5 ns)` = accelerated thermal stress (*Bekker et al., 2019*).

## 🗣️ Traccia Parlata Breve (EN)
> *"Before running production MD, we benchmarked NAMD 3 on our CPU-only laptop and found optimal scaling at eight physical cores, around 12.7 nanoseconds per day—meaning about five hours per 2.5-nanosecond run. Brute-force MD over single mutants would take roughly a year, so we adopted Bekker's 400 K thermal-stress protocol alongside a 300 K control, and averaged observables over the final 30% of each trajectory to discard initial relaxation."*

## ⚡ Importante
- Qui rispondi in modo brillantissimo a **entrambe** le note `<aside>` di Slide 6 (`12.7 ns/day` e `30% finale`) e valorizzi al massimo il ragionamento ingegneristico!
