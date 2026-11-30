# 📚 Riferimenti Bibliografici & Risorse (`reference.md`)

Tutte le fonti sperimentali, metodologiche e computazionali utilizzate nel progetto del Team #10 (`2MYO` — Myotrophin), pronte da citare nelle slide e nel report.

---

## 1. Struttura, Architettura e Funzione Biologica di Myotrophin (`2MYO` / `3AAA`)

1. **Yang, Y., Nanduri, S., Sen, S., & Qin, J. (1998).** *The structural basis of ankyrin-like repeat function as revealed by the solution structure of myotrophin.* **Structure**, 6(5), 619–626.
   - **Perché la citiamo:** Struttura sperimentale NMR di riferimento (**PDB ID: `2MYO`**, *Rattus norvegicus*, 118 aa, 297 K, pH 6.2) e **definizione delle 4 regioni strutturali adottate in tutto il progetto** (`N-terminal: 1–27`, `Ankyrin Repeat 1: 28–60`, `Ankyrin Repeat 2: 61–93`, `C-terminal: 94–118`).
2. **Takeda, S., Minakata, S., Koike, R., Kawahata, I., Narita, A., Kitazawa, M., Ota, M., Yamakuni, T., Maéda, Y., & Nitanai, Y. (2010).** *Two distinct mechanisms for actin capping protein regulation—steric and allosteric inhibition.* **PLoS Biology**, 8(7), e1000416.
   - **Perché la citiamo:** Struttura cristallografica del complesso **Myotrophin (V-1) / Actin-Capping Protein** (**PDB ID: `3AAA`**, risoluzione 2.2 Å), utilizzata per definire oggettivamente la nostra **Functional Mask di 24 residui a `< 4.5 Å` da CP** (inclusa la triade chiave `TRP 8`, `ASP 44`, `GLU 78`).
3. **Gupta, S., Purcell, N. H., Lin, A., & Sen, S. (2002).** *Activation of nuclear factor-κB is necessary for myotrophin-induced cardiac hypertrophy.* **Journal of Cell Biology**, 159(6), 1019–1028.
   - **Perché la citiamo:** Ruolo biologico e fisiopatologico di Myotrophin nella risposta ipertrofica cardiaca e nel signaling NF-κB.
4. **Knuefermann, P., Chen, P., Misra, A., Shi, S. P., Abdellatif, M., & Sivasubramanian, N. (2002).** *Myotrophin/V-1, a protein up-regulated in the failing human heart and in postnatal cerebellum, converts NFκB p50-p65 heterodimers to p50-p50 and p65-p65 homodimers.* **Journal of Biological Chemistry**, 277(26), 23888–23897.
   - **Perché la citiamo:** Evidenza del duplice ruolo intracellulare di Myotrophin/V-1.

---

## 2. Proteine Ankyrin-Repeat, Consenso Evolutivo e Meccanismo di Unfolding

5. **Mosavi, L. K., Minor, D. L., & Peng, Z. Y. (2002).** *Consensus-derived structural determinants of the ankyrin repeat motif.* **Proceedings of the National Academy of Sciences (PNAS)**, 99(25), 16029–16034.
   - **Perché la citiamo:** Sequenza consenso universale di 33 residui degli Ankyrin Repeats (motivo `TPLH` e posizioni idrofobiche/turn conservate), fondamento teorico delle nostre mutazioni *Back-to-Consensus* (`K37L`, `H68G`, `T103L`).
6. **Lowe, A. R., & Itzhaki, L. S. (2007).** *Rational redesign of the folding pathway of a modular protein.* **PNAS**, 104(8), 2679–2684.
   - **Perché la citiamo:** Studio sperimentale di stabilità e pathway di unfolding proprio di **Myotrophin** ($T_m \approx 52^\circ\text{C}$, nucleazione/apertura a cerniera nei moduli repeat e ruolo critico della stabilità locale dei singoli moduli).
7. **Tien, M. Z., Meyer, A. G., Sydykova, D. K., Spielman, S. J., & Wilke, C. O. (2013).** *Maximum allowed solvent accessibilities of residues in proteins.* **PLoS ONE**, 8(11), e80635.
   - **Perché la citiamo:** Valori di riferimento teorici di SASA massima ($\text{MaxASA}$) usati per il calcolo dell'accessibilità relativa al solvente (**RSA**) in Fase 1.

---

## 3. Protocollo MD ad Alta Temperatura e Metrica $Q$-value

8. **Bekker, G.-J., Ma, B., & Kamiya, N. (2019).** *Thermal stability of single-domain antibodies estimated by molecular dynamics simulations.* **Protein Science**, 28(2), 429–438.
   - **Perché la citiamo:** Articolo di riferimento del corso per il protocollo di stress termico a **`400 K`** e il calcolo della frazione di contatti nativi **$Q$-value** per classi chimiche (`Q: hydrophilic-all`, $r = 0.84$ con $T_m$; `Q: all-all`, $r = 0.79$; `Q: hydrophobic-small`, $r = 0.76$; finestra finale 30%).
9. **Best, R. B., Hummer, G., & Eaton, W. A. (2013).** *Native contacts determine protein folding mechanisms in atomistic simulations.* **PNAS**, 110(44), 17874–17879.
   - **Perché la citiamo:** Fondamento teorico della coordinata di reazione $Q$ (contatti nativi tra atomi pesanti).

---

## 4. Strumenti Computazionali, Force Field e Predittori di Stabilità

10. **Phillips, J. C., Hardy, D. J., Maia, J. D. C., et al. (2020).** *Scalable molecular dynamics on CPU and GPU architectures with NAMD.* **Journal of Chemical Physics**, 153(4), 044130. (**NAMD 3.0.3**)
11. **Huang, J., Rauscher, S., Nawrocki, G., et al. (2017).** *CHARMM36m: an improved force field for folded and intrinsically disordered proteins.* **Nature Methods**, 14(1), 71–73. (**Force field `CHARMM36m` + modello acqua `TIP3P`**)
12. **Humphrey, W., Dalke, A., & Schulten, K. (1996).** *VMD: Visual Molecular Dynamics.* **Journal of Molecular Graphics**, 14(1), 33–38. (**VMD 1.9.4**, `psfgen`, `solvate`, `autoionize`, `hbonds`, `STRIDE`, `pbctools`)
13. **Frishman, D., & Argos, P. (1995).** *Knowledge-based protein secondary structure assignment.* **Proteins**, 23(4), 566–579. (**STRIDE**, usato per la caratterizzazione e la dinamica delle 7 $\alpha$-eliche `H1–H7`)
14. **Delgado, J., Radusky, L. G., Cianferoni, D., & Serrano, L. (2019).** *FoldX 5.0: working with RNA, small molecules and a new graphical interface.* **Bioinformatics**, 35(20), 4168–4169. (**FoldX 5**: `RepairPDB`, `PositionScan`, `BuildModel`)
15. **Musil, M., Stourac, J., Bendl, J., et al. (2017) / FireProt 2.0 (2023).** *FireProt: web server for automated design of thermostable proteins.* **Nucleic Acids Research**, 45(W1), W393–W399 (e aggiornamento *FireProt 2.0*, 2023).
16. **Dieckhaus, H., Brocidiacono, M., Randolph, N. Z., & Kuhlman, B. (2024).** *Transfer learning to leverage larger datasets for improving prediction of protein stability changes.* **PNAS**, 121(6), e2314853121. (**ThermoMPNN** & **ThermoMPNN-D** per predizione GNN di mutazioni singole e doppie)
