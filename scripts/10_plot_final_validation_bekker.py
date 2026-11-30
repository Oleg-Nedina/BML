#!/usr/bin/env python3
"""
10_plot_final_validation_bekker.py
Confronto unificato multi-seed (n = 1..3 velocity seeds) a 400 K per tutte le varianti
analizzate in 05_analysis/ (WT, K37L, T103L, K37L_T103L, K37L_H68G_T103L, H68G).
Confini strutturali unificati: Yang et al. (1998) — N-term (1–27), Repeat 1 (28–60),
Repeat 2 (61–93), C-term (94–118).

Statistiche multi-seed:
  - Quando n_seeds >= 2: media inter-seed μ ± deviazione standard campionaria σ (ddof=1)
    + Welch's two-sided t-test (p-value rispetto al Wild-Type) + bande ombreggiate μ ± σ.
  - Quando n_seeds == 1: fallback automatico alla deviazione standard temporale nella
    finestra finale 30% (1.75–2.50 ns).

Genera:
  1. 05_analysis/bekker_table2_and_epistasis_report.txt
  2. 06_presentation/fig9_matched_q_time_and_repeats.pdf
  3. 06_presentation/fig10_per_residue_delta_qi_and_rmsf.pdf
  4. 06_presentation/fig11_epistatic_cycle_and_observables.pdf

Esecuzione dalla cartella BML/:
  python3 scripts/10_plot_final_validation_bekker.py
"""

import os
import re
import glob
import numpy as np
from scipy import stats
import matplotlib.pyplot as plt

os.makedirs("05_analysis", exist_ok=True)
os.makedirs("06_presentation", exist_ok=True)

VARIANT_ORDER = ["WT", "K37L", "T103L", "K37L_T103L", "K37L_H68G_T103L", "H68G"]
VARIANT_LABELS = {
    "WT":              "WT (2MYO)",
    "K37L":            "K37L (Rep1)",
    "T103L":           "T103L (C-term)",
    "K37L_T103L":      "K37L+T103L (Doppio)",
    "K37L_H68G_T103L": "K37L+H68G+T103L (Triplo)",
    "H68G":            "H68G (Rep2)",
}
SHORT_XLABELS = {
    "WT":              "WT\n(2MYO)",
    "K37L":            "K37L\n(Rep1)",
    "T103L":           "T103L\n(C-term)",
    "K37L_T103L":      "Doppio\nK37L+T103L",
    "K37L_H68G_T103L": "Triplo\n3-Mut",
    "H68G":            "H68G\n(Rep2)",
}
VARIANT_COLORS = {
    "WT":              "#d62728",  # Rosso (WT fragile)
    "K37L":            "#1f77b4",  # Blu
    "T103L":           "#ff7f0e",  # Arancione
    "K37L_T103L":      "#2ca02c",  # Verde
    "K37L_H68G_T103L": "#6a3d9a",  # Viola scuro (Triplo vincitore)
    "H68G":            "#17becf",  # Ciano
}
BUILDMODEL_DDG = {
    "WT":              (0.000, 0.000),
    "K37L":            (-2.438, 0.870),
    "T103L":           (-1.150, 0.143),
    "K37L_T103L":      (-3.652, 0.656),
    "K37L_H68G_T103L": (-5.032, 0.210),
    "H68G":            (-1.730, 0.009),
}

ANK_BOUNDS = [
    ("N-term (1–27)",    1,  27, "#e8f4f8"),
    ("Repeat 1 (28–60)", 28, 60, "#fff2e6"),
    ("Repeat 2 (61–93)", 61, 93, "#eef8e8"),
    ("C-term (94–118)",  94, 118, "#f5eef8"),
]


def _seed_sort_key(path):
    m = re.search(r"_s(\d+)_", os.path.basename(path))
    return int(m.group(1)) if m else 999


data_by_var = {}

for vname in VARIANT_ORDER:
    q_files = sorted(glob.glob(f"05_analysis/{vname}_s*_q_time.dat"), key=_seed_sort_key)
    if not q_files:
        continue

    reps = []
    for qf in q_files:
        m = re.search(r"_s(\d+)_", os.path.basename(qf))
        seed_id = int(m.group(1)) if m else len(reps) + 1
        prefix = qf.replace("_q_time.dat", "")
        obs_f = f"{prefix}_observables.dat"
        rmsf_f = f"{prefix}_rmsf.dat"
        qi_f = f"{prefix}_q_per_residue.dat"
        hb_f = f"{prefix}_hbonds.dat"

        q_arr = np.loadtxt(qf)
        obs_arr = np.loadtxt(obs_f) if os.path.exists(obs_f) else None
        rmsf_arr = np.loadtxt(rmsf_f) if os.path.exists(rmsf_f) else None
        hb_arr = np.loadtxt(hb_f) if os.path.exists(hb_f) else None

        res_ids, res_names, n_cont, qi_vals, is_mask = [], [], [], [], []
        if os.path.exists(qi_f):
            with open(qi_f) as f:
                for line in f:
                    if not line.startswith("#") and line.strip():
                        p = line.split()
                        res_ids.append(int(p[0]))
                        res_names.append(p[1])
                        n_cont.append(int(p[2]))
                        qi_vals.append(float(p[3]))
                        is_mask.append(int(p[4]))
        res_ids = np.array(res_ids)
        n_cont = np.array(n_cont)
        qi_vals = np.array(qi_vals)
        is_mask = np.array(is_mask)

        scaffold_unstable_60 = int(np.sum((is_mask == 0) & (res_ids > 3) & (res_ids < 116) & (n_cont >= 30) & (qi_vals < 0.60)))
        scaffold_unstable_75 = int(np.sum((is_mask == 0) & (res_ids > 3) & (res_ids < 116) & (n_cont >= 30) & (qi_vals < 0.75)))
        total_unstable = int(np.sum((res_ids > 3) & (res_ids < 116) & (n_cont >= 30) & (qi_vals < 0.75)))

        nf = len(q_arr)
        f_start = max(1, int(nf * 0.70))
        q_win_mean = np.mean(q_arr[f_start:, 1:], axis=0)
        q_win_std = np.std(q_arr[f_start:, 1:], axis=0)
        obs_win_mean = np.mean(obs_arr[f_start:, 1:], axis=0) if obs_arr is not None else np.zeros(6)
        obs_win_std = np.std(obs_arr[f_start:, 1:], axis=0) if obs_arr is not None else np.zeros(6)
        hb_win_mean = float(np.mean(hb_arr[f_start:, 1])) if hb_arr is not None else 0.0
        hb_win_std = float(np.std(hb_arr[f_start:, 1])) if hb_arr is not None else 0.0

        reps.append({
            "seed_id": seed_id,
            "q_arr": q_arr,
            "obs_arr": obs_arr,
            "rmsf_arr": rmsf_arr,
            "hb_arr": hb_arr,
            "qi_vals": qi_vals,
            "res_ids": res_ids,
            "res_names": res_names,
            "is_mask": is_mask,
            "n_cont": n_cont,
            "q_win": q_win_mean,
            "q_win_std": q_win_std,
            "obs_win": obs_win_mean,
            "obs_win_std": obs_win_std,
            "hb_win": hb_win_mean,
            "hb_win_std": hb_win_std,
            "scaffold_unstable": scaffold_unstable_75,
            "scaffold_unstable_60": scaffold_unstable_60,
            "total_unstable": total_unstable,
        })

    data_by_var[vname] = reps

if not data_by_var:
    print("ATTENZIONE: Nessun file trovato in 05_analysis/. Esegui prima: vmd -dispdev text -e scripts/09_analyze_matched_validation.tcl")
    raise SystemExit(0)

active_vars = [v for v in VARIANT_ORDER if v in data_by_var]
max_seeds = max(len(data_by_var[v]) for v in active_vars)


def get_seed_vals(reps, key, col=None):
    return [float(r[key][col] if col is not None else r[key]) for r in reps]


def get_stat(reps, key, col=None):
    """Restituisce (media, sd): se n_seeds >= 2 usa la SD campionaria inter-seed (ddof=1);
    se n_seeds == 1 usa la SD temporale nella finestra finale 30%."""
    vals = get_seed_vals(reps, key, col)
    if len(reps) >= 2:
        return float(np.mean(vals)), float(np.std(vals, ddof=1))
    r = reps[0]
    std_key = f"{key}_std"
    if std_key in r:
        sval = float(r[std_key][col] if col is not None else r[std_key])
    else:
        sval = 0.0
    return float(vals[0]), sval


def welch_p(reps_mut, reps_wt, key, col=None):
    if len(reps_mut) < 2 or len(reps_wt) < 2:
        return None
    v1 = get_seed_vals(reps_mut, key, col)
    v2 = get_seed_vals(reps_wt, key, col)
    _, pval = stats.ttest_ind(v1, v2, equal_var=False)
    return float(pval) if np.isfinite(pval) else None


def fmt_p(p):
    if p is None:
        return "n/a"
    stars = "***" if p < 0.001 else ("**" if p < 0.01 else ("*" if p < 0.05 else ("†" if p < 0.10 else "")))
    return f"p={p:.3f}{stars}"


def stack_ts(reps, arr_key, col):
    min_nf = min(len(r[arr_key]) for r in reps)
    mat = np.array([r[arr_key][:min_nf, col] for r in reps])
    t_ns = np.linspace(0.0, 2.50, min_nf)
    mean = np.mean(mat, axis=0)
    sd = np.std(mat, axis=0, ddof=1) if len(reps) >= 2 else np.zeros(min_nf)
    return t_ns, mean, sd, mat


# ==============================================================================
# 1. SCRITTURA REPORT TESTUALE: 05_analysis/bekker_table2_and_epistasis_report.txt
# ==============================================================================
report_out = "05_analysis/bekker_table2_and_epistasis_report.txt"
with open(report_out, "w") as f:
    f.write("==============================================================================================================================================================\n")
    f.write(" TABLE II (BEKKER, MA & KAMIYA 2019, p. 434): CONFRONTO UNIFICATO MULTI-SEED A 400 K (FINESTRA FINALE 30%: 1.75–2.50 ns)\n")
    f.write(" Confini strutturali unificati: Yang et al. (1998) — N-term (1–27), Repeat 1 (28–60), Repeat 2 (61–93), C-term (94–118)\n")
    f.write(" Incertezza: ± σ inter-seed (ddof=1) quando Seeds >= 2; altrimenti ± σ temporale nella finestra finale.\n")
    f.write("==============================================================================================================================================================\n")
    f.write(f"{'Sistema':<18} {'Seeds':<6} {'ΔΔG_FoldX(kcal/mol)':<21} {'Q: phil-all (r=.84)':<21} {'Q: all-all (r=.79)':<20} {'Q: phob-small':<18} {'RMSD_BB (Å)':<15} {'Unst(<.75 / <.60)'}\n")
    f.write("-" * 154 + "\n")

    for vname in active_vars:
        reps = data_by_var[vname]
        n_s = len(reps)
        ddg_m, ddg_s = BUILDMODEL_DDG.get(vname, (0.0, 0.0))
        q_all_m, q_all_s = get_stat(reps, "q_win", 0)
        q_phil_m, q_phil_s = get_stat(reps, "q_win", 1)
        q_ps_m, q_ps_s = get_stat(reps, "q_win", 2)
        rmsd_m, rmsd_s = get_stat(reps, "obs_win", 0)
        unst75_m, unst75_s = get_stat(reps, "scaffold_unstable")
        unst60_m, unst60_s = get_stat(reps, "scaffold_unstable_60")

        f.write(
            f"{vname:<18s} {n_s:<6d} "
            f"{ddg_m:+6.2f} ± {ddg_s:.2f}        "
            f"{q_phil_m:.4f} ± {q_phil_s:.4f}      "
            f"{q_all_m:.4f} ± {q_all_s:.4f}     "
            f"{q_ps_m:.4f} ± {q_ps_s:.4f}   "
            f"{rmsd_m:4.2f} ± {rmsd_s:4.2f}    "
            f"{unst75_m:4.1f}±{unst75_s:3.1f} / {unst60_m:4.1f}±{unst60_s:3.1f}\n"
        )

    if "WT" in data_by_var and len(data_by_var["WT"]) >= 2:
        wt_reps = data_by_var["WT"]
        f.write("\n==============================================================================================================================================================\n")
        f.write(" ANALISI DI VARIANZA E SIGNIFICATIVITA' STATISTICA vs WILD-TYPE (Welch's two-sided t-test inter-seed: * p<0.05, ** p<0.01, † p<0.10)\n")
        f.write("==============================================================================================================================================================\n")
        f.write(f"{'Mutante vs WT':<18} {'ΔQ_phil (p-val)':<22} {'ΔQ_all (p-val)':<22} {'ΔQ_Rep1 (p-val)':<22} {'ΔRMSD_BB (p-val)':<22} {'ΔMask3AAA (p-val)':<22} {'ΔSASA Å² (p-val)'}\n")
        f.write("-" * 154 + "\n")
        for vname in active_vars:
            if vname == "WT":
                continue
            reps = data_by_var[vname]
            metrics_p = [
                ("q_win", 1, "{:+.4f}"),
                ("q_win", 0, "{:+.4f}"),
                ("q_win", 4, "{:+.4f}"),
                ("obs_win", 0, "{:+.2f}Å"),
                ("obs_win", 1, "{:+.2f}Å"),
                ("obs_win", 3, "{:+.0f}"),
            ]
            cols = []
            for k, c, fmt in metrics_p:
                dm = get_stat(reps, k, c)[0] - get_stat(wt_reps, k, c)[0]
                pv = welch_p(reps, wt_reps, k, c)
                cols.append(f"{fmt.format(dm)} ({fmt_p(pv)})")
            f.write(f"{vname:<18s} {cols[0]:<22s} {cols[1]:<22s} {cols[2]:<22s} {cols[3]:<22s} {cols[4]:<22s} {cols[5]}\n")

    f.write("\n==============================================================================================================================================================\n")
    f.write(" STABILITA' RISOLTA PER REGIONE STRUTTURALE (YANG ET AL. 1998), INTERFACCE E OSSERVABILI GLOBALI (μ ± σ inter-seed)\n")
    f.write("==============================================================================================================================================================\n")
    f.write(f"{'Sistema':<18} {'Q_Nterm':<14} {'Q_Rep1':<14} {'Q_Rep2':<14} {'Q_Cterm':<14} {'Q_int(N1/12/2C)':<21} {'Rgyr (Å)':<14} {'SASA (Å²)':<15} {'Alpha(%)':<13} {'Mask3AAA_RMSD'}\n")
    f.write("-" * 158 + "\n")
    for vname in active_vars:
        reps = data_by_var[vname]
        qa1, qa1s = get_stat(reps, "q_win", 3)
        qa2, qa2s = get_stat(reps, "q_win", 4)
        qa3, qa3s = get_stat(reps, "q_win", 5)
        qa4, qa4s = get_stat(reps, "q_win", 6)
        qi12, _ = get_stat(reps, "q_win", 7)
        qi23, _ = get_stat(reps, "q_win", 8)
        qi34, _ = get_stat(reps, "q_win", 9)
        rgyr_m, rgyr_s = get_stat(reps, "obs_win", 2)
        sasa_m, sasa_s = get_stat(reps, "obs_win", 3)
        alph_m, alph_s = get_stat(reps, "obs_win", 4)
        m_rmsd, m_rmsd_s = get_stat(reps, "obs_win", 1)
        f.write(
            f"{vname:<18s} "
            f"{qa1:.3f}±{qa1s:.3f}   {qa2:.3f}±{qa2s:.3f}   {qa3:.3f}±{qa3s:.3f}   {qa4:.3f}±{qa4s:.3f}   "
            f"{qi12:.3f}/{qi23:.3f}/{qi34:<6.3f}  "
            f"{rgyr_m:.2f} ± {rgyr_s:<5.2f}  "
            f"{sasa_m:.0f} ± {sasa_s:<5.0f}   "
            f"{alph_m*100.0:4.1f} ± {alph_s*100.0:<4.1f}  "
            f"{m_rmsd:.2f} ± {m_rmsd_s:.2f} Å\n"
        )

    f.write("\n==============================================================================================================================================================\n")
    f.write(" ANALISI LOCALE SUI SITI MUTATI E SULLA CERNIERA ASP 60 (Rep1–Rep2): <Q_i>_400K E FLUTTUAZIONE RMSF(Cα) (media ± σ inter-seed)\n")
    f.write("==============================================================================================================================================================\n")
    f.write(f"{'Sistema':<18} {'Res 37 (<Qi> / RMSF)':<27} {'Res 60 (<Qi> / RMSF)':<27} {'Res 68 (<Qi> / RMSF)':<27} {'Res 102 (<Qi> / RMSF)':<27} {'Res 103 (<Qi> / RMSF)'}\n")
    f.write("-" * 154 + "\n")
    for vname in active_vars:
        reps = data_by_var[vname]
        qi_stack = np.array([r["qi_vals"] for r in reps])
        rmsf_stack = np.array([r["rmsf_arr"][:, 1] for r in reps])
        qi_mean = np.mean(qi_stack, axis=0)
        rmsf_mean = np.mean(rmsf_stack, axis=0)
        rmsf_sd = np.std(rmsf_stack, axis=0, ddof=1) if len(reps) >= 2 else np.zeros_like(rmsf_mean)
        rnames = reps[0]["res_names"]
        cols = []
        for rf in [37, 60, 68, 102, 103]:
            idx = rf - 1
            cols.append(f"{rnames[idx]}{rf}: {qi_mean[idx]:.3f} / {rmsf_mean[idx]:.2f}±{rmsf_sd[idx]:.2f}Å")
        f.write(f"{vname:<18s} {cols[0]:<27s} {cols[1]:<27s} {cols[2]:<27s} {cols[3]:<27s} {cols[4]}\n")

    f.write("\n==============================================================================================================================================================\n")
    f.write(" DETTAGLIO RIPRODUCIBILITA' PER SINGOLO SEED (s1, s2, s3) — FINESTRA FINALE 30% (1.75–2.50 ns)\n")
    f.write("==============================================================================================================================================================\n")
    f.write(f"{'Sistema / Seed':<24} {'Q_all':<10} {'Q_phil':<10} {'Q_Rep1':<10} {'Q_Cterm':<10} {'RMSD_BB(Å)':<12} {'3AAA_RMSD(Å)':<14} {'Rgyr(Å)':<10} {'SASA(Å²)':<11} {'Unst<.60'}\n")
    f.write("-" * 124 + "\n")
    for vname in active_vars:
        for r in data_by_var[vname]:
            lbl = f"{vname} [s{r['seed_id']}]"
            f.write(
                f"{lbl:<24s} "
                f"{r['q_win'][0]:<10.4f} {r['q_win'][1]:<10.4f} {r['q_win'][4]:<10.4f} {r['q_win'][6]:<10.4f} "
                f"{r['obs_win'][0]:<12.2f} {r['obs_win'][1]:<14.2f} {r['obs_win'][2]:<10.2f} {r['obs_win'][3]:<11.0f} "
                f"{r['scaffold_unstable_60']:d}\n"
            )
    f.write("==============================================================================================================================================================\n")

print(f"[OK] Report Bekker Table II unificato salvato in: {report_out}")


# ==============================================================================
# 2. FIGURA 9: 06_presentation/fig9_matched_q_time_and_repeats.pdf
# ==============================================================================
seed_tag = f"Triplicato n = {max_seeds} seeds, μ ± σ" if max_seeds >= 2 else "n = 1 seed"
fig, axes = plt.subplots(2, 2, figsize=(15.0, 9.5))
fig.suptitle(
    f"Matched MD Comparison a 400 K (2.5 ns, {seed_tag}): Evoluzione Temporale del Q-value e Stabilità per Regione (Yang et al. 1998)\n"
    "(Protocollo Bekker, Ma & Kamiya 2019 — Confronto Unificato WT vs Mutanti Singoli, Doppio e Triplo)",
    fontsize=12.5, fontweight="bold", y=0.98
)

# Pannello A: Q: hydrophilic-all(t) con bande ± σ
ax = axes[0, 0]
ax.axvspan(1.75, 2.50, color="#fff8dc", alpha=0.85, label="Finestra finale 30% (1.75–2.50 ns)")
for vname in active_vars:
    reps = data_by_var[vname]
    t_ns, q_mean, q_sd, _ = stack_ts(reps, "q_arr", 2)
    win_m, win_s = get_stat(reps, "q_win", 1)
    lw = 2.3 if vname in ("WT", "K37L_T103L", "K37L_H68G_T103L") else 1.5
    ax.plot(t_ns, q_mean, color=VARIANT_COLORS[vname], lw=lw,
            label=f"{VARIANT_LABELS[vname]} ({win_m:.3f}±{win_s:.3f})")
    if len(reps) >= 2:
        ax.fill_between(t_ns, q_mean - q_sd, q_mean + q_sd, color=VARIANT_COLORS[vname], alpha=0.14)
ax.set_xlabel("Tempo di Simulazione a 400 K (ns)", fontweight="bold")
ax.set_ylabel("Q: hydrophilic-all (r = 0.84 con Tm)", fontweight="bold")
ax.set_ylim(0.62, 1.03)
ax.set_title("A. Evoluzione Temporale Q: hydrophilic-all (Predittore #1 di Tm)", fontweight="bold", fontsize=10.5)
ax.grid(True, linestyle=":", alpha=0.5)
ax.legend(loc="upper right", fontsize=8.0)

# Pannello B: Q: all-all(t) con bande ± σ
ax = axes[0, 1]
ax.axvspan(1.75, 2.50, color="#fff8dc", alpha=0.85, label="Finestra finale 30%")
for vname in active_vars:
    reps = data_by_var[vname]
    t_ns, q_mean, q_sd, _ = stack_ts(reps, "q_arr", 1)
    win_m, win_s = get_stat(reps, "q_win", 0)
    lw = 2.3 if vname in ("WT", "K37L_T103L", "K37L_H68G_T103L") else 1.5
    ax.plot(t_ns, q_mean, color=VARIANT_COLORS[vname], lw=lw,
            label=f"{VARIANT_LABELS[vname]} ({win_m:.3f}±{win_s:.3f})")
    if len(reps) >= 2:
        ax.fill_between(t_ns, q_mean - q_sd, q_mean + q_sd, color=VARIANT_COLORS[vname], alpha=0.14)
ax.set_xlabel("Tempo di Simulazione a 400 K (ns)", fontweight="bold")
ax.set_ylabel("Q: all-all (r = 0.79 con Tm)", fontweight="bold")
ax.set_ylim(0.62, 1.03)
ax.set_title("B. Evoluzione Temporale Q: all-all (Contatti Nativi Totali)", fontweight="bold", fontsize=10.5)
ax.grid(True, linestyle=":", alpha=0.5)
ax.legend(loc="upper right", fontsize=8.0)

# Pannello C: Barplot Classi Chimiche Bekker et al. Table II
ax = axes[1, 0]
classes = ["Q: hydrophilic-all\n(r = 0.84 con Tm)", "Q: all-all\n(r = 0.79 con Tm)", "Q: hydrophobic-small\n(r = 0.76 con Tm)"]
col_indices = [1, 0, 2]
x = np.arange(len(classes))
w = 0.80 / len(active_vars)
c_tops, c_bots = [], []
for i, vname in enumerate(active_vars):
    reps = data_by_var[vname]
    means = [get_stat(reps, "q_win", c)[0] for c in col_indices]
    stds = [get_stat(reps, "q_win", c)[1] for c in col_indices]
    c_tops.extend([m + s for m, s in zip(means, stds)])
    c_bots.extend([m - s for m, s in zip(means, stds)])
    offset = (i - (len(active_vars) - 1) / 2.0) * w
    bars = ax.bar(x + offset, means, width=w * 0.90, yerr=stds, capsize=3,
                  color=VARIANT_COLORS[vname], label=VARIANT_LABELS[vname], edgecolor="black", linewidth=0.5)
    for b, m, s in zip(bars, means, stds):
        ax.text(b.get_x() + b.get_width() / 2.0, m + s + 0.005, f"{m:.3f}",
                ha="center", va="bottom", fontsize=7.0, rotation=90, fontweight="bold")
ax.set_xticks(x)
ax.set_xticklabels(classes, fontweight="bold")
ax.set_ylabel("Q-value Medio ± σ (Finestra Finale 30%)", fontweight="bold")
ax.set_ylim(max(0.50, min(c_bots) - 0.06), min(1.04, max(c_tops) + 0.08))
ax.set_title("C. Confronto per Classe Chimica (Bekker et al. 2019, Table II)", fontweight="bold", fontsize=10.5)
ax.grid(True, axis="y", linestyle=":", alpha=0.5)
ax.legend(loc="lower right", fontsize=7.8)

# Pannello D: Barplot per Regione Strutturale (Yang et al. 1998)
ax = axes[1, 1]
rep_labels = ["N-terminal\n(1–27)", "Repeat 1 (Critico)\n(28–60)", "Repeat 2\n(61–93)", "C-terminal\n(94–118)"]
rep_cols = [3, 4, 5, 6]
x = np.arange(len(rep_labels))
d_tops, d_bots = [], []
for i, vname in enumerate(active_vars):
    reps = data_by_var[vname]
    means = [get_stat(reps, "q_win", c)[0] for c in rep_cols]
    stds = [get_stat(reps, "q_win", c)[1] for c in rep_cols]
    d_tops.extend([m + s for m, s in zip(means, stds)])
    d_bots.extend([m - s for m, s in zip(means, stds)])
    offset = (i - (len(active_vars) - 1) / 2.0) * w
    bars = ax.bar(x + offset, means, width=w * 0.90, yerr=stds, capsize=3,
                  color=VARIANT_COLORS[vname], label=VARIANT_LABELS[vname], edgecolor="black", linewidth=0.5)
    for b, m, s in zip(bars, means, stds):
        ax.text(b.get_x() + b.get_width() / 2.0, m + s + 0.005, f"{m:.3f}",
                ha="center", va="bottom", fontsize=7.0, rotation=90, fontweight="bold")
ax.axhline(0.60, color="#d62728", ls="--", lw=1.2, label="Soglia critica Q = 0.60")
ax.set_xticks(x)
ax.set_xticklabels(rep_labels, fontweight="bold")
ax.set_ylabel("Q-value per Regione ± σ (Finestra Finale 30%)", fontweight="bold")
ax.set_ylim(max(0.50, min(d_bots) - 0.06), min(1.04, max(d_tops) + 0.08))
ax.set_title("D. Stabilità Risolta per Regione Strutturale (Yang et al. 1998)", fontweight="bold", fontsize=10.5)
ax.grid(True, axis="y", linestyle=":", alpha=0.5)
ax.legend(loc="lower right", fontsize=7.6)

plt.tight_layout(rect=[0, 0, 1, 0.93])
fig9_path = "06_presentation/fig9_matched_q_time_and_repeats.pdf"
plt.savefig(fig9_path, dpi=300)
plt.close(fig)
print(f"[OK] Salvata figura comparativa: {fig9_path}")


# ==============================================================================
# 3. FIGURA 10: 06_presentation/fig10_per_residue_delta_qi_and_rmsf.pdf
# ==============================================================================
fig, axes = plt.subplots(3, 1, figsize=(14.5, 10.6), sharex=True)
fig.suptitle(
    f"Analisi Risolta per Residuo (1–118) a 400 K ({seed_tag}): Guarigione dei Residui Instabili (Δ<Q_i>) e Soppressione dell'RMSF(Cα)",
    fontsize=12.8, fontweight="bold", y=0.98
)

wt_qi_stack = np.array([r["qi_vals"] for r in data_by_var["WT"]])
wt_qi = np.mean(wt_qi_stack, axis=0)
res_ids = data_by_var["WT"][0]["res_ids"]

# Pannello A: <Q_i>_400K per residuo con bande ± σ su WT e Triplo
ax = axes[0]
for name, r1, r2, col in ANK_BOUNDS:
    ax.axvspan(r1 - 0.5, r2 + 0.5, color=col, alpha=0.45, zorder=0)
    if r2 < 118:
        ax.axvline(r2 + 0.5, color="#7f7f7f", ls="--", lw=0.8)
    ax.text((r1 + r2) / 2.0, 1.03, name, ha="center", va="top", fontsize=8.5, fontweight="bold")

for vname in ["WT", "K37L", "K37L_T103L", "K37L_H68G_T103L"]:
    if vname not in data_by_var:
        continue
    qmat = np.array([r["qi_vals"] for r in data_by_var[vname]])
    qi_m = np.mean(qmat, axis=0)
    lw = 2.1 if vname in ("WT", "K37L_H68G_T103L") else 1.4
    ls = "--" if vname == "WT" else "-"
    ax.plot(res_ids, qi_m, color=VARIANT_COLORS[vname], lw=lw, ls=ls, label=VARIANT_LABELS[vname])
    if len(qmat) >= 2 and vname in ("WT", "K37L_H68G_T103L"):
        qi_sd = np.std(qmat, axis=0, ddof=1)
        ax.fill_between(res_ids, qi_m - qi_sd, qi_m + qi_sd, color=VARIANT_COLORS[vname], alpha=0.16)

ax.axhline(0.60, color="#d62728", ls=":", lw=1.4, label="Soglia instabilità <Q_i> = 0.60")
ax.set_ylabel("<Q_i>_400K", fontweight="bold")
ax.set_ylim(0.25, 1.06)
ax.set_xlim(0, 119)
ax.set_title("A. Profilo dei Contatti Nativi <Q_i>_400K lungo i 118 Residui (media ± σ inter-seed)", fontweight="bold", fontsize=10.5)
ax.grid(True, linestyle=":", alpha=0.5)
ax.legend(loc="lower right", fontsize=8.3, ncol=3)

# Pannello B: Δ<Q_i>_400K = <Q_i>_Triplo - <Q_i>_WT
ax = axes[1]
for name, r1, r2, col in ANK_BOUNDS:
    ax.axvspan(r1 - 0.5, r2 + 0.5, color=col, alpha=0.45, zorder=0)
    if r2 < 118:
        ax.axvline(r2 + 0.5, color="#7f7f7f", ls="--", lw=0.8)

target_v = "K37L_H68G_T103L" if "K37L_H68G_T103L" in data_by_var else active_vars[-1]
t_qi = np.mean([r["qi_vals"] for r in data_by_var[target_v]], axis=0)
delta_qi = t_qi - wt_qi
bar_cols = ["#2ca02c" if d >= 0 else "#d62728" for d in delta_qi]
ax.bar(res_ids, delta_qi, color=bar_cols, width=0.8, alpha=0.85,
       label=f"Δ<Q_i> ({VARIANT_LABELS[target_v]} − WT): Verde = Stabilizzato (+), Rosso = Ridotto (-)")
if "K37L_T103L" in data_by_var:
    d_qi_dbl = np.mean([r["qi_vals"] for r in data_by_var["K37L_T103L"]], axis=0) - wt_qi
    ax.plot(res_ids, d_qi_dbl, color="#1f77b4", lw=1.3, alpha=0.85, label="Δ<Q_i> (Doppio K37L+T103L − WT)")
ax.axhline(0.0, color="black", lw=1.0)
ymax_dq = max(0.24, float(np.max(np.abs(delta_qi))) * 1.28)
for mr, mlabel in [(37, "K37L"), (68, "H68G"), (103, "T103L")]:
    ax.axvline(mr, color="#2ca02c", ls="--", lw=1.1, alpha=0.8)
    ax.text(mr, ymax_dq * 0.90, mlabel, ha="center", va="top", fontsize=8, fontweight="bold",
            bbox=dict(boxstyle="round,pad=0.2", fc="#e6ffe6", ec="#2ca02c"))
ax.set_ylabel("Δ<Q_i>_400K (Mut − WT)", fontweight="bold")
ax.set_ylim(-ymax_dq, ymax_dq)
ax.set_title("B. Profilo Differenziale di Guarigione Strutturale Δ<Q_i>_400K rispetto al Wild-Type", fontweight="bold", fontsize=10.5)
ax.grid(True, linestyle=":", alpha=0.5)
ax.legend(loc="lower right", fontsize=8.3)

# Pannello C: RMSF(Cα) sovrapposto per tutti i sistemi con bande ± σ su WT e Triplo
ax = axes[2]
for name, r1, r2, col in ANK_BOUNDS:
    ax.axvspan(r1 - 0.5, r2 + 0.5, color=col, alpha=0.45, zorder=0)
    if r2 < 118:
        ax.axvline(r2 + 0.5, color="#7f7f7f", ls="--", lw=0.8)

max_rmsf_y = 4.5
rmsf_means_by_var = {}
for vname in active_vars:
    rmat = np.array([r["rmsf_arr"][:, 1] for r in data_by_var[vname]])
    rmsf_m = np.mean(rmat, axis=0)
    rmsf_means_by_var[vname] = rmsf_m
    lw = 2.3 if vname in ("WT", "K37L_H68G_T103L") else 1.5
    ax.plot(res_ids, rmsf_m, color=VARIANT_COLORS[vname], lw=lw,
            label=f"{VARIANT_LABELS[vname]} (media: {np.mean(rmsf_m):.2f} Å)")
    if len(rmat) >= 2 and vname in ("WT", "K37L_H68G_T103L"):
        rmsf_sd = np.std(rmat, axis=0, ddof=1)
        ax.fill_between(res_ids, np.maximum(0.0, rmsf_m - rmsf_sd), rmsf_m + rmsf_sd,
                        color=VARIANT_COLORS[vname], alpha=0.16)
        max_rmsf_y = max(max_rmsf_y, float(np.max(rmsf_m + rmsf_sd)) * 1.12)
    else:
        max_rmsf_y = max(max_rmsf_y, float(np.max(rmsf_m)) * 1.12)

# Annotazione dinamica su ASP 60 (nessun numero hardcoded!)
if "K37L_H68G_T103L" in rmsf_means_by_var and "WT" in rmsf_means_by_var:
    r60_tr = float(rmsf_means_by_var["K37L_H68G_T103L"][59])
    r60_wt = float(rmsf_means_by_var["WT"][59])
    r60_k37 = float(rmsf_means_by_var["K37L"][59]) if "K37L" in rmsf_means_by_var else r60_wt
    ax.annotate(
        f"Cerniera ASP 60 (Rep1–Rep2)\nWT: {r60_wt:.2f} Å | K37L: {r60_k37:.2f} Å → Triplo: {r60_tr:.2f} Å",
        xy=(60, r60_tr), xytext=(36, max_rmsf_y * 0.78),
        arrowprops=dict(arrowstyle="->", color="#6a3d9a", lw=1.5),
        fontsize=8.3, fontweight="bold", color="#4b0082",
        bbox=dict(boxstyle="round,pad=0.25", fc="#f5eef8", ec="#6a3d9a")
    )

ax.set_xlabel("Numero di Residuo (1–118)", fontweight="bold")
ax.set_ylabel("RMSF Cα (Å)", fontweight="bold")
ax.set_ylim(0.0, max_rmsf_y)
ax.set_title("C. Fluttuazione Atomica Locale RMSF(Cα) lungo la Sequenza (media ± σ inter-seed)", fontweight="bold", fontsize=10.5)
ax.grid(True, linestyle=":", alpha=0.5)
ax.legend(loc="upper right", fontsize=8.0, ncol=2)

plt.tight_layout(rect=[0, 0, 1, 0.94])
fig10_path = "06_presentation/fig10_per_residue_delta_qi_and_rmsf.pdf"
plt.savefig(fig10_path, dpi=300)
plt.close(fig)
print(f"[OK] Salvata figura per residuo: {fig10_path}")


# ==============================================================================
# 4. FIGURA 11: 06_presentation/fig11_epistatic_cycle_and_observables.pdf
# ==============================================================================
fig, axes = plt.subplots(2, 2, figsize=(14.8, 9.2))
fig.suptitle(
    f"Sintesi Multi-Metrica a 400 K ({seed_tag}): RMSD Globale vs Sito 3AAA, Compattezza (Rgyr/SASA), Residui Critici e FoldX vs MD",
    fontsize=12.4, fontweight="bold", y=0.98
)

x = np.arange(len(active_vars))
xlabels = [SHORT_XLABELS.get(v, v) for v in active_vars]

# Pannello A: Backbone RMSD Globale vs Functional Mask 3AAA RMSD
ax = axes[0, 0]
bb_means = [get_stat(data_by_var[v], "obs_win", 0)[0] for v in active_vars]
bb_stds = [get_stat(data_by_var[v], "obs_win", 0)[1] for v in active_vars]
mk_means = [get_stat(data_by_var[v], "obs_win", 1)[0] for v in active_vars]
mk_stds = [get_stat(data_by_var[v], "obs_win", 1)[1] for v in active_vars]

w_bar = 0.36
b1 = ax.bar(x - w_bar/2, bb_means, width=w_bar, yerr=bb_stds, capsize=3, color="#4c72b0", edgecolor="black", label="Backbone Globale (1–118)")
b2 = ax.bar(x + w_bar/2, mk_means, width=w_bar, yerr=mk_stds, capsize=3, color="#55a868", edgecolor="black", label="Sito Funzionale 3AAA (24 res)")
top_a = max([m + s for m, s in zip(bb_means + mk_means, bb_stds + mk_stds)])
for b, m, s in zip(b1, bb_means, bb_stds):
    ax.text(b.get_x() + b.get_width()/2, m + s + top_a * 0.02, f"{m:.2f}Å", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
for b, m, s in zip(b2, mk_means, mk_stds):
    ax.text(b.get_x() + b.get_width()/2, m + s + top_a * 0.02, f"{m:.2f}Å", ha="center", va="bottom", fontsize=7.8, fontweight="bold", color="#1b611b")
ax.set_xticks(x)
ax.set_xticklabels(xlabels, fontsize=8.5, fontweight="bold")
ax.set_ylabel("RMSD Medio ± σ (Å)", fontweight="bold")
ax.set_ylim(0, top_a * 1.24)
ax.set_title("A. Tenuta Geometrica del Backbone e del Sito di Legame 3AAA", fontweight="bold", fontsize=10.5)
ax.grid(True, axis="y", linestyle=":", alpha=0.5)
ax.legend(loc="upper right", fontsize=8.3)

# Pannello B: SASA Totale e Raggio di Girazione Rgyr
ax = axes[0, 1]
sasa_means = [get_stat(data_by_var[v], "obs_win", 3)[0] for v in active_vars]
sasa_stds = [get_stat(data_by_var[v], "obs_win", 3)[1] for v in active_vars]
rgyr_means = [get_stat(data_by_var[v], "obs_win", 2)[0] for v in active_vars]

bars = ax.bar(x, sasa_means, width=0.52, yerr=sasa_stds, capsize=3,
              color=[VARIANT_COLORS[v] for v in active_vars], alpha=0.85, edgecolor="black")
min_sasa = min([m - s for m, s in zip(sasa_means, sasa_stds)])
max_sasa = max([m + s for m, s in zip(sasa_means, sasa_stds)])
for b, m, s, rg in zip(bars, sasa_means, sasa_stds, rgyr_means):
    ax.text(b.get_x() + b.get_width()/2, m + s + 60, f"{m:.0f} Å²\n(Rg={rg:.2f}Å)",
            ha="center", va="bottom", fontsize=7.6, fontweight="bold")
ax.set_xticks(x)
ax.set_xticklabels(xlabels, fontsize=8.5, fontweight="bold")
ax.set_ylabel("SASA Totale Media ± σ (Å²)", fontweight="bold")
ax.set_ylim(max(5000, min_sasa - 600), max_sasa + 650)
ax.set_title("B. Compattezza Globulare (Rgyr) e Riduzione della SASA a 400 K", fontweight="bold", fontsize=10.5)
ax.grid(True, axis="y", linestyle=":", alpha=0.5)

# Pannello C: Numero di Residui dello Scaffold Critici (<Q_i>_400K < 0.60) — CORRETTO!
ax = axes[1, 0]
unst60_means = [get_stat(data_by_var[v], "scaffold_unstable_60")[0] for v in active_vars]
unst60_stds = [get_stat(data_by_var[v], "scaffold_unstable_60")[1] for v in active_vars]
bars = ax.bar(x, unst60_means, width=0.52, yerr=unst60_stds, capsize=3,
              color=[VARIANT_COLORS[v] for v in active_vars], alpha=0.85, edgecolor="black")
top_c = max(10.0, max([m + s for m, s in zip(unst60_means, unst60_stds)]))
for b, m, s in zip(bars, unst60_means, unst60_stds):
    diff = m - unst60_means[0]
    d_str = f"({diff:+.1f})" if abs(diff) > 1e-6 else "(baseline)"
    ax.text(b.get_x() + b.get_width()/2, m + s + top_c * 0.025, f"{m:.1f} res\n{d_str}",
            ha="center", va="bottom", fontsize=8.0, fontweight="bold")
ax.set_xticks(x)
ax.set_xticklabels(xlabels, fontsize=8.5, fontweight="bold")
ax.set_ylabel("N° Residui Scaffold Critici (<Q_i> < 0.60)", fontweight="bold")
ax.set_ylim(0, top_c * 1.28)
ax.set_title("C. Riduzione dei Residui Critici dello Scaffold (<Q_i>_400K < 0.60, μ ± σ)", fontweight="bold", fontsize=10.5)
ax.grid(True, axis="y", linestyle=":", alpha=0.5)

# Pannello D: Correlazione Predizione Energetica Statica (ΔΔG FoldX) vs Stabilità Dinamica MD (Q-value 400 K)
ax = axes[1, 1]
qa_vals_all, qa_sds_all = [], []
for vname in active_vars:
    ddg_m, ddg_s = BUILDMODEL_DDG.get(vname, (0.0, 0.0))
    qa_m, qa_s = get_stat(data_by_var[vname], "q_win", 0)
    qp_m, _ = get_stat(data_by_var[vname], "q_win", 1)
    qa_vals_all.append(qa_m)
    qa_sds_all.append(qa_s)
    ax.errorbar([ddg_m], [qa_m], xerr=[ddg_s], yerr=[qa_s], fmt="o", ms=9,
                color=VARIANT_COLORS[vname], ecolor=VARIANT_COLORS[vname], capsize=4,
                label=f"{VARIANT_LABELS[vname]} (Q_all={qa_m:.3f}, Q_phil={qp_m:.3f})")
    ax.text(ddg_m, qa_m + qa_s + 0.0025, vname, ha="center", va="bottom", fontsize=7.8, fontweight="bold")

ddg_arr = np.array([BUILDMODEL_DDG[v][0] for v in active_vars])
qall_arr = np.array(qa_vals_all)
if len(ddg_arr) >= 3:
    slope, intercept, r_val, _, _ = stats.linregress(ddg_arr, qall_arr)
    x_line = np.linspace(min(ddg_arr) - 0.5, 0.5, 50)
    ax.plot(x_line, slope * x_line + intercept, color="#555555", ls="--", lw=1.3,
            label=f"Trend lineare (r = {r_val:.2f})")

ymin_d = min(m - s for m, s in zip(qa_vals_all, qa_sds_all)) - 0.015
ymax_d = max(m + s for m, s in zip(qa_vals_all, qa_sds_all)) + 0.018
ax.set_xlabel("ΔΔG FoldX BuildModel (kcal/mol, più negativo = più stabile)", fontweight="bold")
ax.set_ylabel("Q: all-all Medio ± σ in MD a 400 K", fontweight="bold")
ax.set_ylim(ymin_d, ymax_d)
ax.invert_xaxis()
ax.set_title("D. Concordanza Design Energetico (FoldX BuildModel) vs Dinamica (MD 400 K)", fontweight="bold", fontsize=10.5)
ax.grid(True, linestyle=":", alpha=0.5)
ax.legend(loc="lower right", fontsize=7.4)

plt.tight_layout(rect=[0, 0, 1, 0.93])
fig11_path = "06_presentation/fig11_epistatic_cycle_and_observables.pdf"
plt.savefig(fig11_path, dpi=300)
plt.close(fig)
print(f"[OK] Salvata figura sintetica multi-metrica: {fig11_path}")
