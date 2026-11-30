#!/usr/bin/env python3
"""
10_plot_single_runs_400K.py
Genera i plot e il report numerico SEPARATI (con aggregazione multi-seed μ ± σ
e dettaglio per singolo seed s1/s2/s3!) per ogni sistema simulato a 400 K:
  - WT               (Wild-Type 2MYO)                -> 05_analysis/single_runs/00_WT/
  - K37L             (Mutante Singolo Repeat 1)      -> 05_analysis/single_runs/01_K37L/
  - T103L            (Mutante Singolo C-terminal)    -> 05_analysis/single_runs/02_T103L/
  - K37L_T103L       (Doppio Mutante K37L+T103L)     -> 05_analysis/single_runs/03_K37L_T103L/
  - K37L_H68G_T103L  (Triplo Mutante K37L+H68G+T103L)-> 05_analysis/single_runs/04_K37L_H68G_T103L/
  - (Opzionale: H68G se presente)

Per OGNI variante disponibile in 05_analysis/<VARIANT>_s*_*, crea nella sua cartella dedicata:
  1. <VARIANT>_01_dynamics_overview.pdf          (Singoli seed + μ ± σ: RMSD, 3AAA, Rgyr, SASA, %α, H-Bonds)
  2. <VARIANT>_02_qvalue_repeats_and_classes.pdf (Singoli seed + μ ± σ: Q classi Bekker e 4 regioni Yang 1998)
  3. <VARIANT>_03_per_residue_qi_and_rmsf.pdf    (<Q_i>_400K con barre ± σ e RMSF Cα con banda ± σ)
  4. <VARIANT>_summary_report.txt                (Report numerico μ ± σ inter-seed + tabella per seed s1/s2/s3)

Esecuzione dalla cartella BML/:
  python3 scripts/10_plot_single_runs_400K.py
"""

import os
import re
import glob
import numpy as np
import matplotlib.pyplot as plt

RUN_SPECS = [
    ("WT",              "00_WT",              "Wild-Type (2MYO) — 400 K",                              [],             "#d62728"),
    ("K37L",            "01_K37L",            "Simulazione 1: Mutante Singolo K37L (Repeat 1) — 400 K", [37],           "#1f77b4"),
    ("T103L",           "02_T103L",           "Simulazione 2: Mutante Singolo T103L (C-terminal) — 400 K", [103],       "#ff7f0e"),
    ("K37L_T103L",      "03_K37L_T103L",      "Simulazione 3: Doppio Mutante K37L+T103L — 400 K",       [37, 103],      "#2ca02c"),
    ("K37L_H68G_T103L", "04_K37L_H68G_T103L", "Simulazione 4: Triplo Mutante K37L+H68G+T103L — 400 K",  [37, 68, 103],  "#6a3d9a"),
    ("H68G",            "05_H68G",            "Simulazione Extra: Mutante Singolo H68G (Repeat 2) — 400 K", [68],       "#17becf"),
]

ANK_BOUNDS = [
    ("N-term (1–27)",    1,  27, "#e8f4f8"),
    ("Repeat 1 (28–60)", 28, 60, "#fff2e6"),
    ("Repeat 2 (61–93)", 61, 93, "#eef8e8"),
    ("C-term (94–118)",  94, 118, "#f5eef8"),
]


def _seed_sort_key(path):
    m = re.search(r"_s(\d+)_", os.path.basename(path))
    return int(m.group(1)) if m else 999


def add_ank_shading(ax, ymin, ymax, label_top=True):
    for name, r1, r2, col in ANK_BOUNDS:
        ax.axvspan(r1 - 0.5, r2 + 0.5, color=col, alpha=0.45, zorder=0)
        if r2 < 118:
            ax.axvline(r2 + 0.5, color="#7f7f7f", linestyle="--", linewidth=0.8, alpha=0.7)
        if label_top:
            ax.text((r1 + r2) / 2.0, ymax - 0.03 * (ymax - ymin), name,
                    ha="center", va="top", fontsize=8.5, fontweight="bold", color="#333333")


def stat_reps(reps, key, col=None):
    vals = [float(r[key][col] if col is not None else r[key]) for r in reps]
    if len(reps) >= 2:
        return float(np.mean(vals)), float(np.std(vals, ddof=1))
    r = reps[0]
    skey = f"{key}_std"
    sd = float(r[skey][col] if col is not None else r[skey]) if skey in r else 0.0
    return float(vals[0]), sd


def stack_ts(reps, arr_key, col):
    min_nf = min(len(r[arr_key]) for r in reps)
    mat = np.array([r[arr_key][:min_nf, col] for r in reps])
    t_ns = np.linspace(0.0, 2.50, min_nf)
    mean = np.mean(mat, axis=0)
    sd = np.std(mat, axis=0, ddof=1) if len(reps) >= 2 else np.zeros(min_nf)
    return t_ns, mean, sd, mat


def process_variant(vname, folder_name, title_label, mut_resids, main_color):
    q_files = sorted(glob.glob(f"05_analysis/{vname}_s*_q_time.dat"), key=_seed_sort_key)
    if not q_files:
        return False

    reps = []
    for qf in q_files:
        m = re.search(r"_s(\d+)_", os.path.basename(qf))
        seed_id = int(m.group(1)) if m else len(reps) + 1
        prefix = qf.replace("_q_time.dat", "")
        obs_f = f"{prefix}_observables.dat"
        rmsf_f = f"{prefix}_rmsf.dat"
        qi_f = f"{prefix}_q_per_residue.dat"
        hb_f = f"{prefix}_hbonds.dat"
        hb35_f = f"05_analysis/helices_hbonds/{vname}_s{seed_id}_hbonds35_prot.dat"

        if not (os.path.exists(obs_f) and os.path.exists(rmsf_f) and os.path.exists(qi_f)):
            continue

        q_arr = np.loadtxt(qf)
        obs_arr = np.loadtxt(obs_f)
        rmsf_arr = np.loadtxt(rmsf_f)
        hb_arr = np.loadtxt(hb35_f) if os.path.exists(hb35_f) else (np.loadtxt(hb_f) if os.path.exists(hb_f) else None)
        hb_is_35 = os.path.exists(hb35_f)

        res_ids, res_names, n_cont, qi_vals, is_mask = [], [], [], [], []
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

        nf = len(q_arr)
        f_start = max(1, int(nf * 0.70))
        unst75 = int(np.sum((is_mask == 0) & (res_ids > 3) & (res_ids < 116) & (n_cont >= 30) & (qi_vals < 0.75)))
        unst60 = int(np.sum((is_mask == 0) & (res_ids > 3) & (res_ids < 116) & (n_cont >= 30) & (qi_vals < 0.60)))

        reps.append({
            "seed_id": seed_id,
            "q": q_arr,
            "obs": obs_arr,
            "rmsf": rmsf_arr,
            "hb": hb_arr,
            "hb_is_35": hb_is_35,
            "res_ids": res_ids,
            "res_names": res_names,
            "n_cont": n_cont,
            "qi": qi_vals,
            "is_mask": is_mask,
            "nf": nf,
            "f_start": f_start,
            "q_win": np.mean(q_arr[f_start:, 1:], axis=0),
            "q_win_std": np.std(q_arr[f_start:, 1:], axis=0),
            "obs_win": np.mean(obs_arr[f_start:, 1:], axis=0),
            "obs_win_std": np.std(obs_arr[f_start:, 1:], axis=0),
            "hb_win": float(np.mean(hb_arr[f_start:, 1])) if hb_arr is not None else 0.0,
            "hb_win_std": float(np.std(hb_arr[f_start:, 1])) if hb_arr is not None else 0.0,
            "unst_75": float(unst75),
            "unst_60": float(unst60),
        })

    if not reps:
        return False

    n_s = len(reps)
    seed_lbl = f"n = {n_s} seeds (μ ± σ inter-seed)" if n_s >= 2 else "Seed 1 (n = 1)"
    hb_tag = "3.5 Å / 30°" if all(r["hb_is_35"] for r in reps) else "VMD default"

    out_dir = os.path.join("05_analysis", "single_runs", folder_name)
    os.makedirs(out_dir, exist_ok=True)
    t_win_start = 1.75

    # ==========================================================================
    # PLOT 1: <VARIANT>_01_dynamics_overview.pdf (4 pannelli temporali multi-seed)
    # ==========================================================================
    fig, axes = plt.subplots(2, 2, figsize=(13.8, 8.6), sharex=True)
    fig.suptitle(f"{title_label} ({seed_lbl})\nEvoluzione Strutturale Globale (2.5 ns, CHARMM36m + TIP3P)",
                 fontsize=12.8, fontweight="bold", y=0.98)

    # Pannello A: Backbone RMSD & 3AAA Functional Mask RMSD
    ax = axes[0, 0]
    ax.axvspan(t_win_start, 2.50, color="#fff8dc", alpha=0.8, label="Finestra finale 30% (1.75–2.50 ns)")
    t_ns, m_bb, s_bb, mat_bb = stack_ts(reps, "obs", 1)
    _, m_mk, s_mk, mat_mk = stack_ts(reps, "obs", 2)
    for row in mat_bb:
        ax.plot(t_ns, row, color=main_color, lw=0.75, alpha=0.25)
    for row in mat_mk:
        ax.plot(t_ns, row, color="#2b5c8f", lw=0.70, ls="--", alpha=0.22)
    bb_m, bb_s = stat_reps(reps, "obs_win", 0)
    mk_m, mk_s = stat_reps(reps, "obs_win", 1)
    ax.plot(t_ns, m_bb, color=main_color, lw=2.0, label=f"Backbone Globale (fin: {bb_m:.2f} ± {bb_s:.2f} Å)")
    if n_s >= 2:
        ax.fill_between(t_ns, m_bb - s_bb, m_bb + s_bb, color=main_color, alpha=0.16)
    ax.plot(t_ns, m_mk, color="#2b5c8f", lw=1.7, ls="--", label=f"Sito Funzionale 3AAA (fin: {mk_m:.2f} ± {mk_s:.2f} Å)")
    if n_s >= 2:
        ax.fill_between(t_ns, m_mk - s_mk, m_mk + s_mk, color="#2b5c8f", alpha=0.14)
    ax.set_ylabel("RMSD rispetto a Frame 0 (Å)", fontweight="bold")
    ax.set_title("A. Deviazione del Backbone (Globale vs Sito 3AAA)", fontweight="bold", fontsize=10.5)
    ax.grid(True, linestyle=":", alpha=0.5)
    ax.legend(loc="upper left", fontsize=8.3)

    # Pannello B: Raggio di Girazione (Rgyr) e SASA
    ax = axes[0, 1]
    ax.axvspan(t_win_start, 2.50, color="#fff8dc", alpha=0.8)
    t_ns, m_rg, s_rg, mat_rg = stack_ts(reps, "obs", 3)
    _, m_sa, s_sa, mat_sa = stack_ts(reps, "obs", 4)
    rg_m, rg_s = stat_reps(reps, "obs_win", 2)
    sa_m, sa_s = stat_reps(reps, "obs_win", 3)
    ax.plot(t_ns, m_rg, color="#d95f02", lw=2.0, label=f"Rgyr (fin: {rg_m:.2f} ± {rg_s:.2f} Å)")
    if n_s >= 2:
        ax.fill_between(t_ns, m_rg - s_rg, m_rg + s_rg, color="#d95f02", alpha=0.16)
    ax.set_ylabel("Raggio di Girazione Rgyr (Å)", fontweight="bold", color="#d95f02")
    ax.set_title("B. Compattezza Globulare (Rgyr) ed Esposizione al Solvente (SASA)", fontweight="bold", fontsize=10.5)
    ax.grid(True, linestyle=":", alpha=0.5)
    ax2 = ax.twinx()
    ax2.plot(t_ns, m_sa, color="#7570b3", lw=1.5, alpha=0.85, label=f"SASA (fin: {sa_m:.0f} ± {sa_s:.0f} Å²)")
    if n_s >= 2:
        ax2.fill_between(t_ns, m_sa - s_sa, m_sa + s_sa, color="#7570b3", alpha=0.14)
    ax2.set_ylabel("SASA Totale (Å²)", fontweight="bold", color="#7570b3")
    lines1, labels1 = ax.get_legend_handles_labels()
    lines2, labels2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, labels1 + labels2, loc="upper left", fontsize=8.3)

    # Pannello C: % Alpha-Helix (STRIDE)
    ax = axes[1, 0]
    ax.axvspan(t_win_start, 2.50, color="#fff8dc", alpha=0.8)
    t_ns, m_al, s_al, mat_al = stack_ts(reps, "obs", 5)
    m_al_p, s_al_p = m_al * 100.0, s_al * 100.0
    for row in mat_al:
        ax.plot(t_ns, row * 100.0, color="#1b9e77", lw=0.75, alpha=0.22)
    al_m, al_s = stat_reps(reps, "obs_win", 4)
    ax.plot(t_ns, m_al_p, color="#1b9e77", lw=1.9, label=f"% α-Helix STRIDE (fin: {al_m*100:.1f} ± {al_s*100:.1f}%)")
    if n_s >= 2:
        ax.fill_between(t_ns, m_al_p - s_al_p, m_al_p + s_al_p, color="#1b9e77", alpha=0.16)
    ax.axhline(45.8, color="#555555", ls=":", lw=1.1, label="Riferimento WT 300 K (45.8%)")
    ax.set_xlabel("Tempo di Simulazione (ns)", fontweight="bold")
    ax.set_ylabel("Contenuto Elicoidale (%)", fontweight="bold")
    ax.set_ylim(20, 68)
    ax.set_title("C. Tenuta della Struttura Secondaria α-Elicoidale (STRIDE)", fontweight="bold", fontsize=10.5)
    ax.grid(True, linestyle=":", alpha=0.5)
    ax.legend(loc="lower left", fontsize=8.3)

    # Pannello D: Legami a Idrogeno Intra-Proteici (H-Bonds)
    ax = axes[1, 1]
    ax.axvspan(t_win_start, 2.50, color="#fff8dc", alpha=0.8)
    if all(r["hb"] is not None for r in reps):
        t_hb, m_hb, s_hb, mat_hb = stack_ts(reps, "hb", 1)
        hb_m, hb_s = stat_reps(reps, "hb_win")
        k = np.ones(15) / 15.0
        for row in mat_hb:
            ax.plot(t_hb[8:-8], np.convolve(row, k, mode="same")[8:-8], color="#e7298a", lw=0.75, alpha=0.25)
        m_sm = np.convolve(m_hb, k, mode="same")
        s_sm = np.convolve(s_hb, k, mode="same")
        ax.plot(t_hb[8:-8], m_sm[8:-8], color="#e7298a", lw=1.9,
                label=f"H-Bonds ({hb_tag}, fin: {hb_m:.1f} ± {hb_s:.1f})")
        if n_s >= 2:
            ax.fill_between(t_hb[8:-8], m_sm[8:-8] - s_sm[8:-8], m_sm[8:-8] + s_sm[8:-8], color="#e7298a", alpha=0.16)
    ax.set_xlabel("Tempo di Simulazione (ns)", fontweight="bold")
    ax.set_ylabel("Numero di H-Bonds", fontweight="bold")
    ax.set_title(f"D. Rete di Legami a Idrogeno Intra-Proteici ({hb_tag})", fontweight="bold", fontsize=10.5)
    ax.grid(True, linestyle=":", alpha=0.5)
    ax.legend(loc="upper right", fontsize=8.3)

    plt.tight_layout(rect=[0, 0, 1, 0.94])
    f1_path = os.path.join(out_dir, f"{vname}_01_dynamics_overview.pdf")
    plt.savefig(f1_path, dpi=300)
    plt.close(fig)

    # ==========================================================================
    # PLOT 2: <VARIANT>_02_qvalue_repeats_and_classes.pdf (2 pannelli Q-value)
    # ==========================================================================
    fig, axes = plt.subplots(1, 2, figsize=(14.2, 5.6), sharex=True)
    fig.suptitle(f"{title_label} ({seed_lbl})\nFrazione dei Contatti Nativi Q(t) per Classe Chimica (Bekker 2019) e Regione Strutturale (Yang 1998)",
                 fontsize=12.2, fontweight="bold", y=0.99)

    # Pannello A: Classi Chimiche
    ax = axes[0]
    ax.axvspan(t_win_start, 2.50, color="#fff8dc", alpha=0.8, label="Finestra 30% finale")
    for col_i, c_idx, col_c, cname in [
        (1, 0, "#222222", "Q: all-all (r=0.79)"),
        (2, 1, "#1f77b4", "Q: hydrophilic-all (r=0.84)"),
        (3, 2, "#ff7f0e", "Q: hydrophobic-small (r=0.76)"),
    ]:
        t_q, mq, sq, _ = stack_ts(reps, "q", col_i)
        wm, ws = stat_reps(reps, "q_win", c_idx)
        ax.plot(t_q, mq, color=col_c, lw=1.9, label=f"{cname} -> {wm:.4f} ± {ws:.4f}")
        if n_s >= 2:
            ax.fill_between(t_q, mq - sq, mq + sq, color=col_c, alpha=0.14)
    ax.set_xlabel("Tempo di Simulazione (ns)", fontweight="bold")
    ax.set_ylabel("Frazione di Contatti Nativi Q(t)", fontweight="bold")
    ax.set_ylim(0.50, 1.03)
    ax.set_title("A. Q-value per Classe Chimica (Bekker et al. 2019, Table II)", fontweight="bold", fontsize=10.5)
    ax.grid(True, linestyle=":", alpha=0.5)
    ax.legend(loc="lower left", fontsize=8.3)

    # Pannello B: Q-value per Regione Strutturale (Yang et al. 1998)
    ax = axes[1]
    ax.axvspan(t_win_start, 2.50, color="#fff8dc", alpha=0.8)
    for col_i, c_idx, col_c, rname in [
        (4, 3, "#1f77b4", "N-terminal (1–27)"),
        (5, 4, "#d62728", "Ankyrin Repeat 1 (28–60)"),
        (6, 5, "#2ca02c", "Ankyrin Repeat 2 (61–93)"),
        (7, 6, "#6a3d9a", "C-terminal (94–118)"),
    ]:
        t_q, mq, sq, _ = stack_ts(reps, "q", col_i)
        wm, ws = stat_reps(reps, "q_win", c_idx)
        ax.plot(t_q, mq, color=col_c, lw=1.9, label=f"{rname} -> {wm:.4f} ± {ws:.4f}")
        if n_s >= 2:
            ax.fill_between(t_q, mq - sq, mq + sq, color=col_c, alpha=0.14)
    ax.axhline(0.60, color="#b22222", ls="--", lw=1.1, label="Soglia critica Q = 0.60")
    ax.set_xlabel("Tempo di Simulazione (ns)", fontweight="bold")
    ax.set_ylabel("Q-value per Regione (Yang et al. 1998)", fontweight="bold")
    ax.set_ylim(0.50, 1.03)
    ax.set_title("B. Stabilità Risolta per Regione Strutturale (Yang et al. 1998)", fontweight="bold", fontsize=10.5)
    ax.grid(True, linestyle=":", alpha=0.5)
    ax.legend(loc="lower left", fontsize=8.2)

    plt.tight_layout(rect=[0, 0, 1, 0.92])
    f2_path = os.path.join(out_dir, f"{vname}_02_qvalue_repeats_and_classes.pdf")
    plt.savefig(f2_path, dpi=300)
    plt.close(fig)

    # ==========================================================================
    # PLOT 3: <VARIANT>_03_per_residue_qi_and_rmsf.pdf (<Q_i>_400K e RMSF multi-seed)
    # ==========================================================================
    res_ids = reps[0]["res_ids"]
    res_names = reps[0]["res_names"]
    is_mask = reps[0]["is_mask"]
    n_cont = reps[0]["n_cont"]

    qi_mat = np.array([r["qi"] for r in reps])
    qi_mean = np.mean(qi_mat, axis=0)
    qi_sd = np.std(qi_mat, axis=0, ddof=1) if n_s >= 2 else np.zeros_like(qi_mean)

    rmsf_mat = np.array([r["rmsf"][:, 1] for r in reps])
    rmsf_mean = np.mean(rmsf_mat, axis=0)
    rmsf_sd = np.std(rmsf_mat, axis=0, ddof=1) if n_s >= 2 else np.zeros_like(rmsf_mean)

    u75_m, u75_s = stat_reps(reps, "unst_75")
    u60_m, u60_s = stat_reps(reps, "unst_60")

    unstable_scaf_mask = (is_mask == 0) & (res_ids > 3) & (res_ids < 116) & (n_cont >= 30) & (qi_mean < 0.75)
    severe_scaf_mask = (is_mask == 0) & (res_ids > 3) & (res_ids < 116) & (n_cont >= 30) & (qi_mean < 0.60)

    fig, axes = plt.subplots(2, 1, figsize=(14.2, 8.4), sharex=True)
    fig.suptitle(f"{title_label} ({seed_lbl})\nProfilo Locale per Residuo: Contatti Nativi <Q_i>_400K e Fluttuazione RMSF(Cα)",
                 fontsize=12.4, fontweight="bold", y=0.98)

    ax = axes[0]
    add_ank_shading(ax, 0.15, 1.08, label_top=True)
    bar_colors = []
    for r, m, u, sev in zip(res_ids, is_mask, unstable_scaf_mask, severe_scaf_mask):
        if r in mut_resids:
            bar_colors.append("#2ca02c")
        elif m == 1:
            bar_colors.append("#aec7e8")
        elif sev:
            bar_colors.append("#b22222")
        elif u:
            bar_colors.append("#ff7f0e")
        else:
            bar_colors.append("#4c72b0")

    ax.bar(res_ids, qi_mean, yerr=qi_sd if n_s >= 2 else None, capsize=1.5, error_kw={"lw": 0.6, "alpha": 0.6},
           color=bar_colors, width=0.82, edgecolor="none", zorder=3)
    ax.axhline(0.75, color="#ff7f0e", ls="--", lw=1.3, zorder=4,
               label=f"Soglia debolezza <Q_i> < 0.75 (media: {u75_m:.1f} ± {u75_s:.1f} res)")
    ax.axhline(0.60, color="#b22222", ls=":", lw=1.3, zorder=4,
               label=f"Soglia critica <Q_i> < 0.60 (media: {u60_m:.1f} ± {u60_s:.1f} res)")

    for mr in mut_resids:
        idx = int(mr - 1)
        ax.scatter([mr], [min(1.01, qi_mean[idx] + qi_sd[idx] + 0.03)], color="#2ca02c", s=70, marker="v", zorder=5)
        ax.text(mr, min(0.99, qi_mean[idx] + qi_sd[idx] + 0.06), f"Mut {res_names[idx]}{mr}\n({qi_mean[idx]:.2f})",
                ha="center", va="bottom", fontsize=8, fontweight="bold", color="#1b611b",
                bbox=dict(boxstyle="round,pad=0.2", fc="#e6ffe6", ec="#2ca02c", lw=0.8))

    ax.set_ylabel("<Q_i>_400K ± σ (ultimi 30%)", fontweight="bold")
    ax.set_ylim(0.15, 1.08)
    ax.set_xlim(0, 119)
    ax.set_title(f"A. Tenuta Locale dei Contatti Nativi <Q_i>_400K (Rosso = Critici <0.60 [{u60_m:.1f}]; Arancio = Deboli <0.75 [{u75_m:.1f}]; Azzurro = Sito 3AAA)",
                 fontweight="bold", fontsize=10.0)
    ax.grid(True, axis="y", linestyle=":", alpha=0.5)
    ax.legend(loc="lower right", fontsize=8.4)

    ax = axes[1]
    ymax_rmsf = max(4.5, float(np.max(rmsf_mean + rmsf_sd)) * 1.14)
    add_ank_shading(ax, 0.0, ymax_rmsf, label_top=False)
    for row in rmsf_mat:
        ax.plot(res_ids, row, color=main_color, lw=0.75, alpha=0.25)
    ax.plot(res_ids, rmsf_mean, color=main_color, lw=2.1, marker="o", ms=2.8, zorder=3,
            label=f"RMSF Cα (media globale: {np.mean(rmsf_mean):.2f} Å)")
    if n_s >= 2:
        ax.fill_between(res_ids, np.maximum(0.0, rmsf_mean - rmsf_sd), rmsf_mean + rmsf_sd,
                        color=main_color, alpha=0.18, zorder=2)
    for mr in mut_resids:
        idx = int(mr - 1)
        ax.scatter([mr], [rmsf_mean[idx]], color="#2ca02c", s=75, zorder=5,
                   label=f"Sito mutato {res_names[idx]}{mr} (RMSF={rmsf_mean[idx]:.2f}±{rmsf_sd[idx]:.2f} Å)")
    ax.set_xlabel("Numero di Residuo (1–118)", fontweight="bold")
    ax.set_ylabel("RMSF Cα (Å)", fontweight="bold")
    ax.set_ylim(0.0, ymax_rmsf)
    ax.set_title("B. Fluttuazione Atomica Locale RMSF(Cα) lungo la Sequenza (singoli seed + μ ± σ)", fontweight="bold", fontsize=10.5)
    ax.grid(True, linestyle=":", alpha=0.5)
    ax.legend(loc="upper left", fontsize=8.3)

    plt.tight_layout(rect=[0, 0, 1, 0.94])
    f3_path = os.path.join(out_dir, f"{vname}_03_per_residue_qi_and_rmsf.pdf")
    plt.savefig(f3_path, dpi=300)
    plt.close(fig)

    # ==========================================================================
    # REPORT TESTUALE MULTI-SEED: <VARIANT>_summary_report.txt
    # ==========================================================================
    rep_path = os.path.join(out_dir, f"{vname}_summary_report.txt")
    with open(rep_path, "w") as f:
        f.write("==========================================================================================\n")
        f.write(f" REPORT MULTI-SEED ({seed_lbl}): {title_label}\n")
        f.write("==========================================================================================\n")
        f.write(f"Repliche analizzate               : {n_s} (seeds: {[r['seed_id'] for r in reps]})\n")
        f.write(f"Finestra finale (30%)             : 1.75–2.50 ns a 400 K | Confini: Yang et al. (1998)\n")
        f.write("------------------------------------------------------------------------------------------\n")
        f.write(" 1. METRICHE GLOBALI NELLA FINESTRA FINALE (30%) — MEDIA ± σ:\n")
        for lbl, key, col, fmt, unit, scale in [
            ("Q: hydrophilic-all (Bekker r=0.84)", "q_win", 1, "{:.4f}", "", 1.0),
            ("Q: all-all         (Bekker r=0.79)", "q_win", 0, "{:.4f}", "", 1.0),
            ("Q: hydrophobic-small (r=0.76)",      "q_win", 2, "{:.4f}", "", 1.0),
            ("Backbone RMSD Globale",              "obs_win", 0, "{:.2f}", " Å", 1.0),
            ("Functional Mask 3AAA RMSD",          "obs_win", 1, "{:.2f}", " Å", 1.0),
            ("Raggio di Girazione (Rgyr)",         "obs_win", 2, "{:.2f}", " Å", 1.0),
            ("SASA Totale",                        "obs_win", 3, "{:.1f}", " Å²", 1.0),
            ("% Alpha-Helix (STRIDE)",             "obs_win", 4, "{:.2f}", "%", 100.0),
            (f"H-Bonds Intra-Proteici ({hb_tag})", "hb_win", None, "{:.1f}", "", 1.0),
        ]:
            m_v, s_v = stat_reps(reps, key, col)
            f.write(f"    - {lbl:<37s}: {fmt.format(m_v*scale)} ± {fmt.format(s_v*scale)}{unit}\n")
        f.write("------------------------------------------------------------------------------------------\n")
        f.write(" 2. STABILITA' PER REGIONE STRUTTURALE (YANG ET AL. 1998) E INTERFACCE:\n")
        for lbl, col in [
            ("Q_Nterm (res 1–27)", 3),
            ("Q_Rep1  (Ankyrin Rep 1, res 28–60)", 4),
            ("Q_Rep2  (Ankyrin Rep 2, res 61–93)", 5),
            ("Q_Cterm (res 94–118)", 6),
        ]:
            m_v, s_v = stat_reps(reps, "q_win", col)
            f.write(f"    - {lbl:<37s}: {m_v:.4f} ± {s_v:.4f}\n")
        i12, _ = stat_reps(reps, "q_win", 7)
        i23, _ = stat_reps(reps, "q_win", 8)
        i34, _ = stat_reps(reps, "q_win", 9)
        f.write(f"    - {'Interfacce (N-R1 / R1-R2 / R2-C)':<37s}: {i12:.3f} / {i23:.3f} / {i34:.3f}\n")
        f.write("------------------------------------------------------------------------------------------\n")
        f.write(" 3. VALORI LOCALI SUI SITI CHIAVE (37, 60, 68, 102, 103) — MEDIA ± σ:\n")
        for r_focus in [37, 60, 68, 102, 103]:
            idx = r_focus - 1
            f.write(f"    - Residuo {r_focus:3d} ({res_names[idx]:3s}): <Q_i> = {qi_mean[idx]:.4f} ± {qi_sd[idx]:.4f} | RMSF_CA = {rmsf_mean[idx]:.2f} ± {rmsf_sd[idx]:.2f} Å\n")
        f.write("------------------------------------------------------------------------------------------\n")
        f.write(" 4. DETTAGLIO PER SINGOLO SEED:\n")
        f.write(f"    {'Seed':<8} {'Q_all':<9} {'Q_phil':<9} {'Q_Rep1':<9} {'RMSD_BB':<9} {'3AAA':<8} {'Rgyr':<8} {'SASA':<9} {'H-Bonds':<9} {'Unst<.60'}\n")
        for r in reps:
            f.write(
                f"    s{r['seed_id']:<7d} {r['q_win'][0]:<9.4f} {r['q_win'][1]:<9.4f} {r['q_win'][4]:<9.4f} "
                f"{r['obs_win'][0]:<9.2f} {r['obs_win'][1]:<8.2f} {r['obs_win'][2]:<8.2f} "
                f"{r['obs_win'][3]:<9.0f} {r['hb_win']:<9.1f} {int(r['unst_60']):d}\n"
            )
        f.write("------------------------------------------------------------------------------------------\n")
        f.write(f" 5. RESIDUI SCAFFOLD INSTABILI (media per replica: <0.60 = {u60_m:.1f}±{u60_s:.1f}, <0.75 = {u75_m:.1f}±{u75_s:.1f}):\n")
        for idx in np.where(unstable_scaf_mask)[0]:
            tag_s = "[CRITICO <0.60]" if qi_mean[idx] < 0.60 else "[DEBOLE  <0.75]"
            f.write(f"    * Res {res_ids[idx]:3d} ({res_names[idx]:3s}) -> <Q_i> = {qi_mean[idx]:.4f} ± {qi_sd[idx]:.4f} {tag_s} (RMSF = {rmsf_mean[idx]:.2f}±{rmsf_sd[idx]:.2f} Å)\n")
        f.write("==========================================================================================\n")

    print(f"[OK] Plot e report individuali multi-seed (n={n_s}) per {vname} salvati in: {out_dir}/")
    return True


if __name__ == "__main__":
    n_done = 0
    for spec in RUN_SPECS:
        if process_variant(*spec):
            n_done += 1
    if n_done == 0:
        print("ATTENZIONE: Nessuna simulazione analizzata trovata in 05_analysis/. Esegui prima 09_analyze_matched_validation.tcl")
    else:
        print(f"\n>>> Generati con successo i pacchetti individuali multi-seed per {n_done} varianti in 05_analysis/single_runs/!")
