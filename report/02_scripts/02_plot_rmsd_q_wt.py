
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

root = Path(__file__).resolve().parents[2]
base = root / "02_wt_baseline"
out = root / "report" / "02_utilities"
out.mkdir(parents=True, exist_ok=True)

# 1000 MD steps * 2 fs = 2 ps = 0.002 ns
dt_ns = 0.002

data = {}

for temp in ["300K", "400K"]:
    rmsd = np.loadtxt(base / f"rmsd_{temp}.dat")
    q = np.loadtxt(base / f"q_time_{temp}.dat")

    # Frame 0 is the first DCD frame (t = 0 ns, where Q = 1.0 and RMSD = 0.0)
    time_ns = rmsd[:, 0] * dt_ns

    data[temp] = {
        "time": time_ns,
        "rmsd": rmsd[:, 1],
        "q": q[:, 1],  # Q_all (starts from 1.0 at t=0)
    }

def moving_average(values, window=25):
    # 25 frames correspond to approximately 50 ps
    if len(values) < window:
        return values
    kernel = np.ones(window) / window
    smoothed = np.convolve(values, kernel, mode="valid")
    left = (window - 1) // 2
    right = len(values) - len(smoothed) - left
    return np.pad(smoothed, (left, right), mode="edge")

plt.rcParams.update({
    "text.color": "#1d3557", "axes.labelcolor": "#1d3557", "axes.titlecolor": "#1d3557",
    "axes.edgecolor": "#1d3557", "xtick.color": "#1d3557", "ytick.color": "#1d3557",
    "legend.facecolor": "#f1faee", "legend.edgecolor": "#a8dadc",
    "figure.facecolor": "none", "axes.facecolor": "none",
})

colors = {"300K": "#457b9d", "400K": "#e63946"}

for metric, ylabel, title_txt, filename in [
    ("rmsd", "Backbone RMSD (Å)", "Wild-Type Backbone RMSD Over Time", "WT_RMSD_time.png"),
    ("q", "Fraction of Native Contacts, Q", "Wild-Type Native Contact Retention Q(t)", "WT_Q_time.png"),
]:
    fig, ax = plt.subplots(figsize=(10, 5))
    ax.axvspan(1.75, 2.50, color="#a8dadc", alpha=0.28, label="Final 30% window (400 K)")

    for temp in ["300K", "400K"]:
        t = data[temp]["time"]
        y = data[temp][metric]

        ax.plot(t, y, color=colors[temp], alpha=0.22, linewidth=0.9)
        ax.plot(
            t,
            moving_average(y),
            color=colors[temp],
            linewidth=2.3,
            label=f"WT {temp}",
        )

    ax.axvline(
        1.5,
        linestyle="--",
        color="#1d3557",
        alpha=0.55,
        linewidth=1.1,
        label="End of 300 K run (1.5 ns)",
    )

    ax.set_xlabel("Simulation Time (ns)", fontweight="bold", fontsize=10.8)
    ax.set_ylabel(ylabel, fontweight="bold", fontsize=10.8)
    ax.set_title(title_txt, fontweight="bold", fontsize=12.8)
    ax.grid(color="#a8dadc", linestyle=":", alpha=0.55)
    ax.legend(frameon=True, fontsize=9.5)

    fig.tight_layout()
    fig.savefig(out / filename, dpi=260, bbox_inches="tight", transparent=True)
    plt.close(fig)

print("Plots saved in:", out)
