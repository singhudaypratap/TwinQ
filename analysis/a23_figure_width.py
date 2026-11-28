#!/usr/bin/env python3
"""Figure (hardware, Rep22 ibm_fez / Rep23 ibm_marrakesh, N = 12): width test.
(a) chain-averaged Mz trajectory RMSE per condition, compiled (orange) vs protected (blue),
    blocks A and B as separate markers; gray band XY4 +/- 0.03 (pre-specified band).
(b) per-qubit Z trajectory RMSE, compiled minus protected, for T4 and T8 (exploratory analysis,
    not pre-specified).
Also prints the exploratory sign counts. Outputs: manuscript/media/figure_width.{png,pdf}
Run from the repository root: python3 analysis/a23_figure_width.py"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import binomtest

ROOT = Path(__file__).resolve().parents[1]
TQ = ROOT / "twinq"
OUT = ROOT / "manuscript/media/figure_width"
RUNS = {"ibm_fez (Rep22)": "hardware_t2n_rep22_ibm_fez_2048shots_N12_width_v1",
        "ibm_marrakesh (Rep23)": "hardware_t2n_rep23_ibm_marrakesh_2048shots_N12_width_v1"}
BLUE, ORANGE, GRAY, INK, INK2 = "#2a78d6", "#eb6834", "#6b6a66", "#0b0b0b", "#52514e"
plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "legend.fontsize": 7, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.labelcolor": INK, "lines.linewidth": 1.6})
N = 12
COND = [("bare", "compiled", "Bare"), ("xy4", "compiled", "XY4"),
        ("t4", "compiled", "T$_4$"), ("t4", "protected", "T$_4$ prot."),
        ("t8", "compiled", "T$_8$"), ("t8", "protected", "T$_8$ prot."),
        ("ur6", "compiled", "UR6"), ("ur6", "protected", "UR6 prot.")]


def mz_rmse(g):
    mz = g[[f"Z_{i}_hw" for i in range(N)]].mean(axis=1) - g[[f"Z_{i}_ideal" for i in range(N)]].mean(axis=1)
    return float(np.sqrt((mz ** 2).mean()))


def zq_rmse(g, i):
    return float(np.sqrt(((g[f"Z_{i}_hw"] - g[f"Z_{i}_ideal"]) ** 2).mean()))


fig, (axa, axb) = plt.subplots(1, 2, figsize=(7.0, 2.7), dpi=300, gridspec_kw={"width_ratios": [1.5, 1]})
fig.subplots_adjust(left=0.07, right=0.99, top=0.80, bottom=0.22, wspace=0.34)
xs = np.arange(len(COND))
for k, (dev, stem) in enumerate(RUNS.items()):
    d = pd.read_csv(TQ / f"{stem}_results_main.csv")
    off = -0.18 if k == 0 else 0.18
    mk = "o" if k == 0 else "^"
    xy = np.mean([mz_rmse(d[(d.method == "xy4") & (d.variant == "compiled") & (d.block == b)]) for b in "AB"])
    axa.hlines(xy, -0.5, len(COND) - 0.5, color=GRAY, lw=0.8, linestyles="--" if k == 0 else ":")
    axa.text(len(COND) - 0.45, xy, " XY4 " + ("fez" if k == 0 else "marr."), va="center", ha="left",
             fontsize=6.5, color=INK2)
    for j, (m, v, _) in enumerate(COND):
        for b in "AB":
            val = mz_rmse(d[(d.method == m) & (d.variant == v) & (d.block == b)])
            col = BLUE if v == "protected" else (ORANGE if m in ("t4", "t8", "ur6") else GRAY)
            axa.scatter(xs[j] + off, val, s=22, marker=mk, color=col, edgecolor="white", linewidth=0.6, zorder=3)
    # (b) per-qubit excess
    for s, (meth, lab) in enumerate((("t4", "T$_4$"), ("t8", "T$_8$"))):
        c = d[(d.method == meth) & (d.variant == "compiled")]
        p = d[(d.method == meth) & (d.variant == "protected")]
        ex = np.array([zq_rmse(c, i) - zq_rmse(p, i) for i in range(N)])
        pos = int((ex > 0).sum())
        print(f"{dev} {meth}: per-qubit Z RMSE compiled - protected > 0 on {pos}/{N} qubits, mean {ex.mean():+.3f}, "
              f"sign test p = {binomtest(pos, N, 0.5, alternative='greater').pvalue:.3f}")
        xpos = np.full(N, 2 * k + s) + np.linspace(-0.25, 0.25, N)
        axb.scatter(xpos, ex, s=10, color=ORANGE if s == 0 else "#b8501f", marker=mk, edgecolor="white", lw=0.4,
                    zorder=3)
        axb.hlines(ex.mean(), 2 * k + s - 0.32, 2 * k + s + 0.32, color=INK, lw=1.2)
axa.set_xticks(xs, [c[2] for c in COND], rotation=40, ha="right")
axa.set_ylabel(r"$M_z$ trajectory RMSE")
axa.set_ylim(0.125, 0.245)
axa.set_xlim(-0.6, len(COND) - 0.4)
axa.set_title("(a) chain-averaged $M_z$, N = 12", loc="left", fontsize=8, pad=18)
from matplotlib.lines import Line2D
axa.legend(handles=[Line2D([], [], marker="o", ls="", color=INK2, label="ibm_fez (Rep22)"),
                    Line2D([], [], marker="^", ls="", color=INK2, label="ibm_marrakesh (Rep23)"),
                    Line2D([], [], marker="s", ls="", color=ORANGE, label="compiled"),
                    Line2D([], [], marker="s", ls="", color=BLUE, label="protected")],
           loc="upper center", bbox_to_anchor=(0.62, 1.16), frameon=False, ncol=4, handletextpad=0.2,
           columnspacing=0.8)
axb.axhline(0, color=GRAY, lw=0.8)
axb.set_xticks([0, 1, 2, 3], ["T$_4$\nfez", "T$_8$\nfez", "T$_4$\nmarr.", "T$_8$\nmarr."])
axb.set_ylabel("Z RMSE, compiled $-$ protected")
axb.set_title("(b) per qubit (exploratory)", loc="left", fontsize=8, pad=18)
OUT.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(f"{OUT}.png"); fig.savefig(f"{OUT}.pdf")
print("wrote", OUT)
