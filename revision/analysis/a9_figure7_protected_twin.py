#!/usr/bin/env python3
"""Figure 7 (hardware, Rep11/Rep12): protected-twin test.
(a) Mz RMSE, compiled -> protected; (b) pulse-train rotation angle vs N;
(c) energy RMSE compiled vs protected (T4, T8).
Outputs: revision/manuscript/media/figure7_protected_twin.{png,pdf}"""
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[2]
T = ROOT / "twinq/hardware_t2n_rep{r}_ibm_fez_2048shots_protected_twin_v1"
OUT = ROOT / "revision/manuscript/media/figure7_protected_twin"
REPS = ["11", "12"]
# validated categorical slots (dataviz reference palette, light)
BLUE, ORANGE, AQUA, YELLOW = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"
GRAY, INK, INK2 = "#6b6a66", "#0b0b0b", "#52514e"
COMP, PROT, REF = ORANGE, BLUE, GRAY
MK = {"11": "o", "12": "s"}
OFF = {"11": -0.06, "12": 0.06}

plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "legend.fontsize": 7, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.labelcolor": INK, "lines.linewidth": 1.6})

S = {r: pd.read_csv(f"{T}_analysis/condition_summary.csv".format(r=r)).set_index("condition") for r in REPS}
E = {r: pd.read_csv(f"{T}_results_eps.csv".format(r=r)) for r in REPS}

fig = plt.figure(figsize=(7.0, 2.6), dpi=300)
gs = fig.add_gridspec(1, 3, width_ratios=[2.25, 1.55, 0.95], wspace=0.42,
                      left=0.08, right=0.985, top=0.92, bottom=0.30)
axa, axb, axc = (fig.add_subplot(gs[0, i]) for i in range(3))

# ---------------- (a) Mz RMSE ----------------
refs = [("bare:compiled:+0.000", "Bare"), ("xy4:compiled:+0.000", "XY4"),
        ("xy4:designed:+0.000", "XY4\ndes."), ("t4:compiled:+0.001", "T\u2084\n+0.001")]
pairs = [("t4", "T\u2084\n\u03b4=0"), ("t8", "T\u2088"), ("t6", "T\u2086")]
# pre-registered band: range of XY4 compiled, XY4 designed, T4(+0.001) +/- 0.03, union over replicates
band_keys = ["xy4:compiled:+0.000", "xy4:designed:+0.000", "t4:compiled:+0.001"]
lo = min(S[r].loc[k, "Z_mean_RMSE"] for r in REPS for k in band_keys) - 0.03
hi = max(S[r].loc[k, "Z_mean_RMSE"] for r in REPS for k in band_keys) + 0.03
axa.axhspan(lo, hi, color=BLUE, alpha=0.10, lw=0, zorder=0)
axa.text(-0.42, lo + 0.004, "pre-registered self-inverting band", ha="left", va="bottom",
         fontsize=6.5, color=INK2)
xt, xl = [], []
for i, (k, lab) in enumerate(refs):
    for r in REPS:
        axa.plot(i + OFF[r], S[r].loc[k, "Z_mean_RMSE"], MK[r], ms=4.5, mfc=REF, mec="white", mew=0.6, color=REF, zorder=3)
    xt.append(i); xl.append(lab)
for j, (m, lab) in enumerate(pairs):
    x = len(refs) + j
    for r in REPS:
        yc = S[r].loc[f"{m}:compiled:+0.000", "Z_mean_RMSE"]
        yp = S[r].loc[f"{m}:protected:+0.000", "Z_mean_RMSE"]
        xc, xp = x - 0.18 + OFF[r], x + 0.18 + OFF[r]
        axa.annotate("", xy=(xp, yp), xytext=(xc, yc),
                     arrowprops=dict(arrowstyle="-|>", color=INK2, lw=0.7, shrinkA=3, shrinkB=3, mutation_scale=6), zorder=2)
        axa.plot(xc, yc, MK[r], ms=4.5, mfc=COMP, mec="white", mew=0.6, zorder=3)
        axa.plot(xp, yp, MK[r], ms=4.5, mfc=PROT, mec="white", mew=0.6, zorder=3)
    xt.append(x); xl.append(lab)
axa.axvline(len(refs) - 0.5, color="#d9d8d4", lw=0.6, zorder=0)
axa.set_xticks(xt); axa.set_xticklabels(xl, fontsize=6.5, linespacing=1.1)
axa.set_xlim(-0.5, len(refs) + len(pairs) - 0.5)
axa.set_ylim(0.12, 0.40)
axa.set_ylabel("$M_z$ trajectory RMSE")
axa.grid(axis="y", color="#e6e5e1", lw=0.5); axa.set_axisbelow(True)

# ---------------- (b) pulse trains ----------------
QC = ["#6250d6", "#1baf7a", "#eda100", "#e87ba4"]   # validated; avoids the compiled/protected hues
for q in range(4):
    for r in REPS:
        for fam, ls, filled in (("eps_same", "-", True), ("eps_twin", "--", False)):
            g = E[r][E[r].method == fam].sort_values("step")
            N = g.step.to_numpy(float)
            ang = np.unwrap(np.arctan2(-g[f"Y{q}_hw"].to_numpy(), g[f"Z{q}_hw"].to_numpy()))
            axb.plot(N, ang, ls=ls, lw=1.0 if fam == "eps_same" else 0.8, color=QC[q], alpha=0.95,
                     marker=MK[r], ms=2.8, mfc=QC[q] if filled else "white", mec=QC[q], mew=0.6,
                     markevery=2, zorder=3 if fam == "eps_same" else 2)
    g = E["11"][E["11"].method == "eps_same"].sort_values("step")
    yend = np.unwrap(np.arctan2(-g[f"Y{q}_hw"].to_numpy(), g[f"Z{q}_hw"].to_numpy()))[-1]
    axb.text(163, yend + {0: 0, 1: 0, 2: 0.18, 3: -0.18}[q], f"q$_{q}$", color=INK, fontsize=7, va="center")
axb.axhline(0, color="#d9d8d4", lw=0.6, zorder=0)
axb.set_xlim(0, 180); axb.set_xticks([0, 40, 80, 120, 160])
axb.set_xlabel("Number of pulses $N$")
axb.set_ylabel("Rotation angle (rad)")
axb.grid(axis="y", color="#e6e5e1", lw=0.5); axb.set_axisbelow(True)

# ---------------- (c) energy ----------------
for j, m in enumerate(["t4", "t8"]):
    for r in REPS:
        yc = S[r].loc[f"{m}:compiled:+0.000", "energy_RMSE"]
        yp = S[r].loc[f"{m}:protected:+0.000", "energy_RMSE"]
        xc, xp = j - 0.18 + OFF[r], j + 0.18 + OFF[r]
        axc.annotate("", xy=(xp, yp), xytext=(xc, yc),
                     arrowprops=dict(arrowstyle="-|>", color=INK2, lw=0.7, shrinkA=3, shrinkB=3, mutation_scale=6))
        axc.plot(xc, yc, MK[r], ms=4.5, mfc=COMP, mec="white", mew=0.6, zorder=3)
        axc.plot(xp, yp, MK[r], ms=4.5, mfc=PROT, mec="white", mew=0.6, zorder=3)
xy4 = np.mean([S[r].loc["xy4:compiled:+0.000", "energy_RMSE"] for r in REPS])
bare = np.mean([S[r].loc["bare:compiled:+0.000", "energy_RMSE"] for r in REPS])
axc.axhline(xy4, color=REF, lw=0.8, ls="-.", zorder=1)
axc.axhline(bare, color=REF, lw=0.8, ls=":", zorder=1)
axc.text(-0.45, xy4 + 0.008, "XY4", fontsize=6.5, color=INK2, va="bottom", ha="left")
axc.text(-0.45, bare + 0.008, "Bare", fontsize=6.5, color=INK2, va="bottom", ha="left")
axc.set_xticks([0, 1]); axc.set_xticklabels(["T\u2084 \u03b4=0", "T\u2088"])
axc.set_xlim(-0.5, 1.5); axc.set_ylim(0.0, 0.5)
axc.set_ylabel("Energy trajectory RMSE")
axc.grid(axis="y", color="#e6e5e1", lw=0.5); axc.set_axisbelow(True)

for ax, L in ((axa, "(a)"), (axb, "(b)"), (axc, "(c)")):
    ax.text(-0.20 if ax is not axa else -0.085, 1.02, L, transform=ax.transAxes, ha="left", va="bottom", fontsize=8.5, fontweight="bold", color=INK)

handles = [Line2D([], [], ls="", marker="o", ms=5, mfc=COMP, mec="white", label="compiled"),
           Line2D([], [], ls="", marker="o", ms=5, mfc=PROT, mec="white", label="protected (twin restored)"),
           Line2D([], [], ls="", marker="o", ms=5, mfc=REF, mec="white", label="reference conditions"),
           Patch(fc=BLUE, alpha=0.15, label="self-inverting band"),
           Line2D([], [], ls="", marker="o", ms=4.5, mfc=INK2, mec="white", label="Rep11"),
           Line2D([], [], ls="", marker="s", ms=4.5, mfc=INK2, mec="white", label="Rep12"),
           Line2D([], [], ls="-", color=INK2, lw=1.0, label="RX($\\pi$)$^N$ train"),
           Line2D([], [], ls="--", color=INK2, lw=0.8, marker="o", mfc="white", ms=3, label="twin train")]
fig.legend(handles=handles, loc="lower center", ncol=8, frameon=False, bbox_to_anchor=(0.5, 0.0),
           handletextpad=0.3, columnspacing=1.0, fontsize=6.5)
fig.savefig(OUT.with_suffix(".png"), dpi=300)
fig.savefig(OUT.with_suffix(".pdf"))
print("wrote", OUT.with_suffix(".png"), OUT.with_suffix(".pdf"))
