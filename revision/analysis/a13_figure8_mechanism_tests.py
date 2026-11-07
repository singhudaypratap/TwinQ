#!/usr/bin/env python3
"""Figure 8 (hardware only): mechanism tests beyond the protected-twin test.
(a) Excess over XY4 (same execution and register) in Mz vs Y sector for every
    compiled T4/T8 case (Rep05-Rep20) and every self-inverting test window
    (protected, twin-injected, optimization level 0, fractional T4; Rep11-Rep20).
(b) Injection dose-response (Rep14, Rep20): Mz excess over XY4 vs injected eta.
(c) Programmed detuning (Rep15, Rep17, Rep19, Rep21): Bare and XY4 X-sector bias.
Outputs: revision/manuscript/media/figure8_mechanism_tests.{png,pdf}"""
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parents[2]
TQ = ROOT / "twinq"
OUT = ROOT / "revision/manuscript/media/figure8_mechanism_tests"
# palette consistent with Fig. 7: orange = uncancelled (compiled / same-sign), blue = self-inverting
BLUE, ORANGE = "#2a78d6", "#eb6834"
GRAY, INK, INK2, GRID = "#6b6a66", "#0b0b0b", "#52514e", "#e6e5e1"
DEVMK = {"fez": "o", "marrakesh": "^"}

plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "xtick.labelsize": 8, "ytick.labelsize": 8,
                     "legend.fontsize": 7.5, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.labelcolor": INK, "lines.linewidth": 1.4, "font.family": "DejaVu Sans"})

def summ(path):
    d = pd.read_csv(path); return d.set_index(d.columns[0])

# ---------------- data (a): compiled cases ----------------
comp = pd.read_csv(ROOT / "revision/outputs/compiled_signature_all_runs.csv")
# self-inverting test windows, excess over XY4 in the same execution and register
prot = []
def add_prot(run, dev, path, pref):
    s = summ(path)
    for N in ([4, 6] if pref else [4]):
        p = f"N{N}:" if pref else ""
        sfx = ":eta=+0.0000" if pref else ":+0.000"
        xy = p + "xy4:compiled" + sfx
        if xy not in s.index: continue
        for k in s.index:
            if not k.startswith(p) if pref else False: continue
            body = k[len(p):] if pref else k
            m, var = body.split(":")[0], body.split(":")[1]
            sel = (var in ("protected", "opt0", "inject_twin", "inject_protected")) or \
                  (m == "t4" and var == "compiled" and ("+0.001" in body or "-0.001" in body or "0.200" in body))
            if pref and not k.startswith(p): sel = False
            if sel:
                prot.append(dict(run=run, dev=dev, N=N, cond=k,
                                 dMz=s.loc[k, "Z_mean_RMSE"] - s.loc[xy, "Z_mean_RMSE"],
                                 dY=s.loc[k, "Y_mean_RMSE"] - s.loc[xy, "Y_mean_RMSE"]))
add_prot("Rep11", "fez", TQ/"hardware_t2n_rep11_ibm_fez_2048shots_protected_twin_v1_analysis/condition_summary.csv", False)
add_prot("Rep12", "fez", TQ/"hardware_t2n_rep12_ibm_fez_2048shots_protected_twin_v1_analysis/condition_summary.csv", False)
add_prot("Rep13", "marrakesh", TQ/"hardware_t2n_rep13_ibm_marrakesh_2048shots_protected_twin_v1_reduced_analysis/condition_summary.csv", False)
add_prot("Rep14", "fez", TQ/"hardware_t2n_rep14_ibm_fez_2048shots_injection_v1_analysis/condition_summary.csv", True)
add_prot("Rep16", "marrakesh", TQ/"hardware_t2n_rep16_ibm_marrakesh_2048shots_injection_v1_gapfill_analysis/condition_summary.csv", True)
add_prot("Rep18", "marrakesh", TQ/"hardware_t2n_rep18_ibm_marrakesh_2048shots_injection_v1_gapfill_analysis/condition_summary.csv", True)
add_prot("Rep20", "fez", TQ/"hardware_t2n_rep20_ibm_fez_2048shots_injection_v1_analysis/condition_summary.csv", True)
prot = pd.DataFrame(prot)

# ---------------- figure ----------------
fig = plt.figure(figsize=(7.16, 2.85), dpi=300)
gs = fig.add_gridspec(1, 3, width_ratios=[1.25, 1.0, 1.15], wspace=0.42,
                      left=0.075, right=0.985, top=0.90, bottom=0.30)
axa, axb, axc = (fig.add_subplot(gs[0, i]) for i in range(3))
for ax, lab in zip((axa, axb, axc), "abc"):
    ax.text(-0.02, 1.07, f"({lab})", transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="right")
    ax.grid(color=GRID, lw=0.5); ax.set_axisbelow(True)

# (a)
axa.axhline(0, color=INK2, lw=0.6, ls="--", zorder=1); axa.axvline(0, color=INK2, lw=0.6, ls="--", zorder=1)
for _, r in prot.iterrows():
    axa.plot(r.dMz, r.dY, DEVMK[r.dev], ms=4.2, mfc=BLUE if r.N == 4 else "white", mec=BLUE, mew=0.9, alpha=0.85, zorder=2)
for _, r in comp.iterrows():
    axa.plot(r.dMz, r.dY, DEVMK[r.dev], ms=5.2, mfc=ORANGE if r.N == 4 else "white", mec=ORANGE, mew=1.0, zorder=3)
axa.set_xlabel("$M_z$ RMSE excess over XY4")
axa.set_ylabel("Y-sector RMSE excess over XY4")
axa.set_xlim(-0.08, 0.25); axa.set_ylim(-0.08, 0.36)
axa.text(0.245, 0.345, "compiled T$_4$/T$_8$\n(24 cases)", ha="right", va="top", fontsize=7.5, color=ORANGE)
axa.text(0.245, -0.07, "self-inverting test windows", ha="right", va="bottom", fontsize=7.5, color=BLUE)

# (b) injection dose-response
for rep, mk in (("14", "o"), ("20", "s")):
    dr = pd.read_csv(TQ/f"hardware_t2n_rep{rep}_ibm_fez_2048shots_injection_v1_analysis/dose_response.csv").sort_values("eta")
    axb.plot(dr.eta*100, dr.Mz_excess_hw, "-", color=ORANGE, lw=1.2, zorder=2)
    axb.plot(dr.eta*100, dr.Mz_excess_hw, mk, ms=5, mfc=ORANGE, mec="white", mew=0.6, zorder=3)
    s = summ(TQ/f"hardware_t2n_rep{rep}_ibm_fez_2048shots_injection_v1_analysis/condition_summary.csv")
    xy = s.loc["N4:xy4:compiled:eta=+0.0000", "Z_mean_RMSE"]
    for eta in (0.01, 0.02):
        k = f"N4:t4:inject_twin:eta=+{eta:.4f}"
        axb.plot(eta*100, s.loc[k, "Z_mean_RMSE"] - xy, mk, ms=5, mfc="white", mec=BLUE, mew=1.1, zorder=3)
axb.axhline(0, color=INK2, lw=0.6, ls="--", zorder=1)
axb.axhspan(-0.03, 0.03, color=BLUE, alpha=0.10, lw=0, zorder=0)
axb.set_xlabel("Injected pulse-area error $\\eta$ (%)")
axb.set_ylabel("$M_z$ RMSE excess over XY4")
axb.set_xticks([0, 0.5, 1, 2]); axb.set_xlim(-0.15, 2.15); axb.set_ylim(-0.06, 0.42)
axb.text(2.1, 0.40, "same-sign", ha="right", va="top", fontsize=7.5, color=ORANGE)
axb.text(2.1, 0.045, "twin", ha="right", va="bottom", fontsize=7.5, color=BLUE)

# (c) programmed detuning
runs = [("15", "fez"), ("21", "fez"), ("17", "marrakesh"), ("19", "marrakesh")]
for rep, dev in runs:
    d = pd.read_csv(TQ/f"hardware_t2n_rep{rep}_ibm_{dev if dev=='fez' else 'marrakesh'}_2048shots_detuning_v1_analysis/condition_summary.csv")
    b = d[d.method == "bare"].sort_values("d_khz"); x = d[d.method == "xy4"].sort_values("d_khz")
    axc.plot(b.d_khz, b.X_sector_bias, "-", color=GRAY, lw=1.0, zorder=2)
    axc.plot(b.d_khz, b.X_sector_bias, DEVMK[dev], ms=4.6, mfc=GRAY, mec="white", mew=0.6, zorder=3)
    axc.plot(x.d_khz, x.X_sector_bias, "-", color=BLUE, lw=1.0, zorder=2)
    axc.plot(x.d_khz, x.X_sector_bias, DEVMK[dev], ms=4.6, mfc="white", mec=BLUE, mew=1.0, zorder=3)
axc.axhline(0, color=INK2, lw=0.6, ls="--", zorder=1)
axc.set_xlabel("Programmed detuning $D$ (kHz)")
axc.set_ylabel("X-sector energy bias")
axc.set_xticks([-10, -5, 0, 5, 10]); axc.set_ylim(-0.5, 0.55)
axc.text(-10.5, 0.50, "Bare (no DD)", ha="left", va="top", fontsize=7.5, color=GRAY)
axc.text(5.0, -0.40, "XY4", ha="center", va="top", fontsize=7.5, color=BLUE)

# shared legend (markers / fills)
h = [Line2D([], [], ls="", marker="o", mfc=INK2, mec=INK2, ms=5, label="ibm_fez"),
     Line2D([], [], ls="", marker="^", mfc=INK2, mec=INK2, ms=5, label="ibm_marrakesh"),
     Line2D([], [], ls="", marker="o", mfc="white", mec=INK2, mew=1, ms=5, label="open: N = 6 (a) / twin (b) / XY4 (c)"),
     Line2D([], [], ls="", marker="s", mfc=INK2, mec=INK2, ms=5, label="Rep20 replicate (b)")]
fig.legend(handles=h, loc="lower center", ncol=4, frameon=False, bbox_to_anchor=(0.53, 0.0), handletextpad=0.3, columnspacing=1.2)
fig.savefig(f"{OUT}.png", dpi=320); fig.savefig(f"{OUT}.pdf")
print("compiled", len(comp), "self-inverting", len(prot),
      "max |excess| self-inverting Mz %.3f Y %.3f" % (prot.dMz.abs().max(), prot.dY.abs().max()))
