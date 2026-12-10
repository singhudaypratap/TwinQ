#!/usr/bin/env python3
"""Study-design schematic (Supplementary Fig. S1), black and white, slide style.
Drawn at print size (7.16 in wide). Outputs manuscript/media/figure1_study_design.{pdf,png}.
Run from the repository root: python3 analysis/a12_figure1_study_design.py"""
import sys
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, FancyArrowPatch

ROOT = Path(__file__).resolve().parents[1]
OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "manuscript/media/figure1_study_design"
plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42})
K, W_ = "#000000", "#FFFFFF"
W, H = 7.16, 4.05
fig = plt.figure(figsize=(W, H))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")
TFS, BFS, HB = 10, 9, 0.27          # title size, body size, header-bar height (in)


def box(x, y, w, h, title, body):
    ax.add_patch(Rectangle((x, y), w, h, fc=W_, ec=K, lw=1.2))
    ax.add_patch(Rectangle((x, y + h - HB), w, HB, fc=K, ec=K, lw=1.2))
    ax.text(x + w / 2, y + h - HB / 2, title, ha="center", va="center", fontsize=TFS,
            fontweight="bold", color=W_)
    ax.text(x + w / 2, y + (h - HB) / 2, body, ha="center", va="center", fontsize=BFS,
            color=K, linespacing=1.25)


def arrow(x0, y0, x1, y1):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=12,
                                 lw=1.3, color=K, shrinkA=0, shrinkB=0))


m = 0.06
# row 1: design
g1 = 0.30; bw1 = (W - 2 * m - 2 * g1) / 3; xs1 = [m + i * (bw1 + g1) for i in range(3)]
r1y, r1h = 2.95, 1.02
row1 = [("1  Workload", "Ising chain, Trotter Δt = 0.25\n40 steps; 4, 6 and 12 qubits"),
        ("2  DD window", "800 ns after every step\nBare, XY4, T4, T6, T8, UR6"),
        ("3  Compile audit", "executed gate lists tested for\nself-inversion (Algorithm 1)")]
for x, (t, b) in zip(xs1, row1):
    box(x, r1y, bw1, r1h, t, b)
for i in range(2):
    arrow(xs1[i] + bw1, r1y + (r1h - HB) / 2, xs1[i + 1], r1y + (r1h - HB) / 2)

# row 2: four hardware studies
g2 = 0.14; bw2 = (W - 2 * m - 3 * g2) / 4; xs2 = [m + i * (bw2 + g2) for i in range(4)]
r2y, r2h = 1.30, 1.15
row2 = [("A  Characterize", "ibm_fez, 8 runs\nE, Mz, Cij\nangle offset δ"),
        ("B  Mechanism", "protected twin\nopt. level 0, injection\n6 qubits, 2 devices"),
        ("C  Energy origin", "sector decomposition\nprogrammed detuning\nRamsey, 2 devices"),
        ("D  Generality", "12 sequences audited\n12 qubits, 2 devices\nstandard gates, ZNE")]
for x, (t, b) in zip(xs2, row2):
    box(x, r2y, bw2, r2h, t, b)
# bus from row 1 to row 2
busy = (r1y + r2y + r2h) / 2
ax.plot([xs1[1] + bw1 / 2, xs1[1] + bw1 / 2], [r1y, busy], color=K, lw=1.3)
ax.plot([xs2[0] + bw2 / 2, xs2[3] + bw2 / 2], [busy, busy], color=K, lw=1.3)
for x in xs2:
    arrow(x + bw2 / 2, busy, x + bw2 / 2, r2y + r2h)

# row 3: findings
r3y, r3h = 0.05, 0.92
ax.add_patch(Rectangle((m, r3y), W - 2 * m, r3h, fc=W_, ec=K, lw=1.2))
ax.add_patch(Rectangle((m, r3y), 1.05, r3h, fc=K, ec=K, lw=1.2))
ax.text(m + 0.525, r3y + r3h / 2, "Findings", ha="center", va="center", fontsize=TFS,
        fontweight="bold", color=W_)
ax.text(m + 1.25, r3y + r3h / 2,
        "Compiled T4/T8 lose twin protection: Z/Y excess in 24/24 compiled cases\n"
        "Restoring the twin or opt. level 0 removes it; energy is sensitive to kHz frequency offsets\n"
        "Rewrite general across sequences and Qiskit releases; hardware effect chain-dependent",
        ha="left", va="center", fontsize=BFS, color=K, linespacing=1.3)
busy2 = (r2y + r3y + r3h) / 2
for x in xs2:
    ax.plot([x + bw2 / 2, x + bw2 / 2], [r2y, busy2], color=K, lw=1.3)
ax.plot([xs2[0] + bw2 / 2, xs2[3] + bw2 / 2], [busy2, busy2], color=K, lw=1.3)
arrow(W / 2, busy2, W / 2, r3y + r3h)

fig.savefig(OUT.with_suffix(".pdf"))
fig.savefig(OUT.with_suffix(".png"), dpi=600)
print("saved", OUT)
