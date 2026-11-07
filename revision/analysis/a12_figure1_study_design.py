#!/usr/bin/env python3
"""Figure 1 (study design), drawn at final print size (7.16 in wide) with 12-pt text.
Outputs: revision/manuscript/media/figure1_study_design.pdf and .png (600 dpi)."""
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "revision/manuscript/media/figure1_study_design"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 12, "pdf.fonttype": 42})

W, H = 7.16, 3.55
fig = plt.figure(figsize=(W, H))
ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, W); ax.set_ylim(0, H); ax.axis("off")

# colour-blind-safe light fills (Okabe-Ito tints), dark outline
C_DESIGN, C_HW, C_FIND = "#D6E6F5", "#FBE3C8", "#D9EFE3"
EDGE, TXT = "#2B2B2B", "#111111"
TFS, BFS = 12.5, 12           # title / body font sizes (pt)

def box(x, y, w, h, title, body, fill):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0,rounding_size=0.08",
                                fc=fill, ec=EDGE, lw=0.9))
    ax.text(x + w/2, y + h - 0.07, title, ha="center", va="top", fontsize=TFS,
            fontweight="bold", color=TXT)
    ax.text(x + w/2, y + (h - 0.30)/2, body, ha="center", va="center", fontsize=BFS,
            color=TXT, linespacing=1.10)

def arrow(x0, y0, x1, y1):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=11,
                                 lw=1.1, color=EDGE, shrinkA=0, shrinkB=0))

m, gap = 0.06, 0.20
bw = (W - 2*m - 2*gap) / 3
xs = [m + i*(bw + gap) for i in range(3)]

# Row 1: design
r1y, r1h = 2.40, 1.08
row1 = [("1  Workload", "4-qubit Ising chain\nTrotter, Δt = 0.25\n40 steps, t = 1–10"),
        ("2  DD window", "800 ns after each step\nBare, XY4\nT4, T6, T8"),
        ("3  Compile audit", "executed gate lists\nself-inversion test\n(Algorithm 1)")]
for x, (t, b) in zip(xs, row1):
    box(x, r1y, bw, r1h, t, b, C_DESIGN)
for i in range(2):
    arrow(xs[i] + bw, r1y + r1h/2, xs[i+1], r1y + r1h/2)

# Row 2: hardware studies
r2y, r2h = 1.06, 1.08
row2 = [("A  Characterize", "ibm_fez, 8 runs\nE, Mz, Cij\nangle offset δ"),
        ("B  Mechanism", "protected twin\nopt. level 0, injection\n6 qubits, 2 devices"),
        ("C  Energy origin", "sector decomposition\nprogrammed detuning\nRamsey, 2 devices")]
for x, (t, b) in zip(xs, row2):
    box(x, r2y, bw, r2h, t, b, C_HW)
# row1 (audit box) -> row2: drop from centre of row-1 band to each study box
for x in xs:
    arrow(x + bw/2, r1y, x + bw/2, r2y + r2h)

# Row 3: findings
r3y, r3h = 0.05, 0.80
ax.add_patch(FancyBboxPatch((m, r3y), W - 2*m, r3h, boxstyle="round,pad=0,rounding_size=0.08",
                            fc=C_FIND, ec=EDGE, lw=0.9))
ax.text(m + 0.15, r3y + r3h/2, "Findings", ha="left", va="center", fontsize=TFS,
        fontweight="bold", color=TXT)
ax.text(m + 1.30, r3y + r3h/2,
        "Compiled T4/T8 lose twin protection: Z/Y excess (24/24)\n"
        "Twin restored or opt. level 0 removes it; energy\n"
        "varies with kHz qubit-frequency offsets",
        ha="left", va="center", fontsize=BFS, color=TXT, linespacing=1.10)
for x in xs:
    arrow(x + bw/2, r2y, x + bw/2, r3y + r3h)

fig.savefig(OUT.with_suffix(".pdf"))
fig.savefig(OUT.with_suffix(".png"), dpi=600)
print("saved", OUT)
