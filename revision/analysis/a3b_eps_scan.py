#!/usr/bin/env python3
"""Scan of the common pulse-area error eps (with 50 kHz quasi-static detuning):
size of the exact-pi (T4 d=0, T8) Z-type excess over the self-inverting class (XY4).
Output: revision/outputs/eps_scan.csv"""
import sys, csv, numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from a3_window_error_model_sim import load_k40, simulate, observables, derived, rmse, ROOT
c = load_k40()
ref = np.array([derived(observables(s)) for s in simulate(c[("bare", 0.0)])])
rows = []
for eps in [0.0, 0.0025, 0.005, 0.0075, 0.01, 0.015]:
    v = {}
    for k in [("xy4", 0.0), ("t4", 0.0), ("t8", 0.0), ("t4", 0.001)]:
        r = np.array([derived(observables(s)) for s in simulate(c[k], eps, 5e4, 0, 200)])
        v[k] = [rmse(r[:, j], ref[:, j]) for j in range(3)]
    ex = [v[("t4", 0.0)][j] - v[("xy4", 0.0)][j] for j in range(3)]
    print(f"eps={eps:.4f}  per-pulse infidelity~{(np.pi*eps/2)**2:.1e}  T4(0)-XY4 excess: E={ex[0]:+.3f} Mz={ex[1]:+.3f} Cij={ex[2]:+.3f}  T8 Mz={v[('t8',0.0)][1]:.3f} T4(0) Mz={v[('t4',0.0)][1]:.3f} T4(+0.001) Mz={v[('t4',0.001)][1]:.3f}")
    rows.append(dict(eps=eps, infid=(np.pi*eps/2)**2, exE=ex[0], exMz=ex[1], exCij=ex[2]))
with open(ROOT/"revision/outputs/eps_scan.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
