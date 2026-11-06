#!/usr/bin/env python3
"""Simulation (not hardware): static common detuning in the idle windows of the
archived Rep05 circuits. Reports the X-sector energy bias and energy RMSE of
Bare, T4(delta=0) and XY4 against the noiseless reference, for detunings of
-30..+30 kHz. Tests whether a kHz-level frequency offset, too small to appear in
reported calibration, can produce the observed execution dependence of the energy
(Bare X-sector bias +0.19/+0.10 in Rep05/Rep06, -0.49/-0.40 in Rep09/Rep10).
Output: revision/outputs/detuning_energy_sim.csv"""
import sys, csv, numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
import a3_window_error_model_sim as S
from qiskit import qpy
ROOT = S.ROOT
circs = {}
for c in qpy.load(open(ROOT/"twinq/hardware_t2n_rep05_ibm_fez_2048shots_mechdiag_v3_circuits.qpy", "rb")):
    m = c.metadata; circs[(m["method"], round(float(m["delta"]), 4), int(m["step"]))] = c

class _Const:                       # replaces the Gaussian sampler by a constant detuning
    def __init__(self, d): self.d = d
    def normal(self, mu, sig, size): return np.full(size, self.d)

def run(key, det_hz):
    orig = S.np.random.default_rng
    S.np.random.default_rng = lambda *a: _Const(det_hz)
    try:
        return [S.observables(S.simulate(circs[key + (k,)], 0.0, 1.0, 0, 1)[-1]) for k in range(4, 41, 4)]
    finally:
        S.np.random.default_rng = orig

ref = [S.observables(S.simulate(circs[("bare", 0.0, k)])[-1]) for k in range(4, 41, 4)]
E = lambda d: sum(d[f"X{q}"] for q in range(4)) + 0.1*sum(d[f"Z{q}"] for q in range(4)) + 0.2*sum(d[f"ZZ{a}{a+1}"] for a in range(3))
rows = []
for dk in [-30, -20, -10, -5, 0, 5, 10, 20, 30]:
    for key in [("bare", 0.0), ("t4", 0.0), ("xy4", 0.0)]:
        o = run(key, dk*1e3)
        xb = np.mean([sum(o[t][f"X{q}"] - ref[t][f"X{q}"] for q in range(4)) for t in range(10)])
        er = np.sqrt(np.mean([(E(o[t]) - E(ref[t]))**2 for t in range(10)]))
        rows.append(dict(detuning_kHz=dk, condition=f"{key[0]}({key[1]:+g})", X_sector_bias=xb, energy_RMSE=er))
        print(f"{dk:+4d} kHz {key[0]:5s}  X-sector bias {xb:+.3f}  energy RMSE {er:.3f}")
with open(ROOT/"revision/outputs/detuning_energy_sim.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
