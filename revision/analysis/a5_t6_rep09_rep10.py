#!/usr/bin/env python3
"""T6 audit and Rep09/Rep10 re-derivation (added after the Rep09/Rep10 files
were archived). (1) residual of the compiled T6 window under a common
pulse-area error; (2) simulation of the archived Rep09 circuits (incl. T6) under
the same error models as a3; (3) Rep09/Rep10 hardware RMSE and change vs Bare
for every condition, recomputed from the archived analysis outputs.
Outputs: revision/outputs/t6_*.csv"""
import sys, numpy as np, pandas as pd, math
from pathlib import Path
from scipy.linalg import expm
sys.path.insert(0, str(Path(__file__).parent))
import a3_window_error_model_sim as S
from qiskit import qpy
ROOT = S.ROOT; OUT = ROOT/"revision/outputs"
X = np.array([[0,1],[1,0]],complex); Y = np.array([[0,-1j],[1j,0]]); Z = np.diag([1.,-1]).astype(complex)
RX = lambda t: expm(-0.5j*t*X); RZ = lambda t: expm(-0.5j*t*Z)
def resid(seq, eps):
    U = np.eye(2)
    for g, a in seq: U = (RX(np.pi*a*(1+eps)) if g == "rx" else RZ(np.pi*a)) @ U
    ph = np.trace(U)/abs(np.trace(U)); V = U/ph
    v = np.array([-np.imag(np.trace(V@P))/2 for P in (X, Y, Z)]); n = np.linalg.norm(v)
    return 2*np.arcsin(min(1, n)), v/n if n > 1e-14 else v
seqs = {"T4(0)": [("rx",1)]*4,
        "T8": [("rx",1),("rx",-1),("rz",-1),("rx",-1),("rz",-1),("rx",1),("rx",1),("rx",-1),("rz",-1),("rx",-1),("rz",-1),("rx",1)],
        "T6 (compiled)": [("rx",1),("rz",2/3),("rx",1),("rx",1),("rx",1),("rz",2/3),("rx",1),("rx",1)]}
print("== residual rotation per window under common pulse-area error ==")
for k, sq in seqs.items():
    for e in (0.0025, 0.01, 0.05):
        ang, ax = resid(sq, e)
        print(f"{k:14s} eps={e:<7} angle={ang:.5f} rad ({ang/(np.pi*e):.3f} x pi*eps) axis={np.round(ax,3)}")
# (2) simulation on Rep09 circuits
circs = {}
for c in qpy.load(open(ROOT/"twinq/hardware_t2n_rep09_ibm_fez_2048shots_mechdiag_v3_circuits.qpy", "rb")):
    m = c.metadata
    if int(m["step"]) == 40: circs[(m["method"], round(float(m["delta"]), 4))] = c
ref = np.array([S.derived(S.observables(s)) for s in S.simulate(circs[("bare", 0.0)])])
rows = []
print("\n== simulation (not hardware), Rep09 circuits, 50 kHz quasi-static detuning ==")
for eps in (0.0, 0.0025, 0.005):
    for key in sorted(circs):
        r = np.array([S.derived(S.observables(s)) for s in S.simulate(circs[key], eps, 5e4, 0, 200)])
        v = [S.rmse(r[:, j], ref[:, j]) for j in range(3)]
        rows.append(dict(eps=eps, method=key[0], delta=key[1], E=v[0], Mz=v[1], Cij=v[2]))
sim = pd.DataFrame(rows); sim.to_csv(OUT/"t6_simulation_rep09_circuits.csv", index=False)
print(sim[sim.delta.abs() < 1e-9].pivot_table(index="method", columns="eps", values=["Mz", "Cij", "E"]).round(3).to_string())
# (3) hardware Rep09/Rep10
hw = []
for rep in ("09", "10"):
    s = pd.read_csv(ROOT/f"twinq/hardware_t2n_rep{rep}_ibm_fez_2048shots_mechdiag_v3_analysis/condition_sector_summary.csv")
    b = s[s.method == "bare"].iloc[0]
    for _, r in s.iterrows():
        hw.append(dict(execution=f"Rep{rep}", method=r.method, delta=round(r.delta, 4), X=r.Xmean_RMSE, Y=r.Ymean_RMSE, Z=r.Zmean_RMSE,
                       ZZmean=r.ZZmean_RMSE, NNZZ=r.ZZ_NN_RMSE, E=r.Energy_RMSE,
                       dE_pct=100*(r.Energy_RMSE/b.Energy_RMSE-1), dMz_pct=100*(r.Zmean_RMSE/b.Zmean_RMSE-1), dCij_pct=100*(r.ZZmean_RMSE/b.ZZmean_RMSE-1)))
hw = pd.DataFrame(hw); hw.to_csv(OUT/"t6_rep09_rep10_hardware.csv", index=False)
print("\n== hardware Rep09/Rep10 ==\n" + hw.round(4).to_string(index=False))
