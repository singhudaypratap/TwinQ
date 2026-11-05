#!/usr/bin/env python3
"""Simulation (not hardware) of the archived Rep11 circuits with the per-qubit
pulse-area errors measured by the Rep11 pulse trains (eps_same fit), plus the
50-kHz quasi-static detuning used before. Compares predicted Mz/Cij excess of
compiled T4(0)/T8/T6 over XY4 with the Rep11 hardware values.
Output: revision/outputs/rep11_measured_eps_sim.csv"""
import sys, numpy as np, pandas as pd
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
import a3_window_error_model_sim as S
from qiskit import qpy
ROOT = S.ROOT; T = "twinq/hardware_t2n_rep11_ibm_fez_2048shots_protected_twin_v1"
fit = pd.read_csv(ROOT/f"{T}_analysis/eps_fit.csv")
eps_q = fit[fit.family == "eps_same"].sort_values("qubit").eps_estimate.to_numpy()
print("measured per-qubit eps (q0..q3):", np.round(eps_q, 4))

def simulate_q(c, eps_vec, sigma, S_=200, seed=1):
    """as S.simulate but with a per-qubit pulse-area error inside windows"""
    rng = np.random.default_rng(seed)
    det = rng.normal(0, sigma, size=(S_, S.N))
    psi = np.zeros((S_, 16), complex); psi[:, 0] = 1
    ops = S.parse(c); i = 0
    def idle(psi, qubits, dur):
        t = dur*S.DT; ph = np.zeros((S_, 16))
        for q in qubits: ph += -np.pi*det[:, q][:, None]*S.zsign[:, q][None, :]*t
        return psi*np.exp(1j*ph)
    while i < len(ops):
        op = ops[i]
        if op[0] == "B":
            if op[1] % 2 == 1:
                j = i+1; win = []
                while ops[j][0] != "B": win.append(ops[j]); j += 1
                q0 = [o for o in win if (o[0] == "d" and o[1] == 0) or (o[0] == "g" and o[3] == [0])]
                for o in q0:
                    if o[0] == "d": psi = idle(psi, range(S.N), o[2])
                    else:
                        for q in range(S.N):
                            U = S.RX(o[2]*(1+eps_vec[q])) if o[1] == "rx" else S.RZ(o[2])
                            psi = S.apply_1q(psi, U, q)
                        if o[1] == "rx": psi = idle(psi, range(S.N), 6)
                i = j; continue
        elif op[0] == "d": psi = idle(psi, [op[1]], op[2])
        else:
            _, name, th, qs, inw = op
            if name == "rzz":
                a, b = qs; psi = psi*np.exp(-0.5j*th*S.zsign[:, a]*S.zsign[:, b])[None, :]
            else:
                psi = S.apply_1q(psi, S.RX(th) if name == "rx" else S.RZ(th), qs[0])
        i += 1
    return psi

circs = {}
for c in qpy.load(open(ROOT/f"{T}_circuits.qpy", "rb")):
    m = c.metadata
    if m["kind"] == "main" and int(m["step"]) == 40:
        circs[(m["method"], m["variant"], round(float(m["delta"]), 4))] = c
ref = np.array([S.derived(S.observables(s)) for s in S.simulate(circs[("bare", "compiled", 0.0)])])
# simulate full trajectory: k=40 circuit snapshots are not stored here, so use every k circuit
allc = {}
for c in qpy.load(open(ROOT/f"{T}_circuits.qpy", "rb")):
    m = c.metadata
    if m["kind"] == "main": allc[(m["method"], m["variant"], round(float(m["delta"]), 4), int(m["step"]))] = c
rows = []
hw = pd.read_csv(ROOT/f"{T}_analysis/condition_summary.csv").set_index("condition")
for scale, lab in ((1.0, "measured eps"), (0.5, "0.5 x measured eps")):
    res = {}
    for key in sorted(circs):
        vals = []
        for k in range(4, 41, 4):
            psi = simulate_q(allc[key + (k,)], scale*eps_q, 5e4)
            vals.append(S.derived(S.observables(psi)))
        v = np.array(vals); res[key] = [S.rmse(v[:, j], ref[:, j]) for j in range(3)]
    for key, v in res.items():
        hk = f"{key[0]}:{key[1]}:{key[2]:+.3f}"
        rows.append(dict(model=lab, condition=hk, sim_E=v[0], sim_Mz=v[1], sim_Cij=v[2],
                         hw_Mz=hw.loc[hk, "Z_mean_RMSE"], hw_Cij=hw.loc[hk, "Cij_mean_RMSE"], hw_E=hw.loc[hk, "energy_RMSE"]))
df = pd.DataFrame(rows); df.to_csv(ROOT/"revision/outputs/rep11_measured_eps_sim.csv", index=False)
pd.set_option("display.width", 200); print(df.round(3).to_string(index=False))
