#!/usr/bin/env python3
"""Reviewer R1.6, R1.7, R1.9, R2.5, R3.4, R3.5 -- hypothesis test by simulation.

Simulates the ARCHIVED transpiled k=40 circuits (QPY) of every condition on the
four active qubits, snapshotting after windows 4,8,...,40 (t = 1..10), under
simple, separately switchable error models acting on the executed gate list:

  eps   : common multiplicative pulse-area error of the DD pulses inside the
          800-ns windows, rx(theta) -> rx(theta(1+eps))   (rz are virtual/exact)
  sigma : quasi-static Gaussian detuning (Hz) on each qubit during every delay
          and DD pulse (ensemble average over samples -> dephasing)
  zz    : static nearest-neighbour ZZ coupling (Hz) during the windows

No hardware is used. The eps=sigma=zz=0 run must reproduce the archived ideal
reference (checked and printed). This is a mechanism *plausibility* test, not a
fit to the hardware: the parameters are not calibrated device values.
Output: revision/outputs/window_error_model_sim.csv
"""
import numpy as np, itertools, csv, json, sys
from pathlib import Path
from qiskit import qpy
ROOT = Path(__file__).resolve().parents[2]
DT = 4e-9
J, HX, HZ = 0.2, 1.0, 0.1
QPY_FILES = [ROOT/"twinq/hardware_t2n_rep05_ibm_fez_2048shots_mechdiag_v3_circuits.qpy",
             ROOT/"twin/hardware_rq1_rq2_fractional_circuits.qpy"]

def load_k40():
    out = {}
    for f in QPY_FILES:
        for c in qpy.load(open(f, "rb")):
            m = c.metadata
            if int(m.get("step", 0)) != 40: continue
            key = (m["method"], round(float(m["delta"]), 4))
            if key not in out: out[key] = c
    return out

def parse(c):
    """Return list of ops: ('g', name, params, qubits, in_window) or ('d', q, dt, in_window)."""
    ops, nbar = [], 0
    for it in c.data:
        name = it.operation.name
        qs = [c.find_bit(q).index for q in it.qubits]
        if name == "barrier":
            nbar += 1; ops.append(("B", nbar)); continue
        inw = (nbar % 2 == 1)
        if any(q >= 4 for q in qs):
            continue                      # idle ancilla-free qubits outside the chain
        if name == "delay":
            ops.append(("d", qs[0], float(it.operation.params[0]), inw))
        elif name in ("rx", "rz", "rzz"):
            ops.append(("g", name, float(it.operation.params[0]), qs, inw))
        else:
            raise ValueError(name)
    return ops

N = 4
def apply_1q(psi, U, q):
    S = psi.shape[0]
    p = psi.reshape(S, *([2]*N))          # axes 1..N correspond to qubits N-1..0
    ax = N - q
    p = np.moveaxis(p, ax, -1) @ U.T
    return np.moveaxis(p, -1, ax).reshape(S, 2**N)
bits = np.array([[(b >> q) & 1 for q in range(N)] for b in range(2**N)])
zsign = 1 - 2*bits                        # (16, N)
def RX(t): c, s = np.cos(t/2), np.sin(t/2); return np.array([[c, -1j*s], [-1j*s, c]])
def RZ(t): return np.diag([np.exp(-0.5j*t), np.exp(0.5j*t)])

def simulate(c, eps=0.0, sigma=0.0, zz=0.0, S=1, seed=1):
    rng = np.random.default_rng(seed)
    det = rng.normal(0, sigma, size=(S, N)) if sigma > 0 else np.zeros((S, N))
    psi = np.zeros((S, 2**N), complex); psi[:, 0] = 1
    snaps, wcount = [], 0
    nn = [(0, 1), (1, 2), (2, 3)]
    zzdiag = sum(zsign[:, a]*zsign[:, b] for a, b in nn)          # (16,)
    def idle(psi, qubits, dur_dt, with_zz):
        t = dur_dt*DT
        ph = np.zeros((S, 2**N))
        for q in qubits:
            ph += -np.pi*det[:, q][:, None]*zsign[:, q][None, :]*t   # H = (2 pi Delta /2) Z
        if with_zz and zz:
            ph += -np.pi*zz*zzdiag[None, :]*t/2                      # H = (2 pi zz /4) ZZ
        return psi*np.exp(1j*ph)
    ops = parse(c)
    i = 0
    while i < len(ops):
        op = ops[i]
        if op[0] == "B":
            if op[1] % 2 == 1:   # window opens: replay q0's op list on all four qubits
                j = i + 1; win = []
                while ops[j][0] != "B": win.append(ops[j]); j += 1
                q0 = [o for o in win if (o[0] == "d" and o[1] == 0) or (o[0] == "g" and o[3] == [0])]
                for o in q0:
                    if o[0] == "d":
                        psi = idle(psi, range(N), o[2], True)
                    else:
                        th = o[2]*(1+eps) if o[1] == "rx" else o[2]
                        U = RX(th) if o[1] == "rx" else RZ(th)
                        for q in range(N): psi = apply_1q(psi, U, q)
                        if o[1] == "rx": psi = idle(psi, range(N), 6, True)
                i = j; continue
            else:
                wcount += 1
                if wcount % 4 == 0: snaps.append(psi.copy())
        elif op[0] == "d":
            psi = idle(psi, [op[1]], op[2], False)
        else:
            _, name, th, qs, inw = op
            if name == "rzz":
                a, b = qs
                psi = psi*np.exp(-0.5j*th*zsign[:, a]*zsign[:, b])[None, :]
            else:
                U = RX(th) if name == "rx" else RZ(th)
                psi = apply_1q(psi, U, qs[0])
        i += 1
    return snaps

Xm = np.array([[0, 1], [1, 0]]); Ym = np.array([[0, -1j], [1j, 0]])
def observables(psi):
    """ensemble-averaged dict of X_i, Y_i, Z_i, ZZ_ij."""
    out = {}
    pr = np.abs(psi)**2
    for q in range(N):
        out[f"Z{q}"] = float(np.mean(pr @ zsign[:, q]))
        out[f"X{q}"] = float(np.mean(np.real(np.sum(psi.conj()*apply_1q(psi, Xm, q), 1))))
        out[f"Y{q}"] = float(np.mean(np.real(np.sum(psi.conj()*apply_1q(psi, Ym, q), 1))))
    for a, b in itertools.combinations(range(N), 2):
        out[f"ZZ{a}{b}"] = float(np.mean(pr @ (zsign[:, a]*zsign[:, b])))
    return out
def derived(o):
    E = HX*sum(o[f"X{q}"] for q in range(N)) + HZ*sum(o[f"Z{q}"] for q in range(N)) + J*sum(o[f"ZZ{a}{a+1}"] for a in range(3))
    Mz = np.mean([o[f"Z{q}"] for q in range(N)])
    Cij = np.mean([o[f"ZZ{a}{b}"] for a, b in itertools.combinations(range(N), 2)])
    return E, Mz, Cij

def rmse(a, b): return float(np.sqrt(np.mean((np.array(a)-np.array(b))**2)))

if __name__ == "__main__":
    circs = load_k40()
    keys = sorted(circs)
    print("conditions:", keys)
    ref = [derived(observables(s)) for s in simulate(circs[("bare", 0.0)])]
    ref = np.array(ref)
    # validation against archived ideal reference
    ideal = json.load(open(ROOT/"twin/hardware_rq1_rq2_fractional_ideal_reference.json"))
    k0 = ideal["4"] if "4" in ideal else ideal[list(ideal)[0]]
    print("archived ideal ref (k=4):", k0, " simulated:", ref[0])
    maxdev = 0
    for key in keys:
        r = np.array([derived(observables(s)) for s in simulate(circs[key])])
        maxdev = max(maxdev, np.abs(r-ref).max())
    print(f"noiseless check: max |condition - bare| over all conditions/times/observables = {maxdev:.2e}")
    scenarios = [
        dict(name="pulse-area error eps=0.01", eps=0.01, sigma=0, zz=0, S=1),
        dict(name="pulse-area error eps=0.02", eps=0.02, sigma=0, zz=0, S=1),
        dict(name="quasi-static detuning sigma=50kHz", eps=0, sigma=5e4, zz=0, S=300),
        dict(name="static NN ZZ 50kHz", eps=0, sigma=0, zz=5e4, S=1),
        dict(name="eps=0.02 + detuning 50kHz", eps=0.02, sigma=5e4, zz=0, S=300),
        dict(name="eps=0.02 + detuning 50kHz + ZZ 50kHz", eps=0.02, sigma=5e4, zz=5e4, S=300),
    ]
    rows = []
    for sc in scenarios:
        res = {}
        for key in keys:
            r = np.array([derived(observables(s)) for s in simulate(circs[key], sc["eps"], sc["sigma"], sc["zz"], sc["S"])])
            res[key] = [rmse(r[:, j], ref[:, j]) for j in range(3)]
        b = res[("bare", 0.0)]
        print(f"\n--- {sc['name']} ---   (RMSE vs ideal; % change vs Bare)")
        for key in keys:
            v = res[key]
            rel = [100*(v[j]/b[j]-1) if b[j] > 1e-9 else float('nan') for j in range(3)]
            print(f"{key[0]:4s} d={key[1]:+.3f}  E={v[0]:.4f} Mz={v[1]:.4f} Cij={v[2]:.4f}   dE={rel[0]:+7.1f}% dMz={rel[1]:+7.1f}% dCij={rel[2]:+7.1f}%")
            rows.append(dict(scenario=sc["name"], method=key[0], delta=key[1], E_rmse=v[0], Mz_rmse=v[1], Cij_rmse=v[2],
                             dE_pct=rel[0], dMz_pct=rel[1], dCij_pct=rel[2]))
    with open(ROOT/"revision/outputs/window_error_model_sim.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
