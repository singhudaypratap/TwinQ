#!/usr/bin/env python3
"""Chain-aware n-qubit statevector simulator for transpiled (ISA) circuits.

Used by twinq/t2n_injection_analysis_v1.py (model predictions) and by the
offline synthetic test of twinq/hardware_t2n_injection_v1.py. Simulation only.

The circuit's physical qubits listed in `chain` are mapped to local indices
0..n-1; operations on other qubits (idle padding) are ignored. Supported
operations: rx, rz, rzz, x, sx, delay, barrier. Inside a DD window (between a
pair of boundary barriers) every RX gets the per-qubit pulse-area error
eps[q] (RX(theta) -> RX(theta (1+eps[q]))); RZ is virtual and exact. A
quasi-static Gaussian detuning of standard deviation sigma (Hz) acts on every
delay and on the 24-ns duration of each window pulse (ensemble of S samples).
"""
import math
import numpy as np

DT = 4e-9
RX_DT = 6


def _rx(t):
    c, s = math.cos(t / 2), math.sin(t / 2)
    return np.array([[c, -1j * s], [-1j * s, c]])


def _rz(t):
    return np.diag([np.exp(-0.5j * t), np.exp(0.5j * t)])


class Sim:
    def __init__(self, n, S=1, sigma=0.0, seed=1):
        self.n, self.S = n, S
        self.bits = np.array([[(b >> q) & 1 for q in range(n)] for b in range(2 ** n)])
        self.zs = 1 - 2 * self.bits
        rng = np.random.default_rng(seed)
        self.det = rng.normal(0, sigma, size=(S, n)) if sigma > 0 else np.zeros((S, n))
        self.psi = np.zeros((S, 2 ** n), complex)
        self.psi[:, 0] = 1

    def u1(self, U, q):
        n, S = self.n, self.S
        p = self.psi.reshape(S, *([2] * n))
        ax = n - q
        p = np.moveaxis(p, ax, -1) @ U.T
        self.psi = np.moveaxis(p, -1, ax).reshape(S, 2 ** n)

    def zz(self, th, a, b):
        self.psi = self.psi * np.exp(-0.5j * th * self.zs[:, a] * self.zs[:, b])[None, :]

    def idle(self, qs, dur_dt):
        t = dur_dt * DT
        ph = np.zeros((self.S, 2 ** self.n))
        for q in qs:
            ph += -np.pi * self.det[:, q][:, None] * self.zs[:, q][None, :] * t
        self.psi = self.psi * np.exp(1j * ph)

    # ---- observables ----
    def expect(self, labels):
        """labels: dict name -> {local_qubit: 'X'|'Y'|'Z'} ; ensemble average."""
        X = np.array([[0, 1], [1, 0]], complex)
        Y = np.array([[0, -1j], [1j, 0]])
        out = {}
        pr = np.abs(self.psi) ** 2
        for name, d in labels.items():
            if all(v == "Z" for v in d.values()):
                sgn = np.prod([self.zs[:, q] for q in d], axis=0)
                out[name] = float(np.mean(pr @ sgn))
            else:
                saved = self.psi.copy()
                for q, P in d.items():
                    if P == "X":
                        self.u1(X, q)
                    elif P == "Y":
                        self.u1(Y, q)
                    else:
                        self.u1(np.diag([1, -1]).astype(complex), q)
                out[name] = float(np.mean(np.real(np.sum(saved.conj() * self.psi, 1))))
                self.psi = saved
        return out


def run_circuit(circ, chain, eps=None, sigma=0.0, S=1, seed=1):
    """Simulate an ISA circuit on `chain`; returns the Sim object after the circuit."""
    n = len(chain)
    loc = {p: i for i, p in enumerate(chain)}
    eps = np.zeros(n) if eps is None else np.asarray(eps, float)
    sim = Sim(n, S, sigma, seed)
    nbar = 0
    for it in circ.data:
        name = it.operation.name
        qs = [circ.find_bit(q).index for q in it.qubits]
        if name == "barrier":
            if all(q in loc for q in qs) and len(qs) >= n:
                nbar += 1
            continue
        if any(q not in loc for q in qs):
            continue
        lq = [loc[q] for q in qs]
        inw = nbar % 2 == 1
        if name == "delay":
            sim.idle(lq, float(it.operation.params[0]))
        elif name == "rx":
            th = float(it.operation.params[0])
            if inw:
                th *= 1 + eps[lq[0]]
            sim.u1(_rx(th), lq[0])
            if inw:
                sim.idle(lq, RX_DT)
        elif name == "rz":
            sim.u1(_rz(float(it.operation.params[0])), lq[0])
        elif name == "x":
            sim.u1(_rx(math.pi), lq[0])
        elif name == "sx":
            sim.u1(_rx(math.pi / 2), lq[0])
        elif name == "rzz":
            sim.zz(float(it.operation.params[0]), lq[0], lq[1])
        elif name in ("measure", "id"):
            continue
        else:
            raise ValueError(f"inj_sim: unsupported op {name}")
    return sim


def catalog(n, all_pairs=True):
    """name -> {local qubit: Pauli} for X_i, Y_i, Z_i and ZZ_ij."""
    d = {}
    for P in "XYZ":
        for i in range(n):
            d[f"{P}{i}"] = {i: P}
    pairs = [(i, j) for i in range(n) for j in range(i + 1, n)] if all_pairs else [(i, i + 1) for i in range(n - 1)]
    for i, j in pairs:
        d[f"ZZ{i}{j}"] = {i: "Z", j: "Z"}
    return d
