#!/usr/bin/env python3
"""Detuning model for hardware_t2n_detuning_v1.py (simulation only).

Simulates an archived ISA circuit on its chain with inj_sim.Sim, with a static
per-qubit intrinsic detuning d_int (Hz, convention U = exp(-i*pi*D*t*Z)) plus an
optional quasi-static Gaussian detuning of standard deviation sigma (Hz) acting on
every delay and on the duration of each DD pulse. Programmed detuning is already in
the circuit as RZ gates and is simulated exactly.
"""
import math
import numpy as np
import inj_sim as IS


def run(circ, chain, d_int=None, sigma=0.0, S=1, seed=1):
    n = len(chain)
    loc = {p: i for i, p in enumerate(chain)}
    sim = IS.Sim(n, S, sigma, seed)
    if d_int is not None:
        sim.det = sim.det + np.asarray(d_int, float)[None, :]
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
            sim.u1(IS._rx(float(it.operation.params[0])), lq[0])
            if inw:
                sim.idle(lq, IS.RX_DT)
        elif name == "rz":
            sim.u1(IS._rz(float(it.operation.params[0])), lq[0])
        elif name == "rzz":
            sim.zz(float(it.operation.params[0]), lq[0], lq[1])
        elif name in ("x", "sx"):
            sim.u1(IS._rx(math.pi if name == "x" else math.pi / 2), lq[0])
        elif name in ("measure", "id"):
            continue
        else:
            raise ValueError(f"detune_sim: unsupported op {name}")
    return sim


def observables(sim, n=4):
    pairs = [(0, 1), (1, 2), (2, 3), (0, 2), (1, 3), (0, 3)]
    lab = {f"{P}{i}": {i: P} for P in "XYZ" for i in range(n)}
    lab.update({f"ZZ{i}{j}": {i: "Z", j: "Z"} for i, j in pairs})
    return sim.expect(lab)
