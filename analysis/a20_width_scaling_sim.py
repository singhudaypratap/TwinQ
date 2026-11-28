#!/usr/bin/env python3
"""
a20: does the compiled-window effect persist at larger width? (offline simulation, not hardware)

Model: the study's Trotterized Ising chain (J = 0.2, hx = 1.0, hz = 0.1, dt = 0.25, Lie-Trotter),
an 800-ns window after every step, sample steps 4, 8, ..., 40. The only error is a static
per-qubit pulse-area error eps_q applied to every physical pulse of the window as executed
(RX(theta) -> RX(theta (1 + eps_q)); RZ virtual and exact). Executed windows are taken from Qiskit's
transpilation of one window at optimization level 1 on the fractional fake-ibm_fez target
(same procedure as a18); 'protected' windows are the designed pulse lists. No decoherence, so the
numbers isolate the coherent mechanism and are not a prediction of absolute hardware RMSE.
eps_q is drawn i.i.d. from N(0, sigma^2) with sigma = 1% (the measured ibm_fez values were
-1.5%, +0.9%, -0.4%), 40 draws per width, the same draws for every condition.
Output: Mz, Cij (all pairs) and energy trajectory RMSE excess over Bare-free ideal, per condition
and width N = 4, 6, 8, 10, 12. Writes outputs/width_scaling_sim.csv
"""
import csv
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import a18_compiler_dd_audit as A  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "outputs"
J, HX, HZ, DT, NSTEPS = 0.2, 1.0, 0.1, 0.25, 40
SAMPLE = list(range(4, NSTEPS + 1, 4))
SIGMA, NDRAW, SEED = 0.01, 40, 20261128
COND = {"XY4 compiled": ("XY4", "c"), "T4 compiled": ("T4", "c"), "T4 protected": ("T4", "p"),
        "T8 compiled": ("T8", "c"), "T8 protected": ("T8", "p"),
        "UR6 compiled": ("UR6", "c"), "UR6 protected": ("UR6", "p"),
        "KDD compiled": ("KDD", "c"), "KDD protected": ("KDD", "p")}


def executed_lists():
    from qiskit.transpiler import generate_preset_pass_manager
    tgt = A.targets()["fractional"]
    out = {}
    for name in {v[0] for v in COND.values()}:
        ph = A.SEQS[name]
        pm = generate_preset_pass_manager(optimization_level=1, target=tgt, initial_layout=[0],
                                          seed_transpiler=12345)
        out[(name, "c")] = A.executed_gates(pm.run(A.window(ph)))
        des = []
        for p in ph:
            des += [("rz", [p]), ("rx", [np.pi]), ("rz", [-p])]
        out[(name, "p")] = des
    return out


def apply_1q(psi, U, q, n):
    psi = psi.reshape([2] * n)
    ax = n - 1 - q
    psi = np.moveaxis(np.tensordot(U, psi, axes=([1], [ax])), 0, ax)
    return psi.reshape(-1)


def trotter_diag(n):
    # diagonals of exp(-i dt J sum ZZ_nn) and exp(-i dt hz sum Z)
    idx = np.arange(2 ** n)
    z = 1 - 2 * ((idx[:, None] >> np.arange(n)) & 1)
    return (np.exp(-1j * DT * J * (z[:, :-1] * z[:, 1:]).sum(1)),
            np.exp(-1j * DT * HZ * z.sum(1)), z)


def rx(t): return A.RX(t)


def run(n, window_U):
    """window_U: list of per-qubit 2x2 unitaries (or None for no window)."""
    dzz, dz, z = trotter_diag(n)
    Ux = rx(2 * HX * DT)
    psi = np.zeros(2 ** n, complex); psi[0] = 1
    obs = []
    for s in range(1, NSTEPS + 1):
        # Lie-Trotter ordering of the study's Hamiltonian terms: ZZ, then X, then Z
        psi = dzz * psi
        for q in range(n):
            psi = apply_1q(psi, Ux, q, n)
        psi = dz * psi
        if window_U is not None:
            for q in range(n):
                psi = apply_1q(psi, window_U[q], q, n)
        if s in SAMPLE:
            p = np.abs(psi) ** 2
            mz = (p @ z).mean()
            zz = np.einsum("s,si,sj->ij", p, z, z)
            iu = np.triu_indices(n, 1)
            cij = zz[iu].mean()
            obs.append((mz, cij))
    return np.array(obs)


def main():
    OUT.mkdir(exist_ok=True)
    ex = executed_lists()
    rng = np.random.default_rng(SEED)
    rows = []
    print("Mz RMSE excess over XY4 compiled (mean over draws, simulation; eps ~ N(0, 1%))")
    for n in (4, 6, 8, 10, 12):
        ideal = run(n, None)
        res = {k: [] for k in COND}
        for _ in range(NDRAW):
            eps = rng.normal(0, SIGMA, n)
            for k, key in COND.items():
                U = [A.executed_U(ex[key], e) for e in eps]
                tr = run(n, U)
                res[k].append(np.sqrt(((tr - ideal) ** 2).mean(0)))
        base = np.mean(res["XY4 compiled"], 0)
        line = f"N={n:2d} "
        for k in COND:
            m = np.mean(res[k], 0)
            rows.append(dict(N=n, condition=k, mz_rmse=m[0], cij_rmse=m[1],
                             mz_excess_vs_xy4=m[0] - base[0], cij_excess_vs_xy4=m[1] - base[1]))
            if k != "XY4 compiled":
                line += f"| {k.replace(' compiled', ' c').replace(' protected', ' p')} {m[0]-base[0]:+.3f} "
        print(line, flush=True)
    with (OUT / "width_scaling_sim.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    main()
