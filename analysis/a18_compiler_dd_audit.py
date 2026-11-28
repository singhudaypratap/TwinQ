#!/usr/bin/env python3
"""
a18: compiler audit of a library of robust DD sequences (offline).

For each sequence, a single window of pi pulses R_phi(pi) = RZ(phi) RX(pi) RZ(-phi), separated by
delays, is written into the circuit (as a user does for a custom sequence) and transpiled with the
Qiskit preset pass manager on the fake ibm_fez target, for
  * basis "fractional": the target with native fractional RX(theta) (as in this study), and
  * basis "standard":   the default target (sx, x, rz), i.e. no fractional gates,
at optimization levels 0-3. The executed gate list is then evaluated under a common pulse-area
error: every physical pulse RX(theta) -> RX(theta (1+eps)), SX -> RX(pi/2 (1+eps)), X -> RX(pi (1+eps));
RZ is virtual and exact. Reported per case:
  dev(eps)  = min over global phase of ||U(eps) - U(0)||_F / sqrt(2), at eps = 1e-2
  order     = leading order of dev in eps (log-log slope between eps = 1e-3 and 1e-2)
and the same for the designed sequence. A sequence is "broken by compilation" when the executed
window's order is lower than the designed one.
Second part: Qiskit's own scheduling-stage DD pass (PadDynamicalDecoupling), which inserts the
sequence after optimization, for the same sequences.
Run from the repository root:  python3 analysis/a18_compiler_dd_audit.py
Writes outputs/compiler_dd_audit.csv
"""
import csv
from pathlib import Path

import numpy as np
import qiskit
from qiskit import QuantumCircuit
from qiskit.circuit import Parameter
from qiskit.circuit.library import RXGate
from qiskit.transpiler import InstructionProperties, generate_preset_pass_manager
import qiskit_ibm_runtime.fake_provider as fp

OUT = Path(__file__).resolve().parents[1] / "outputs"
X = np.array([[0, 1], [1, 0]], complex); Z = np.diag([1, -1]).astype(complex)


def RX(t): return np.cos(t / 2) * np.eye(2) - 1j * np.sin(t / 2) * X
def RZ(t): return np.diag([np.exp(-0.5j * t), np.exp(0.5j * t)])
def Rphi(phi, t): return RZ(phi) @ RX(t) @ RZ(-phi)


def dev(U, V):
    """Frobenius distance between U and V minimised over global phase, normalised (0 = equal)."""
    ov = np.trace(V.conj().T @ U)
    ph = ov / abs(ov) if abs(ov) > 1e-15 else 1
    return np.linalg.norm(U - ph * V) / np.sqrt(2)


# ---------------- sequence library (phases of the pi pulses, time order) ----------------
def t2n(n): return [((k - 1) * (n - k) / n * np.pi) % (2 * np.pi) for k in range(1, 2 * n + 1)]


def ur(n, phi2=0.0):
    # Genov et al., PRL 118, 133202 (2017): phi_k = (k-1)(k-2)/2 * Phi(n) + (k-1) phi2
    m = n // 4 if n % 4 == 0 else (n - 2) // 4
    Phi = np.pi / m if n % 4 == 0 else 2 * m * np.pi / (2 * m + 1)
    return [((k - 1) * (k - 2) / 2 * Phi + (k - 1) * phi2) % (2 * np.pi) for k in range(1, n + 1)]


def kdd():
    knill = [np.pi / 6, 0, np.pi / 2, 0, np.pi / 6]
    return [(a + b) % (2 * np.pi) for b in (0, np.pi / 2, 0, np.pi / 2) for a in knill]


H = np.pi / 2
SEQS = {
    "CPMG (XX)": [0, 0],
    "X Xbar": [0, np.pi],
    "XY4": [0, H, 0, H],
    "XY8": [0, H, 0, H, H, 0, H, 0],
    "KDD": kdd(),
    "UR6": ur(6), "UR8": ur(8), "UR10": ur(10),
    "T4": t2n(2), "T6": t2n(3), "T8": t2n(4), "T10": t2n(5),
}


def designed_U(phases, eps):
    U = np.eye(2, dtype=complex)
    for p in phases:
        U = Rphi(p, np.pi * (1 + eps)) @ U
    return U


def window(phases):
    qc = QuantumCircuit(1)
    qc.delay(96, 0, unit="dt")
    for p in phases:
        qc.rz(-p, 0); qc.rx(np.pi, 0); qc.rz(p, 0)
        qc.delay(192, 0, unit="dt")
    return qc


def executed_gates(c):
    return [(i.operation.name, [float(x) for x in i.operation.params]) for i in c.data
            if i.operation.name not in ("delay", "barrier", "measure")]


def executed_U(gl, eps):
    U = np.eye(2, dtype=complex)
    for n, p in gl:
        if n == "rz": G = RZ(p[0])
        elif n == "rx": G = RX(p[0] * (1 + eps))
        elif n == "sx": G = RX(np.pi / 2 * (1 + eps))
        elif n == "x": G = RX(np.pi * (1 + eps))
        else: raise ValueError(n)
        U = G @ U
    return U


def order(f):
    e1, e2 = 1e-3, 1e-2
    d1, d2 = f(e1), f(e2)
    if d2 < 1e-12: return np.inf, d2
    return np.log(d2 / max(d1, 1e-300)) / np.log(e2 / e1), d2


def n_pulses(gl): return sum(1 for n, _ in gl if n in ("rx", "x", "sx"))


def targets():
    std = fp.FakeFez().target
    frac_b = fp.FakeFez(); frac = frac_b.target
    th = Parameter("theta")
    frac.add_instruction(RXGate(th), {(q,): InstructionProperties(duration=24e-9, error=3e-4)
                                      for q in range(frac_b.num_qubits)})
    return {"fractional": frac, "standard": std}


def fmt_order(o): return "exact" if not np.isfinite(o) or o > 20 else f"{o:.1f}"


def main():
    OUT.mkdir(exist_ok=True)
    rows = []
    T = targets()
    print(f"Qiskit {qiskit.__version__}, fake ibm_fez; common pulse-area error, dev at eps=1e-2")
    print(f"{'sequence':10s} {'designed':>9s} | " + " | ".join(f"{b[:4]} L{l}" for b in T for l in range(4)))
    for name, ph in SEQS.items():
        U0d = designed_U(ph, 0)
        od, dd = order(lambda e: dev(designed_U(ph, e), U0d))
        line = f"{name:10s} {fmt_order(od):>9s} |"
        for b, tgt in T.items():
            for lvl in range(4):
                pm = generate_preset_pass_manager(optimization_level=lvl, target=tgt, initial_layout=[0],
                                                  seed_transpiler=12345)
                gl = executed_gates(pm.run(window(ph)))
                U0 = executed_U(gl, 0)
                ideal_ok = dev(U0, U0d) < 1e-9
                oe, de = order(lambda e: dev(executed_U(gl, e), U0))
                broken = (oe + 0.5 < od) if np.isfinite(od) else np.isfinite(oe) and oe < 20
                rows.append(dict(sequence=name, n_designed=len(ph), basis=b, opt_level=lvl,
                                 n_executed_pulses=n_pulses(gl), ideal_op_kept=ideal_ok,
                                 designed_order=fmt_order(od), executed_order=fmt_order(oe),
                                 designed_dev_1e2=f"{dd:.2e}", executed_dev_1e2=f"{de:.2e}",
                                 broken=broken))
                line += f" {fmt_order(oe):>4s}{'*' if broken else ' '} |"
        print(line)
    # Qiskit scheduling-stage DD insertion
    from qiskit.transpiler import PassManager
    from qiskit.transpiler.passes import ALAPScheduleAnalysis, PadDynamicalDecoupling
    print("\nQiskit PadDynamicalDecoupling (inserted after optimization), fractional target, level 1:")
    tgt = T["fractional"]
    for name, ph in SEQS.items():
        seq = []
        for p in ph:
            g = QuantumCircuit(1); g.rz(-p, 0); g.rx(np.pi, 0); g.rz(p, 0)
            seq.append(g.to_gate(label=f"R{p:.2f}"))
        qc = QuantumCircuit(1); qc.rx(0.3, 0); qc.delay(4000, 0, unit="dt"); qc.rx(0.3, 0)
        pm = generate_preset_pass_manager(optimization_level=1, target=tgt, initial_layout=[0],
                                          seed_transpiler=12345)
        base = pm.run(qc)
        try:
            dd = PassManager([ALAPScheduleAnalysis(target=tgt),
                              PadDynamicalDecoupling(target=tgt, dd_sequence=[g.definition.to_gate() for g in seq])])
            out = dd.run(base)
            gl = [(n, p) for n, p in executed_gates(out)]
            # strip the two payload rx(0.3)
            gl = gl[1:-1]
            U0 = executed_U(gl, 0)
            oe, de = order(lambda e: dev(executed_U(gl, e), U0))
            print(f"  {name:10s} executed order {fmt_order(oe)}  (pulses {n_pulses(gl)})")
            rows.append(dict(sequence=name, n_designed=len(ph), basis="fractional+PadDD", opt_level=1,
                             n_executed_pulses=n_pulses(gl), ideal_op_kept="", designed_order="",
                             executed_order=fmt_order(oe), designed_dev_1e2="", executed_dev_1e2=f"{de:.2e}",
                             broken=""))
        except Exception as ex:
            print(f"  {name:10s} PadDynamicalDecoupling failed: {type(ex).__name__}: {ex}"[:160])
    with (OUT / "compiler_dd_audit.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    main()
