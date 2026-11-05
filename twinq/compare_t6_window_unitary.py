#!/usr/bin/env python3
"""
compare_t6_window_unitary.py

Closes the loop opened by the QPY text-dump check: does the COMPILED T6
window actually implement the unitary the phase-list math predicted, or
did the transpiler's virtual-Z fusion (visible in the check output as
just 2 rz ops instead of the naively-expected 8) change something?

Rather than hand-parsing gate counts, this computes the exact unitary of
the compiled q0 sub-circuit inside the first preservation window and
compares it -- up to global phase -- against the ideal T6 block computed
independently from the same closed-form phase rule already used
elsewhere in this project (never trusting the compiled circuit as its
own ground truth). Does this for t4, t6, t8 for cross-checking against
the already-established T4 result (should reproduce "collapses to
identity, single axis" for t4, and "non-degenerate" for t6/t8).

Usage (run on the server, needs qiskit + the QPY file):
    python compare_t6_window_unitary.py <file.qpy>
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np
from qiskit import qpy, QuantumCircuit
from qiskit.quantum_info import Operator


def t2n_phases(n: int):
    phases = []
    for k in range(1, 2 * n + 1):
        phi = (k - 1) * (n - k) / n * math.pi
        phases.append(phi % (2.0 * math.pi))
    return phases


def ideal_phases(method: str):
    if method == "xy4":
        return [0.0, math.pi / 2.0, 0.0, math.pi / 2.0]
    if method == "t4":
        return t2n_phases(2)
    if method == "t6":
        return t2n_phases(3)
    if method == "t8":
        return t2n_phases(4)
    raise ValueError(method)


def ideal_block_unitary(method: str, delta: float = 0.0) -> np.ndarray:
    """Ground truth: build the block from the phase rule directly, independent
    of anything read from a compiled circuit."""
    qc = QuantumCircuit(1)
    theta = (1.0 + delta) * math.pi
    for phi in ideal_phases(method):
        qc.rz(phi, 0)
        qc.rx(theta, 0)
        qc.rz(-phi, 0)
    return np.asarray(Operator(qc).data, dtype=complex)


def load(path: Path):
    with path.open("rb") as f:
        return list(qpy.load(f))


def first_window_q0_unitary(circuit) -> np.ndarray:
    """Same window-finding logic as check_t2n_qpy_window_sequences.py:
    q0 ops strictly between the first two barriers, replayed as a 1-qubit
    circuit (delays dropped -- they don't affect the unitary)."""
    barrier_indices = [i for i, item in enumerate(circuit.data) if item.operation.name == "barrier"]
    if len(barrier_indices) < 2:
        raise RuntimeError(f"{circuit.name}: fewer than two barriers.")
    start, end = barrier_indices[0], barrier_indices[1]

    qc = QuantumCircuit(1)
    for i in range(start + 1, end):
        item = circuit.data[i]
        op = item.operation
        q_indices = [circuit.find_bit(q).index for q in item.qubits]
        if 0 not in q_indices:
            continue
        if op.name == "delay":
            continue
        if op.name == "rz":
            qc.rz(float(op.params[0]), 0)
        elif op.name == "rx":
            qc.rx(float(op.params[0]), 0)
        else:
            raise RuntimeError(f"Unexpected op {op.name} on q0 inside window -- extend this script.")
    return np.asarray(Operator(qc).data, dtype=complex)


def compare_up_to_global_phase(U_compiled: np.ndarray, U_ideal: np.ndarray, tol: float = 1e-6):
    idx = np.unravel_index(np.argmax(np.abs(U_ideal)), U_ideal.shape)
    if abs(U_ideal[idx]) < 1e-12:
        return False, None
    g = U_compiled[idx] / U_ideal[idx]
    ok = abs(abs(g) - 1.0) < tol and np.max(np.abs(U_compiled - g * U_ideal)) < tol
    return ok, g


def condition_key(c):
    m = str((c.metadata or {}).get("method", "UNKNOWN"))
    d = float((c.metadata or {}).get("delta", 0.0))
    return m, d


def main():
    if len(sys.argv) != 2:
        print("Usage: python compare_t6_window_unitary.py <file.qpy>")
        sys.exit(2)

    path = Path(sys.argv[1])
    circuits = load(path)

    from collections import defaultdict
    candidates = defaultdict(list)
    for c in circuits:
        candidates[condition_key(c)].append(c)

    print("=" * 92)
    print("COMPILED-WINDOW vs IDEAL-PHASE-RULE UNITARY COMPARISON (delta=0 conditions)")
    print("=" * 92)

    for method in ["t4", "t6", "t8", "xy4"]:
        key = (method, 0.0)
        if key not in candidates:
            print(f"{method:6s}  -- not present in this QPY, skipping")
            continue
        c = sorted(candidates[key], key=lambda c: int((c.metadata or {}).get("step", 1e9)))[0]

        U_compiled = first_window_q0_unitary(c)
        U_ideal = ideal_block_unitary(method, delta=0.0)

        ok, g = compare_up_to_global_phase(U_compiled, U_ideal)

        g_is_identity = bool(
            abs(abs(U_compiled[0, 0]) - 1.0) < 1e-6
            and np.max(np.abs(U_compiled - U_compiled[0, 0] * np.eye(2))) < 1e-6
        )

        print(f"\n{method} (delta=0), circuit={c.name}")
        print(f"  compiled window net unitary ~ identity up to global phase: {g_is_identity}")
        print(f"  compiled window MATCHES independently-derived ideal T-block "
              f"(up to global phase): {ok}" + (f"  [global phase factor {g:.4f}]" if ok else ""))
        if not ok:
            print("  compiled U:\n", np.round(U_compiled, 4))
            print("  ideal U:\n", np.round(U_ideal, 4))
            print("  >>> MISMATCH: the compiled circuit does NOT implement the intended block.")
            print("      Do not trust this condition's physical interpretation without investigating.")

    print()
    print("Interpretation: 'net unitary ~ identity' is EXPECTED and fine for every DD block")
    print("(that's the point of a returning echo sequence) -- it is NOT itself a red flag.")
    print("The number that matters is 'MATCHES independently-derived ideal T-block': True means")
    print("the transpiler's optimizations (virtual-Z fusion, gate count reduction, etc.) preserved")
    print("the exact intended physical operation despite looking different in the raw gate dump.")
    print("False would mean something real changed during compilation and needs investigating")
    print("before trusting any physical interpretation built on the compiled circuit.")


if __name__ == "__main__":
    main()
