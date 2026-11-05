#!/usr/bin/env python3
"""
t2n_family_check_t6.py

Follow-up candidate for the TWINQ T2n study: T6 (n=3), the next member of
the PUBLISHED T2n family (Nedev & Vitanov, "Twinned dynamical decoupling,"
PRL accepted 2026, arXiv:2510.17692) after T4 (n=2) and before T8 (n=4).

CONTEXT (see manuscript v13, Section 3.3 and this project's memory):
T4(delta=0) compiling to an XXXX-equivalent single-axis pulse train is NOT
a bug in the manuscript or its code. It is an intrinsic, correct feature
of the published closed-form phase rule

    phi_k = (k-1)(n-k)/n * pi,   k = 1..2n            (paper eq. 6 / manuscript eq. 4)

at n=2: phi = [0, 0, pi, pi] -> pulses X, X, -X, -X, all one physical axis
up to global phase. The manuscript already states this plainly and is not
claiming otherwise. There is no "genuinely axis-alternating T4" hiding
inside this theory to recover — n=2 is structurally degenerate at exact
pi by construction, which is exactly why the twin-cancellation mechanism
only becomes visible once delta is perturbed away from exact pi (a pi and
a (pi + pi)-shifted pulse ARE physically identical only at theta = pi
exactly; the same phase shift on a (1+delta)*pi pulse, delta != 0, is not
degenerate, which is the whole point of the theory's pulse-area-error
cancellation).

WHAT IS a legitimate, theory-faithful next step: the SAME closed-form rule
at n=3 gives T6 (6 pulses), which is NOT degenerate at delta=0 -- its base
half alone already touches two rotation axes. This script verifies that
computationally and checks T6 is not a relabeling of any condition already
in the manuscript's design (Bare, XY4, T4, T8), so it could be added as a
genuine new T2n family member in a follow-up hardware run.

This script draws no conclusion beyond "T6 passes the same two guards used
throughout this project" -- it does not claim T6 will behave any
particular way on hardware, and does not replace reading more of the
Nedev-Vitanov paper if a full follow-up study is planned.
"""

from __future__ import annotations

import math
from typing import Dict, List

import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import Operator


def t2n_phases(n: int) -> List[float]:
    """Published T2n closed-form rule (paper eq. 6 = manuscript eq. 4)."""
    phases = []
    for k in range(1, 2 * n + 1):
        phi = (k - 1) * (n - k) / n * math.pi
        phases.append(phi % (2.0 * math.pi))
    return phases


def append_fractional_pi(qc: QuantumCircuit, qubit: int, phase: float, delta: float = 0.0) -> None:
    theta = (1.0 + delta) * math.pi
    qc.rz(phase, qubit)
    qc.rx(theta, qubit)
    qc.rz(-phase, qubit)


def dd_phases(method: str) -> List[float]:
    if method == "xy4":
        return [0.0, math.pi / 2.0, 0.0, math.pi / 2.0]
    if method == "t4":
        return t2n_phases(2)
    if method == "t6":
        return t2n_phases(3)   # candidate follow-up condition
    if method == "t8":
        return t2n_phases(4)
    raise ValueError(f"Unknown method: {method}")


def single_qubit_unitary(phases: List[float], delta: float = 0.0) -> np.ndarray:
    qc = QuantumCircuit(1)
    for phi in phases:
        append_fractional_pi(qc, 0, phi, delta)
    return np.asarray(Operator(qc).data, dtype=complex)


def distinct_axis_classes(phases: List[float], tolerance: float = 1e-6) -> List[float]:
    classes: List[float] = []
    for phi in phases:
        reduced = phi % math.pi
        if reduced > math.pi - tolerance:
            reduced = 0.0
        if not any(abs(reduced - c) < tolerance or abs(reduced - c - math.pi) < tolerance for c in classes):
            classes.append(reduced)
    return classes


def sequences_physically_equal(phases_a, phases_b, delta=0.0, tolerance=1e-6) -> bool:
    if len(phases_a) != len(phases_b):
        return False
    qc_a, qc_b = QuantumCircuit(1), QuantumCircuit(1)
    for phi_a, phi_b in zip(phases_a, phases_b):
        append_fractional_pi(qc_a, 0, phi_a, delta)
        append_fractional_pi(qc_b, 0, phi_b, delta)
        Ua = np.asarray(Operator(qc_a.copy()).data, dtype=complex)
        Ub = np.asarray(Operator(qc_b.copy()).data, dtype=complex)
        idx = np.unravel_index(np.argmax(np.abs(Ub)), Ub.shape)
        if abs(Ub[idx]) < 1e-12:
            return False
        g = Ua[idx] / Ub[idx]
        if abs(abs(g) - 1.0) > tolerance or np.max(np.abs(Ua - g * Ub)) > tolerance:
            return False
    return True


def main():
    print("=" * 92)
    print("T2n FAMILY CHECK: is T6 (n=3) a legitimate, non-degenerate follow-up condition?")
    print("=" * 92)

    conditions: Dict[str, List[float]] = {
        "t4": dd_phases("t4"),
        "t6": dd_phases("t6"),
        "t8": dd_phases("t8"),
        "xy4": dd_phases("xy4"),
    }

    print("\n-- Phases (units of pi) --")
    for name, phases in conditions.items():
        print(f"{name:6s} {[round(p/math.pi,4) for p in phases]}")

    print("\n-- Guard 1: axis-class diversity at delta=0 --")
    for name, phases in conditions.items():
        axes = distinct_axis_classes(phases)
        collapsed = len(axes) < 2
        tag = "COLLAPSES (single axis)" if collapsed else "OK (>=2 axes)"
        print(f"{name:6s} axis_classes/pi={str([round(a/math.pi,4) for a in axes]):22} -> {tag}")

    print("\n-- Net block unitary at delta=0 (should be ~identity up to global phase, for all) --")
    for name, phases in conditions.items():
        U = single_qubit_unitary(phases, 0.0)
        g = U[0, 0]
        is_id = bool(abs(abs(g) - 1.0) < 1e-6 and np.max(np.abs(U - g * np.eye(2))) < 1e-6)
        print(f"{name:6s} net_identity_up_to_phase={is_id}")

    print("\n-- Guard 2: pairwise distinctness (is T6 secretly equal to an existing condition?) --")
    names = list(conditions.keys())
    any_dup = False
    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            a, b = names[i], names[j]
            eq = sequences_physically_equal(conditions[a], conditions[b], delta=0.0)
            if eq:
                any_dup = True
            print(f"{a:6s} vs {b:6s} -> {'SAME SEQUENCE (problem)' if eq else 'distinct'}")

    print()
    if not any_dup and len(distinct_axis_classes(conditions['t6'])) >= 2:
        print("RESULT: T6 (n=3) is non-degenerate at delta=0 and physically distinct from t4/t8/xy4.")
        print("        It is a legitimate next member of the published T2n family to test as a new")
        print("        hardware condition, derived from the SAME closed-form rule already in the paper —")
        print("        nothing invented or off-theory.")
    else:
        print("RESULT: problem found — do not use T6 as proposed.")


if __name__ == "__main__":
    main()
