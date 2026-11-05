#!/usr/bin/env python3
"""
t2n_pulse_design_v4.py  (rev 2 — corrected after review)

STATUS: diagnostic / guard tooling only. Does NOT yet contain a validated
replacement T4 sequence. See "WHAT STILL NEEDS TO HAPPEN" at the bottom.

--------------------------------------------------------------------------
WHY THE ORIGINAL T4(delta=0) IS AN EXACT NO-OP  (confirmed, not compiler-caused)
--------------------------------------------------------------------------
The driver builds each DD pulse as a phase-shifted pi-pulse:

    R_phi(pi) = Rz(phi) . Rx(pi) . Rz(-phi)

a rotation by pi about axis (cos(phi), sin(phi), 0). The old T2n phase rule
for T4 (n=2) gives phases [0, 0, pi, pi] (mod 2*pi).

Because R_{-n}(pi) = -R_n(pi) (a pi-rotation about axis n and about axis -n
are the same unitary up to global phase), phi=0 and phi=pi are the SAME
physical pulse. [0,0,pi,pi] is therefore four repeats of one pulse:
X^4 = I.

IMPORTANT CORRECTION vs. the first pass of this analysis: this is not a
transpiler artifact. The degeneracy is already present in the abstract
phase list, before any compilation. The QPY inspection (RX angles all
reading '1pi', X-count 0) is IBM Heron's transpiler faithfully exposing an
already-degenerate construction, not destroying a valid one. Any writeup
of this should say "the nominal T4 phase construction is physically
degenerate at delta=0" — not "the compiler collapsed T4."

T8 (n=4) does not have this problem: its phase list already contains pi/2
and 3*pi/2 terms, so its pulses are not all mod-pi degenerate.

--------------------------------------------------------------------------
THE FIRST CANDIDATE FIX WAS ALSO WRONG — RETRACTED
--------------------------------------------------------------------------
An earlier version of this file proposed "t4_axis" = [0, pi/2, pi, 3*pi/2]
as a corrected T4. That is WRONG: at delta=0, pi/2-rotated-axis pulses
[0, pi/2, pi, 3*pi/2] are physically [X, Y, -X, -Y], and -X/-Y are each
identical to X/Y up to global phase. So the sequence reduces, pulse by
pulse, to [X, Y, X, Y] — which is exactly the xy4 condition already in
this experimental design. Verified computationally: the two sequences'
unitaries agree after every single pulse step, to floating-point
precision (~1e-16), not just in the net product. "t4_axis" was not a new,
independently-distinguishable T4 — it was xy4 under a different name,
which would have silently made the T4-vs-XY4 comparison in the paper
circular. It has been removed as a proposed fix (kept below only as a
regression case the guard must catch).

The axis-class guard from the first pass (does the sequence use >=2 pulse
axes mod pi?) is necessary but not sufficient — it does not catch "this
sequence is a relabeling of a DIFFERENT condition already in the design."
This revision adds that check.

--------------------------------------------------------------------------
WHAT THIS FILE NOW DOES
--------------------------------------------------------------------------
  - dd_phases(method): bare / t4 (old, kept only as a known-bad regression
    case) / t8 / xy4, unchanged from the original driver.
  - append_fractional_pi(): unchanged pulse primitive.
  - verify_dd_block(method, delta): refuses a sequence whose pulses are
    all one axis class mod pi (catches the XXXX-collapse bug).
  - sequences_physically_equal(phases_a, phases_b, delta): pulse-by-pulse
    unitary comparison up to global phase. Use this to check any proposed
    new sequence against every OTHER condition already in the design
    before adding it — this is the check that would have caught the
    t4_axis == xy4 mistake immediately.
  - check_condition_set(conditions, delta): runs verify_dd_block on every
    condition AND pairwise sequences_physically_equal across all of them;
    refuses if any two nominally-different conditions turn out to be the
    same physical sequence at that delta.
  - self_test(): demonstrates both failure modes (old t4 -> single-axis
    collapse; the retracted t4_axis -> duplicate-of-xy4) and shows the
    remaining conditions (t8, xy4) pass both checks cleanly.

--------------------------------------------------------------------------
WHAT STILL NEEDS TO HAPPEN
--------------------------------------------------------------------------
This file can tell you when a candidate T4 sequence is degenerate (single
axis, or a relabeling of an existing condition). It cannot yet tell you
what the CORRECT non-degenerate T4 sequence is, because that depends on
the specific T2n/twinned-DD theory the manuscript's theory section
defines (what error term T4 is meant to cancel, what "twin" symmetry
means in that derivation, what order of cancellation is being claimed).
Guessing another phase list ad hoc risks repeating the same mistake in a
new disguise. The next step is to pull the exact defining equations for
T2n/T4 from the theory section (or wherever they were derived) and derive
phases directly from them, then run those phases through
check_condition_set() before anything touches hardware again.
"""

from __future__ import annotations

import itertools
import math
import sys
from typing import Dict, List

import numpy as np
from qiskit import QuantumCircuit
from qiskit.quantum_info import Operator


# ============================================================
# Phase primitive (unchanged from the original driver)
# ============================================================

def append_fractional_pi(qc: QuantumCircuit, qubit: int, phase: float, delta: float = 0.0) -> None:
    """
    Apply R_phi((1+delta)*pi) = Rz(phi) . Rx((1+delta)*pi) . Rz(-phi).
    delta=0 gives an exact pi-pulse about axis (cos(phi), sin(phi), 0).
    """
    theta = (1.0 + delta) * math.pi
    qc.rz(phase, qubit)
    qc.rx(theta, qubit)
    qc.rz(-phase, qubit)


# ============================================================
# Phase sets
# ============================================================

def t2n_phases_old(n: int) -> List[float]:
    """Original T2n phase rule. n=2 -> T4 (degenerate, see header). n=4 -> T8 (fine)."""
    phases = []
    for k in range(1, 2 * n + 1):
        phi = (k - 1) * (n - k) / n * math.pi
        phases.append(phi % (2.0 * math.pi))
    return phases


def dd_phases(method: str) -> List[float]:
    if method == "xy4":
        return [0.0, math.pi / 2.0, 0.0, math.pi / 2.0]

    if method == "t4":
        # KNOWN BAD. Kept only so the guard has a regression case to catch.
        # [0,0,pi,pi] -> single axis class mod pi -> collapses to X^4 = I.
        return t2n_phases_old(2)

    if method == "t4_axis_RETRACTED":
        # KNOWN BAD in a different way. Kept only so the guard has a
        # regression case for "duplicate of an existing condition."
        # [0, pi/2, pi, 3*pi/2] -> physically [X,Y,X,Y] == xy4.
        return [0.0, math.pi / 2.0, math.pi, 3.0 * math.pi / 2.0]

    if method == "t8":
        return t2n_phases_old(4)

    raise ValueError(f"Unknown DD method: {method}")


# ============================================================
# Guard 1: does every pulse share one axis class? (catches XXXX-collapse)
# ============================================================

def single_qubit_unitary(phases: List[float], delta: float = 0.0) -> np.ndarray:
    qc = QuantumCircuit(1)
    for phi in phases:
        append_fractional_pi(qc, 0, phi, delta)
    return np.asarray(Operator(qc).data, dtype=complex)


def _distinct_axis_classes(phases: List[float], tolerance: float = 1e-6) -> List[float]:
    """phi and phi+pi are the same pi-pulse axis up to global phase; cluster mod pi."""
    classes: List[float] = []
    for phi in phases:
        reduced = phi % math.pi
        if reduced > math.pi - tolerance:
            reduced = 0.0
        if not any(abs(reduced - c) < tolerance or abs(reduced - c - math.pi) < tolerance for c in classes):
            classes.append(reduced)
    return classes


def verify_dd_block(method: str, delta: float = 0.0, tolerance: float = 1e-6) -> dict:
    """Refuses a sequence whose pulses are all one axis class mod pi (delta=0 only —
    nonzero delta breaks the degeneracy trivially and is not a meaningful test)."""
    if method == "bare":
        return {"method": method, "delta": delta, "note": "bare has no DD block"}

    phases = dd_phases(method)
    axis_classes = _distinct_axis_classes(phases, tolerance)
    single_axis_only = len(axis_classes) < 2

    report = {
        "method": method,
        "delta": delta,
        "phases_over_pi": [p / math.pi for p in phases],
        "distinct_axis_classes_over_pi": [c / math.pi for c in axis_classes],
        "collapsed_single_axis": single_axis_only,
    }

    if delta == 0.0 and single_axis_only:
        raise RuntimeError(
            f"REFUSED: method={method!r} at delta=0 uses only one physical pulse-axis "
            f"class (phases/pi = {report['phases_over_pi']}). Collapses to X^n = I — "
            f"an exact no-op. Do not submit this to hardware as-is."
        )

    return report


# ============================================================
# Guard 2: is this sequence secretly the same as another condition?
# ============================================================

def sequences_physically_equal(
    phases_a: List[float], phases_b: List[float], delta: float = 0.0, tolerance: float = 1e-6
) -> bool:
    """
    True if the two pulse sequences are the SAME unitary trajectory up to a
    (possibly step-dependent) global phase at every step — i.e. physically
    indistinguishable pulse-by-pulse, not just matching in the net product.
    Sequences of different length are compared up to the shorter length's
    matched prefix only if lengths match; mismatched lengths return False.
    """
    if len(phases_a) != len(phases_b):
        return False

    qc_a, qc_b = QuantumCircuit(1), QuantumCircuit(1)
    for phi_a, phi_b in zip(phases_a, phases_b):
        append_fractional_pi(qc_a, 0, phi_a, delta)
        append_fractional_pi(qc_b, 0, phi_b, delta)
        Ua = np.asarray(Operator(qc_a.copy()).data, dtype=complex)
        Ub = np.asarray(Operator(qc_b.copy()).data, dtype=complex)
        # find global phase from the largest-magnitude entry of Ub
        idx = np.unravel_index(np.argmax(np.abs(Ub)), Ub.shape)
        if abs(Ub[idx]) < 1e-12:
            return False
        g = Ua[idx] / Ub[idx]
        if abs(abs(g) - 1.0) > tolerance:
            return False
        if np.max(np.abs(Ua - g * Ub)) > tolerance:
            return False
    return True


def check_condition_set(conditions: Dict[str, List[float]], delta: float = 0.0) -> None:
    """
    Run both guards across a full set of named conditions (method -> phases).
    Raises on the first problem found: any single condition that collapses
    to one axis class, or any pair of nominally different conditions that
    are secretly the same physical sequence.
    """
    for name, phases in conditions.items():
        axis_classes = _distinct_axis_classes(phases)
        if delta == 0.0 and len(axis_classes) < 2:
            raise RuntimeError(
                f"REFUSED: condition {name!r} collapses to a single pulse-axis class "
                f"at delta=0 (phases/pi={[p/math.pi for p in phases]})."
            )

    for (name_a, phases_a), (name_b, phases_b) in itertools.combinations(conditions.items(), 2):
        if sequences_physically_equal(phases_a, phases_b, delta):
            raise RuntimeError(
                f"REFUSED: conditions {name_a!r} and {name_b!r} are physically the same "
                f"pulse sequence (up to global phase, at every step) at delta={delta}. "
                f"They cannot be treated as independent conditions in the experimental design."
            )


# ============================================================
# Self-test
# ============================================================

def self_test() -> int:
    print("=" * 92)
    print("T2n PULSE DESIGN v4 (rev 2) — SELF TEST")
    print("=" * 92)

    exit_code = 0

    print("\n-- Guard 1: single-axis collapse (per-condition) --")
    for method in ["t4", "t4_axis_RETRACTED", "t8", "xy4"]:
        try:
            report = verify_dd_block(method, delta=0.0)
            print(f"{method:22s} -> OK (axis classes/pi = {report['distinct_axis_classes_over_pi']})")
        except RuntimeError as e:
            expected_bad = method == "t4"
            print(f"{method:22s} -> REFUSED{' (expected)' if expected_bad else ' *** UNEXPECTED ***'}: {e}")
            if not expected_bad:
                exit_code = 1

    print("\n-- Guard 2: duplicate-of-existing-condition check --")
    design = {
        "t4_axis_RETRACTED": dd_phases("t4_axis_RETRACTED"),
        "t8": dd_phases("t8"),
        "xy4": dd_phases("xy4"),
    }
    try:
        check_condition_set(design, delta=0.0)
        print("*** UNEXPECTED ***: check_condition_set did not flag t4_axis_RETRACTED == xy4")
        exit_code = 1
    except RuntimeError as e:
        print(f"REFUSED (expected): {e}")

    print("\n-- Guard 2 on the sequences that are actually fine together --")
    design_ok = {"t8": dd_phases("t8"), "xy4": dd_phases("xy4")}
    try:
        check_condition_set(design_ok, delta=0.0)
        print("OK: t8 and xy4 are both non-degenerate and mutually distinct.")
    except RuntimeError as e:
        print(f"*** UNEXPECTED REFUSAL ***: {e}")
        exit_code = 1

    print()
    if exit_code == 0:
        print("PASS: both known failure modes (single-axis collapse, duplicate-condition) are caught;")
        print("      t8/xy4 correctly pass both checks. No validated replacement T4 exists yet —")
        print("      see 'WHAT STILL NEEDS TO HAPPEN' in the module docstring.")
    else:
        print("FAIL: a guard did not behave as expected. Do not trust this module as-is.")
    return exit_code


if __name__ == "__main__":
    sys.exit(self_test())
