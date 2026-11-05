#!/usr/bin/env python3
"""
check_t2n_qpy_window_sequences.py

Read a prepared T2n mechanism-diagnostic QPY and inspect the first complete
800-ns preservation window for one representative circuit of each condition.

Purpose:
  - Detect exact-pi T4 collapsing to an XXXX/CCCC-style sequence.
  - Verify that T4(+/-delta) retain sign/axis structure.
  - Show the actual transpiled q0 operations inside one DD window.
  - Never submit to IBM.

Usage:
  python check_t2n_qpy_window_sequences.py \
      hardware_t2n_rep05_ibm_fez_2048shots_mechdiag_b3_circuits.qpy
"""

from __future__ import annotations

import math
import sys
from collections import defaultdict
from pathlib import Path

from qiskit import qpy


def fmt_param(x):
    try:
        v = float(x)
    except Exception:
        return str(x)
    if abs(v) < 1e-12:
        return "0"
    p = v / math.pi
    if abs(p - round(p)) < 1e-10:
        return f"{int(round(p))}π"
    if abs(p * 2 - round(p * 2)) < 1e-10:
        return f"{round(p*2)/2:g}π"
    return f"{v:.12g}"


def load(path: Path):
    with path.open("rb") as f:
        return list(qpy.load(f))


def first_window_ops(circuit, qubit_index=0):
    """Return q0 operations strictly between the first two barriers."""
    barrier_indices = [
        i for i, item in enumerate(circuit.data)
        if item.operation.name == "barrier"
    ]

    if len(barrier_indices) < 2:
        raise RuntimeError(
            f"{circuit.name}: fewer than two barriers; "
            "cannot identify a complete DD window."
        )

    start = barrier_indices[0]
    end = barrier_indices[1]

    ops = []
    for i in range(start + 1, end):
        item = circuit.data[i]
        op = item.operation

        # q0 participation?
        q_indices = [
            circuit.find_bit(q).index
            for q in item.qubits
        ]
        if qubit_index not in q_indices:
            continue

        params = [fmt_param(p) for p in op.params]
        ops.append((op.name, params, i, q_indices))

    return ops


def condition_key(c):
    m = str((c.metadata or {}).get("method", "UNKNOWN"))
    d = float((c.metadata or {}).get("delta", 0.0))
    return m, d


def main():
    if len(sys.argv) != 2:
        print("Usage: python check_t2n_qpy_window_sequences.py <file.qpy>")
        sys.exit(2)

    path = Path(sys.argv[1])
    if not path.exists():
        raise FileNotFoundError(path)

    circuits = load(path)

    print("=" * 100)
    print("T2n QPY FIRST-WINDOW COMPILED SEQUENCE CHECK")
    print("=" * 100)
    print("QPY:", path)
    print("Circuits:", len(circuits))
    print()

    # One representative circuit per (method, delta), preferably step=4.
    candidates = defaultdict(list)
    for c in circuits:
        meta = dict(c.metadata or {})
        key = condition_key(c)
        candidates[key].append(c)

    for key in sorted(candidates, key=lambda x: (x[0], x[1])):
        group = sorted(
            candidates[key],
            key=lambda c: (
                int((c.metadata or {}).get("step", 10**9)),
                int((c.metadata or {}).get("block", 0)),
                int((c.metadata or {}).get("interleave_index", 10**9)),
            ),
        )
        c = group[0]
        meta = dict(c.metadata or {})

        print()
        print("-" * 100)
        print(
            f"CONDITION: method={key[0]}  delta={key[1]:+.6f}  "
            f"circuit={c.name}"
        )
        print(
            f"step={meta.get('step')}  time={meta.get('time')}  "
            f"block={meta.get('block')}"
        )
        print(
            "All ops:",
            dict(c.count_ops())
        )

        ops = first_window_ops(c, 0)

        print("Qubit-0 operations in FIRST complete preservation window:")
        if not ops:
            print("  <none>")
            continue

        for op_name, params, index, q_indices in ops:
            print(
                f"  data[{index:04d}] "
                f"{op_name:>6s} "
                f"params={params} "
                f"qubits={q_indices}"
            )

        rx_angles = []
        x_count = 0
        rz_angles = []

        for name, params, _, _ in ops:
            if name == "rx" and params:
                rx_angles.append(params[0])
            elif name == "x":
                x_count += 1
            elif name == "rz" and params:
                rz_angles.append(params[0])

        print("SUMMARY q0:")
        print("  RX angles:", rx_angles)
        print("  X count  :", x_count)
        print("  RZ angles:", rz_angles)

        if key == ("t4", 0.0):
            if x_count >= 4 and not rx_angles:
                print("  >>> WARNING: T4(delta=0) looks XXXX-compiled.")
            else:
                print("  >>> T4(delta=0) retains non-X structure.")

        if key[0] == "t4" and abs(key[1]) > 1e-15:
            if rx_angles:
                print("  >>> Nonzero-delta T4 retains native RX structure.")
            else:
                print("  >>> WARNING: nonzero-delta T4 lost RX structure.")

        if key[0] == "t8":
            if rx_angles or rz_angles:
                print("  >>> T8 retains explicit axis/frame structure.")
            else:
                print("  >>> WARNING: T8 reduced to discrete structure.")

    print()
    print("=" * 100)
    print("INTERPRETATION GUIDE")
    print("=" * 100)
    print("Desired exact-pi T4 twin signature:")
    print("  the q0 window must retain distinguishable sign/axis information")
    print("  between the first two and last two π rotations.")
    print()
    print("If T4(delta=0) shows four X operations / no signed RX structure,")
    print("the current QPY does NOT isolate the intended twin from XXXX.")
    print()
    print("If that occurs, add a tiny non-Clifford T4 condition, e.g. delta=+/-0.001,")
    print("or use another construction that demonstrably survives transpilation.")
    print("Do not label XXXX-compiled T4 as the ideal twin sequence.")
    print("=" * 100)


if __name__ == "__main__":
    main()

