#!/usr/bin/env python3
"""Reviewer R1.2/R1.3/R2.1/R2.2: tabulate the gates actually present in the
first complete 800-ns window of every condition in every archived QPY file.

Reads only archived, already-transpiled circuits (no hardware access).
Output: revision/outputs/compiled_window_table.csv
"""
import csv, math, sys
from pathlib import Path
from qiskit import qpy

ROOT = Path(__file__).resolve().parents[2]
QPYS = {
    "Runs1-3 (main)": ROOT / "twin/hardware_rq1_rq2_fractional_circuits.qpy",
    "rep01_2048shots file": ROOT / "twinq/hardware_rq1_rq2_fractional_rep01_ibm_fez_2048shots_circuits.qpy",
    "Run 4": ROOT / "twinq/hardware_rq1_rq2_fractional_rep04_ibm_fez_2048shots_circuits.qpy",
    "Rep05": ROOT / "twinq/hardware_t2n_rep05_ibm_fez_2048shots_mechdiag_v3_circuits.qpy",
    "Rep06": ROOT / "twinq/hardware_t2n_rep06_ibm_fez_2048shots_mechdiag_v3_circuits.qpy",
}

def fmt(v):
    v = float(v); p = v / math.pi
    return f"{p:+.4f}pi"

def window_ops(circ, q):
    bars = [i for i, it in enumerate(circ.data) if it.operation.name == "barrier"]
    s, e = bars[0], bars[1]
    out = []
    for it in circ.data[s + 1:e]:
        idx = [circ.find_bit(b).index for b in it.qubits]
        if q in idx and it.operation.name != "delay":
            out.append(it.operation.name + ("(" + ",".join(fmt(p) for p in it.operation.params) + ")" if it.operation.params else ""))
        elif q in idx:
            out.append(f"d{int(float(it.operation.params[0]))}")
    return out

rows = []
for label, path in QPYS.items():
    if not path.exists():
        print("missing", path); continue
    circs = list(qpy.load(open(path, "rb")))
    seen = set()
    for c in circs:
        # condition key from circuit name, e.g. mech_t4_d-0.200_k4 or similar
        name = c.name
        key = name.rsplit("_k", 1)[0] if "_k" in name else name
        if key in seen:
            continue
        seen.add(key)
        ops_q = {q: window_ops(c, q) for q in range(4)}
        same = all(ops_q[q] == ops_q[0] for q in range(4))
        pulses = [o for o in ops_q[0] if not o.startswith("d")]
        gaps = [o[1:] for o in ops_q[0] if o.startswith("d")]
        rows.append(dict(dataset=label, circuit_key=key, pulses_q0=" ".join(pulses),
                         gaps_dt=",".join(gaps), identical_on_all_4_qubits=same,
                         n_pulse_ops=len(pulses)))
out = ROOT / "revision/outputs/compiled_window_table.csv"
with open(out, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
for r in rows:
    print(f"{r['dataset']:18s} {r['circuit_key']:28s} gaps={r['gaps_dt']:28s} {r['pulses_q0']}  all4={r['identical_on_all_4_qubits']}")
