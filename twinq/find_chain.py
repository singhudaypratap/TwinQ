#!/usr/bin/env python3
"""Find well-calibrated connected qubit chains on an IBM backend (no QPU time).
usage: python find_chain.py --backend ibm_marrakesh --length 6 [--contains 52,53,54,55]
Needs IBM_QUANTUM_TOKEN and IBM_QUANTUM_INSTANCE in the environment.
Qubits with missing calibration are skipped; filters: T1 > --min-t1-us, readout < --max-ro."""
import argparse, os
from qiskit_ibm_runtime import QiskitRuntimeService
ap = argparse.ArgumentParser()
ap.add_argument("--backend", required=True); ap.add_argument("--length", type=int, default=6)
ap.add_argument("--contains", default=""); ap.add_argument("--min-t1-us", type=float, default=100)
ap.add_argument("--max-ro", type=float, default=0.02); ap.add_argument("--top", type=int, default=8)
a = ap.parse_args()
s = QiskitRuntimeService(channel="ibm_quantum_platform", token=os.environ["IBM_QUANTUM_TOKEN"], instance=os.environ["IBM_QUANTUM_INSTANCE"])
b = s.backend(a.backend, use_fractional_gates=True); p = b.properties()
def cal(q):
    try: return p.t1(q)*1e6, p.readout_error(q), p.gate_error("rx", q)
    except Exception: return None
adj = {}
for x, y in b.coupling_map.get_edges(): adj.setdefault(x, set()).add(y); adj.setdefault(y, set()).add(x)
good = {q for q in adj if (c := cal(q)) and c[0] > a.min_t1_us and c[1] < a.max_ro}
need = {int(x) for x in a.contains.split(",") if x}
found = set()
def dfs(path):
    if len(path) == a.length:
        key = tuple(path) if path[0] < path[-1] else tuple(path[::-1])
        if need <= set(path): found.add(key)
        return
    for n in adj[path[-1]] & good:
        if n not in path: dfs(path + [n])
for q in good: dfs([q])
rows = sorted(found, key=lambda ch: sum(cal(q)[1] for q in ch))
if not rows: print("No chain passes the filters; try --min-t1-us 60 --max-ro 0.03 or drop --contains.")
for ch in rows[:a.top]:
    print(",".join(map(str, ch)), " readout sum=%.3f" % sum(cal(q)[1] for q in ch),
          " T1(us)=", [round(cal(q)[0]) for q in ch], " rx err=", [f"{cal(q)[2]:.1e}" for q in ch])
