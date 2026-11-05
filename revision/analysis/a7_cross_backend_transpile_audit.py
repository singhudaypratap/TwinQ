#!/usr/bin/env python3
"""Cross-backend / cross-chain / register-size / optimization-level audit of the
exact-pi transpiler rewrite of the DD windows (revision, R3.6). TRANSPILER ONLY:
offline, on qiskit-ibm-runtime fake backends with fractional RX/RZZ added to the
target; no QPU, no account. Hardware behaviour on other devices is NOT tested.

For each case the first 800-ns window after a Trotter step (k = 4) is extracted
on every qubit and its single-qubit operator is evaluated under a common
pulse-area error eps (RX(theta) -> RX(theta(1+eps)), RZ exact).
Outputs: revision/outputs/cross_backend_transpile_audit.{csv,txt}
"""
import csv, importlib.util, math, sys
from pathlib import Path
import numpy as np
from qiskit import QuantumCircuit
from qiskit.circuit import Parameter
from qiskit.circuit.library import RXGate, RZZGate, PauliEvolutionGate
from qiskit.quantum_info import SparsePauliOp
from qiskit.synthesis import LieTrotter
from qiskit.transpiler import InstructionProperties, generate_preset_pass_manager
import qiskit_ibm_runtime.fake_provider as fp

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "revision/outputs"
sys.path.insert(0, str(ROOT / "twinq"))


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


drv = load(ROOT / "twinq/hardware_rq1_rq2_fractional_v2.py", "drv")
pt = load(ROOT / "twinq/hardware_t2n_protected_twin_v1.py", "pt")
pt.patch_driver_for_t6(drv)

CONDS = [("xy4", 0.0), ("t4", 0.0), ("t4", 0.001), ("t8", 0.0), ("t6", 0.0)]
K = 4


def with_fractional(b):
    t = b.target
    th = Parameter("theta")
    if "rx" not in t.operation_names:
        t.add_instruction(RXGate(th), {(q,): InstructionProperties(duration=24e-9, error=3e-4)
                                       for q in range(b.num_qubits)})
    if "rzz" not in t.operation_names:
        twoq = "cz" if "cz" in t.operation_names else "ecr"
        edges = sorted({tuple(sorted(e)) for e in t[twoq].keys()})
        props = {e: InstructionProperties(duration=68e-9, error=3e-3) for e in edges}
        props.update({e[::-1]: InstructionProperties(duration=68e-9, error=3e-3) for e in edges})
        t.add_instruction(RZZGate(th), props)
    return b


def chain_from(b, start, n):
    adj = {}
    for a, c in b.coupling_map.get_edges():
        adj.setdefault(a, set()).add(c); adj.setdefault(c, set()).add(a)
    sol = None
    def dfs(path):
        nonlocal sol
        if sol: return
        if len(path) == n: sol = list(path); return
        for x in sorted(adj.get(path[-1], ())):
            if x not in path: path.append(x); dfs(path); path.pop()
    for s in [start] + sorted(adj):
        dfs([s])
        if sol: return sol


def trotter_step(n):
    """N-qubit mirror of drv.build_trotter_step (same term order and synthesis)."""
    lab = lambda d: "".join(d.get(n - 1 - i, "I") for i in range(n))
    terms = [(lab({i: "Z", i + 1: "Z"}), drv.J) for i in range(n - 1)]
    terms += [(lab({i: "X"}), drv.HX) for i in range(n)]
    terms += [(lab({i: "Z"}), drv.HZ) for i in range(n)]
    ev = PauliEvolutionGate(SparsePauliOp.from_list(terms), time=drv.DT, synthesis=LieTrotter(reps=1, insert_barriers=False))
    return LieTrotter(reps=1, insert_barriers=False).synthesize(ev)


def dd_window(qc, n, backend, rx_dt, method, delta):
    """N-qubit mirror of drv.append_dd_window (same gap arithmetic, two barriers)."""
    phases = drv.dd_phases(method)
    wdt = drv.ns_to_dt(backend, drv.IDLE_WINDOW_NS)
    gaps = drv.distribute_integer(wdt - len(phases) * rx_dt, len(phases) + 1)
    qc.barrier(*range(n))
    for q in range(n): qc.delay(gaps[0], q, unit="dt")
    for i, ph in enumerate(phases):
        for q in range(n): drv.append_fractional_pi(qc, qubit=q, phase=ph, delta=delta)
        for q in range(n): qc.delay(gaps[i + 1], q, unit="dt")
    qc.barrier(*range(n))


def run_case(backend_name, b, chain, opt, rows):
    n = len(chain)
    _, rx_dt = drv.get_rx_duration(b, chain)
    step = drv.build_trotter_step() if n == 4 else trotter_step(n)
    pm = generate_preset_pass_manager(optimization_level=opt, backend=b, initial_layout=chain,
                                      scheduling_method="alap", seed_transpiler=drv.SEED_TRANSPILER)
    for m, d in CONDS:
        qc = QuantumCircuit(n)
        for _ in range(K):
            qc.compose(step, qubits=range(n), inplace=True)
            if n == 4:
                drv.append_dd_window(qc, b, rx_dt, m, d)
            else:
                dd_window(qc, n, b, rx_dt, m, d)
        isa = pm.run(qc)
        win = pt.window_op_lists(isa, chain)[0]
        ref = win[chain[0]]["ops"]
        same = all(win[p]["ops"] == ref for p in chain)
        devs = [pt.dev_from_identity(pt.window_operator(win[p]["ops"], 0.05)) for p in chain]
        d0 = max(pt.dev_from_identity(pt.window_operator(win[p]["ops"], 0.0)) for p in chain)
        rows.append(dict(backend=backend_name, n_qubits=n, chain=" ".join(map(str, chain)), opt_level=opt,
                         condition=f"{m}(d={d:+.3f})", identical_all_qubits=same,
                         ideal_identity=d0 < 1e-9, self_inverting=max(devs) < 1e-9,
                         dev_eps005_max=max(devs), n_rx=sum(1 for o in ref if o[0] == "rx"),
                         ops_first_qubit=" ".join(f"{a}({v / math.pi:+.4f}pi)" for a, v in ref)))


def main():
    heron = ["FakeFez", "FakeMarrakesh", "FakeKingston", "FakeAachen", "FakeTorino",
             "FakeBoston", "FakePittsburgh"]
    eagle = ["FakeSherbrooke"]
    rows = []
    for nm in heron + eagle:
        if not hasattr(fp, nm): continue
        b = with_fractional(getattr(fp, nm)())
        chain = drv.find_linear_chain(b, 4)
        run_case(b.name, b, chain, drv.OPTIMIZATION_LEVEL, rows)
        print("done", b.name, chain)
    fez = with_fractional(fp.FakeFez())
    for start in (40, 100):
        run_case("fake_fez (other chain)", fez, chain_from(fez, start, 4), drv.OPTIMIZATION_LEVEL, rows)
    for n in (6, 8):
        run_case(f"fake_fez (N={n})", fez, chain_from(fez, 0, n), drv.OPTIMIZATION_LEVEL, rows)
    for opt in (0, 1, 2, 3):
        run_case(f"fake_fez (opt {opt})", fez, [0, 1, 2, 3], opt, rows)
    with open(OUT / "cross_backend_transpile_audit.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    # summary
    cases = []
    for r in rows:
        key = (r["backend"], r["n_qubits"], r["chain"], r["opt_level"])
        if key not in cases: cases.append(key)
    lines = ["TRANSPILER-ONLY AUDIT (fake backends + fractional RX/RZZ added; no hardware). "
             "Hardware behaviour on other devices is NOT tested.",
             "Entry = self-inverting under a common pulse-area error (Y/N); '*' = ops differ between qubits;",
             "'!' = not ideal identity.", "",
             f"{'backend':26s} {'N':>2s} {'chain':22s} {'opt':>3s}  " + "  ".join(f"{m}({d:+.3f})" for m, d in CONDS)]
    for key in cases:
        rs = {r["condition"]: r for r in rows if (r["backend"], r["n_qubits"], r["chain"], r["opt_level"]) == key}
        cells = []
        for m, d in CONDS:
            r = rs[f"{m}(d={d:+.3f})"]
            cells.append(("Y" if r["self_inverting"] else "N") + ("" if r["identical_all_qubits"] else "*")
                         + ("" if r["ideal_identity"] else "!"))
        lines.append(f"{key[0]:26s} {key[1]:>2d} {key[2][:22]:22s} {key[3]:>3d}  " + "  ".join(f"{c:>10s}" for c in cells))
    lines.append("")
    lines.append("Executed first-window ops on the first chain qubit, one line per distinct pattern:")
    seen = set()
    for r in rows:
        k = (r["condition"], r["ops_first_qubit"])
        if k in seen: continue
        seen.add(k)
        lines.append(f"  {r['condition']:14s} [{r['backend']}, opt {r['opt_level']}] {r['ops_first_qubit']}")
    txt = "\n".join(lines)
    (OUT / "cross_backend_transpile_audit.txt").write_text(txt + "\n")
    print(txt)


if __name__ == "__main__":
    main()
