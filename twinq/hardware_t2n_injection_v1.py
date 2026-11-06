#!/usr/bin/env python3
"""
hardware_t2n_injection_v1.py

Controlled coherent-error injection, compiler setting and larger register
(revision R1, IEEE Access Access-2026-49798). One EstimatorV2 job:

Part A, N = 4 chain (18 observables), trajectory steps 8, 16, 24, 32, 40:
   A1 bare                        A2 xy4 compiled (opt level 1)
   A3 t4 compiled, delta = 0      (XXXX, residual RX(4*pi*eps) per window)
   A4 t4 protected                (designed twin, self-inverting)
   A5-A7 same-sign injection      four identical RX((1+eta)pi) per window,
                                  executed as RX(-(1-eta)pi) (same unitary up to
                                  global phase; |angle| <= pi). Ideal residual per
                                  window: RX(4*pi*eta); with a pulse-area error
                                  eps it becomes ~RX(4*pi*(eta - eps)).
                                  eta = 0.005, 0.010, 0.020
   A8-A9 twin injection           (+,+,-,-) with magnitude (1-eta)pi: identity
                                  for any eta (control). eta = 0.010, 0.020
   A10 t4 at optimization level 0  A11 t8 at optimization level 0
Part B, N = 6 chain (33 observables): bare, xy4 compiled, t4 compiled, t4 protected
Part C, pulse trains on the N = 4 chain: RX(pi)^N and twin, N = 0, 32, ..., 160

Circuits are built and transpiled exactly as in hardware_t2n_protected_twin_v1.py
(same driver, same pass manager settings); substituted windows keep pulse count,
pulse duration and delays, are re-scheduled and re-verified at 800 ns, and every
window is audited algebraically before anything is written.

DESIGN "gapfill" (--design gapfill; second-device gap-filling run, default chains
for ibm_marrakesh: N=4 52,53,54,55 and N=6 51,52,53,54,55,59, both validated
against the live coupling map; file tag injection_v1_gapfill):
  N=4: bare, xy4, t4/t8/t6 compiled, t4/t8/t6 protected, t8 inject_protected
       (designed T8 phases with under-rotated pulses (1-0.02)pi; self-inverting)
  N=6: bare, xy4, t6/t8 compiled, t6/t8 protected
  pulse trains (12) and the full 2^4 readout calibration (16) on the N=4 chain.

USAGE (from twinq/, with IBM_QUANTUM_TOKEN and IBM_QUANTUM_INSTANCE exported)
  python hardware_t2n_injection_v1.py --prepare --replicate 14 [--backend ibm_fez] [--chain 0,1,2,3] [--chain6 0,1,2,3,4,5]
  python hardware_t2n_injection_v1.py --submit  --replicate 14 [same options]
  python hardware_t2n_injection_v1.py --recover <JOB_ID> --replicate 14 [same options]
  python hardware_t2n_injection_v1.py --prepare --fake-backend --replicate 99   # offline dry run
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import math
import random
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
PROTOCOL = "injection_v1"
DEFAULT_SEED = 20261107
STEPS = [8, 16, 24, 32, 40]
EPS_TRAIN_N = [0, 32, 64, 96, 128, 160]
ETAS_SAME = [0.005, 0.010, 0.020]
ETAS_TWIN = [0.010, 0.020]

DESIGN = "full"
QPU_S_PER_CIRCUIT = 1.59
GAPFILL_CHAIN4 = "52,53,54,55"
GAPFILL_CHAIN6 = "51,52,53,54,55,59"     # extends 52-55 at both ends on ibm_marrakesh / FakeMarrakesh
GAPFILL_ETA = 0.02

CONDITIONS = (
    [{"part": "A", "n": 4, "method": "bare", "variant": "compiled", "eta": 0.0, "opt": 1},
     {"part": "A", "n": 4, "method": "xy4", "variant": "compiled", "eta": 0.0, "opt": 1},
     {"part": "A", "n": 4, "method": "t4", "variant": "compiled", "eta": 0.0, "opt": 1},
     {"part": "A", "n": 4, "method": "t4", "variant": "protected", "eta": 0.0, "opt": 1}]
    + [{"part": "A", "n": 4, "method": "t4", "variant": "inject_same", "eta": e, "opt": 1} for e in ETAS_SAME]
    + [{"part": "A", "n": 4, "method": "t4", "variant": "inject_twin", "eta": e, "opt": 1} for e in ETAS_TWIN]
    + [{"part": "A", "n": 4, "method": "t4", "variant": "opt0", "eta": 0.0, "opt": 0},
       {"part": "A", "n": 4, "method": "t8", "variant": "opt0", "eta": 0.0, "opt": 0}]
    + [{"part": "B", "n": 6, "method": m, "variant": v, "eta": 0.0, "opt": 1}
       for m, v in (("bare", "compiled"), ("xy4", "compiled"), ("t4", "compiled"), ("t4", "protected"))]
)


GAPFILL_CONDITIONS = (
    [{"part": "A", "n": 4, "method": m, "variant": v, "eta": 0.0, "opt": 1}
     for m, v in (("bare", "compiled"), ("xy4", "compiled"), ("t4", "compiled"), ("t4", "protected"),
                  ("t8", "compiled"), ("t8", "protected"), ("t6", "compiled"), ("t6", "protected"))]
    + [{"part": "A", "n": 4, "method": "t8", "variant": "inject_protected", "eta": GAPFILL_ETA, "opt": 1}]
    + [{"part": "B", "n": 6, "method": m, "variant": v, "eta": 0.0, "opt": 1}
       for m, v in (("bare", "compiled"), ("xy4", "compiled"), ("t6", "compiled"), ("t6", "protected"),
                    ("t8", "compiled"), ("t8", "protected"))]
)


def apply_design(design):
    """Select the condition set; 'full' leaves every global exactly as before."""
    global CONDITIONS, PROTOCOL, DESIGN, QPU_S_PER_CIRCUIT
    DESIGN = design
    if design == "gapfill":
        CONDITIONS = GAPFILL_CONDITIONS
        PROTOCOL = "injection_v1_gapfill"
        QPU_S_PER_CIRCUIT = 1.76          # Rep14: 153 s / 87 circuits


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


PT = load(HERE / "hardware_t2n_protected_twin_v1.py", "t2n_protected_twin")   # reused helpers only


def ckey(c):
    return f"N{c['n']}:{c['method']}:{c['variant']}:eta={c['eta']:+.4f}"


def names(backend, rep, shots):
    tag = f"rep{rep}_{backend}_{shots}shots_{PROTOCOL}"
    return {k: Path(f"hardware_t2n_{tag}_{v}") for k, v in {
        "manifest": "manifest.json", "qpy": "circuits.qpy", "target_ref4": "target_ideal_reference_N4.json",
        "target_ref6": "target_ideal_reference_N6.json", "schedule": "schedule_check.csv",
        "window_audit": "window_audit.csv", "order": "interleave_order.json",
        "calibration": "calibration_snapshot.json", "result_csv": "results.csv",
        "result_json": "results.json", "job_id": "job_id.txt", "audit": "audit.txt"}.items()}


# ---------------------------------------------------------------------------
# N-qubit building blocks (mirror of the driver for N != 4)
# ---------------------------------------------------------------------------
def trotter_step(module, n):
    from qiskit.circuit.library import PauliEvolutionGate
    from qiskit.quantum_info import SparsePauliOp
    from qiskit.synthesis import LieTrotter
    if n == 4:
        return module.build_trotter_step()
    lab = lambda d: "".join(d.get(n - 1 - i, "I") for i in range(n))
    terms = [(lab({i: "Z", i + 1: "Z"}), module.J) for i in range(n - 1)]
    terms += [(lab({i: "X"}), module.HX) for i in range(n)]
    terms += [(lab({i: "Z"}), module.HZ) for i in range(n)]
    ev = PauliEvolutionGate(SparsePauliOp.from_list(terms), time=module.DT,
                            synthesis=LieTrotter(reps=1, insert_barriers=False))
    return LieTrotter(reps=1, insert_barriers=False).synthesize(ev)


def bare_window(module, qc, n, backend):
    if n == 4:
        return module.append_bare_window(qc, backend)
    wdt = module.ns_to_dt(backend, module.IDLE_WINDOW_NS)
    qc.barrier(*range(n))
    for q in range(n):
        qc.delay(wdt, q, unit="dt")
    qc.barrier(*range(n))


def dd_window(module, qc, n, backend, rx_dt, method, delta):
    if n == 4:
        return module.append_dd_window(qc, backend, rx_dt, method, delta)
    phases = module.dd_phases(method)
    wdt = module.ns_to_dt(backend, module.IDLE_WINDOW_NS)
    gaps = module.distribute_integer(wdt - len(phases) * rx_dt, len(phases) + 1)
    qc.barrier(*range(n))
    for q in range(n):
        qc.delay(gaps[0], q, unit="dt")
    for i, ph in enumerate(phases):
        for q in range(n):
            module.append_fractional_pi(qc, qubit=q, phase=ph, delta=delta)
        for q in range(n):
            qc.delay(gaps[i + 1], q, unit="dt")
    qc.barrier(*range(n))


def catalog(n):
    """(labels, names): X_i, Y_i, Z_i, then ZZ for all pairs (NN pairs first)."""
    lab = lambda d: "".join(d.get(n - 1 - i, "I") for i in range(n))
    if n == 4:
        pairs = [(0, 1), (1, 2), (2, 3), (0, 2), (1, 3), (0, 3)]     # identical to Rep05-Rep13
    else:
        nn = [(i, i + 1) for i in range(n - 1)]
        pairs = nn + [(i, j) for i in range(n) for j in range(i + 2, n)]
    labels, nms = [], []
    for P in "XYZ":
        for i in range(n):
            labels.append(lab({i: P}))
            nms.append(f"{P}{i}")
    for i, j in pairs:
        labels.append(lab({i: "Z", j: "Z"}))
        nms.append(f"ZZ{i}{j}")
    return labels, nms


def target_reference(module, n, steps):
    from qiskit.quantum_info import SparsePauliOp, Statevector
    step = trotter_step(module, n)
    labels, nms = catalog(n)
    ops = [SparsePauliOp.from_list([(l, 1.0)]) for l in labels]
    st = Statevector.from_label("0" * n)
    out = {}
    for k in range(1, max(steps) + 1):
        st = st.evolve(step)
        if k in steps:
            out[str(k)] = {"step": k, "time": k * module.DT,
                           "observables": {nm: float(np.real(st.expectation_value(o))) for nm, o in zip(nms, ops)}}
    return out


def window_substitute(isa, chain, pulses):
    """Replace the RX/RZ ops of every window by `pulses` (list of op lists per pulse)."""
    new = isa.copy_empty_like()
    nbar, pidx = 0, {p: 0 for p in chain}
    for it in isa.data:
        name = it.operation.name
        q0 = isa.find_bit(it.qubits[0]).index if it.qubits else None
        if name == "barrier":
            nbar += 1
            if nbar % 2 == 1:
                pidx = {p: 0 for p in chain}
            elif any(v != len(pulses) for v in pidx.values()):
                raise RuntimeError(f"{isa.name}: pulse count mismatch")
            new.append(it.operation, it.qubits, it.clbits)
            continue
        if nbar % 2 == 1 and name in ("rx", "rz") and q0 in pidx:
            if name == "rz":
                continue
            k = pidx[q0]
            for g, a in pulses[k]:
                (new.rx if g == "rx" else new.rz)(a, it.qubits[0])
            pidx[q0] = k + 1
            continue
        new.append(it.operation, it.qubits, it.clbits)
    return new


def residual(ops, eps):
    U = PT.window_operator(ops, eps)
    tr = np.trace(U)
    V = U / (tr / abs(tr))
    X = np.array([[0, 1], [1, 0]], complex)
    Y = np.array([[0, -1j], [1j, 0]])
    Z = np.diag([1.0, -1.0]).astype(complex)
    v = np.array([-np.imag(np.trace(V @ P)) / 2 for P in (X, Y, Z)])
    return float(2 * math.asin(min(1.0, np.linalg.norm(v)))), v


def audit(isa, chain, cond, base=None):
    rows = []
    wins = PT.window_op_lists(isa, chain)
    bw = PT.window_op_lists(base, chain) if base is not None else None
    for w_i, win in enumerate(wins):
        ref = win[chain[0]]["ops"]
        for p in chain:
            if win[p]["ops"] != ref:
                raise RuntimeError(f"{isa.name}: window {w_i} differs between qubits")
            if bw is not None and win[p]["delays"] != bw[w_i][p]["delays"]:
                raise RuntimeError(f"{isa.name}: window {w_i} delays changed")
        d0 = PT.dev_from_identity(PT.window_operator(ref, 0.0))
        d05 = PT.dev_from_identity(PT.window_operator(ref, 0.05))
        var, m = cond["variant"], cond["method"]
        if var == "inject_same":
            ang, v = residual(ref, 0.0)
            want = 4 * math.pi * cond["eta"]
            if abs(ang - want) > 1e-9 or abs(abs(v[0]) / max(np.linalg.norm(v), 1e-15) - 1) > 1e-9:
                raise RuntimeError(f"{isa.name}: injected residual {ang:.6f} rad, axis {v}, expected X rotation {want:.6f}")
        elif m != "bare" and d0 > 1e-9:
            raise RuntimeError(f"{isa.name}: window {w_i} not identity for ideal pulses ({d0:.2e})")
        if var in ("protected", "inject_twin", "opt0", "inject_protected") and d05 > 1e-9:
            raise RuntimeError(f"{isa.name}: {var} window {w_i} not self-inverting ({d05:.2e})")
        if var == "compiled" and m == "t4" and d05 < 1e-3:
            raise RuntimeError(f"{isa.name}: compiled T4 unexpectedly self-inverting")
        if DESIGN == "gapfill" and var == "compiled" and m in ("t8", "t6") and d05 < 1e-3:
            raise RuntimeError(f"{isa.name}: compiled {m.upper()} unexpectedly self-inverting")
        if w_i == 0:
            ang, v = residual(ref, 0.0)
            rows.append({"circuit": isa.name, "condition": ckey(cond), "n_qubits": len(chain),
                         "ops_q0": " ".join(f"{g}({a / math.pi:+.4f}pi)" for g, a in ref),
                         "delays_q0": ",".join(str(int(x)) for x in win[chain[0]]["delays"]),
                         "ideal_residual_rad": ang, "dev_eps0p05": d05,
                         "self_inverting": d05 < 1e-9, "n_windows": len(wins)})
    return rows


# ---------------------------------------------------------------------------
def build(args):
    module = PT.load_module(Path(args.driver).resolve(), "t2n_driver")
    P = PT.load_module(Path(args.pipeline).resolve(), "t2n_pipeline_v3")
    PT.patch_driver_for_t6(module)
    backend, _ = PT.get_backend(args, module)
    if not args.fake_backend and not backend.status().operational:
        raise RuntimeError(f"{args.backend} is not operational")
    if DESIGN == "gapfill" and not args.chain:
        args.chain = GAPFILL_CHAIN4
    chain4 = PT.choose_chain(args, module, backend)
    if args.chain6 is None:
        args.chain6 = GAPFILL_CHAIN6 if DESIGN == "gapfill" else "0,1,2,3,4,5"
        if DESIGN == "gapfill":
            print(f"Using default gapfill chain6 {args.chain6} (validated below against {backend.name}); "
                  "pass --chain6 to override")
    chain6 = [int(x) for x in args.chain6.split(",")]
    edges = {tuple(sorted(e)) for e in module.get_coupling_edges(backend)}
    if len(chain6) != 6 or len(set(chain6)) != 6 or any(tuple(sorted(p)) not in edges for p in zip(chain6, chain6[1:])):
        raise SystemExit(f"--chain6 {chain6} is not a connected 6-qubit path on {backend.name}")
    _, rx_dt = module.get_rx_duration(backend, chain4)
    _, rx_dt6 = module.get_rx_duration(backend, chain6)
    if rx_dt6 != rx_dt:
        raise SystemExit(f"RX duration differs between chains ({rx_dt} vs {rx_dt6} dt)")
    from qiskit import QuantumCircuit
    from qiskit.transpiler import generate_preset_pass_manager
    pms = {}

    def pm(opt, chain):
        key = (opt, tuple(chain))
        if key not in pms:
            pms[key] = generate_preset_pass_manager(optimization_level=opt, backend=backend, initial_layout=chain,
                                                    scheduling_method="alap", seed_transpiler=module.SEED_TRANSPILER)
        return pms[key]

    steps = {n: trotter_step(module, n) for n in (4, 6)}
    rng = random.Random(args.seed)
    blocks = []
    for k in STEPS:
        local = [dict(c) for c in CONDITIONS]
        rng.shuffle(local)
        blocks.append({"step": k, "conditions": local})
    circuits, sched, audits, idx = [], [], [], 0
    for blk in blocks:
        k = blk["step"]
        for c in blk["conditions"]:
            n, m, var, eta = c["n"], c["method"], c["variant"], c["eta"]
            chain = chain4 if n == 4 else chain6
            build_m = "t4" if var in ("inject_same", "inject_twin") else m
            qc = QuantumCircuit(n, name=f"inj_N{n}_{m}_{var}_e{eta:.3f}_k{k}")
            for _ in range(k):
                qc.compose(steps[n], qubits=range(n), inplace=True)
                if m == "bare":
                    bare_window(module, qc, n, backend)
                else:
                    dd_window(module, qc, n, backend, rx_dt, build_m, 0.0)
            qc.metadata = {**c, "kind": f"main{n}", "step": k, "time": k * module.DT, "interleave_index": idx,
                           "physical_chain": list(chain), "target_window_ns": float(module.IDLE_WINDOW_NS)}
            isa = pm(c["opt"], chain).run(qc)
            isa.metadata = dict(qc.metadata)
            base = isa
            pulses = None
            if var == "protected":
                pulses = [[("rz", ph), ("rx", math.pi), ("rz", -ph)] if abs(ph) > 1e-12 else [("rx", math.pi)]
                          for ph in module.dd_phases(m)]
            elif var == "inject_same":
                pulses = [[("rx", -(1 - eta) * math.pi)]] * 4
            elif var == "inject_twin":
                th = (1 - eta) * math.pi
                pulses = [[("rx", th)], [("rx", th)], [("rx", -th)], [("rx", -th)]]
            elif var == "inject_protected":
                th = (1 - eta) * math.pi
                pulses = [[("rz", ph), ("rx", th), ("rz", -ph)] if abs(ph) > 1e-12 else [("rx", th)]
                          for ph in module.dd_phases(m)]
            if pulses is not None:
                isa = PT.reschedule(window_substitute(isa, chain, pulses), backend, base.layout)
                if PT.outside_window_signature(isa) != PT.outside_window_signature(base):
                    raise RuntimeError(f"{isa.name}: gates outside the windows changed")
            bad_angles = [float(it.operation.params[0]) for it in isa.data
                          if it.operation.name == "rx" and abs(float(it.operation.params[0])) > math.pi + 1e-9]
            if bad_angles:
                raise RuntimeError(f"{isa.name}: RX angle outside [-pi, pi]: {bad_angles[:3]}")
            wins = module.verify_schedule(isa, backend)
            err = max(abs(float(w["error_ns"])) for w in wins)
            if len(wins) != k or err > 6.0:
                raise RuntimeError(f"{isa.name}: schedule check failed ({len(wins)} windows, {err} ns)")
            audits += audit(isa, chain, c, base if pulses is not None else None)
            md = dict(isa.metadata)
            md.update({"transpiled_depth": int(isa.depth()), "transpiled_ops": dict(isa.count_ops()),
                       "max_window_error_ns": err})
            isa.metadata = md
            circuits.append(isa)
            for w in wins:
                sched.append({"circuit_index": idx, "circuit_name": isa.name, "condition": ckey(c), "step": k, **w})
            idx += 1
    PT.EPS_TRAIN_N = list(EPS_TRAIN_N)
    eps = PT.build_eps_trains(backend, chain4)
    if DESIGN == "gapfill":
        eps = eps + PT.build_readout(backend, chain4)
    return module, P, backend, chain4, chain6, rx_dt, blocks, circuits, eps, sched, audits


def prepare(args):
    module, P, backend, chain4, chain6, rx_dt, blocks, main, eps, sched, audits = build(args)
    circuits = main + eps
    nm = names(backend.name, args.replicate, args.shots)
    from qiskit import qpy
    with nm["qpy"].open("wb") as f:
        qpy.dump(circuits, f)
    for path, rows in ((nm["schedule"], sched), (nm["window_audit"], audits)):
        with path.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
    PT.dump(nm["target_ref4"], target_reference(module, 4, STEPS))
    PT.dump(nm["target_ref6"], target_reference(module, 6, STEPS))
    PT.dump(nm["order"], blocks)
    PT.dump(nm["calibration"], P.calibration_snapshot(backend) if not args.fake_backend else {"fake_backend": True})
    max_err = max(abs(float(r["error_ns"])) for r in sched)
    n_main4 = sum(1 for c in main if c.metadata["n"] == 4)
    n_ro = sum(1 for c in eps if c.metadata["kind"] == "readout")
    eps_only = [c for c in eps if c.metadata["kind"] != "readout"]
    est = QPU_S_PER_CIRCUIT * len(circuits)
    man = {"experiment": "T2n controlled coherent-error injection, compiler setting and 6-qubit register",
           "protocol_version": PROTOCOL, "backend": backend.name, "fake_backend": bool(args.fake_backend),
           "chain4": chain4, "chain6": chain6, "rx_duration_dt": int(rx_dt), "conditions": CONDITIONS,
           "steps": STEPS, "eps_train_N": EPS_TRAIN_N, "n_main4": n_main4, "n_main6": len(main) - n_main4,
           "n_eps": len(eps_only), "n_total": len(circuits), "interleave_seed": int(args.seed),
           "estimated_qpu_s": round(est),
           **({"design": DESIGN, "n_readout": n_ro, "gapfill_eta": GAPFILL_ETA} if DESIGN != "full" else {}),
           "runtime": {"shots": args.shots, "resilience_level": 0, "runtime_dd": False,
                       "twirling_gates": False, "twirling_measurement": False},
           "validation": {"windows_checked": len(sched), "max_window_error_ns": max_err,
                          "window_audit_rows": len(audits)},
           "provenance": {"prepared_utc": PT.utc_now(), "script_sha256": PT.sha256_file(Path(__file__)),
                          "driver_sha256": PT.sha256_file(Path(args.driver).resolve()),
                          "qpy_sha256": PT.sha256_file(nm["qpy"])},
           "qpu_submission": False}
    PT.dump(nm["manifest"], man)
    print("=" * 78)
    print("INJECTION / OPT-LEVEL / N=6 PREPARATION (no QPU job submitted)")
    print("=" * 78)
    print(f"Backend {backend.name}  chain4 {chain4}  chain6 {chain6}  RX {rx_dt} dt  shots {args.shots}")
    if DESIGN == "full":
        print(f"Circuits: N=4 main {n_main4} + N=6 main {len(main) - n_main4} + eps trains {len(eps)} = {len(circuits)}")
    else:
        print(f"Design {DESIGN}: N=4 main {n_main4} + N=6 main {len(main) - n_main4} + eps trains {len(eps_only)}"
              f" + readout {n_ro} = {len(circuits)}")
    print(f"Windows checked: {len(sched)}   max window error: {max_err:.3g} ns   est. QPU ~{est:.0f} s")
    print("\nFirst window of each condition (first chain qubit):")
    seen = set()
    for r in audits:
        if r["condition"] in seen:
            continue
        seen.add(r["condition"])
        print(f"  {r['condition']:36s} ideal residual={r['ideal_residual_rad']:.4f} rad  self-inv={str(r['self_inverting']):5s}  {r['ops_q0']}")
    print("\nAll audits PASSED. Files:")
    for k in ("manifest", "qpy", "target_ref4", "target_ref6", "schedule", "window_audit", "order", "calibration"):
        print(f"  {nm[k].name}")


def make_pubs(circuits):
    from qiskit.quantum_info import SparsePauliOp
    pubs, obsnames = [], []
    for qc in circuits:
        if qc.metadata["kind"] == "readout":
            labels, nms = PT.z_string_labels()
            pubs.append((qc, [SparsePauliOp.from_list([(l, 1.0)]).apply_layout(qc.layout) for l in labels]))
            obsnames.append(nms)
            continue
        n = 6 if qc.metadata["kind"] == "main6" else 4
        labels, nms = catalog(n)
        pubs.append((qc, [SparsePauliOp.from_list([(l, 1.0)]).apply_layout(qc.layout) for l in labels]))
        obsnames.append(nms)
    return pubs, obsnames


def load_prepared(nm):
    from qiskit import qpy
    man = json.loads(nm["manifest"].read_text())
    if man.get("fake_backend"):
        raise RuntimeError("These files were prepared on the FAKE backend. Re-run --prepare without --fake-backend.")
    if PT.sha256_file(nm["qpy"]) != man["provenance"]["qpy_sha256"]:
        raise RuntimeError("QPY SHA-256 mismatch: prepared circuits were modified")
    with nm["qpy"].open("rb") as f:
        circuits = list(qpy.load(f))
    if len(circuits) != man["n_total"]:
        raise RuntimeError("circuit count mismatch")
    return man, circuits


def write_results(nm, man, circuits, obsnames, result, job, backend_name, job_id):
    refs = {"main4": json.loads(nm["target_ref4"].read_text()), "main6": json.loads(nm["target_ref6"].read_text())}
    returned = list(result)
    if len(returned) != len(circuits):
        raise RuntimeError(f"expected {len(circuits)} PUB results, got {len(returned)}")
    rows = []
    for i, (qc, pr, nms) in enumerate(zip(circuits, returned, obsnames)):
        m = qc.metadata
        evs = np.asarray(pr.data.evs, float).reshape(-1)
        sds = np.asarray(pr.data.stds, float).reshape(-1)
        row = {"job_id": job_id, "backend": backend_name, "pub_index": i, "kind": m["kind"],
               "method": m["method"], "variant": m["variant"], "eta": float(m.get("eta", 0.0)),
               "delta": 0.0, "step": int(m["step"]), "interleave_index": m.get("interleave_index", "")}
        for nme, v, s in zip(nms, evs, sds):
            row[f"{nme}_hw"] = float(v)
            row[f"{nme}_stderr"] = float(s)
            if m["kind"] in refs:
                ideal = refs[m["kind"]][str(m["step"])]["observables"][nme]
                row[f"{nme}_ideal"] = ideal
                row[f"{nme}_error"] = float(v) - ideal
        rows.append(row)
    for kind in ("main4", "main6", "eps", "readout"):
        sub = [r for r in rows if r["kind"] == kind]
        if not sub:
            continue
        path = nm["result_csv"].with_name(nm["result_csv"].name.replace("results.csv", f"results_{kind}.csv"))
        with path.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(sub[0].keys()))
            w.writeheader()
            w.writerows(sub)
        print("wrote", path.name)
    usage = {}
    for k in ("usage", "metrics"):
        try:
            usage[k] = getattr(job, k)()
        except Exception as exc:
            usage[f"{k}_error"] = repr(exc)
    PT.dump(nm["result_json"], {"protocol": PROTOCOL, "job_id": job_id, "backend": backend_name,
                                "status": str(job.status()), "completed_utc": PT.utc_now(),
                                "provider_usage": usage, "n_pubs": len(rows),
                                "qpy_sha256": man["provenance"]["qpy_sha256"], "rows": rows})
    nm["audit"].write_text(f"job_id={job_id}\nbackend={backend_name}\nstatus={job.status()}\n"
                           f"pubs_returned={len(returned)}\nprovider_usage={usage}\n")
    print("provider usage:", usage)


def submit(args):
    module = PT.load_module(Path(args.driver).resolve(), "t2n_driver")
    nm = names(args.backend, args.replicate, args.shots)
    man, circuits = load_prepared(nm)
    backend, _ = PT.get_backend(args, module)
    if backend.name != man["backend"]:
        raise RuntimeError("prepared/backend mismatch")
    from qiskit_ibm_runtime import EstimatorV2
    pubs, obsnames = make_pubs(circuits)
    est = EstimatorV2(mode=backend)
    est.options.resilience_level = 0
    est.options.default_shots = args.shots
    est.options.dynamical_decoupling.enable = False
    est.options.twirling.enable_gates = False
    est.options.twirling.enable_measure = False
    print(f"Submitting {len(pubs)} PUBs x {args.shots} shots to {backend.name} (est. ~{man['estimated_qpu_s']} s QPU) ...")
    job = est.run(pubs)
    job_id = job.job_id()
    nm["job_id"].write_text(job_id + "\n")
    print(f"JOB ID {job_id} (saved to {nm['job_id'].name}). Waiting for result ...")
    write_results(nm, man, circuits, obsnames, job.result(), job, backend.name, job_id)


def recover(args):
    module = PT.load_module(Path(args.driver).resolve(), "t2n_driver")
    nm = names(args.backend, args.replicate, args.shots)
    man, circuits = load_prepared(nm)
    _, service = PT.get_backend(args, module)
    job = service.job(args.recover)
    _, obsnames = make_pubs(circuits)
    write_results(nm, man, circuits, obsnames, job.result(), job, man["backend"], args.recover)


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--prepare", action="store_true")
    g.add_argument("--submit", action="store_true")
    g.add_argument("--recover", metavar="JOB_ID")
    ap.add_argument("--replicate", required=True)
    ap.add_argument("--backend", default="ibm_fez")
    ap.add_argument("--shots", type=int, default=2048)
    ap.add_argument("--seed", type=int, default=None)
    ap.add_argument("--chain", default=None, help="N=4 chain, e.g. 0,1,2,3 (default: driver DFS choice)")
    ap.add_argument("--chain6", default=None,
                    help="N=6 chain (connected path); default 0,1,2,3,4,5 (full) or 51,52,53,54,55,59 (gapfill)")
    ap.add_argument("--design", default="full", choices=["full", "gapfill"])
    ap.add_argument("--driver", default="hardware_rq1_rq2_fractional_v2.py")
    ap.add_argument("--pipeline", default="hardware_t2n_mechanism_diag_v3.py")
    ap.add_argument("--fake-backend", action="store_true")
    ap.add_argument("--fake-name", default="FakeFez")
    ap.add_argument("--env-file", default="~/.twinq_ibm.env")
    a = ap.parse_args()
    apply_design(a.design)
    if a.seed is None:
        a.seed = DEFAULT_SEED + int(a.replicate)
    if a.fake_backend:
        a.backend = a.fake_name.replace("Fake", "fake_").lower()
        if not a.prepare:
            raise SystemExit("--fake-backend is only allowed with --prepare")
    prepare(a) if a.prepare else submit(a) if a.submit else recover(a)


if __name__ == "__main__":
    main()
