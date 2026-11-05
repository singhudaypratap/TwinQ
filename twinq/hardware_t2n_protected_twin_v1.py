#!/usr/bin/env python3
"""
hardware_t2n_protected_twin_v1.py

Protected-twin test of the compiled-window hypothesis (revision R1, IEEE Access
Access-2026-49798).

Hypothesis (manuscript Sections 4.6, 5.15, Table 20d): the Z-type excess of
T4(delta=0) and T8 is caused by exact-pi transpiler rewrites that make their
executed windows non-self-inverting under a common pulse-area error eps.
Prediction: if the designed signs/phases are restored ("protected"), the
Z-type excess disappears.

One Runtime job (EstimatorV2, resilience 0, no twirling, no Runtime DD) holds:

  A. 10 conditions x 10 trajectory points = 100 circuits, interleaved with a
     recorded seed, 18 observables each (same protocol as Rep05-Rep10):
       bare | xy4 compiled | xy4 DESIGNED (true Y pulses, frame-change control)
       t4(0) compiled | t4(0) PROTECTED | t4(+0.001) compiled (link control)
       t8 compiled | t8 PROTECTED | t6 compiled | t6 PROTECTED
  B. 22 pulse-train circuits that measure eps directly on q0-q3:
       RX(pi)^N and twin (pi, pi, -pi, -pi)^(N/4), N = 0, 16, ..., 160
  C. 16 readout-calibration circuits (all 2^4 basis states, 15 Z-strings each),
     giving the full 16x16 assignment matrix (correlated readout, R3.5).

Protection method: each circuit is built and transpiled EXACTLY as in
hardware_t2n_mechanism_diag_v3.py. For protected/designed variants, the RX/RZ
operations inside each 800-ns window are then replaced by the designed pulse
list  rz(phi) rx(pi) rz(-phi)  (driver convention), which has the same pulse
count and the same delays, so timing is unchanged. The circuit is re-scheduled
(timing analysis only) and every window is re-verified at 800 ns. Every window
of every circuit is audited algebraically before anything is written:
protected/designed windows must be the identity for ideal pulses, protected
windows must be self-inverting under a common pulse-area error, the designed
XY4 must NOT be (it is the positive control), and all gates outside the
windows must be identical to the unprotected build.

CREDENTIALS: set IBM_QUANTUM_TOKEN and IBM_QUANTUM_INSTANCE in the shell, or put
them in ~/.twinq_ibm.env (never inside the repository). The token is never
printed or saved.

USAGE (run from the folder that contains the driver files, e.g. twinq/)

  # 1) prepare only -- no QPU time; prints the audit
  python hardware_t2n_protected_twin_v1.py --prepare --replicate 11

  # 2) submit the prepared circuits (uses QPU time, ~2-4 min)
  python hardware_t2n_protected_twin_v1.py --submit --replicate 11

  # if the connection drops while waiting, recover the finished job later:
  python hardware_t2n_protected_twin_v1.py --recover <JOB_ID> --replicate 11

  # offline dry run of the whole preparation on a fake Fez (no account needed):
  python hardware_t2n_protected_twin_v1.py --prepare --fake-backend --replicate 99
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import importlib.util
import json
import math
import random
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

DEFAULT_BACKEND = "ibm_fez"
DEFAULT_SHOTS = 2048
DEFAULT_SEED = 20261105
NQ = 4
EPS_TRAIN_N = list(range(0, 161, 16))          # 0, 16, ..., 160 pulses
PROTOCOL = "protected_twin_v1"
STEPS = None          # None -> pipeline SAMPLE_STEPS (4, 8, ..., 40); set by --design
DESIGN = "full"

CONDITIONS = [
    {"method": "bare", "variant": "compiled", "delta": 0.0,
     "role": "idle baseline"},
    {"method": "xy4", "variant": "compiled", "delta": 0.0,
     "role": "as in all previous executions (self-inverting as compiled)"},
    {"method": "xy4", "variant": "designed", "delta": 0.0,
     "role": "frame-change control: designed X,Y,X,Y (residual only 2nd order in eps) -> predicted same as compiled XY4"},
    {"method": "t4", "variant": "compiled", "delta": 0.0,
     "role": "compiled XXXX (not self-inverting) -> predicted high Z-type error"},
    {"method": "t4", "variant": "protected", "delta": 0.0,
     "role": "designed twin +,+,-,- -> predicted drop to XY4 level"},
    {"method": "t4", "variant": "compiled", "delta": 0.001,
     "role": "link control to Rep05-Rep10 (signed fractional twin)"},
    {"method": "t8", "variant": "compiled", "delta": 0.0,
     "role": "compiled X-only T8 (not self-inverting) -> predicted high Z-type error"},
    {"method": "t8", "variant": "protected", "delta": 0.0,
     "role": "designed T8 phases -> predicted drop to XY4 level"},
    {"method": "t6", "variant": "compiled", "delta": 0.0,
     "role": "compiled T6 (partly protected) -> predicted intermediate"},
    {"method": "t6", "variant": "protected", "delta": 0.0,
     "role": "designed T6 phases -> predicted drop to XY4 level"},
]

# Reduced design for a second backend (~58 circuits, ~90-100 s QPU at 2048 shots).
REDUCED_KEYS = [("bare", "compiled"), ("xy4", "compiled"), ("t4", "compiled"),
                ("t4", "protected"), ("t8", "compiled"), ("t8", "protected")]
REDUCED_STEPS = [8, 16, 24, 32, 40]
REDUCED_EPS_TRAIN_N = [0, 32, 64, 96, 128, 160]


def apply_design(design):
    """Switch module-level design parameters. 'full' leaves everything unchanged."""
    global CONDITIONS, EPS_TRAIN_N, PROTOCOL, STEPS, DESIGN
    DESIGN = design
    if design == "full":
        return
    if design != "reduced":
        raise SystemExit(f"unknown --design {design}")
    CONDITIONS = [c for c in CONDITIONS if (c["method"], c["variant"]) in REDUCED_KEYS
                  and abs(float(c["delta"])) < 1e-12]
    assert len(CONDITIONS) == 6, CONDITIONS
    EPS_TRAIN_N = list(REDUCED_EPS_TRAIN_N)
    STEPS = list(REDUCED_STEPS)
    PROTOCOL = "protected_twin_v1_reduced"


# ---------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------
def load_module(path: Path, name: str):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def dump(p: Path, d: Any) -> None:
    p.write_text(json.dumps(d, indent=2, default=str))


def ckey(c: Dict[str, Any]) -> str:
    return f"{c['method']}:{c['variant']}:delta={float(c['delta']):+.6f}"


def names(backend: str, rep: str, shots: int) -> Dict[str, Path]:
    tag = f"rep{rep}_{backend}_{shots}shots_{PROTOCOL}"
    return {k: Path(f"hardware_t2n_{tag}_{v}") for k, v in {
        "manifest": "manifest.json", "qpy": "circuits.qpy",
        "target_ref": "target_ideal_reference.json",
        "schedule": "schedule_check.csv", "window_audit": "window_audit.csv",
        "order": "interleave_order.json", "calibration": "calibration_snapshot.json",
        "result_csv": "results.csv", "result_json": "results.json",
        "job_id": "job_id.txt", "audit": "audit.txt"}.items()}


def patch_driver_for_t6(module):
    """Add T6 (n = 3) to the driver's dd_phases() without editing the file."""
    original = module.dd_phases

    def dd_phases(method):
        if method == "t6":
            return module.t2n_phases(3)
        return original(method)

    module.dd_phases = dd_phases


# --- single-qubit algebra of one window (RZ exact, RX with pulse-area error) --
_X = np.array([[0, 1], [1, 0]], complex)
_Z = np.diag([1.0, -1.0]).astype(complex)


def _rx(t):
    return math.cos(t / 2) * np.eye(2) - 1j * math.sin(t / 2) * _X


def _rz(t):
    return np.diag([np.exp(-0.5j * t), np.exp(0.5j * t)])


def window_operator(ops, eps):
    U = np.eye(2, dtype=complex)
    for name, ang in ops:
        U = (_rx(ang * (1 + eps)) if name == "rx" else _rz(ang)) @ U
    return U


def dev_from_identity(U):
    tr = np.trace(U)
    ph = tr / abs(tr) if abs(tr) > 1e-12 else 1.0
    return float(np.linalg.norm(U / ph - np.eye(2)))



def load_credentials(args, module):
    """Credentials, in order: environment variables IBM_QUANTUM_TOKEN and
    IBM_QUANTUM_INSTANCE; then --env-file (default ~/.twinq_ibm.env, a private
    file OUTSIDE the repository); then the driver's server credential file.
    The token is never printed or written to any output file."""
    import os
    tok, inst = os.environ.get("IBM_QUANTUM_TOKEN"), os.environ.get("IBM_QUANTUM_INSTANCE")
    src = "environment variables"
    if not (tok and inst):
        f = Path(args.env_file).expanduser()
        if f.exists():
            vals = {}
            for line in f.read_text().splitlines():
                line = line.strip()
                if line and not line.startswith("#") and "=" in line:
                    k, v = line.split("=", 1)
                    vals[k.strip()] = v.strip().strip('"').strip("'")
            tok = tok or vals.get("IBM_QUANTUM_TOKEN")
            inst = inst or vals.get("IBM_QUANTUM_INSTANCE")
            src = str(f)
    if tok and inst:
        print(f"IBM credentials from {src} (instance ...{inst[-12:]})")
        return tok, inst
    print("No IBM_QUANTUM_TOKEN/IBM_QUANTUM_INSTANCE found; trying the driver's credential file.")
    return module.load_account2_credentials()

# ---------------------------------------------------------------------------
# backend
# ---------------------------------------------------------------------------
def get_backend(args, module):
    if args.fake_backend:
        from qiskit.circuit import Parameter
        from qiskit.circuit.library import RXGate, RZZGate
        from qiskit.transpiler import InstructionProperties
        import qiskit_ibm_runtime.fake_provider as fp
        b = getattr(fp, args.fake_name)()
        t = b.target
        th = Parameter("theta")
        t.add_instruction(RXGate(th), {(q,): InstructionProperties(duration=24e-9, error=3e-4)
                                       for q in range(b.num_qubits)})
        edges = sorted({tuple(sorted(e)) for e in t["cz"].keys()})
        t.add_instruction(RZZGate(th), {e: InstructionProperties(duration=68e-9, error=3e-3)
                                        for e in edges} | {e[::-1]: InstructionProperties(duration=68e-9, error=3e-3)
                                                           for e in edges})
        print(f"*** FAKE BACKEND {args.fake_name} (offline dry run). Files are for testing only, never submit them. ***")
        return b, None
    token, instance = load_credentials(args, module)
    from qiskit_ibm_runtime import QiskitRuntimeService
    service = QiskitRuntimeService(channel="ibm_quantum_platform", token=token, instance=instance)
    backend = service.backend(args.backend, use_fractional_gates=True)
    return backend, service



def choose_chain(args, module, backend):
    """--chain override (validated as a connected path) or the driver's DFS choice."""
    if not args.chain:
        return module.find_linear_chain(backend, NQ)
    chain = [int(x) for x in args.chain.split(",")]
    if len(chain) != NQ or len(set(chain)) != NQ:
        raise SystemExit(f"--chain needs {NQ} distinct qubits, got {chain}")
    edges = {tuple(sorted(e)) for e in module.get_coupling_edges(backend)}
    for a, b in zip(chain, chain[1:]):
        if tuple(sorted((a, b))) not in edges:
            raise SystemExit(f"--chain {chain}: qubits {a} and {b} are not coupled on {backend.name}")
    print(f"Using user-specified chain {chain}")
    return chain

# ---------------------------------------------------------------------------
# window substitution, re-scheduling, audit
# ---------------------------------------------------------------------------
def window_op_lists(circ, chain):
    """Per window, per chain qubit: list of ('rx'|'rz', angle) and of delays."""
    out, cur, nbar = [], None, 0
    for it in circ.data:
        name = it.operation.name
        if name == "barrier":
            nbar += 1
            if nbar % 2 == 1:
                cur = {p: {"ops": [], "delays": []} for p in chain}
            else:
                out.append(cur)
                cur = None
            continue
        if cur is None:
            continue
        q = circ.find_bit(it.qubits[0]).index
        if q not in cur:
            continue
        if name in ("rx", "rz"):
            cur[q]["ops"].append((name, float(it.operation.params[0])))
        elif name == "delay":
            cur[q]["delays"].append(float(it.operation.params[0]))
        else:
            raise RuntimeError(f"{circ.name}: unexpected '{name}' inside a window")
    return out


def outside_window_signature(circ):
    sig, nbar = [], 0
    for it in circ.data:
        name = it.operation.name
        if name == "barrier":
            nbar += 1
            continue
        if nbar % 2 == 1:
            continue
        sig.append((name, tuple(round(float(p), 12) for p in it.operation.params),
                    tuple(circ.find_bit(q).index for q in it.qubits)))
    return sig


def substitute_windows(isa, chain, phases, delta):
    """Replace RX/RZ inside every window by rz(phi) rx(theta) rz(-phi) per pulse."""
    theta = (1.0 + float(delta)) * math.pi
    new = isa.copy_empty_like()
    nbar, pidx = 0, {p: 0 for p in chain}
    for it in isa.data:
        name = it.operation.name
        qidx = [isa.find_bit(q).index for q in it.qubits]
        if name == "barrier":
            nbar += 1
            if nbar % 2 == 1:
                pidx = {p: 0 for p in chain}
            else:
                bad = {p: n for p, n in pidx.items() if n != len(phases)}
                if bad:
                    raise RuntimeError(f"{isa.name}: pulse count mismatch in window {nbar // 2}: {bad}")
            new.append(it.operation, it.qubits, it.clbits)
            continue
        if nbar % 2 == 1 and name in ("rx", "rz") and qidx[0] in pidx:
            if name == "rz":
                continue                       # compiler frame changes are dropped
            p = qidx[0]
            k = pidx[p]
            if k >= len(phases):
                raise RuntimeError(f"{isa.name}: more RX than designed pulses on q{p}")
            phi = float(phases[k])
            qb = it.qubits[0]
            if abs(phi) > 1e-12:
                new.rz(phi, qb)
            new.rx(theta, qb)
            if abs(phi) > 1e-12:
                new.rz(-phi, qb)
            pidx[p] = k + 1
            continue
        new.append(it.operation, it.qubits, it.clbits)
    return new


def reschedule(circ, backend, layout):
    from qiskit.transpiler import PassManager
    from qiskit.transpiler.passes import ALAPScheduleAnalysis, PadDelay
    pm = PassManager([ALAPScheduleAnalysis(target=backend.target), PadDelay(target=backend.target)])
    out = pm.run(circ)
    out._layout = layout
    out.metadata = dict(circ.metadata or {})
    return out


def audit_circuit(circ, chain, cond, base_isa=None):
    """Return per-window audit rows; raise if an expectation is violated."""
    rows = []
    wins = window_op_lists(circ, chain)
    base_wins = window_op_lists(base_isa, chain) if base_isa is not None else None
    for w_i, win in enumerate(wins):
        ref_ops = win[chain[0]]["ops"]
        for p in chain:
            if win[p]["ops"] != ref_ops:
                raise RuntimeError(f"{circ.name}: window {w_i} differs between qubits")
            if base_wins is not None and win[p]["delays"] != base_wins[w_i][p]["delays"]:
                raise RuntimeError(f"{circ.name}: window {w_i} delays changed by substitution")
        d0 = dev_from_identity(window_operator(ref_ops, 0.0))
        d05 = dev_from_identity(window_operator(ref_ops, 0.05))
        if cond["method"] != "bare" and d0 > 1e-9:
            raise RuntimeError(f"{circ.name}: window {w_i} is not the identity for ideal pulses ({d0:.2e})")
        if cond["variant"] == "protected" and d05 > 1e-9:
            raise RuntimeError(f"{circ.name}: protected window {w_i} is not self-inverting ({d05:.2e})")
        if cond["variant"] == "designed" and d05 < 1e-3:
            raise RuntimeError(f"{circ.name}: designed XY4 window {w_i} unexpectedly self-inverting")
        if w_i == 0:
            rows.append({"circuit": circ.name, "condition": ckey(cond),
                         "ops_q0": " ".join(f"{n}({a / math.pi:+.4f}pi)" for n, a in ref_ops),
                         "delays_q0": ",".join(str(int(x)) for x in win[chain[0]]["delays"]),
                         "dev_ideal": d0, "dev_eps0p05": d05,
                         "self_inverting": d05 < 1e-9, "n_windows": len(wins)})
    return rows


# ---------------------------------------------------------------------------
# circuit families
# ---------------------------------------------------------------------------
def interleave(seed, sample_steps):
    rng = random.Random(seed)
    blocks = []
    for step in sample_steps:
        local = [dict(c) for c in CONDITIONS]
        rng.shuffle(local)
        blocks.append({"step": int(step), "conditions": local})
    return blocks


def build_main(module, P, backend, chain, rx_dt, blocks):
    from qiskit import QuantumCircuit
    from qiskit.transpiler import generate_preset_pass_manager
    step_circuit = module.build_trotter_step()
    pm = generate_preset_pass_manager(optimization_level=module.OPTIMIZATION_LEVEL, backend=backend,
                                      initial_layout=chain, scheduling_method="alap",
                                      seed_transpiler=module.SEED_TRANSPILER)
    circuits, sched_rows, audit_rows, idx = [], [], [], 0
    for block in blocks:
        step = block["step"]
        for cond in block["conditions"]:
            m, var, d = cond["method"], cond["variant"], float(cond["delta"])
            qc = QuantumCircuit(NQ, name=f"pt_{m}_{var}_d{d:+.3f}_k{step}")
            for _ in range(step):
                qc.compose(step_circuit, qubits=range(NQ), inplace=True)
                if m == "bare":
                    module.append_bare_window(qc, backend)
                else:
                    module.append_dd_window(qc, backend, rx_dt, m, d)
            qc.metadata = {**cond, "kind": "main", "step": int(step), "time": float(step * P.DT),
                           "interleave_index": idx, "physical_chain": list(chain),
                           "target_window_ns": float(P.IDLE_WINDOW_NS)}
            isa = pm.run(qc)
            isa.metadata = dict(qc.metadata)
            base = isa
            if var in ("protected", "designed"):
                phases = module.dd_phases(m)
                sub = substitute_windows(isa, chain, phases, d)
                isa = reschedule(sub, backend, base.layout)
                if outside_window_signature(isa) != outside_window_signature(base):
                    raise RuntimeError(f"{isa.name}: gates outside the windows changed")
            windows = module.verify_schedule(isa, backend)
            err = max(abs(float(w["error_ns"])) for w in windows)
            if len(windows) != step or err > 6.0:
                raise RuntimeError(f"{isa.name}: schedule check failed ({len(windows)} windows, max err {err})")
            audit_rows += audit_circuit(isa, chain, cond, base if var in ("protected", "designed") else None)
            meta = dict(isa.metadata)
            meta.update({"transpiled_depth": int(isa.depth()), "transpiled_ops": dict(isa.count_ops()),
                         "max_window_error_ns": err, "number_windows": len(windows)})
            isa.metadata = meta
            circuits.append(isa)
            for w in windows:
                sched_rows.append({"circuit_index": idx, "circuit_name": isa.name, "condition": ckey(cond),
                                   "step": step, **w})
            idx += 1
    return circuits, sched_rows, audit_rows


def build_eps_trains(backend, chain):
    from qiskit import QuantumCircuit
    from qiskit.transpiler import generate_preset_pass_manager
    pm = generate_preset_pass_manager(optimization_level=0, backend=backend, initial_layout=chain)
    out = []
    for family in ("same", "twin"):
        for N in EPS_TRAIN_N:
            qc = QuantumCircuit(NQ, name=f"eps_{family}_N{N}")
            signs = [1] * N if family == "same" else [1, 1, -1, -1] * (N // 4)
            for s in signs:
                for q in range(NQ):
                    qc.rx(s * math.pi, q)
                qc.barrier(*range(NQ))        # prevents any merging of pulses
            qc.metadata = {"kind": "eps", "method": f"eps_{family}", "variant": "train",
                           "delta": 0.0, "step": int(N), "physical_chain": list(chain)}
            isa = pm.run(qc)
            isa.metadata = dict(qc.metadata)
            for q in chain:
                got = [round(float(it.operation.params[0]) / math.pi, 9) for it in isa.data
                       if it.operation.name == "rx" and isa.find_bit(it.qubits[0]).index == q]
                if got != [float(s) for s in signs]:
                    raise RuntimeError(f"{isa.name}: pulse train altered by transpiler on q{q}")
                other = {it.operation.name for it in isa.data
                         if it.operation.name not in ("rx", "barrier", "delay")}
                if other:
                    raise RuntimeError(f"{isa.name}: unexpected gates {other}")
            out.append(isa)
    return out


def build_readout(backend, chain):
    from qiskit import QuantumCircuit
    from qiskit.transpiler import generate_preset_pass_manager
    pm = generate_preset_pass_manager(optimization_level=0, backend=backend, initial_layout=chain)
    out = []
    for b in range(2 ** NQ):
        qc = QuantumCircuit(NQ, name=f"ro_{b:04b}")
        for q in range(NQ):
            if (b >> q) & 1:
                qc.x(q)
        qc.metadata = {"kind": "readout", "method": "readout", "variant": f"{b:04b}",
                       "delta": 0.0, "step": int(b), "prepared_bits_q3q2q1q0": f"{b:04b}",
                       "physical_chain": list(chain)}
        isa = pm.run(qc)
        isa.metadata = dict(qc.metadata)
        out.append(isa)
    return out


def z_string_labels():
    labs, nm = [], []
    for mask in range(1, 2 ** NQ):
        labs.append("".join("Z" if (mask >> (NQ - 1 - i)) & 1 else "I" for i in range(NQ)))
        nm.append("Z_" + "".join(str(q) for q in range(NQ) if (mask >> q) & 1))
    return labs, nm


# ---------------------------------------------------------------------------
# prepare / submit / recover
# ---------------------------------------------------------------------------
def prepare(args):
    module = load_module(Path(args.driver).resolve(), "t2n_driver")
    P = load_module(Path(args.pipeline).resolve(), "t2n_pipeline_v3")
    patch_driver_for_t6(module)
    backend, _ = get_backend(args, module)
    if not args.fake_backend and not backend.status().operational:
        raise RuntimeError(f"{args.backend} is not operational")
    chain = choose_chain(args, module, backend)
    rx_s, rx_dt = module.get_rx_duration(backend, chain)
    steps = STEPS if STEPS is not None else list(P.SAMPLE_STEPS)
    if not set(steps) <= set(P.SAMPLE_STEPS):
        raise RuntimeError("design steps must be a subset of the reference SAMPLE_STEPS")
    blocks = interleave(args.seed, steps)
    main, sched, audit = build_main(module, P, backend, chain, rx_dt, blocks)
    eps = build_eps_trains(backend, chain)
    ro = build_readout(backend, chain)
    circuits = main + eps + ro
    target_ref = P.compute_target_reference(module, module.build_trotter_step())
    nm = names(backend.name, args.replicate, args.shots)
    from qiskit import qpy
    with nm["qpy"].open("wb") as f:
        qpy.dump(circuits, f)
    for path, rows in ((nm["schedule"], sched), (nm["window_audit"], audit)):
        with path.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
    dump(nm["target_ref"], target_ref)
    dump(nm["order"], blocks)
    calib = P.calibration_snapshot(backend) if not args.fake_backend else {"fake_backend": True}
    dump(nm["calibration"], calib)
    max_err = max(abs(float(r["error_ns"])) for r in sched)
    manifest = {
        "experiment": "T2n protected-twin test of the compiled-window hypothesis",
        "protocol_version": PROTOCOL, "backend": backend.name, "fake_backend": bool(args.fake_backend),
        "physical_chain": [int(x) for x in chain], "rx_duration_dt": int(rx_dt),
        "design": DESIGN, "trajectory_steps": steps,
        "conditions": CONDITIONS, "eps_train_N": EPS_TRAIN_N,
        "n_main": len(main), "n_eps": len(eps), "n_readout": len(ro), "n_total": len(circuits),
        "interleave_seed": int(args.seed),
        "runtime": {"shots": int(args.shots), "resilience_level": 0, "runtime_dd": False,
                    "twirling_gates": False, "twirling_measurement": False},
        "validation": {"windows_checked": len(sched), "max_window_error_ns": max_err,
                       "window_audit_rows": len(audit)},
        "provenance": {"prepared_utc": utc_now(), "driver": str(Path(args.driver).resolve()),
                       "driver_sha256": sha256_file(Path(args.driver).resolve()),
                       "pipeline_sha256": sha256_file(Path(args.pipeline).resolve()),
                       "script_sha256": sha256_file(Path(__file__).resolve()),
                       "qpy_sha256": sha256_file(nm["qpy"])},
        "qpu_submission": False,
    }
    dump(nm["manifest"], manifest)
    print("=" * 78)
    print("PROTECTED-TWIN PREPARATION (no QPU job submitted)")
    print("=" * 78)
    print(f"Backend {backend.name}  chain {chain}  RX {rx_dt} dt  shots {args.shots}")
    print(f"Circuits: main {len(main)} + eps trains {len(eps)} + readout {len(ro)} = {len(circuits)}")
    print(f"Windows checked: {len(sched)}   max window error: {max_err:.3g} ns")
    print("\nFirst window of each condition (q0), self-inversion under eps = 0.05:")
    seen = set()
    for r in audit:
        if r["condition"] in seen:
            continue
        seen.add(r["condition"])
        print(f"  {r['condition']:32s} self-inverting={str(r['self_inverting']):5s} dev={r['dev_eps0p05']:.3f}  {r['ops_q0']}")
    print("\nAll audits PASSED. Files:")
    for k in ("manifest", "qpy", "target_ref", "schedule", "window_audit", "order", "calibration"):
        print(f"  {nm[k]}")
    print("=" * 78)


def make_pubs(circuits):
    from qiskit.quantum_info import SparsePauliOp
    P = None
    labels18, names18 = observable_catalog18()
    zl, zn = z_string_labels()
    pubs, obsnames = [], []
    for qc in circuits:
        kind = qc.metadata["kind"]
        labs, nms = (zl, zn) if kind == "readout" else (labels18, names18)
        obs = [SparsePauliOp.from_list([(l, 1.0)]).apply_layout(qc.layout) for l in labs]
        pubs.append((qc, obs))
        obsnames.append(nms)
    return pubs, obsnames


def observable_catalog18():
    pairs = [(0, 1), (1, 2), (2, 3), (0, 2), (1, 3), (0, 3)]
    lab = lambda d: "".join(d.get(NQ - 1 - i, "I") for i in range(NQ))
    labels, nms = [], []
    for P_ in "XYZ":
        for i in range(NQ):
            labels.append(lab({i: P_}))
            nms.append(f"{P_}{i}")
    for i, j in pairs:
        labels.append(lab({i: "Z", j: "Z"}))
        nms.append(f"ZZ{i}{j}")
    return labels, nms


def load_prepared(nm):
    from qiskit import qpy
    man = json.loads(nm["manifest"].read_text())
    if man.get("fake_backend"):
        raise RuntimeError("These files were prepared on the FAKE backend. Re-run --prepare without --fake-backend.")
    if sha256_file(nm["qpy"]) != man["provenance"]["qpy_sha256"]:
        raise RuntimeError("QPY SHA-256 mismatch: prepared circuits were modified")
    with nm["qpy"].open("rb") as f:
        circuits = list(qpy.load(f))
    if len(circuits) != man["n_total"]:
        raise RuntimeError("circuit count mismatch")
    return man, circuits


def write_results(nm, man, circuits, obsnames, result, job, backend_name, job_id):
    target = json.loads(nm["target_ref"].read_text())
    rows = []
    returned = list(result)
    if len(returned) != len(circuits):
        raise RuntimeError(f"expected {len(circuits)} PUB results, got {len(returned)}")
    for i, (qc, pr, nms) in enumerate(zip(circuits, returned, obsnames)):
        m = qc.metadata
        evs = np.asarray(pr.data.evs, float).reshape(-1)
        sds = np.asarray(pr.data.stds, float).reshape(-1)
        row = {"job_id": job_id, "backend": backend_name, "pub_index": i, "kind": m["kind"],
               "method": m["method"], "variant": m["variant"], "delta": float(m["delta"]),
               "step": int(m["step"]), "interleave_index": m.get("interleave_index", "")}
        for n, v, s in zip(nms, evs, sds):
            row[f"{n}_hw"] = float(v)
            row[f"{n}_stderr"] = float(s)
            if m["kind"] == "main":
                ideal = target[str(m["step"])]["observables"][n]
                row[f"{n}_ideal"] = ideal
                row[f"{n}_error"] = float(v) - ideal
        rows.append(row)
    for kind in ("main", "eps", "readout"):
        sub = [r for r in rows if r["kind"] == kind]
        path = nm["result_csv"].with_name(nm["result_csv"].name.replace("results.csv", f"results_{kind}.csv"))
        with path.open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(sub[0].keys()))
            w.writeheader()
            w.writerows(sub)
        print("wrote", path)
    usage = {}
    for k in ("usage", "metrics"):
        try:
            usage[k] = getattr(job, k)()
        except Exception as exc:
            usage[f"{k}_error"] = repr(exc)
    dump(nm["result_json"], {"protocol": PROTOCOL, "job_id": job_id, "backend": backend_name,
                             "status": str(job.status()), "completed_utc": utc_now(),
                             "provider_usage": usage, "n_pubs": len(rows),
                             "qpy_sha256": man["provenance"]["qpy_sha256"], "rows": rows})
    nm["audit"].write_text(f"job_id={job_id}\nbackend={backend_name}\nstatus={job.status()}\n"
                           f"pubs_returned={len(returned)}\nprovider_usage={usage}\n")
    print("wrote", nm["result_json"], nm["audit"])
    print("provider usage:", usage)


def submit(args):
    module = load_module(Path(args.driver).resolve(), "t2n_driver")
    nm = names(args.backend, args.replicate, args.shots)
    man, circuits = load_prepared(nm)
    backend, service = get_backend(args, module)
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
    print(f"Submitting {len(pubs)} PUBs x {args.shots} shots to {backend.name} ...")
    job = est.run(pubs)
    job_id = job.job_id()
    nm["job_id"].write_text(job_id + "\n")
    print(f"JOB ID {job_id} (saved to {nm['job_id']}). Waiting for result ...")
    result = job.result()
    write_results(nm, man, circuits, obsnames, result, job, backend.name, job_id)


def recover(args):
    module = load_module(Path(args.driver).resolve(), "t2n_driver")
    nm = names(args.backend, args.replicate, args.shots)
    man, circuits = load_prepared(nm)
    _, service = get_backend(args, module)
    job = service.job(args.recover)
    _, obsnames = make_pubs(circuits)
    write_results(nm, man, circuits, obsnames, job.result(), job, man["backend"], args.recover)


def main():
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--prepare", action="store_true")
    g.add_argument("--submit", action="store_true")
    g.add_argument("--recover", metavar="JOB_ID")
    ap.add_argument("--replicate", required=True, help="e.g. 11, then 12 for the second replicate")
    ap.add_argument("--backend", default=DEFAULT_BACKEND)
    ap.add_argument("--shots", type=int, default=DEFAULT_SHOTS)
    ap.add_argument("--seed", type=int, default=None, help="interleave seed (default: 20261105 + replicate)")
    ap.add_argument("--driver", default="hardware_rq1_rq2_fractional_v2.py")
    ap.add_argument("--pipeline", default="hardware_t2n_mechanism_diag_v3.py")
    ap.add_argument("--fake-backend", action="store_true", help="offline dry run on a fake backend (prepare only)")
    ap.add_argument("--fake-name", default="FakeFez", help="FakeFez, FakeMarrakesh, FakeKingston, FakeTorino")
    ap.add_argument("--design", default="full", choices=["full", "reduced"],
                    help="full: 138-circuit Rep11/Rep12 design; reduced: 58-circuit second-backend design")
    ap.add_argument("--chain", default=None, help="optional physical chain, e.g. 0,1,2,3 (must be a connected path)")
    ap.add_argument("--env-file", default="~/.twinq_ibm.env",
                    help="private credential file (outside the repo) with IBM_QUANTUM_TOKEN= and IBM_QUANTUM_INSTANCE=")
    args = ap.parse_args()
    apply_design(args.design)
    if args.seed is None:
        args.seed = DEFAULT_SEED + int(args.replicate)
    if args.fake_backend:
        import qiskit_ibm_runtime.fake_provider as fp
        args.backend = getattr(fp, args.fake_name)().name
        if not args.prepare:
            raise SystemExit("--fake-backend is only allowed with --prepare")
    if args.prepare:
        prepare(args)
    elif args.submit:
        submit(args)
    else:
        recover(args)


if __name__ == "__main__":
    main()
