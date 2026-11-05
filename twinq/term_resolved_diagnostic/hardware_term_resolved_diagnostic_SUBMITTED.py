#!/usr/bin/env python3
"""
Compact term-resolved diagnostic for the IBM Heron T2n study.

PURPOSE
-------
Resolve which Hamiltonian contributions are responsible for the
observable-dependent RQ1 behaviour already seen in the 3-replicate
fractional-gate experiment.

CONDITIONS
----------
Bare, XY4, T4, T8 at delta = 0.
Sampled Trotter steps: 4, 20, 40 (t = 1, 5, 10).
12 circuits total, 1024 shots/circuit.

MEASURED OBSERVABLES
--------------------
X_i for i=0..3
Z_i for i=0..3
Z_i Z_{i+1} for i=0..2
Total E = E_X + E_Z + E_ZZ
Mz and mean Cij are included as consistency checks.

IMPORTANT
---------
- Uses the same four-qubit chain [0,1,2,3] and the same fixed
  first-order Lie-Trotter step as the final experiment.
- Uses IBM Heron's fractional-gate target.
- The delta variable is NOT varied here; delta=0 only.
- Two boundary barriers per 800 ns preservation window; no internal barriers.
- Preparation mode NEVER submits to QPU. Add --submit only after inspecting.
- Does not overwrite hardware_rq1_rq2_fractional_results.csv/.json.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np
from dotenv import dotenv_values
from qiskit import QuantumCircuit
from qiskit.circuit.library import PauliEvolutionGate
from qiskit.quantum_info import SparsePauliOp, Statevector
from qiskit.synthesis import LieTrotter
from qiskit.transpiler import generate_preset_pass_manager
from qiskit_ibm_runtime import QiskitRuntimeService, EstimatorV2

# --------------------------- configuration ---------------------------
NQ = 4
J = 0.2
HX = 1.0
HZ = 0.1
DT = 0.25
IDLE_WINDOW_NS = 800.0
SHOTS = 1024
BACKEND_NAME = "ibm_fez"
PHYSICAL_CHAIN = [0, 1, 2, 3]
SAMPLE_STEPS = [4, 20, 40]
METHODS = ["bare", "xy4", "t4", "t8"]
DELTA = 0.0
OPTIMIZATION_LEVEL = 1
SEED_TRANSPILER = 12345
OUT_CSV = Path("term_resolved_diagnostic_results.csv")
OUT_JSON = Path("term_resolved_diagnostic_results.json")
OUT_SCHEDULE = Path("term_resolved_diagnostic_schedule_check.csv")
OUT_REFERENCE = Path("term_resolved_diagnostic_ideal_reference.json")
ENV_FILE = Path.home() / "uday" / "twin" / ".env"

# --------------------------- helpers ---------------------------
def pauli_label(n: int, terms: Dict[int, str]) -> str:
    chars = ["I"] * n
    for q, op in terms.items():
        chars[n - 1 - q] = op
    return "".join(chars)


def build_hamiltonian() -> SparsePauliOp:
    terms = []
    for i in range(NQ - 1):
        terms.append((pauli_label(NQ, {i: "Z", i + 1: "Z"}), J))
    for i in range(NQ):
        terms.append((pauli_label(NQ, {i: "X"}), HX))
    for i in range(NQ):
        terms.append((pauli_label(NQ, {i: "Z"}), HZ))
    return SparsePauliOp.from_list(terms)


def build_term_observables() -> Dict[str, SparsePauliOp]:
    obs: Dict[str, SparsePauliOp] = {}
    for i in range(NQ):
        obs[f"X_{i}"] = SparsePauliOp.from_list([(pauli_label(NQ, {i: "X"}), 1.0)])
        obs[f"Z_{i}"] = SparsePauliOp.from_list([(pauli_label(NQ, {i: "Z"}), 1.0)])
    for i in range(NQ - 1):
        obs[f"ZZ_{i}_{i+1}"] = SparsePauliOp.from_list(
            [(pauli_label(NQ, {i: "Z", i + 1: "Z"}), 1.0)]
        )
    obs["Energy"] = build_hamiltonian()
    obs["Mz"] = SparsePauliOp.from_list(
        [(pauli_label(NQ, {i: "Z"}), 1.0 / NQ) for i in range(NQ)]
    )
    pair_count = NQ * (NQ - 1) // 2
    obs["Cij"] = SparsePauliOp.from_list(
        [
            (pauli_label(NQ, {i: "Z", j: "Z"}), 1.0 / pair_count)
            for i in range(NQ)
            for j in range(i + 1, NQ)
        ]
    )
    return obs


def build_trotter_step() -> QuantumCircuit:
    H = build_hamiltonian()
    evolution = PauliEvolutionGate(
        H, time=DT, synthesis=LieTrotter(reps=1, insert_barriers=False)
    )
    step = LieTrotter(reps=1, insert_barriers=False).synthesize(evolution)
    if not isinstance(step, QuantumCircuit):
        raise TypeError("Lie-Trotter synthesis did not return QuantumCircuit")
    return step


def load_account2_credentials() -> Tuple[str, str | None]:
    """Load *only* the IBM credentials stored in ~/uday/twin/.env.

    Required:
        IBM_QUANTUM_TOKEN=<44-character IBM Quantum Platform API key>

    Optional:
        IBM_QUANTUM_INSTANCE=<instance name or CRN>

    No token is read from Qiskit saved-account files and no instance is
    invented by this script.  If an instance is present in .env, it is passed
    exactly as configured there.  If it is absent, the script requests
    automatic instance selection from the IBM Quantum Platform API.
    """
    if not ENV_FILE.exists():
        raise FileNotFoundError(f"Missing credential file: {ENV_FILE}")

    vals = dotenv_values(ENV_FILE)
    token_value = vals.get("IBM_QUANTUM_TOKEN")
    if not token_value or not str(token_value).strip():
        raise RuntimeError(
            f"IBM_QUANTUM_TOKEN is missing or empty in {ENV_FILE}. "
            "Do not hard-code the API key in this script."
        )

    token = str(token_value).strip()
    instance_value = vals.get("IBM_QUANTUM_INSTANCE")
    instance = str(instance_value).strip() if instance_value and str(instance_value).strip() else None

    print("ACCOUNT 2 CREDENTIAL CHECK")
    print(f"Credential file: {ENV_FILE}")
    print("Token source:    IBM_QUANTUM_TOKEN")
    print("Token status:    loaded")
    print(
        "Instance source: IBM_QUANTUM_INSTANCE"
        if instance is not None
        else "Instance source: IBM_QUANTUM_INSTANCE not set"
    )
    print(f"Instance:        {instance if instance is not None else 'automatic selection by IBM Quantum Platform'}")
    print("Token value is NOT printed.")
    return token, instance


def ns_to_dt(backend, ns: float) -> int:
    return int(round((ns * 1e-9) / backend.target.dt))


def distribute_integer(total: int, count: int) -> List[int]:
    q, r = divmod(total, count)
    return [q + (1 if i < r else 0) for i in range(count)]


def t2n_phases(n: int) -> List[float]:
    phases = []
    for k in range(1, 2 * n + 1):
        phases.append(((k - 1) * (n - k) / n * math.pi) % (2 * math.pi))
    return phases


def dd_phases(method: str) -> List[float]:
    if method == "xy4":
        return [0.0, math.pi / 2.0, 0.0, math.pi / 2.0]
    if method == "t4":
        return t2n_phases(2)
    if method == "t8":
        return t2n_phases(4)
    raise ValueError(method)


def get_rx_duration_dt(backend) -> int:
    durations = []
    for q in PHYSICAL_CHAIN:
        props = backend.target["rx"].get((q,)) if "rx" in backend.target.operation_names else None
        if props is not None and props.duration is not None:
            durations.append(float(props.duration))
    if not durations:
        raise RuntimeError("No native RX duration available on selected chain")
    return int(round(max(durations) / backend.target.dt))


def append_fractional_pi(qc: QuantumCircuit, q: int, phase: float):
    qc.rz(phase, q)
    qc.rx(math.pi, q)
    qc.rz(-phase, q)


def append_bare_window(qc: QuantumCircuit, backend):
    wdt = ns_to_dt(backend, IDLE_WINDOW_NS)
    qc.barrier(*range(NQ))
    for q in range(NQ):
        qc.delay(wdt, q, unit="dt")
    qc.barrier(*range(NQ))


def append_dd_window(qc: QuantumCircuit, backend, rx_duration_dt: int, method: str):
    phases = dd_phases(method)
    wdt = ns_to_dt(backend, IDLE_WINDOW_NS)
    n = len(phases)
    free = wdt - n * rx_duration_dt
    if free <= 0:
        raise RuntimeError("DD sequence does not fit in 800 ns window")
    gaps = distribute_integer(free, n + 1)
    qc.barrier(*range(NQ))
    for q in range(NQ):
        qc.delay(gaps[0], q, unit="dt")
    for idx, phase in enumerate(phases):
        for q in range(NQ):
            append_fractional_pi(qc, q, phase)
        for q in range(NQ):
            qc.delay(gaps[idx + 1], q, unit="dt")
    qc.barrier(*range(NQ))


def verify_schedule(circuit: QuantumCircuit, backend) -> List[Dict[str, Any]]:
    if not hasattr(circuit, "op_start_times"):
        raise RuntimeError("Scheduled circuit has no op_start_times")
    starts = list(circuit.op_start_times)
    bars = [i for i, item in enumerate(circuit.data) if item.operation.name == "barrier"]
    k = int(circuit.metadata["step"])
    if len(bars) != 2 * k:
        raise RuntimeError(f"{circuit.name}: expected {2*k} barriers, found {len(bars)}")
    out = []
    for w in range(k):
        a = int(starts[bars[2*w]]); b = int(starts[bars[2*w+1]])
        dur_dt = b - a
        dur_ns = dur_dt * backend.target.dt * 1e9
        out.append({"window": w, "start_dt": a, "end_dt": b, "duration_ns": float(dur_ns), "error_ns": float(dur_ns-IDLE_WINDOW_NS)})
    return out


def ideal_reference(step_circuit: QuantumCircuit) -> Dict[str, Dict[str, float]]:
    obs = build_term_observables()
    state = Statevector.from_label("0" * NQ)
    ref: Dict[str, Dict[str, float]] = {}
    for k in range(1, max(SAMPLE_STEPS)+1):
        state = state.evolve(step_circuit)
        if k in SAMPLE_STEPS:
            ref[str(k)] = {name: float(np.real(state.expectation_value(op))) for name, op in obs.items()}
    return ref


def build_circuits(backend, step_circuit: QuantumCircuit, rx_duration_dt: int) -> List[QuantumCircuit]:
    circuits = []
    for method in METHODS:
        for step in SAMPLE_STEPS:
            qc = QuantumCircuit(NQ, name=f"{method}_k{step}")
            for _ in range(step):
                qc.compose(step_circuit, qubits=range(NQ), inplace=True)
                if method == "bare":
                    append_bare_window(qc, backend)
                else:
                    append_dd_window(qc, backend, rx_duration_dt, method)
            qc.metadata = {
                "method": method, "delta": 0.0, "step": int(step), "time": float(step*DT),
                "physical_chain": PHYSICAL_CHAIN, "fractional_gates": True,
                "target_window_ns": IDLE_WINDOW_NS, "experiment": "term_resolved_diagnostic"
            }
            circuits.append(qc)
    return circuits


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--submit", action="store_true")
    args = parser.parse_args()

    print("="*72); print("IBM HERON TERM-RESOLVED T2n DIAGNOSTIC"); print("="*72)
    token, instance = load_account2_credentials()

    # The API key is the ONLY authentication credential read by this script.
    # The optional instance, when present, is read only from the same .env file.
    service_kwargs = {
        "channel": "ibm_quantum_platform",
        "token": token,
    }
    if instance is not None:
        service_kwargs["instance"] = instance

    service = QiskitRuntimeService(**service_kwargs)
    backend = service.backend(BACKEND_NAME, use_fractional_gates=True)
    status = backend.status()
    print(f"Backend: {backend.name}")
    print(f"Qubits: {backend.num_qubits}")
    print(f"Operational: {status.operational}")
    print(f"Pending jobs: {status.pending_jobs}")
    if not status.operational: raise RuntimeError("Backend is not operational")
    if backend.num_qubits != 156: raise RuntimeError(f"Expected 156 qubits, got {backend.num_qubits}")
    ops = sorted(backend.target.operation_names)
    print(f"Fractional RX target: {'PASS' if 'rx' in ops else 'FAIL'}")
    print(f"Fractional RZZ target: {'PASS' if 'rzz' in ops else 'FAIL'}")
    if "rx" not in ops or "rzz" not in ops: raise RuntimeError("Required fractional operations unavailable")
    backend_dt = float(backend.target.dt)
    rx_duration_dt = get_rx_duration_dt(backend)
    print(f"Chain: {PHYSICAL_CHAIN}")
    print(f"dt: {backend_dt:.3e} s; RX duration: {rx_duration_dt} dt")
    wdt = ns_to_dt(backend, IDLE_WINDOW_NS)
    print(f"Window: {IDLE_WINDOW_NS:.1f} ns = {wdt} dt")
    step = build_trotter_step()
    print(f"Trotter step depth={step.depth()} size={step.size()} ops={dict(step.count_ops())}")
    ref = ideal_reference(step)
    OUT_REFERENCE.write_text(json.dumps(ref, indent=2))

    circuits = build_circuits(backend, step, rx_duration_dt)
    print(f"Circuits: {len(circuits)} (4 methods x 3 time points)")
    pm = generate_preset_pass_manager(
        optimization_level=OPTIMIZATION_LEVEL,
        backend=backend,
        initial_layout=PHYSICAL_CHAIN,
        scheduling_method="alap",
        seed_transpiler=SEED_TRANSPILER,
    )
    isa = []
    schedule_rows = []
    for idx, c in enumerate(circuits, 1):
        t = pm.run(c)
        meta = dict(c.metadata or {})
        meta["transpiled_depth"] = int(t.depth()); meta["transpiled_size"] = int(t.size())
        t.metadata = meta
        checks = verify_schedule(t, backend)
        for chk in checks:
            schedule_rows.append({"circuit_index": idx, "method": meta["method"], "step": meta["step"], **chk})
        counts = t.count_ops()
        if meta["method"] != "bare":
            if "rx" not in counts:
                raise RuntimeError(f"{t.name}: native RX not retained")
            if "rzz" not in counts:
                raise RuntimeError(f"{t.name}: native RZZ not retained")
        isa.append(t)
        print(f"[{idx:02d}/12] {meta['method']:>4s} k={meta['step']:02d} depth={t.depth():4d} windows={len(checks):02d}")
    max_err = max(abs(x["error_ns"]) for x in schedule_rows) if schedule_rows else 0.0
    print(f"Schedule windows checked: {len(schedule_rows)}; max error={max_err:.3g} ns")
    if max_err > backend_dt * 1e9 * 1.5: raise RuntimeError("800 ns timing verification FAILED")
    with OUT_SCHEDULE.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(schedule_rows[0].keys())); w.writeheader(); w.writerows(schedule_rows)
    print("All pre-flight checks PASS")

    obs = build_term_observables()
    names = [f"X_{i}" for i in range(NQ)] + [f"Z_{i}" for i in range(NQ)] + [f"ZZ_{i}_{i+1}" for i in range(NQ-1)] + ["Energy", "Mz", "Cij"]
    pubs = []
    for c in isa:
        applied = [obs[name].apply_layout(c.layout) for name in names]
        pubs.append((c, applied))

    print("="*72)
    print("TERM-RESOLVED DIAGNOSTIC PREPARATION COMPLETE")
    print("="*72)
    print("No QPU job was submitted.")
    print("Prepared files:")
    print(f"  {OUT_REFERENCE}")
    print(f"  {OUT_SCHEDULE}")
    print("Measurement channels:")
    print("  X_0..X_3, Z_0..Z_3, ZZ_0_1, ZZ_1_2, ZZ_2_3, Energy, Mz, Cij")

    if not args.submit:
        return

    estimator = EstimatorV2(mode=backend)
    estimator.options.resilience_level = 0
    estimator.options.default_shots = SHOTS
    estimator.options.dynamical_decoupling.enable = False
    estimator.options.twirling.enable_gates = False
    estimator.options.twirling.enable_measure = False
    print("Submitting 12 PUBs...")
    job = estimator.run(pubs)
    job_id = job.job_id()
    print(f"JOB ID: {job_id}")
    result = job.result()
    provider_usage = {}
    for key, fn in [("job_usage", job.usage), ("job_metrics", job.metrics)]:
        try: provider_usage[key] = fn()
        except Exception as exc: provider_usage[key+"_error"] = repr(exc)

    rows = []
    for i, pub_result in enumerate(result):
        c = isa[i]; meta = dict(c.metadata or {})
        evs = np.asarray(pub_result.data.evs, dtype=float).reshape(-1)
        stds = np.asarray(pub_result.data.stds, dtype=float).reshape(-1)
        if len(evs) != len(names): raise RuntimeError(f"Expected {len(names)} observables, got {len(evs)}")
        ref = ref[str(meta["step"])]
        row = {"job_id": job_id, "backend": backend.name, "method": meta["method"], "delta": 0.0,
               "step": meta["step"], "time": meta["time"], "shots": SHOTS}
        for name, value, stderr in zip(names, evs, stds):
            row[name] = float(value); row[name+"_stderr"] = float(stderr); row[name+"_ref"] = float(ref[name])
            row[name+"_error"] = float(value - ref[name])
        # Explicit Hamiltonian pieces reconstructed from term-resolved expectations.
        ex = HX * sum(row[f"X_{i}"] for i in range(NQ))
        ez = HZ * sum(row[f"Z_{i}"] for i in range(NQ))
        ezz = J * sum(row[f"ZZ_{i}_{i+1}"] for i in range(NQ-1))
        ex_ref = HX * sum(ref[f"X_{i}"] for i in range(NQ))
        ez_ref = HZ * sum(ref[f"Z_{i}"] for i in range(NQ))
        ezz_ref = J * sum(ref[f"ZZ_{i}_{i+1}"] for i in range(NQ-1))
        row.update({"E_X": float(ex), "E_Z": float(ez), "E_ZZ": float(ezz), "E_reconstructed": float(ex+ez+ezz),
                    "E_X_ref": float(ex_ref), "E_Z_ref": float(ez_ref), "E_ZZ_ref": float(ezz_ref),
                    "E_X_error": float(ex-ex_ref), "E_Z_error": float(ez-ez_ref), "E_ZZ_error": float(ezz-ezz_ref),
                    "transpiled_depth": int(meta["transpiled_depth"]), "transpiled_size": int(meta["transpiled_size"])})
        rows.append(row)
    with OUT_CSV.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    bundle = {"experiment": "term-resolved IBM Heron T2n diagnostic", "job_id": job_id,
              "backend": backend.name, "provider_usage": provider_usage,
              "configuration": {"shots": SHOTS, "methods": METHODS, "sample_steps": SAMPLE_STEPS,
                                 "chain": PHYSICAL_CHAIN, "delta": 0.0, "window_ns": IDLE_WINDOW_NS,
                                 "fractional_gates": True, "runtime_dd": False, "twirling_gates": False,
                                 "twirling_measure": False, "resilience_level": 0},
              "observable_names": names, "trajectory_results": rows,
              "note": "delta=0 only; term-resolved measurement is a diagnostic, not a replacement for the final RQ1/RQ2 dataset."}
    OUT_JSON.write_text(json.dumps(bundle, indent=2, default=str))
    print("="*72); print("TERM-RESOLVED DIAGNOSTIC COMPLETE"); print("="*72)
    print(f"JOB ID: {job_id}"); print(f"CSV: {OUT_CSV}"); print(f"JSON: {OUT_JSON}"); print(json.dumps(provider_usage, indent=2, default=str))

if __name__ == "__main__":
    main()
