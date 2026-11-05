#!/usr/bin/env python3
"""
FINAL, reproducible term-resolved diagnostic for the IBM Heron T2n study.

Scientific design
-----------------
Hamiltonian:
    H = J sum_i Z_i Z_{i+1} + h_x sum_i X_i + h_z sum_i Z_i

Parameters:
    N = 4
    J = 0.2
    h_x = 1.0
    h_z = 0.1
    dt = 0.25
    sampled steps = [4, 20, 40]
    physical chain = [0, 1, 2, 3]

Four conditions:
    bare, XY4, T4 (T2n n=2), T8 (T2n n=4)

Each Trotter step is followed by an exactly scheduled 800 ns
preservation window. Heron's backend grid is used; the window is
verified from the ALAP-scheduled circuit operation start times.

Term-resolved observables:
    X_0 ... X_3
    Z_0 ... Z_3
    ZZ_0_1, ZZ_1_2, ZZ_2_3
    Energy, Mz, Cij

The energy is reconstructed independently from the measured terms:
    E_X  = h_x * sum_i <X_i>
    E_Z  = h_z * sum_i <Z_i>
    E_ZZ = J   * sum_i <Z_i Z_{i+1}>
    E_reconstructed = E_X + E_Z + E_ZZ

The ideal reference is the SAME fixed first-order Lie-Trotter
trajectory used in the main study. The preservation window is an
identity in the ideal reference because XY4/T2n pulse blocks are
explicitly checked to equal the identity up to global phase.

IMPORTANT
---------
* API key is read ONLY from ~/uday/twin/.env, variable IBM_QUANTUM_TOKEN.
* No API key is hard-coded or printed.
* IBM_QUANTUM_INSTANCE is optional and is used only when explicitly set
  in .env. If absent, current IBM Quantum Platform automatic instance
  selection is used.
* This script never creates a second job when used with --recover.
* The already-submitted job daqlb42kqcdc73aatlh0 is recoverable without
  another QPU submission.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import platform
from pathlib import Path
from typing import Any

import numpy as np
from dotenv import dotenv_values

from qiskit import QuantumCircuit, __version__ as qiskit_version
from qiskit.circuit.library import PauliEvolutionGate
from qiskit.quantum_info import Operator, SparsePauliOp, Statevector
from qiskit.synthesis import LieTrotter
from qiskit.transpiler import generate_preset_pass_manager
from qiskit_ibm_runtime import EstimatorV2, QiskitRuntimeService

# --------------------------- fixed experiment ---------------------------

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

OPTIMIZATION_LEVEL = 1
SEED_TRANSPILER = 12345

ENV_FILE = Path.home() / "uday" / "twin" / ".env"

OUT_CSV = Path("term_resolved_diagnostic_results.csv")
OUT_JSON = Path("term_resolved_diagnostic_results.json")
OUT_SCHEDULE = Path("term_resolved_diagnostic_schedule_check.csv")
OUT_REFERENCE = Path("term_resolved_diagnostic_ideal_reference.json")
OUT_JOB = Path("term_resolved_diagnostic_job.json")

DEFAULT_EXISTING_JOB = "daqlb42kqcdc73aatlh0"


# --------------------------- physics helpers ---------------------------

def pauli_label(n: int, terms: dict[int, str]) -> str:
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


def build_term_observables() -> dict[str, SparsePauliOp]:
    obs: dict[str, SparsePauliOp] = {}

    for i in range(NQ):
        obs[f"X_{i}"] = SparsePauliOp.from_list(
            [(pauli_label(NQ, {i: "X"}), 1.0)]
        )
        obs[f"Z_{i}"] = SparsePauliOp.from_list(
            [(pauli_label(NQ, {i: "Z"}), 1.0)]
        )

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
            (
                pauli_label(NQ, {i: "Z", j: "Z"}),
                1.0 / pair_count,
            )
            for i in range(NQ)
            for j in range(i + 1, NQ)
        ]
    )

    return obs


def build_trotter_step() -> QuantumCircuit:
    hamiltonian = build_hamiltonian()

    evolution = PauliEvolutionGate(
        hamiltonian,
        time=DT,
        synthesis=LieTrotter(reps=1, insert_barriers=False),
    )

    step = LieTrotter(reps=1, insert_barriers=False).synthesize(evolution)

    if not isinstance(step, QuantumCircuit):
        raise TypeError("Lie-Trotter synthesis did not return QuantumCircuit")

    return step


# --------------------------- DD definitions ---------------------------

def t2n_phases(n: int) -> list[float]:
    """
    T2n phase rule used in the manuscript.

    Returns 2n phases modulo 2*pi.
    """
    phases: list[float] = []

    for k in range(1, 2 * n + 1):
        phi = (k - 1) * (n - k) / n * math.pi
        phases.append(phi % (2.0 * math.pi))

    return phases


def dd_phases(method: str) -> list[float]:
    if method == "xy4":
        return [
            0.0,
            math.pi / 2.0,
            0.0,
            math.pi / 2.0,
        ]

    if method == "t4":
        return t2n_phases(2)

    if method == "t8":
        return t2n_phases(4)

    raise ValueError(f"Unknown DD method: {method}")


def append_fractional_pi(qc: QuantumCircuit, q: int, phase: float) -> None:
    """
    R_phi(pi) = Rz(phi) Rx(pi) Rz(-phi).

    Global phases are irrelevant for expectation values.
    """
    qc.rz(phase, q)
    qc.rx(math.pi, q)
    qc.rz(-phase, q)


def verify_dd_identity(method: str, tolerance: float = 1e-10) -> None:
    """
    Verify that the pulse block used for the ideal reference is identity
    up to global phase.

    This is a scientific guard against accidentally comparing the hardware
    circuit to an ideal reference that omitted a non-identity DD operation.
    """
    phases = dd_phases(method)

    qc = QuantumCircuit(1)

    for phase in phases:
        append_fractional_pi(qc, 0, phase)

    unitary = np.asarray(Operator(qc).data, dtype=complex)

    phase = unitary[0, 0]

    if abs(phase) < 1.0 - tolerance:
        raise RuntimeError(
            f"{method}: DD block is not unitary as expected."
        )

    target = phase * np.eye(2, dtype=complex)
    err = float(np.max(np.abs(unitary - target)))

    if err > tolerance:
        raise RuntimeError(
            f"{method}: DD pulse block is not identity up to global phase; "
            f"max deviation={err:.3e}"
        )


# --------------------------- account / backend ---------------------------

def load_credentials() -> tuple[str, str | None]:
    if not ENV_FILE.exists():
        raise FileNotFoundError(f"Missing credential file: {ENV_FILE}")

    values = dotenv_values(ENV_FILE)

    token = values.get("IBM_QUANTUM_TOKEN")
    if token is None or not str(token).strip():
        raise RuntimeError(
            f"IBM_QUANTUM_TOKEN is missing from {ENV_FILE}"
        )

    token = str(token).strip()

    instance_value = values.get("IBM_QUANTUM_INSTANCE")
    instance = (
        str(instance_value).strip()
        if instance_value is not None and str(instance_value).strip()
        else None
    )

    print("ACCOUNT CREDENTIAL CHECK")
    print(f"Credential file: {ENV_FILE}")
    print("Token source:    IBM_QUANTUM_TOKEN")
    print("Token status:    loaded")
    if instance is None:
        print("Instance source: IBM_QUANTUM_INSTANCE not set")
        print("Instance:        automatic selection by IBM Quantum Platform")
    else:
        print("Instance source: IBM_QUANTUM_INSTANCE")
        print(f"Instance:        {instance}")
    print("Token value is NOT printed.")

    return token, instance


def make_service(token: str, instance: str | None) -> QiskitRuntimeService:
    kwargs: dict[str, Any] = {
        "channel": "ibm_quantum_platform",
        "token": token,
    }

    if instance is not None:
        kwargs["instance"] = instance

    return QiskitRuntimeService(**kwargs)


# --------------------------- backend timing ---------------------------

def ns_to_dt(backend: Any, ns: float) -> int:
    return int(round((ns * 1e-9) / float(backend.target.dt)))


def distribute_integer(total: int, count: int) -> list[int]:
    if total < 0:
        raise ValueError("total must be non-negative")

    q, r = divmod(total, count)
    return [q + (1 if i < r else 0) for i in range(count)]


def get_rx_duration_dt(backend: Any) -> int:
    durations: list[float] = []

    for q in PHYSICAL_CHAIN:
        props = backend.target["rx"].get((q,))
        if props is not None and props.duration is not None:
            durations.append(float(props.duration))

    if not durations:
        raise RuntimeError("No native RX duration found on selected chain")

    return int(round(max(durations) / float(backend.target.dt)))


def append_bare_window(qc: QuantumCircuit, backend: Any) -> None:
    window_dt = ns_to_dt(backend, IDLE_WINDOW_NS)

    qc.barrier(*range(NQ))

    for q in range(NQ):
        qc.delay(window_dt, q, unit="dt")

    qc.barrier(*range(NQ))


def append_dd_window(
    qc: QuantumCircuit,
    backend: Any,
    rx_duration_dt: int,
    method: str,
) -> None:
    phases = dd_phases(method)
    window_dt = ns_to_dt(backend, IDLE_WINDOW_NS)

    pulse_count = len(phases)
    free_dt = window_dt - pulse_count * rx_duration_dt

    if free_dt <= 0:
        raise RuntimeError(
            f"{method}: 800 ns window does not fit "
            f"{pulse_count} RX(pi) pulses"
        )

    gaps = distribute_integer(free_dt, pulse_count + 1)

    qc.barrier(*range(NQ))

    for q in range(NQ):
        qc.delay(gaps[0], q, unit="dt")

    for idx, phase in enumerate(phases):
        for q in range(NQ):
            append_fractional_pi(qc, q, phase)

        for q in range(NQ):
            qc.delay(gaps[idx + 1], q, unit="dt")

    qc.barrier(*range(NQ))


def verify_schedule(
    circuit: QuantumCircuit,
    backend: Any,
) -> list[dict[str, Any]]:
    if not hasattr(circuit, "op_start_times"):
        raise RuntimeError(
            f"{circuit.name}: circuit has no op_start_times; "
            "ALAP scheduling verification cannot be performed."
        )

    starts = list(circuit.op_start_times)

    barriers = [
        i
        for i, item in enumerate(circuit.data)
        if item.operation.name == "barrier"
    ]

    step = int(circuit.metadata["step"])
    expected_barriers = 2 * step

    if len(barriers) != expected_barriers:
        raise RuntimeError(
            f"{circuit.name}: expected {expected_barriers} barriers, "
            f"found {len(barriers)}"
        )

    rows: list[dict[str, Any]] = []

    for w in range(step):
        start_dt = int(starts[barriers[2 * w]])
        end_dt = int(starts[barriers[2 * w + 1]])

        duration_dt = end_dt - start_dt
        duration_ns = duration_dt * float(backend.target.dt) * 1e9
        error_ns = duration_ns - IDLE_WINDOW_NS

        rows.append(
            {
                "window": w,
                "start_dt": start_dt,
                "end_dt": end_dt,
                "duration_ns": float(duration_ns),
                "error_ns": float(error_ns),
            }
        )

    return rows


# --------------------------- ideal reference ---------------------------

def ideal_reference() -> dict[str, dict[str, float]]:
    """
    Ideal fixed-dt Lie-Trotter trajectory.

    The DD block is not inserted here because verify_dd_identity() proves
    that each XY4/T2n pulse block is identity up to global phase. Therefore
    the correct noiseless reference for all four conditions is the same
    fixed-dt Lie-Trotter trajectory.
    """
    for method in METHODS:
        if method != "bare":
            verify_dd_identity(method)

    step_circuit = build_trotter_step()
    observables = build_term_observables()

    state = Statevector.from_label("0" * NQ)
    reference: dict[str, dict[str, float]] = {}

    for k in range(1, max(SAMPLE_STEPS) + 1):
        state = state.evolve(step_circuit)

        if k in SAMPLE_STEPS:
            reference[str(k)] = {
                name: float(
                    np.real(state.expectation_value(operator))
                )
                for name, operator in observables.items()
            }

    return reference


# --------------------------- circuit construction ---------------------------

def build_circuits(
    backend: Any,
    step_circuit: QuantumCircuit,
    rx_duration_dt: int,
) -> list[QuantumCircuit]:
    circuits: list[QuantumCircuit] = []

    for method in METHODS:
        for step in SAMPLE_STEPS:
            qc = QuantumCircuit(
                NQ,
                name=f"{method}_k{step}",
            )

            for _ in range(step):
                # Exact same fixed Lie-Trotter step is repeated.
                qc.compose(
                    step_circuit,
                    qubits=range(NQ),
                    inplace=True,
                )

                if method == "bare":
                    append_bare_window(qc, backend)
                else:
                    append_dd_window(
                        qc,
                        backend,
                        rx_duration_dt,
                        method,
                    )

            qc.metadata = {
                "method": method,
                "delta": 0.0,
                "step": int(step),
                "time": float(step * DT),
                "physical_chain": list(PHYSICAL_CHAIN),
                "fractional_gates": True,
                "target_window_ns": IDLE_WINDOW_NS,
                "experiment": "term_resolved_diagnostic",
            }

            circuits.append(qc)

    return circuits


# --------------------------- preparation ---------------------------

def prepare(
    service: QiskitRuntimeService,
) -> tuple[Any, list[QuantumCircuit], list[dict[str, Any]], dict[str, dict[str, float]]]:
    backend = service.backend(
        BACKEND_NAME,
        use_fractional_gates=True,
    )

    status = backend.status()

    print(f"Backend: {backend.name}")
    print(f"Qubits: {backend.num_qubits}")
    print(f"Operational: {status.operational}")
    print(f"Pending jobs: {status.pending_jobs}")

    if not status.operational:
        raise RuntimeError("Selected backend is not operational")

    if backend.num_qubits != 156:
        raise RuntimeError(
            f"Expected 156 programmable qubits, "
            f"got {backend.num_qubits}"
        )

    operations = set(backend.target.operation_names)

    rx_ok = "rx" in operations
    rzz_ok = "rzz" in operations

    print(f"Fractional RX target: {'PASS' if rx_ok else 'FAIL'}")
    print(f"Fractional RZZ target: {'PASS' if rzz_ok else 'FAIL'}")

    if not rx_ok:
        raise RuntimeError("Native RX target is unavailable")

    if not rzz_ok:
        raise RuntimeError("Native RZZ target is unavailable")

    backend_dt = float(backend.target.dt)
    rx_duration_dt = get_rx_duration_dt(backend)
    window_dt = ns_to_dt(backend, IDLE_WINDOW_NS)

    print(f"Chain: {PHYSICAL_CHAIN}")
    print(f"dt: {backend_dt:.3e} s; RX duration: {rx_duration_dt} dt")
    print(f"Window: {IDLE_WINDOW_NS:.1f} ns = {window_dt} dt")

    step_circuit = build_trotter_step()

    print(
        "Trotter step "
        f"depth={step_circuit.depth()} "
        f"size={step_circuit.size()} "
        f"ops={dict(step_circuit.count_ops())}"
    )

    reference = ideal_reference()
    OUT_REFERENCE.write_text(
        json.dumps(reference, indent=2)
    )

    circuits = build_circuits(
        backend,
        step_circuit,
        rx_duration_dt,
    )

    print(
        f"Circuits: {len(circuits)} "
        "(4 methods x 3 time points)"
    )

    pass_manager = generate_preset_pass_manager(
        optimization_level=OPTIMIZATION_LEVEL,
        backend=backend,
        initial_layout=PHYSICAL_CHAIN,
        scheduling_method="alap",
        seed_transpiler=SEED_TRANSPILER,
    )

    isa: list[QuantumCircuit] = []
    schedule_rows: list[dict[str, Any]] = []

    for index, circuit in enumerate(circuits, 1):
        transpiled = pass_manager.run(circuit)

        metadata = dict(circuit.metadata or {})
        metadata["transpiled_depth"] = int(
            transpiled.depth()
        )
        metadata["transpiled_size"] = int(
            transpiled.size()
        )
        transpiled.metadata = metadata

        checks = verify_schedule(
            transpiled,
            backend,
        )

        for check in checks:
            schedule_rows.append(
                {
                    "circuit_index": index,
                    "method": metadata["method"],
                    "step": metadata["step"],
                    **check,
                }
            )

        if (
            metadata["method"] != "bare"
            and "rx" not in transpiled.count_ops()
        ):
            raise RuntimeError(
                f"{transpiled.name}: native RX gates were not retained"
            )

        isa.append(transpiled)

        print(
            f"[{index:02d}/12] "
            f"{metadata['method']:>4s} "
            f"k={metadata['step']:02d} "
            f"depth={transpiled.depth():4d} "
            f"windows={len(checks):02d}"
        )

    max_error = max(
        abs(row["error_ns"])
        for row in schedule_rows
    )

    print(
        f"Schedule windows checked: "
        f"{len(schedule_rows)}; "
        f"max error={max_error:.3g} ns"
    )

    tolerance_ns = float(backend.target.dt) * 1e9 * 1.5

    if max_error > tolerance_ns:
        raise RuntimeError(
            "800 ns timing verification FAILED: "
            f"max error={max_error:.3g} ns"
        )

    if not any(
        "rzz" in circuit.count_ops()
        for circuit in isa
    ):
        raise RuntimeError(
            "No transpiled circuit retained native RZZ"
        )

    with OUT_SCHEDULE.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(schedule_rows[0].keys()),
        )
        writer.writeheader()
        writer.writerows(schedule_rows)

    print("All pre-flight checks PASS")

    return backend, isa, schedule_rows, reference


# --------------------------- Estimator PUB construction ---------------------------

def observable_names() -> list[str]:
    return (
        [f"X_{i}" for i in range(NQ)]
        + [f"Z_{i}" for i in range(NQ)]
        + [f"ZZ_{i}_{i+1}" for i in range(NQ - 1)]
        + ["Energy", "Mz", "Cij"]
    )


def build_pubs(
    isa: list[QuantumCircuit],
) -> list[tuple[QuantumCircuit, list[SparsePauliOp]]]:
    observables = build_term_observables()
    names = observable_names()

    pubs = []

    for circuit in isa:
        isa_observables = [
            observables[name].apply_layout(circuit.layout)
            for name in names
        ]
        pubs.append(
            (
                circuit,
                isa_observables,
            )
        )

    return pubs


# --------------------------- result processing ---------------------------

def flatten_result_array(value: Any) -> np.ndarray:
    array = np.asarray(value, dtype=float).reshape(-1)

    if array.size == 0:
        raise RuntimeError("Estimator returned an empty array")

    return array


def get_standard_errors(pub_result: Any, expected: int) -> np.ndarray:
    """
    With resilience_level=0 and twirling disabled, stds is the estimator
    standard error associated with each expectation value.
    """
    if not hasattr(pub_result.data, "stds"):
        raise RuntimeError(
            "Estimator result does not contain 'stds'"
        )

    values = flatten_result_array(
        pub_result.data.stds
    )

    if values.size != expected:
        raise RuntimeError(
            f"Expected {expected} standard errors, "
            f"got {values.size}"
        )

    return values


def reconstruct_energy(row: dict[str, Any]) -> tuple[float, float, float]:
    e_x = HX * sum(
        float(row[f"X_{i}"])
        for i in range(NQ)
    )

    e_z = HZ * sum(
        float(row[f"Z_{i}"])
        for i in range(NQ)
    )

    e_zz = J * sum(
        float(row[f"ZZ_{i}_{i+1}"])
        for i in range(NQ - 1)
    )

    return e_x, e_z, e_zz


def process_result(
    job: Any,
    backend: Any,
    reference: dict[str, dict[str, float]],
) -> None:
    result = job.result()

    names = observable_names()

    if len(result) != len(METHODS) * len(SAMPLE_STEPS):
        raise RuntimeError(
            f"Expected 12 PUB results, got {len(result)}"
        )

    rows: list[dict[str, Any]] = []

    for pub_index, pub_result in enumerate(result):
        method_index, step_index = divmod(
            pub_index,
            len(SAMPLE_STEPS),
        )

        method = METHODS[method_index]
        step = SAMPLE_STEPS[step_index]

        evs = flatten_result_array(
            pub_result.data.evs
        )

        if evs.size != len(names):
            raise RuntimeError(
                f"PUB {pub_index}: expected "
                f"{len(names)} observables, got {evs.size}"
            )

        stds = get_standard_errors(
            pub_result,
            len(names),
        )

        ref_step = reference[str(step)]

        row: dict[str, Any] = {
            "job_id": job.job_id(),
            "backend": backend.name,
            "method": method,
            "delta": 0.0,
            "step": int(step),
            "time": float(step * DT),
            "shots": SHOTS,
        }

        for name, value, stderr in zip(
            names,
            evs,
            stds,
        ):
            value = float(value)
            stderr = float(stderr)
            ref_value = float(ref_step[name])

            row[name] = value
            row[f"{name}_stderr"] = stderr
            row[f"{name}_ref"] = ref_value
            row[f"{name}_error"] = value - ref_value

        e_x, e_z, e_zz = reconstruct_energy(row)

        row["E_X"] = e_x
        row["E_Z"] = e_z
        row["E_ZZ"] = e_zz
        row["E_reconstructed"] = e_x + e_z + e_zz
        row["E_reconstruction_residual"] = (
            row["Energy"] - row["E_reconstructed"]
        )

        ref_ex = HX * sum(
            ref_step[f"X_{i}"]
            for i in range(NQ)
        )
        ref_ez = HZ * sum(
            ref_step[f"Z_{i}"]
            for i in range(NQ)
        )
        ref_ezz = J * sum(
            ref_step[f"ZZ_{i}_{i+1}"]
            for i in range(NQ - 1)
        )

        row["E_X_ref"] = float(ref_ex)
        row["E_Z_ref"] = float(ref_ez)
        row["E_ZZ_ref"] = float(ref_ezz)
        row["E_reconstructed_ref"] = float(
            ref_ex + ref_ez + ref_ezz
        )

        row["E_X_error"] = float(e_x - ref_ex)
        row["E_Z_error"] = float(e_z - ref_ez)
        row["E_ZZ_error"] = float(e_zz - ref_ezz)
        row["E_reconstructed_error"] = float(
            row["E_reconstructed"]
            - row["E_reconstructed_ref"]
        )

        circuit_metadata = pub_result.metadata.get(
            "circuit_metadata",
            {},
        )

        row["result_metadata_circuit"] = json.dumps(
            circuit_metadata,
            default=str,
        )

        rows.append(row)

    with OUT_CSV.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(rows[0].keys()),
        )
        writer.writeheader()
        writer.writerows(rows)

    provider_usage: dict[str, Any] = {}

    try:
        provider_usage["job_usage"] = job.usage()
    except Exception as exc:
        provider_usage["job_usage_error"] = repr(exc)

    try:
        provider_usage["job_metrics"] = job.metrics()
    except Exception as exc:
        provider_usage["job_metrics_error"] = repr(exc)

    bundle = {
        "experiment": (
            "Term-resolved IBM Heron T2n diagnostic"
        ),
        "job_id": job.job_id(),
        "backend": backend.name,
        "scientific_model": {
            "NQ": NQ,
            "J": J,
            "HX": HX,
            "HZ": HZ,
            "DT": DT,
            "initial_state": "|0000>",
        },
        "configuration": {
            "shots": SHOTS,
            "methods": METHODS,
            "sample_steps": SAMPLE_STEPS,
            "physical_chain": PHYSICAL_CHAIN,
            "delta": 0.0,
            "window_ns": IDLE_WINDOW_NS,
            "fractional_gates": True,
            "runtime_dynamical_decoupling": False,
            "twirling_gates": False,
            "twirling_measure": False,
            "resilience_level": 0,
            "optimization_level": OPTIMIZATION_LEVEL,
            "scheduling_method": "alap",
            "seed_transpiler": SEED_TRANSPILER,
        },
        "observable_names": names,
        "provider_usage": provider_usage,
        "trajectory_results": rows,
        "note": (
            "Diagnostic at delta=0 only. "
            "The ideal reference is the fixed-dt Lie-Trotter trajectory; "
            "the DD identity blocks were independently verified up to "
            "global phase before reference generation."
        ),
    }

    OUT_JSON.write_text(
        json.dumps(
            bundle,
            indent=2,
            default=str,
        )
    )


# --------------------------- job submission ---------------------------

def submit_job(
    backend: Any,
    isa: list[QuantumCircuit],
    reference: dict[str, dict[str, float]],
) -> str:
    pubs = build_pubs(isa)

    estimator = EstimatorV2(mode=backend)

    estimator.options.resilience_level = 0
    estimator.options.default_shots = SHOTS

    estimator.options.dynamical_decoupling.enable = False
    estimator.options.twirling.enable_gates = False
    estimator.options.twirling.enable_measure = False

    print(
        f"Submitting {len(pubs)} PUBs..."
    )

    job = estimator.run(pubs)

    job_id = job.job_id()

    # Persist immediately so a post-processing crash cannot lose the job ID.
    OUT_JOB.write_text(
        json.dumps(
            {
                "job_id": job_id,
                "backend": backend.name,
                "shots": SHOTS,
                "methods": METHODS,
                "sample_steps": SAMPLE_STEPS,
            },
            indent=2,
        )
    )

    print(f"JOB ID: {job_id}")
    print("Waiting for IBM result...")

    process_result(
        job,
        backend,
        reference,
    )

    print("=" * 72)
    print("TERM-RESOLVED DIAGNOSTIC COMPLETE")
    print("=" * 72)
    print(f"JOB ID: {job_id}")
    print(f"CSV: {OUT_CSV}")
    print(f"JSON: {OUT_JSON}")
    print("=" * 72)

    return job_id


# --------------------------- recovery ---------------------------

def recover_existing_job(
    service: QiskitRuntimeService,
    job_id: str,
) -> None:
    if not OUT_REFERENCE.exists():
        raise FileNotFoundError(
            f"Missing ideal reference file: {OUT_REFERENCE}"
        )

    reference = json.loads(
        OUT_REFERENCE.read_text()
    )

    expected_steps = {str(k) for k in SAMPLE_STEPS}

    if set(reference.keys()) != expected_steps:
        raise RuntimeError(
            "Ideal reference does not contain exactly the expected "
            f"steps {sorted(expected_steps)}"
        )

    print("=" * 72)
    print("RECOVER EXISTING IBM HERON T2n DIAGNOSTIC JOB")
    print("=" * 72)
    print(f"JOB ID: {job_id}")
    print("No new QPU job will be submitted.")

    job = service.job(job_id)

    status = job.status()
    print(f"Job status: {status}")

    backend_name = str(
        getattr(job, "backend_name", None)
        or BACKEND_NAME
    )

    backend = service.backend(
        backend_name,
        use_fractional_gates=True,
    )

    print(f"Backend: {backend.name}")

    print("Retrieving stored result...")
    process_result(
        job,
        backend,
        reference,
    )

    print("=" * 72)
    print("RECOVERY COMPLETE")
    print("=" * 72)
    print(f"JOB ID: {job_id}")
    print(f"CSV: {OUT_CSV}")
    print(f"JSON: {OUT_JSON}")
    print("No additional QPU submission occurred.")
    print("=" * 72)


# --------------------------- main ---------------------------

def main() -> None:
    parser = argparse.ArgumentParser(
        description=(
            "Scientific IBM Heron term-resolved T2n diagnostic"
        )
    )

    parser.add_argument(
        "--prepare",
        action="store_true",
        help="Run preparation only; never submit.",
    )

    parser.add_argument(
        "--submit",
        action="store_true",
        help="Submit one new diagnostic job.",
    )

    parser.add_argument(
        "--recover",
        nargs="?",
        const=DEFAULT_EXISTING_JOB,
        help=(
            "Recover an existing job. If no ID is supplied, "
            f"use {DEFAULT_EXISTING_JOB}."
        ),
    )

    args = parser.parse_args()

    selected_modes = sum(
        bool(x)
        for x in [
            args.prepare,
            args.submit,
            args.recover,
        ]
    )

    if selected_modes > 1:
        raise SystemExit(
            "Choose only one of --prepare, --submit, or --recover."
        )

    # Default action is preparation only.
    if selected_modes == 0:
        args.prepare = True

    print("=" * 72)
    print("IBM HERON TERM-RESOLVED T2n DIAGNOSTIC")
    print("=" * 72)

    print(f"Python: {platform.python_version()}")
    print(f"Qiskit: {qiskit_version}")

    token, instance = load_credentials()

    service = make_service(
        token,
        instance,
    )

    if args.recover:
        recover_existing_job(
            service,
            args.recover,
        )
        return

    backend, isa, _, reference = prepare(
        service,
    )

    names = observable_names()

    print("=" * 72)
    print("TERM-RESOLVED DIAGNOSTIC PREPARATION COMPLETE")
    print("=" * 72)
    print("No QPU job was submitted.")
    print("Measurement channels:")
    print(
        "  "
        + ", ".join(
            names
        )
    )

    if args.prepare:
        return

    # --submit is the only path that reaches the QPU.
    submit_job(
        backend,
        isa,
        reference,
    )


if __name__ == "__main__":
    main()
