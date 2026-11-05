#!/usr/bin/env python3
"""
hardware_t2n_mechanism_diag_v3.py

Same-session, interleaved mechanism-identification experiment for the
IBM Heron T2n active-Trotter study.

SCIENTIFIC PURPOSE
------------------
Use one Runtime job containing interleaved circuits at matched Trotter
depths to distinguish:
  (A) common trajectory/depth-dependent error,
  (B) DD-condition-dependent residual error,
  (C) coherent transverse (X/Y) rotation,
  (D) population/contrast attenuation,
  (E) interaction-sector (ZZ) error.

DESIGN
------
Eight conditions, at each of the 10 trajectory points:
  1. Bare
  2. XY4, delta=0
  3. T4,  delta=-0.20  [strong negative fractional perturbation]
  4. T4,  delta=-0.001 [near-zero signed-axis discriminator]
  5. T4,  delta=0
  6. T4,  delta=+0.001 [near-zero signed-axis discriminator]
  7. T4,  delta=+0.20  [strong positive fractional perturbation]
  8. T8,  delta=0

Total:
  8 conditions x 10 depths = 80 circuits.

Each circuit estimates:
  X0..X3
  Y0..Y3
  Z0..Z3
  ZZ01, ZZ12, ZZ23, ZZ02, ZZ13, ZZ03

Derived:
  X_mean, Y_mean, Z_mean
  Cij_mean = mean over all 6 ZZ pairs
  NN_ZZ_mean = mean over 01,12,23
  Energy = J*(ZZ01+ZZ12+ZZ23) + HX*sum(Xi) + HZ*sum(Zi)

A key addition is a TWO-BASELINE ideal reference:
  target_ideal:
      noiseless fixed-dt Lie-Trotter trajectory without DD
  conditioned_ideal:
      noiseless unitary of the actual DD-conditioned logical sequence

This avoids attributing deterministic ideal control action to hardware error,
especially for the nonzero-delta diagnostic condition.

NO IBM JOB IS SUBMITTED WITH --prepare.
--submit submits the exact previously prepared QPY circuits.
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
from typing import Any, Dict, List, Tuple

import numpy as np


# ---------------------------------------------------------------------
# Defaults
# ---------------------------------------------------------------------

DEFAULT_BACKEND = "ibm_fez"
DEFAULT_SHOTS = 2048
DEFAULT_REPLICATE = "05"
DEFAULT_OFFSET_DELTA = 0.20
DEFAULT_SEED = 20260925
NEAR_ZERO_DELTAS = (-0.001, +0.001)

CONDITIONS_TEMPLATE = [
    {"method": "bare", "delta": 0.00, "rq": "MECH"},
    {"method": "xy4",  "delta": 0.00, "rq": "MECH"},
    {"method": "t4",   "delta": 0.00, "rq": "MECH"},
    {"method": "t8",   "delta": 0.00, "rq": "MECH"},
]

SAMPLE_STEPS = list(range(4, 41, 4))
NQ = 4
J = 0.2
HX = 1.0
HZ = 0.1
DT = 0.25
NSTEPS = 40
IDLE_WINDOW_NS = 800.0

# ---------------------------------------------------------------------
# Observable labels
# ---------------------------------------------------------------------

PAIR_LIST = [(0, 1), (1, 2), (2, 3), (0, 2), (1, 3), (0, 3)]
NN_PAIRS = [(0, 1), (1, 2), (2, 3)]


def pauli_label(n: int, terms: Dict[int, str]) -> str:
    chars = ["I"] * n
    for qubit, operation in terms.items():
        chars[n - 1 - qubit] = operation
    return "".join(chars)


def observable_catalog(module) -> Tuple[List[str], List[str]]:
    """Return (labels, semantic_names) in fixed order."""
    labels = []
    names = []

    for i in range(NQ):
        labels.append(pauli_label(NQ, {i: "X"}))
        names.append(f"X{i}")

    for i in range(NQ):
        labels.append(pauli_label(NQ, {i: "Y"}))
        names.append(f"Y{i}")

    for i in range(NQ):
        labels.append(pauli_label(NQ, {i: "Z"}))
        names.append(f"Z{i}")

    for i, j in PAIR_LIST:
        labels.append(pauli_label(NQ, {i: "Z", j: "Z"}))
        names.append(f"ZZ{i}{j}")

    return labels, names


def load_driver(path: Path):
    if not path.exists():
        raise FileNotFoundError(f"Driver not found: {path}")

    spec = importlib.util.spec_from_file_location("t2n_driver", path)
    if spec is None or spec.loader is None:
        raise RuntimeError("Could not load T2n driver.")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat()


def dumps_json(path: Path, data: Any) -> None:
    with path.open("w") as f:
        json.dump(data, f, indent=2, default=str)


def build_names(backend: str, replicate: str, shots: int) -> Dict[str, Path]:
    tag = f"rep{replicate}_{backend}_{shots}shots_mechdiag_v3"
    return {
        "manifest": Path(f"hardware_t2n_{tag}_manifest.json"),
        "qpy": Path(f"hardware_t2n_{tag}_circuits.qpy"),
        "target_ref": Path(f"hardware_t2n_{tag}_target_ideal_reference.json"),
        "conditioned_ref": Path(f"hardware_t2n_{tag}_conditioned_ideal_reference.json"),
        "schedule": Path(f"hardware_t2n_{tag}_schedule_check.csv"),
        "order": Path(f"hardware_t2n_{tag}_interleave_order.json"),
        "calibration": Path(f"hardware_t2n_{tag}_calibration_snapshot.json"),
        "result_csv": Path(f"hardware_t2n_{tag}_results.csv"),
        "result_json": Path(f"hardware_t2n_{tag}_results.json"),
        "audit": Path(f"hardware_t2n_{tag}_audit.txt"),
    }


def condition_list(offset_delta: float) -> List[Dict[str, Any]]:
    """Return the full 8-condition symmetric T4 diagnostic design."""
    offset = abs(float(offset_delta))
    if offset <= 1e-15:
        raise ValueError("offset_delta must be nonzero for the symmetric +/- offset design.")

    out = [
        {"method": "bare", "delta": 0.00, "rq": "MECH"},
        {"method": "xy4", "delta": 0.00, "rq": "MECH"},
        {
            "method": "t4",
            "delta": -offset,
            "rq": "MECH_OFFSET_NEG",
            "scientific_role": "large negative fractional perturbation control",
        },
        {
            "method": "t4",
            "delta": float(NEAR_ZERO_DELTAS[0]),
            "rq": "MECH_NEAR_ZERO",
            "scientific_role": "near-zero signed-axis discriminator",
        },
        {"method": "t4", "delta": 0.00, "rq": "MECH"},
        {
            "method": "t4",
            "delta": float(NEAR_ZERO_DELTAS[1]),
            "rq": "MECH_NEAR_ZERO",
            "scientific_role": "near-zero signed-axis discriminator",
        },
        {
            "method": "t4",
            "delta": +offset,
            "rq": "MECH_OFFSET_POS",
            "scientific_role": "large positive fractional perturbation control",
        },
        {"method": "t8", "delta": 0.00, "rq": "MECH"},
    ]
    return out


def build_condition_logical_step(module, step_circuit, method: str, delta: float):
    """
    One logical Trotter+preservation step without barriers/delays.

    This is for noiseless conditioned-ideal simulation only.
    Hardware preparation uses the exact module's timed window functions.
    """
    from qiskit import QuantumCircuit

    qc = QuantumCircuit(NQ)
    qc.compose(step_circuit, qubits=range(NQ), inplace=True)

    if method == "bare":
        return qc

    for phase in module.dd_phases(method):
        for q in range(NQ):
            module.append_fractional_pi(
                qc,
                qubit=q,
                phase=phase,
                delta=delta,
            )

    return qc



def compute_target_reference(module, step_circuit) -> Dict[str, Dict[str, Any]]:
    from qiskit.quantum_info import SparsePauliOp, Statevector

    labels, names = observable_catalog(module)
    operators = [
        SparsePauliOp.from_list([(lab, 1.0)])
        for lab in labels
    ]

    state = Statevector.from_label("0" * NQ)
    out = {}

    for step in range(1, NSTEPS + 1):
        state = state.evolve(step_circuit)

        if step in SAMPLE_STEPS:
            vals = np.array([
                float(np.real(state.expectation_value(op)))
                for op in operators
            ])

            out[str(step)] = {
                "step": int(step),
                "time": float(step * DT),
                "observables": {
                    name: float(val)
                    for name, val in zip(names, vals)
                },
            }

    return out


def condition_key(method: str, delta: float) -> str:
    """Stable condition key; retains 0.001-scale perturbations."""
    return f"{method}:delta={float(delta):+.6f}"


def format_delta(delta: float) -> str:
    """Compact filename-safe decimal representation without rounding away small deltas."""
    d = float(delta)
    if abs(d) < 1e-12:
        return "+0.000"
    return f"{d:+.3f}"



def compute_conditioned_references(
    module,
    step_circuit,
    conditions: List[Dict[str, Any]],
) -> Dict[str, Dict[str, Dict[str, Any]]]:
    from qiskit.quantum_info import SparsePauliOp, Statevector

    labels, names = observable_catalog(module)
    operators = [
        SparsePauliOp.from_list([(lab, 1.0)])
        for lab in labels
    ]

    refs = {}

    for cond in conditions:
        method = cond["method"]
        delta = float(cond["delta"])
        key = condition_key(method, delta)

        logical_step = build_condition_logical_step(
            module, step_circuit, method, delta
        )

        state = Statevector.from_label("0" * NQ)
        refs[key] = {}

        for step in range(1, NSTEPS + 1):
            state = state.evolve(logical_step)

            if step in SAMPLE_STEPS:
                vals = np.array([
                    float(np.real(state.expectation_value(op)))
                    for op in operators
                ])

                refs[key][str(step)] = {
                    "step": int(step),
                    "time": float(step * DT),
                    "observables": {
                        name: float(val)
                        for name, val in zip(names, vals)
                    },
                }

    return refs


def derived_observables(values: Dict[str, float]) -> Dict[str, float]:
    x_mean = np.mean([values[f"X{i}"] for i in range(NQ)])
    y_mean = np.mean([values[f"Y{i}"] for i in range(NQ)])
    z_mean = np.mean([values[f"Z{i}"] for i in range(NQ)])

    cij_values = [values[f"ZZ{i}{j}"] for i, j in PAIR_LIST]
    nn_values = [values[f"ZZ{i}{j}"] for i, j in NN_PAIRS]

    energy = (
        J * sum(nn_values)
        + HX * sum(values[f"X{i}"] for i in range(NQ))
        + HZ * sum(values[f"Z{i}"] for i in range(NQ))
    )

    return {
        "X_mean": float(x_mean),
        "Y_mean": float(y_mean),
        "Z_mean": float(z_mean),
        "Cij_mean": float(np.mean(cij_values)),
        "NN_ZZ_mean": float(np.mean(nn_values)),
        "energy_reconstructed": float(energy),
    }


def add_derived(obs: Dict[str, float]) -> Dict[str, float]:
    out = dict(obs)
    out.update(derived_observables(obs))
    return out


def make_interleave_order(conditions, seed: int) -> List[Dict[str, Any]]:
    rng = random.Random(seed)
    order = []

    for step in SAMPLE_STEPS:
        local = [dict(c) for c in conditions]
        rng.shuffle(local)

        order.append({
            "step": int(step),
            "time": float(step * DT),
            "condition_order": [
                {
                    "method": c["method"],
                    "delta": float(c["delta"]),
                    "rq": c["rq"],
                }
                for c in local
            ],
        })

    return order


def flatten_order(order: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    flat = []
    for block in order:
        for c in block["condition_order"]:
            flat.append({
                "step": block["step"],
                "time": block["time"],
                **c,
            })
    return flat


def build_and_transpile(
    module,
    backend,
    physical_chain,
    rx_duration_dt: int,
    conditions,
    flat_order,
    seed_transpiler: int,
):
    from qiskit import QuantumCircuit
    from qiskit.transpiler import generate_preset_pass_manager

    step_circuit = module.build_trotter_step()

    pass_manager = generate_preset_pass_manager(
        optimization_level=module.OPTIMIZATION_LEVEL,
        backend=backend,
        initial_layout=physical_chain,
        scheduling_method="alap",
        seed_transpiler=seed_transpiler,
    )

    cond_lookup = {
        (c["method"], round(float(c["delta"]), 10)): c
        for c in conditions
    }

    circuits = []
    schedule_rows = []

    for idx, spec in enumerate(flat_order, start=1):
        method = spec["method"]
        delta = float(spec["delta"])
        step = int(spec["step"])

        qc = QuantumCircuit(
            NQ,
            name=f"mech_{method}_d{format_delta(delta)}_k{step}",
        )

        for _ in range(step):
            qc.compose(
                step_circuit,
                qubits=range(NQ),
                inplace=True,
            )

            if method == "bare":
                module.append_bare_window(qc, backend)
            else:
                module.append_dd_window(
                    qc,
                    backend,
                    rx_duration_dt,
                    method,
                    delta,
                )

        cmeta = dict(cond_lookup[(method, round(delta, 10))])
        qc.metadata = {
            **cmeta,
            "step": step,
            "time": float(step * DT),
            "target_window_ns": float(IDLE_WINDOW_NS),
            "physical_chain": list(physical_chain),
            "fractional_gates": True,
            "delta_definition": "RX((1+delta)*pi)",
            "interleave_index": int(idx - 1),
            "interleave_block": int(SAMPLE_STEPS.index(step)),
        }

        isa = pass_manager.run(qc)

        meta = dict(qc.metadata)
        meta["transpiled_depth"] = int(isa.depth())
        meta["transpiled_size"] = int(isa.size())
        meta["transpiled_ops"] = dict(isa.count_ops())

        if abs(delta) > 1e-15 and "rx" not in isa.count_ops():
            raise RuntimeError(
                f"{isa.name}: nonzero-delta native RX lost."
            )

        windows = module.verify_schedule(isa, backend)
        errors = [abs(float(w["error_ns"])) for w in windows]

        meta["schedule_windows"] = windows
        meta["number_windows"] = len(windows)
        meta["max_window_error_ns"] = max(errors) if errors else 0.0

        isa.metadata = meta

        circuits.append(isa)

        for w in windows:
            schedule_rows.append({
                "circuit_index": int(idx - 1),
                "circuit_name": isa.name,
                "method": method,
                "delta": delta,
                "step": step,
                "time": float(step * DT),
                "interleave_index": int(idx - 1),
                **w,
            })

    return circuits, schedule_rows


def calibration_snapshot(backend) -> Dict[str, Any]:
    out = {
        "backend": backend.name,
        "captured_utc": utc_now(),
        "backend_version": getattr(backend, "backend_version", None),
        "num_qubits": int(backend.num_qubits),
        "processor_type": getattr(backend, "processor_type", None),
        "dt": getattr(backend.target, "dt", None),
    }

    try:
        status = backend.status()
        out["status"] = {
            "operational": bool(status.operational),
            "pending_jobs": int(status.pending_jobs),
        }
    except Exception as exc:
        out["status_error"] = repr(exc)

    try:
        props = backend.properties()
        out["properties_last_update_date"] = str(
            getattr(props, "last_update_date", None)
        )
        if hasattr(props, "to_dict"):
            out["properties"] = props.to_dict()
    except Exception as exc:
        out["properties_error"] = repr(exc)

    return out


def prepare(args):
    module = load_driver(Path(args.driver).resolve())

    # Reuse exact Account-2 loader from validated driver.
    token, instance = module.load_account2_credentials()

    from qiskit_ibm_runtime import QiskitRuntimeService

    service = QiskitRuntimeService(
        channel="ibm_quantum_platform",
        token=token,
        instance=instance,
    )

    backend = service.backend(
        args.backend,
        use_fractional_gates=True,
    )

    if not backend.status().operational:
        raise RuntimeError(f"{args.backend} is not operational.")

    physical_chain = module.find_linear_chain(backend, NQ)
    rx_seconds, rx_duration_dt = module.get_rx_duration(
        backend, physical_chain
    )

    conditions = condition_list(args.offset_delta)
    if len(conditions) != 8:
        raise RuntimeError(f"Mechanism diagnostic requires 8 conditions, got {len(conditions)}.")
    order = make_interleave_order(conditions, args.seed)
    flat_order = flatten_order(order)

    names = build_names(args.backend, args.replicate, args.shots)

    step_circuit = module.build_trotter_step()

    target_ref = compute_target_reference(
        module, step_circuit
    )
    conditioned_ref = compute_conditioned_references(
        module, step_circuit, conditions
    )

    circuits, schedule_rows = build_and_transpile(
        module,
        backend,
        physical_chain,
        rx_duration_dt,
        conditions,
        flat_order,
        module.SEED_TRANSPILER,
    )

    if len(circuits) != len(flat_order):
        raise RuntimeError("Circuit/order count mismatch.")

    expected_circuits = len(flat_order)
    if len(circuits) != expected_circuits:
        raise RuntimeError(
            f"Expected {expected_circuits} circuits, got {len(circuits)}."
        )

    total_windows = len(schedule_rows)
    expected_windows = sum(
        int(x["step"]) for x in flat_order
    )

    max_error = max(
        abs(float(x["error_ns"])) for x in schedule_rows
    )

    # Fractional RX / RZZ checks.
    all_ops = set()
    for c in circuits:
        all_ops.update(str(x) for x in c.count_ops().keys())

    if "rzz" not in all_ops:
        raise RuntimeError("Native RZZ missing from prepared workload.")

    for c in circuits:
        d = float(c.metadata["delta"])
        if abs(d) > 1e-15 and "rx" not in c.count_ops():
            raise RuntimeError(
                f"{c.name}: fractional RX was not retained."
            )

    # Ideal-action check at the sampled times.
    identity_checks = {}
    for cond in conditions:
        key = condition_key(cond["method"], float(cond["delta"]))
        if cond["method"] == "bare":
            target = target_ref
        else:
            target = target_ref

        cond_ref = conditioned_ref[key]
        max_abs = {}
        for step_key in target:
            max_abs[step_key] = max(
                abs(
                    cond_ref[step_key]["observables"][name]
                    - target[step_key]["observables"][name]
                )
                for name in cond_ref[step_key]["observables"]
            )
        identity_checks[key] = {
            "max_abs_observable_difference_vs_target_by_step": max_abs,
            "global_max_abs_difference": max(max_abs.values()),
        }

    manifest = {
        "experiment": "IBM Heron T2n same-session interleaved mechanism diagnostic",
        "protocol_version": "mechanism_diag_v3",
        "backend": backend.name,
        "backend_provenance": calibration_snapshot(backend),
        "physical_chain": [int(x) for x in physical_chain],
        "hamiltonian": {"J": J, "HX": HX, "HZ": HZ},
        "trotter": {
            "formula": "first-order Lie-Trotter",
            "dt": DT,
            "steps": NSTEPS,
            "total_time": DT * NSTEPS,
            "sample_steps": SAMPLE_STEPS,
        },
        "dd": {
            "window_ns": IDLE_WINDOW_NS,
            "rx_duration_seconds": float(rx_seconds),
            "rx_duration_ns": float(rx_seconds * 1e9),
            "rx_duration_dt": int(rx_duration_dt),
        },
        "conditions": conditions,
        "scientific_design": {
            "t4_zero_role": (
                "XXXX-equivalent control: exact +/-pi signs are physically degenerate "
                "up to global phase and are not treated as an observable signed-axis discriminator."
            ),
            "near_zero_t4_role": (
                "T4 delta +/-0.001 conditions are the primary signed-axis discriminator; "
                "their QPY must be inspected before submission."
            ),
            "large_offset_t4_role": (
                "Symmetric T4 delta -offset and +offset conditions provide a matched large-perturbation response pair."
            ),
        },
        "condition_ordering": [
            "bare",
            "xy4:delta=+0.000000",
            f"t4:delta={-abs(float(args.offset_delta)):+.6f}",
            "t4:delta=-0.001000",
            "t4:delta=+0.000000",
            "t4:delta=+0.001000",
            f"t4:delta={abs(float(args.offset_delta)):+.6f}",
            "t8:delta=+0.000000",
        ],
        "interleaving": {
            "seed": int(args.seed),
            "blocks": order,
            "total_circuits": len(flat_order),
            "execution_note": (
                "Conditions are interleaved within one submitted Runtime "
                "job. This controls job/session grouping but does not by "
                "itself prove exact backend wall-clock execution order."
            ),
        },
        "observables": {
            "single_qubit": ["X0", "X1", "X2", "X3",
                             "Y0", "Y1", "Y2", "Y3",
                             "Z0", "Z1", "Z2", "Z3"],
            "zz_pairs": [f"ZZ{i}{j}" for i, j in PAIR_LIST],
            "derived": [
                "X_mean",
                "Y_mean",
                "Z_mean",
                "Cij_mean",
                "NN_ZZ_mean",
                "energy_reconstructed",
            ],
        },
        "runtime": {
            "shots": int(args.shots),
            "resilience_level": 0,
            "runtime_dd": False,
            "twirling_gates": False,
            "twirling_measurement": False,
        },
        "validation": {
            "total_schedule_windows_checked": int(total_windows),
            "expected_schedule_windows": int(expected_windows),
            "max_window_error_ns": float(max_error),
            "target_800ns_pass": bool(max_error <= 6.0),
            "identity_action_checks": identity_checks,
        },
        "provenance": {
            "prepared_utc": utc_now(),
            "driver": str(Path(args.driver).resolve()),
            "driver_sha256": sha256_file(Path(args.driver).resolve()),
            "shots": int(args.shots),
        },
        "qpu_submission": False,
        "qpu_submission_note": "Prepare-only unless --submit is explicitly used.",
    }

    with names["qpy"].open("wb") as f:
        from qiskit import qpy
        qpy.dump(circuits, f)

    with names["schedule"].open("w", newline="") as f:
        fields = list(schedule_rows[0].keys())
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(schedule_rows)

    dumps_json(names["target_ref"], target_ref)
    dumps_json(names["conditioned_ref"], conditioned_ref)
    dumps_json(names["order"], order)
    dumps_json(names["calibration"], calibration_snapshot(backend))

    manifest["provenance"]["qpy_sha256"] = sha256_file(names["qpy"])
    dumps_json(names["manifest"], manifest)

    print()
    print("=" * 72)
    print("T2n SAME-SESSION MECHANISM DIAGNOSTIC PREPARATION")
    print("=" * 72)
    print(f"Backend          : {backend.name}")
    print(f"Chain            : {physical_chain}")
    print(f"Shots            : {args.shots}")
    print(f"Conditions       : {len(conditions)}")
    print(f"Trajectory points: {len(SAMPLE_STEPS)}")
    print(f"Circuits         : {len(circuits)}")
    print(f"Interleave seed  : {args.seed}")
    print(f"Offset delta     : +/-{abs(args.offset_delta):.2f}")
    print(f"Windows checked  : {total_windows}")
    print(f"Expected windows : {expected_windows}")
    print(f"Max window error : {max_error:.6g} ns")
    print()
    print("FILES")
    print(f"Manifest       : {names['manifest']}")
    print(f"QPY            : {names['qpy']}")
    print(f"Target ref     : {names['target_ref']}")
    print(f"Conditioned ref: {names['conditioned_ref']}")
    print(f"Schedule       : {names['schedule']}")
    print(f"Interleave     : {names['order']}")
    print(f"Calibration    : {names['calibration']}")
    print()
    print("CHECKS")
    print("  Fractional RZZ retained ........ PASS")
    print("  Nonzero-delta fractional RX .... PASS")
    print(f"  800-ns schedule verification ... {'PASS' if max_error <= 6.0 else 'FAIL'}")
    print(f"  {len(circuits)}-circuit count ............. PASS")
    print()
    print("NO QPU JOB SUBMITTED.")
    print("=" * 72)


def load_prepared(args):
    names = build_names(args.backend, args.replicate, args.shots)

    required = [
        names["manifest"],
        names["qpy"],
        names["target_ref"],
        names["conditioned_ref"],
    ]
    for p in required:
        if not p.exists():
            raise FileNotFoundError(f"Missing prepared file: {p}")

    from qiskit import qpy

    with names["qpy"].open("rb") as f:
        circuits = list(qpy.load(f))

    manifest = json.loads(names["manifest"].read_text())
    target_ref = json.loads(names["target_ref"].read_text())
    conditioned_ref = json.loads(names["conditioned_ref"].read_text())

    expected_circuits = int(manifest["interleaving"]["total_circuits"])
    if len(circuits) != expected_circuits:
        raise RuntimeError(
            f"Expected {expected_circuits} prepared circuits, got {len(circuits)}."
        )

    expected_hash = manifest["provenance"]["qpy_sha256"]
    actual_hash = sha256_file(names["qpy"])
    if expected_hash != actual_hash:
        raise RuntimeError(
            "QPY SHA-256 mismatch. Prepared circuits were modified."
        )

    return names, circuits, manifest, target_ref, conditioned_ref


def submit(args):
    module = load_driver(Path(args.driver).resolve())
    token, instance = module.load_account2_credentials()

    from qiskit import qpy
    from qiskit.quantum_info import SparsePauliOp
    from qiskit_ibm_runtime import QiskitRuntimeService, EstimatorV2

    service = QiskitRuntimeService(
        channel="ibm_quantum_platform",
        token=token,
        instance=instance,
    )

    backend = service.backend(
        args.backend,
        use_fractional_gates=True,
    )

    names, circuits, manifest, target_ref, conditioned_ref = load_prepared(args)

    if manifest["backend"] != backend.name:
        raise RuntimeError("Prepared/backend mismatch.")

    labels, obs_names = observable_catalog(module)

    # IMPORTANT:
    # Each Pauli term must be a separate observable.
    # A multi-term SparsePauliOp is treated as ONE observable by
    # EstimatorV2 and therefore returns only one expectation value.
    base_observables = [
        SparsePauliOp.from_list([(lab, 1.0)])
        for lab in labels
    ]

    pubs = []

    for qc in circuits:
        if qc.layout is None:
            raise RuntimeError(f"{qc.name}: missing layout.")

        isa_observables = [
            obs.apply_layout(qc.layout)
            for obs in base_observables
        ]

        pubs.append((
            qc,
            isa_observables,
        ))

    if len(pubs) != len(circuits):
        raise RuntimeError("PUB count mismatch.")

    estimator = EstimatorV2(mode=backend)
    estimator.options.resilience_level = 0
    estimator.options.default_shots = args.shots
    estimator.options.dynamical_decoupling.enable = False
    estimator.options.twirling.enable_gates = False
    estimator.options.twirling.enable_measure = False

    submission_utc = utc_now()
    prep_backend_prov = calibration_snapshot(backend)

    print()
    print("=" * 72)
    print("T2n SAME-SESSION MECHANISM DIAGNOSTIC SUBMISSION")
    print("=" * 72)
    print(f"Backend : {backend.name}")
    print(f"PUBs    : {len(pubs)}")
    print(f"Shots   : {args.shots}")
    print("Runtime DD          : OFF")
    print("Gate twirling      : OFF")
    print("Measurement twirl  : OFF")
    print("Resilience level   : 0")
    print()
    print("Submitting exact prepared QPY circuits...")

    job = estimator.run(pubs)
    job_id = job.job_id()

    print(f"JOB ID : {job_id}")
    print(f"STATUS : {job.status()}")
    print("Waiting for result...")

    result = job.result()

    print("Result received.")

    returned = list(result)
    if len(returned) != len(circuits):
        raise RuntimeError(
            f"Expected {len(circuits)} PUB results, got {len(returned)}."
        )

    rows = []

    for pub_index, pub_result in enumerate(returned):
        qc = circuits[pub_index]
        meta = dict(qc.metadata or {})

        evs = np.asarray(pub_result.data.evs, dtype=float).reshape(-1)
        stds = np.asarray(pub_result.data.stds, dtype=float).reshape(-1)

        if len(evs) != len(obs_names):
            raise RuntimeError(
                f"PUB {pub_index}: expected {len(obs_names)} evs, got {len(evs)}."
            )

        if len(stds) != len(obs_names):
            raise RuntimeError(
                f"PUB {pub_index}: expected {len(obs_names)} stds, got {len(stds)}."
            )

        hw = {
            name: float(value)
            for name, value in zip(obs_names, evs)
        }

        hw_se = {
            name: float(value)
            for name, value in zip(obs_names, stds)
        }

        hw_derived = derived_observables(hw)
        hw_all = {**hw, **hw_derived}

        method = str(meta["method"])
        delta = float(meta["delta"])
        step = int(meta["step"])
        key = condition_key(method, delta)

        target = add_derived(
            target_ref[str(step)]["observables"]
        )
        cond = add_derived(
            conditioned_ref[key][str(step)]["observables"]
        )

        row = {
            "job_id": job_id,
            "backend": backend.name,
            "pub_index": int(pub_index),
            "interleave_index": int(meta.get("interleave_index", pub_index)),
            "method": method,
            "delta": delta,
            "rq": str(meta.get("rq", "")),
            "step": step,
            "time": float(meta["time"]),
        }

        for name in obs_names:
            row[f"{name}_hw"] = hw[name]
            row[f"{name}_stderr"] = hw_se[name]
            row[f"{name}_target_ideal"] = target[name]
            row[f"{name}_conditioned_ideal"] = cond[name]
            row[f"{name}_error_target"] = hw[name] - target[name]
            row[f"{name}_error_conditioned"] = hw[name] - cond[name]

        for name in [
            "X_mean",
            "Y_mean",
            "Z_mean",
            "Cij_mean",
            "NN_ZZ_mean",
            "energy_reconstructed",
        ]:
            row[f"{name}_hw"] = hw_all[name]
            # Derived SEs are intentionally not treated as independent;
            # preserve only raw primitive stderr columns above.

            row[f"{name}_target_ideal"] = target[name]
            row[f"{name}_conditioned_ideal"] = cond[name]
            row[f"{name}_error_target"] = hw_all[name] - target[name]
            row[f"{name}_error_conditioned"] = hw_all[name] - cond[name]

            row[f"{name}_control_action"] = cond[name] - target[name]

        row["transpiled_depth"] = meta.get("transpiled_depth")
        row["transpiled_size"] = meta.get("transpiled_size")

        rows.append(row)

    # Write CSV.
    with names["result_csv"].open("w", newline="") as f:
        fields = list(rows[0].keys())
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)

    # Condition summaries.
    summary = []

    metric_names = [
        "X_mean",
        "Y_mean",
        "Z_mean",
        "Cij_mean",
        "NN_ZZ_mean",
        "energy_reconstructed",
    ]

    groups = {}
    for row in rows:
        groups.setdefault(
            (row["method"], row["delta"]),
            []
        ).append(row)

    for (method, delta), group in groups.items():
        s = {
            "method": method,
            "delta": float(delta),
            "n_points": len(group),
        }

        for name in metric_names:
            target_err = np.asarray(
                [r[f"{name}_error_target"] for r in group], dtype=float
            )
            cond_err = np.asarray(
                [r[f"{name}_error_conditioned"] for r in group], dtype=float
            )
            control = np.asarray(
                [r[f"{name}_control_action"] for r in group], dtype=float
            )

            s[f"{name}_rmse_target"] = float(
                np.sqrt(np.mean(target_err ** 2))
            )
            s[f"{name}_rmse_conditioned"] = float(
                np.sqrt(np.mean(cond_err ** 2))
            )
            s[f"{name}_control_action_rmse"] = float(
                np.sqrt(np.mean(control ** 2))
            )

        summary.append(s)

    provider_usage = {}
    try:
        provider_usage["job_usage"] = job.usage()
    except Exception as exc:
        provider_usage["job_usage_error"] = repr(exc)

    try:
        provider_usage["job_metrics"] = job.metrics()
    except Exception as exc:
        provider_usage["job_metrics_error"] = repr(exc)

    final_bundle = {
        "experiment": manifest["experiment"],
        "protocol_version": manifest["protocol_version"],
        "job_id": job_id,
        "backend": backend.name,
        "submission_utc": submission_utc,
        "completion_status": str(job.status()),
        "error": job.error_message(),
        "shots": args.shots,
        "prepared_qpy_sha256": sha256_file(names["qpy"]),
        "submission_backend_provenance": prep_backend_prov,
        "provider_usage": provider_usage,
        "n_prepared_circuits": len(circuits),
        "n_returned_pubs": len(returned),
        "trajectory_results": rows,
        "condition_summary": summary,
        "scientific_note": (
            "Target-ideal error and conditioned-ideal error are both "
            "reported. For nonzero delta, conditioned-ideal action is "
            "separated from hardware error."
        ),
    }

    dumps_json(names["result_json"], final_bundle)

    audit_lines = [
        "T2n SAME-SESSION MECHANISM DIAGNOSTIC AUDIT",
        f"job_id={job_id}",
        f"backend={backend.name}",
        f"status={job.status()}",
        f"error={job.error_message()}",
        f"prepared_circuits={len(circuits)}",
        f"returned_pubs={len(returned)}",
        f"observables_per_pub={len(obs_names)}",
        f"result_rows={len(rows)}",
        "prepared_qpy_hash_verified=True",
        "all_pubs_returned=True",
        "all_pubs_have_expected_observable_count=True",
        "result_recovery=PASS",
        "",
        "CONDITION SUMMARY",
    ]

    for s in summary:
        audit_lines.append(
            f"{s['method']} delta={s['delta']:+.3f} "
            f"X={s['X_mean_rmse_target']:.6f}/"
            f"{s['X_mean_rmse_conditioned']:.6f} "
            f"Y={s['Y_mean_rmse_target']:.6f}/"
            f"{s['Y_mean_rmse_conditioned']:.6f} "
            f"Z={s['Z_mean_rmse_target']:.6f}/"
            f"{s['Z_mean_rmse_conditioned']:.6f} "
            f"Cij={s['Cij_mean_rmse_target']:.6f}/"
            f"{s['Cij_mean_rmse_conditioned']:.6f} "
            f"NNZZ={s['NN_ZZ_mean_rmse_target']:.6f}/"
            f"{s['NN_ZZ_mean_rmse_conditioned']:.6f} "
            f"E={s['energy_reconstructed_rmse_target']:.6f}/"
            f"{s['energy_reconstructed_rmse_conditioned']:.6f}"
        )

    names["audit"].write_text("\n".join(audit_lines) + "\n")

    print()
    print("=" * 72)
    print("MECHANISM DIAGNOSTIC COMPLETE")
    print("=" * 72)
    print(f"Job ID : {job_id}")
    print(f"CSV    : {names['result_csv']}")
    print(f"JSON   : {names['result_json']}")
    print(f"Audit  : {names['audit']}")
    print()
    print("CONDITION SUMMARY")
    for s in summary:
        print(
            f"{s['method']:>4s} delta={s['delta']:+.3f} "
            f"X={s['X_mean_rmse_target']:.6f}/"
            f"{s['X_mean_rmse_conditioned']:.6f} "
            f"Y={s['Y_mean_rmse_target']:.6f}/"
            f"{s['Y_mean_rmse_conditioned']:.6f} "
            f"Z={s['Z_mean_rmse_target']:.6f}/"
            f"{s['Z_mean_rmse_conditioned']:.6f} "
            f"Cij={s['Cij_mean_rmse_target']:.6f}/"
            f"{s['Cij_mean_rmse_conditioned']:.6f} "
            f"NNZZ={s['NN_ZZ_mean_rmse_target']:.6f}/"
            f"{s['NN_ZZ_mean_rmse_conditioned']:.6f} "
            f"E={s['energy_reconstructed_rmse_target']:.6f}/"
            f"{s['energy_reconstructed_rmse_conditioned']:.6f}"
        )


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--prepare", action="store_true")
    parser.add_argument("--submit", action="store_true")
    parser.add_argument("--driver", default="hardware_rq1_rq2_fractional_v2.py")
    parser.add_argument("--backend", default=DEFAULT_BACKEND)
    parser.add_argument("--replicate", default=DEFAULT_REPLICATE)
    parser.add_argument("--shots", type=int, default=DEFAULT_SHOTS)
    parser.add_argument(
        "--offset-delta",
        type=float,
        default=DEFAULT_OFFSET_DELTA,
        help="Magnitude of the symmetric large T4 fractional perturbation; both -offset and +offset are included, along with ±0.001 and exact T4(0).",
    )
    parser.add_argument("--seed", type=int, default=DEFAULT_SEED)
    args = parser.parse_args()

    if args.prepare and args.submit:
        raise ValueError("Use --prepare or --submit, not both.")

    if not args.prepare and not args.submit:
        args.prepare = True

    if args.shots < 256:
        raise ValueError("--shots must be >= 256.")

    if abs(args.offset_delta) < 1e-15:
        raise ValueError("--offset-delta must be nonzero.")

    if not np.isfinite(args.offset_delta):
        raise ValueError("--offset-delta must be finite.")

    if args.prepare:
        prepare(args)
    else:
        submit(args)


if __name__ == "__main__":
    main()
