#!/usr/bin/env python3
"""
hardware_rq1_rq2_fractional.py

IBM Heron fractional-gate T2n experiment.

============================================================
PURPOSE
============================================================

This is the improved version of the original hardware RQ1/RQ2
experiment.

RQ1:
    Bare vs XY4 vs T4 vs T8 at delta = 0.

RQ2:
    T4 under controlled fractional RX rotation-angle perturbation:

        delta = {-0.20, -0.10, 0, +0.10, +0.20}

The perturbation is implemented as:

        RX((1 + delta) * pi)

using IBM Heron's fractional-gate target.

============================================================
IMPORTANT SCIENTIFIC DEFINITION
============================================================

delta is a systematic FRACTIONAL SINGLE-QUBIT
ROTATION-ANGLE perturbation.

It is NOT a direct microwave pulse-amplitude perturbation.

The public modern Heron/Qiskit workflow does not expose
the former Qiskit Pulse programming interface.

============================================================
PHYSICS MODEL
============================================================

Four-qubit transverse-field Ising model:

    H = J sum_i Zi Zi+1
        + HX sum_i Xi
        + HZ sum_i Zi

Parameters:

    NQ = 4
    J  = 0.2
    HX = 1.0
    HZ = 0.1

First-order fixed Lie-Trotter:

    dt = 0.25
    NSTEPS = 40
    T = 10

The exact same fixed dt Trotter step is repeatedly composed.

============================================================
OBSERVABLES
============================================================

    Energy = <H>

    Mz = (1/N) sum_i <Zi>

    Cij = mean_{i<j} <Zi Zj>

Hardware error is measured relative to the noiseless
ideal fixed-dt Trotter trajectory.

============================================================
DD TIMING
============================================================

Target preservation window:

    800 ns

Each DD window has exactly TWO boundary barriers:

    START
      |
      | complete 800 ns DD/bare block
      |
    END

There are NO internal barriers between DD pulses.

This is essential for correct window-duration verification.

============================================================
SCHEDULE
============================================================

Transpilation:

    optimization_level = 1
    scheduling_method = "alap"

The scheduled circuit is inspected using:

    circuit.op_start_times

============================================================
BACKEND
============================================================

    ibm_fez

Loaded with:

    use_fractional_gates=True

Account 2 credentials:

    ~/uday/twin/.env

Accepted token names:

    IBM_TOKEN
    IBM_QUANTUM_TOKEN
    IBM_API_KEY
    IBM_QUANTUM_API_KEY

Instance:

    IBM_QUANTUM_INSTANCE
    or IBM_INSTANCE

Default:

    open-instance

No save_account() is ever called.

============================================================
SAFE OPERATION
============================================================

Preparation only:

    python hardware_rq1_rq2_fractional.py

Actual QPU submission:

    python hardware_rq1_rq2_fractional.py --submit

============================================================
OUTPUT
============================================================

Preparation:

    hardware_rq1_rq2_fractional_manifest.json
    hardware_rq1_rq2_fractional_ideal_reference.json
    hardware_rq1_rq2_fractional_circuits.qpy
    hardware_rq1_rq2_fractional_schedule_check.csv

Submission:

    hardware_rq1_rq2_fractional_results.csv
    hardware_rq1_rq2_fractional_results.json
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import platform
import hashlib
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Tuple

import numpy as np

from dotenv import dotenv_values

import qiskit
from qiskit import QuantumCircuit, qpy
from qiskit.circuit.library import PauliEvolutionGate
from qiskit.quantum_info import SparsePauliOp, Statevector
from qiskit.synthesis import LieTrotter
from qiskit.transpiler import generate_preset_pass_manager

from qiskit_ibm_runtime import (
    QiskitRuntimeService,
    EstimatorV2,
)


# ============================================================
# CONFIGURATION
# ============================================================

NQ = 4

# Hamiltonian
J = 0.2
HX = 1.0
HZ = 0.1

# Validated Trotter configuration
DT = 0.25
NSTEPS = 40
TOTAL_TIME = DT * NSTEPS

# Preservation window
IDLE_WINDOW_NS = 800.0

# Hardware shots
SHOTS = 2048  # validation rerun default

# IBM backend
BACKEND_NAME = "ibm_fez"

# Transpiler
OPTIMIZATION_LEVEL = 1
SEED_TRANSPILER = 12345

# Ten trajectory points:
#
# step 4  -> t=1
# step 8  -> t=2
# ...
# step 40 -> t=10
SAMPLE_STEPS = list(
    range(
        4,
        NSTEPS + 1,
        4,
    )
)

# ------------------------------------------------------------
# RQ1 + RQ2
# ------------------------------------------------------------
#
# RQ1:
#   Bare, XY4, T4, T8 at delta=0
#
# RQ2:
#   T4 delta sweep
#
CONDITIONS = [
    {
        "method": "bare",
        "delta": 0.00,
        "rq": "RQ1",
    },
    {
        "method": "xy4",
        "delta": 0.00,
        "rq": "RQ1",
    },
    {
        "method": "t4",
        "delta": 0.00,
        "rq": "RQ1+RQ2",
    },
    {
        "method": "t8",
        "delta": 0.00,
        "rq": "RQ1",
    },
    {
        "method": "t4",
        "delta": -0.20,
        "rq": "RQ2",
    },
    {
        "method": "t4",
        "delta": -0.10,
        "rq": "RQ2",
    },
    {
        "method": "t4",
        "delta": +0.10,
        "rq": "RQ2",
    },
    {
        "method": "t4",
        "delta": +0.20,
        "rq": "RQ2",
    },
]

# ------------------------------------------------------------
# Account 2 credential file
# ------------------------------------------------------------

ENV_FILE = (
    Path.home()
    / "uday"
    / "twin"
    / ".env"
)

# ------------------------------------------------------------
# Preparation outputs
# ------------------------------------------------------------

MANIFEST_FILE = Path(
    "hardware_rq1_rq2_fractional_manifest.json"
)

REFERENCE_FILE = Path(
    "hardware_rq1_rq2_fractional_ideal_reference.json"
)

QPY_FILE = Path(
    "hardware_rq1_rq2_fractional_circuits.qpy"
)

SCHEDULE_FILE = Path(
    "hardware_rq1_rq2_fractional_schedule_check.csv"
)

# ------------------------------------------------------------
# Hardware result outputs
# ------------------------------------------------------------

RESULT_CSV = Path(
    "hardware_rq1_rq2_fractional_results.csv"
)

RESULT_JSON = Path(
    "hardware_rq1_rq2_fractional_results.json"
)


# ============================================================
# REPRODUCIBLE RERUN CONFIGURATION
# ============================================================

def configure_rerun():
    global BACKEND_NAME, SHOTS
    global MANIFEST_FILE, REFERENCE_FILE, QPY_FILE, SCHEDULE_FILE
    global RESULT_CSV, RESULT_JSON

    parser = argparse.ArgumentParser()
    parser.add_argument("--submit", action="store_true")
    parser.add_argument("--prepare", action="store_true")
    parser.add_argument("--replicate", default="01")
    parser.add_argument("--shots", type=int, default=SHOTS)
    parser.add_argument("--backend", default=BACKEND_NAME)
    args = parser.parse_args()

    if args.shots < 256:
        raise ValueError("--shots must be >= 256.")
    if args.prepare and args.submit:
        raise ValueError("Use either --prepare or --submit, not both.")
    if not args.prepare and not args.submit:
        args.prepare = True

    BACKEND_NAME = str(args.backend)
    SHOTS = int(args.shots)
    tag = f"rep{args.replicate}_{BACKEND_NAME}_{SHOTS}shots"

    MANIFEST_FILE = Path(f"hardware_rq1_rq2_fractional_{tag}_manifest.json")
    REFERENCE_FILE = Path(f"hardware_rq1_rq2_fractional_{tag}_ideal_reference.json")
    QPY_FILE = Path(f"hardware_rq1_rq2_fractional_{tag}_circuits.qpy")
    SCHEDULE_FILE = Path(f"hardware_rq1_rq2_fractional_{tag}_schedule_check.csv")
    RESULT_CSV = Path(f"hardware_rq1_rq2_fractional_{tag}_results.csv")
    RESULT_JSON = Path(f"hardware_rq1_rq2_fractional_{tag}_results.json")
    return args

def source_sha256():
    return hashlib.sha256(Path(__file__).read_bytes()).hexdigest()

def utc_now():
    return datetime.now(timezone.utc).isoformat()

def backend_provenance(backend):
    out = {
        "backend": backend.name,
        "backend_version": getattr(backend, "backend_version", None),
        "num_qubits": int(backend.num_qubits),
        "processor_type": getattr(backend, "processor_type", None),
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
    except Exception as exc:
        out["properties_error"] = repr(exc)
    return out

# ============================================================
# HELPER: JSON
# ============================================================

def write_json(
    path: Path,
    data: Any,
) -> None:

    with path.open(
        "w"
    ) as f:

        json.dump(
            data,
            f,
            indent=2,
            default=str,
        )


# ============================================================
# HELPER: PAULI LABEL
# ============================================================

def pauli_label(
    n: int,
    terms: Dict[int, str],
) -> str:

    chars = [
        "I"
        for _ in range(n)
    ]

    for qubit, operation in terms.items():

        chars[
            n - 1 - qubit
        ] = operation

    return "".join(
        chars
    )


# ============================================================
# HAMILTONIAN
# ============================================================

def build_hamiltonian() -> SparsePauliOp:

    terms = []

    # J * Zi Zi+1
    for i in range(
        NQ - 1
    ):

        terms.append(
            (
                pauli_label(
                    NQ,
                    {
                        i: "Z",
                        i + 1: "Z",
                    },
                ),
                J,
            )
        )

    # HX * Xi
    for i in range(
        NQ
    ):

        terms.append(
            (
                pauli_label(
                    NQ,
                    {
                        i: "X",
                    },
                ),
                HX,
            )
        )

    # HZ * Zi
    for i in range(
        NQ
    ):

        terms.append(
            (
                pauli_label(
                    NQ,
                    {
                        i: "Z",
                    },
                ),
                HZ,
            )
        )

    return SparsePauliOp.from_list(
        terms
    )


# ============================================================
# OBSERVABLES
# ============================================================

def build_observables():

    # Energy
    energy = build_hamiltonian()

    # Mz
    mz_terms = []

    for i in range(
        NQ
    ):

        mz_terms.append(
            (
                pauli_label(
                    NQ,
                    {
                        i: "Z",
                    },
                ),
                1.0 / NQ,
            )
        )

    mz = SparsePauliOp.from_list(
        mz_terms
    )

    # Mean pair correlation
    cij_terms = []

    pair_count = (
        NQ * (NQ - 1)
        // 2
    )

    for i in range(
        NQ
    ):

        for j in range(
            i + 1,
            NQ,
        ):

            cij_terms.append(
                (
                    pauli_label(
                        NQ,
                        {
                            i: "Z",
                            j: "Z",
                        },
                    ),
                    1.0 / pair_count,
                )
            )

    cij = SparsePauliOp.from_list(
        cij_terms
    )

    return (
        energy,
        mz,
        cij,
    )


# ============================================================
# FIXED LIE-TROTTER STEP
# ============================================================

def build_trotter_step() -> QuantumCircuit:
    """
    Build ONE fixed first-order Lie-Trotter step.

    Hardware circuits repeatedly compose this exact same step.

    This deliberately avoids using:

        time = step * DT

    for each circuit depth.
    """

    hamiltonian = (
        build_hamiltonian()
    )

    evolution = PauliEvolutionGate(
        hamiltonian,
        time=DT,
        synthesis=LieTrotter(
            reps=1,
            insert_barriers=False,
        ),
    )

    synthesizer = LieTrotter(
        reps=1,
        insert_barriers=False,
    )

    circuit = (
        synthesizer.synthesize(
            evolution
        )
    )

    if not isinstance(
        circuit,
        QuantumCircuit,
    ):

        raise TypeError(
            "LieTrotter synthesis did not return QuantumCircuit."
        )

    return circuit


# ============================================================
# ACCOUNT 2
# ============================================================

def load_account2_credentials() -> (
    Tuple[str, str]
):

    print(
        "=" * 72
    )

    print(
        "ACCOUNT 2 CREDENTIAL CHECK"
    )

    print(
        "=" * 72
    )

    print(
        f"Credential file: {ENV_FILE}"
    )

    if not ENV_FILE.exists():

        raise FileNotFoundError(
            f"\nMissing Account-2 credential file:\n"
            f"    {ENV_FILE}\n"
        )

    values = dotenv_values(
        ENV_FILE
    )

    token_names = [
        "IBM_TOKEN",
        "IBM_QUANTUM_TOKEN",
        "IBM_API_KEY",
        "IBM_QUANTUM_API_KEY",
    ]

    instance_names = [
        "IBM_QUANTUM_INSTANCE",
        "IBM_INSTANCE",
    ]

    token = None
    token_source = None

    # --------------------------------------------------------
    # Token
    # --------------------------------------------------------

    for name in token_names:

        value = values.get(
            name
        )

        if (
            value is not None
            and str(value).strip()
        ):

            token = (
                str(value)
                .strip()
            )

            token_source = name

            break

    if token is None:

        found = [
            str(k)
            for k in values.keys()
        ]

        raise RuntimeError(
            "\nNo IBM token was found in .env.\n\n"
            "Accepted names:\n"
            "  IBM_TOKEN\n"
            "  IBM_QUANTUM_TOKEN\n"
            "  IBM_API_KEY\n"
            "  IBM_QUANTUM_API_KEY\n\n"
            f"Variables found: {found}\n"
        )

    # --------------------------------------------------------
    # Instance
    # --------------------------------------------------------

    instance = None
    instance_source = None

    for name in instance_names:

        value = values.get(
            name
        )

        if (
            value is not None
            and str(value).strip()
        ):

            instance = (
                str(value)
                .strip()
            )

            instance_source = name

            break

    if instance is None:

        instance = (
            "open-instance"
        )

        instance_source = (
            "default"
        )

    print(
        f"Token source:    {token_source}"
    )

    print(
        "Token status:    loaded"
    )

    print(
        f"Instance source: {instance_source}"
    )

    print(
        f"Instance:        {instance}"
    )

    print(
        "Token value is NOT printed."
    )

    return (
        token,
        instance,
    )


# ============================================================
# BACKEND CONNECTIVITY
# ============================================================

def get_coupling_edges(
    backend,
) -> List[Tuple[int, int]]:

    edges = []

    coupling_map = getattr(
        backend,
        "coupling_map",
        None,
    )

    if coupling_map is not None:

        try:

            edges = list(
                coupling_map.get_edges()
            )

        except Exception:

            edges = []

    if not edges:

        for (
            instruction,
            qargs,
        ) in (
            backend.target.instructions
        ):

            if len(qargs) == 2:

                edges.append(
                    tuple(qargs)
                )

    unique = set()

    for a, b in edges:

        unique.add(
            (
                int(a),
                int(b),
            )
        )

    return sorted(
        unique
    )


def find_linear_chain(
    backend,
    length: int = 4,
) -> List[int]:

    edges = (
        get_coupling_edges(
            backend
        )
    )

    if not edges:

        raise RuntimeError(
            "Backend coupling graph is unavailable."
        )

    adjacency: Dict[
        int,
        set,
    ] = {}

    for a, b in edges:

        adjacency.setdefault(
            a,
            set(),
        ).add(b)

        adjacency.setdefault(
            b,
            set(),
        ).add(a)

    solution = None

    def dfs(
        path: List[int]
    ):

        nonlocal solution

        if solution is not None:
            return

        if len(path) == length:

            solution = (
                path.copy()
            )

            return

        current = path[
            -1
        ]

        for nxt in sorted(
            adjacency.get(
                current,
                set(),
            )
        ):

            if nxt in path:

                continue

            path.append(
                nxt
            )

            dfs(
                path
            )

            path.pop()

    for start in sorted(
        adjacency
    ):

        dfs(
            [start]
        )

        if solution is not None:

            break

    if solution is None:

        raise RuntimeError(
            f"No connected {length}-qubit chain found."
        )

    return solution


# ============================================================
# NATIVE FRACTIONAL RX DURATION
# ============================================================

def get_rx_duration(
    backend,
    physical_chain: List[int],
) -> Tuple[float, int]:

    target = (
        backend.target
    )

    # --------------------------------------------------------
    # Prefer native RX timing.
    # --------------------------------------------------------

    if "rx" in (
        target.operation_names
    ):

        durations = []

        for physical_q in (
            physical_chain
        ):

            props = target[
                "rx"
            ].get(
                (
                    physical_q,
                )
            )

            if props is None:
                continue

            if props.duration is None:
                continue

            durations.append(
                float(
                    props.duration
                )
            )

        if durations:

            duration_seconds = max(
                durations
            )

            duration_dt = int(
                round(
                    duration_seconds
                    / target.dt
                )
            )

            return (
                duration_seconds,
                duration_dt,
            )

    # --------------------------------------------------------
    # Fallback to X timing only if RX timing is unavailable.
    # --------------------------------------------------------

    if "x" in (
        target.operation_names
    ):

        durations = []

        for physical_q in (
            physical_chain
        ):

            props = target[
                "x"
            ].get(
                (
                    physical_q,
                )
            )

            if props is None:
                continue

            if props.duration is None:
                continue

            durations.append(
                float(
                    props.duration
                )
            )

        if durations:

            duration_seconds = max(
                durations
            )

            duration_dt = int(
                round(
                    duration_seconds
                    / target.dt
                )
            )

            return (
                duration_seconds,
                duration_dt,
            )

    raise RuntimeError(
        "No valid RX/X duration was found."
    )


# ============================================================
# TIME HELPERS
# ============================================================

def ns_to_dt(
    backend,
    ns: float,
) -> int:

    return int(
        round(
            (
                ns * 1e-9
            )
            / backend.target.dt
        )
    )


def distribute_integer(
    total: int,
    count: int,
) -> List[int]:

    quotient, remainder = (
        divmod(
            total,
            count,
        )
    )

    result = [
        quotient
        for _ in range(count)
    ]

    for i in range(
        remainder
    ):

        result[i] += 1

    return result


# ============================================================
# T2n PHASES
# ============================================================

def t2n_phases(
    n: int,
) -> List[float]:

    phases = []

    for k in range(
        1,
        2 * n + 1,
    ):

        phase = (
            (k - 1)
            * (n - k)
            / n
            * math.pi
        )

        phases.append(
            phase
            % (
                2.0
                * math.pi
            )
        )

    return phases


def dd_phases(
    method: str,
) -> List[float]:

    if method == "xy4":

        return [
            0.0,
            math.pi / 2.0,
            0.0,
            math.pi / 2.0,
        ]

    if method == "t4":

        return t2n_phases(
            2
        )

    if method == "t8":

        return t2n_phases(
            4
        )

    raise ValueError(
        f"Unknown DD method: {method}"
    )


# ============================================================
# DIRECT FRACTIONAL RX
# ============================================================

def append_fractional_pi(
    qc: QuantumCircuit,
    qubit: int,
    phase: float,
    delta: float,
):
    """
    Apply:

        RZ(phi)
        RX((1+delta)*pi)
        RZ(-phi)

    The arbitrary-angle RX is retained as native fractional RX
    by the Heron fractional-gate backend target.
    """

    theta = (
        1.0
        + delta
    ) * math.pi

    qc.rz(
        phase,
        qubit,
    )

    qc.rx(
        theta,
        qubit,
    )

    qc.rz(
        -phase,
        qubit,
    )


# ============================================================
# BARE PRESERVATION WINDOW
# ============================================================

def append_bare_window(
    qc: QuantumCircuit,
    backend,
):
    """
    One 800-ns bare preservation interval.

    EXACTLY two boundary barriers.

    No internal barriers.
    """

    window_dt = ns_to_dt(
        backend,
        IDLE_WINDOW_NS,
    )

    # Window START
    qc.barrier(
        *range(NQ)
    )

    for q in range(
        NQ
    ):

        qc.delay(
            window_dt,
            q,
            unit="dt",
        )

    # Window END
    qc.barrier(
        *range(NQ)
    )


# ============================================================
# DD PRESERVATION WINDOW
# ============================================================

def append_dd_window(
    qc: QuantumCircuit,
    backend,
    rx_duration_dt: int,
    method: str,
    delta: float,
):
    """
    Construct ONE complete DD preservation window.

    IMPORTANT:
    There are only two barriers:

        START
        ...
        END

    No internal barriers are used.

    This is essential because the schedule verifier treats
    each boundary-barrier pair as one 800-ns window.
    """

    phases = dd_phases(
        method
    )

    pulse_count = len(
        phases
    )

    window_dt = ns_to_dt(
        backend,
        IDLE_WINDOW_NS,
    )

    estimated_pulse_time = (
        pulse_count
        * rx_duration_dt
    )

    if estimated_pulse_time >= (
        window_dt
    ):

        raise RuntimeError(
            f"{method}: DD pulse time "
            f"{estimated_pulse_time} dt >= "
            f"target window "
            f"{window_dt} dt."
        )

    total_free_dt = (
        window_dt
        - estimated_pulse_time
    )

    gaps = distribute_integer(
        total_free_dt,
        pulse_count + 1,
    )

    # --------------------------------------------------------
    # WINDOW START
    # --------------------------------------------------------

    qc.barrier(
        *range(NQ)
    )

    # Initial free interval
    for q in range(
        NQ
    ):

        qc.delay(
            gaps[0],
            q,
            unit="dt",
        )

    # --------------------------------------------------------
    # DD PULSES
    # --------------------------------------------------------

    for idx, phase in enumerate(
        phases
    ):

        for q in range(
            NQ
        ):

            append_fractional_pi(
                qc,
                qubit=q,
                phase=phase,
                delta=delta,
            )

        # ----------------------------------------------------
        # NO BARRIER HERE
        # ----------------------------------------------------
        #
        # The complete DD sequence must remain one scheduling
        # window.

        gap_dt = gaps[
            idx + 1
        ]

        for q in range(
            NQ
        ):

            qc.delay(
                gap_dt,
                q,
                unit="dt",
            )

    # --------------------------------------------------------
    # WINDOW END
    # --------------------------------------------------------

    qc.barrier(
        *range(NQ)
    )


# ============================================================
# IDEAL REFERENCE
# ============================================================

def compute_ideal_reference(
    step_circuit: QuantumCircuit,
):

    energy, mz, cij = (
        build_observables()
    )

    state = Statevector.from_label(
        "0" * NQ
    )

    reference = {}

    for step in range(
        1,
        NSTEPS + 1,
    ):

        state = state.evolve(
            step_circuit
        )

        if step in (
            SAMPLE_STEPS
        ):

            energy_value = (
                state.expectation_value(
                    energy
                )
            )

            mz_value = (
                state.expectation_value(
                    mz
                )
            )

            cij_value = (
                state.expectation_value(
                    cij
                )
            )

            reference[
                str(step)
            ] = {
                "step": int(
                    step
                ),
                "time": float(
                    step * DT
                ),
                "energy": float(
                    np.real(
                        energy_value
                    )
                ),
                "mz": float(
                    np.real(
                        mz_value
                    )
                ),
                "cij": float(
                    np.real(
                        cij_value
                    )
                ),
            }

    return reference


# ============================================================
# SCHEDULE VERIFICATION
# ============================================================

def verify_schedule(
    circuit: QuantumCircuit,
    backend,
) -> List[Dict[str, Any]]:
    """
    Verify complete preservation-window durations.

    For a circuit containing k Trotter steps, there must be:

        2*k barriers

    corresponding to:

        START / END
        START / END
        ...
        START / END

    Each pair is one complete preservation window.

    The verifier does NOT inspect individual delays.

    It measures the actual scheduled duration between boundary
    barriers using op_start_times.
    """

    if not hasattr(
        circuit,
        "op_start_times",
    ):

        raise RuntimeError(
            "Circuit does not expose op_start_times."
        )

    start_times = list(
        circuit.op_start_times
    )

    barrier_indices = []

    for index, item in enumerate(
        circuit.data
    ):

        if (
            item.operation.name
            == "barrier"
        ):

            barrier_indices.append(
                index
            )

    expected_windows = int(
        circuit.metadata[
            "step"
        ]
    )

    expected_barriers = (
        2
        * expected_windows
    )

    if (
        len(barrier_indices)
        != expected_barriers
    ):

        raise RuntimeError(
            f"{circuit.name}: expected "
            f"{expected_barriers} boundary barriers "
            f"for {expected_windows} preservation windows, "
            f"but found "
            f"{len(barrier_indices)}."
        )

    checks = []

    # --------------------------------------------------------
    # Every two barriers = one complete window
    # --------------------------------------------------------

    for window_index in range(
        expected_windows
    ):

        start_barrier = barrier_indices[
            2 * window_index
        ]

        end_barrier = barrier_indices[
            2 * window_index + 1
        ]

        start_dt = int(
            start_times[
                start_barrier
            ]
        )

        end_dt = int(
            start_times[
                end_barrier
            ]
        )

        duration_dt = (
            end_dt
            - start_dt
        )

        duration_ns = (
            duration_dt
            * backend.target.dt
            * 1e9
        )

        error_ns = (
            duration_ns
            - IDLE_WINDOW_NS
        )

        checks.append(
            {
                "window_index": int(
                    window_index
                ),
                "start_dt": start_dt,
                "end_dt": end_dt,
                "duration_dt": int(
                    duration_dt
                ),
                "duration_ns": float(
                    duration_ns
                ),
                "target_ns": float(
                    IDLE_WINDOW_NS
                ),
                "error_ns": float(
                    error_ns
                ),
            }
        )

    return checks


# ============================================================
# PREPARATION
# ============================================================

def prepare():

    print(
        "=" * 72
    )

    print(
        "IBM HERON FRACTIONAL-RX T2n PREPARATION"
    )

    print(
        "=" * 72
    )

    # --------------------------------------------------------
    # Account 2
    # --------------------------------------------------------

    token, instance = (
        load_account2_credentials()
    )

    service = QiskitRuntimeService(
        channel="ibm_quantum_platform",
        token=token,
        instance=instance,
    )

    print()
    print(
        "IBM service authentication: PASS"
    )

    # --------------------------------------------------------
    # Fractional-gate backend
    # --------------------------------------------------------

    backend = service.backend(
        BACKEND_NAME,
        use_fractional_gates=True,
    )

    print()
    print(
        f"Backend: {backend.name}"
    )

    print(
        f"Qubits:  {backend.num_qubits}"
    )

    status = backend.status()

    print(
        f"Operational: {status.operational}"
    )

    print(
        f"Pending jobs: {status.pending_jobs}"
    )

    if not status.operational:

        raise RuntimeError(
            f"{BACKEND_NAME} is not operational."
        )

    if backend.num_qubits < 156:

        raise RuntimeError(
            f"This protocol expects a 156-qubit Heron-class backend; "
            f"got {backend.num_qubits}."
        )

    # --------------------------------------------------------
    # Fractional target verification
    # --------------------------------------------------------

    operation_names = sorted(
        backend.target.operation_names
    )

    print()
    print(
        "Backend target operation names:"
    )

    print(
        operation_names
    )

    if "rx" not in operation_names:

        raise RuntimeError(
            "Fractional RX is not available in backend target."
        )

    if "rzz" not in operation_names:

        raise RuntimeError(
            "Fractional RZZ is not available in backend target."
        )

    print()
    print(
        "Fractional RX target: PASS"
    )

    print(
        "Fractional RZZ target: PASS"
    )

    # --------------------------------------------------------
    # Chain
    # --------------------------------------------------------

    physical_chain = (
        find_linear_chain(
            backend,
            4,
        )
    )

    print()
    print(
        f"Physical chain: {physical_chain}"
    )

    # --------------------------------------------------------
    # Backend dt
    # --------------------------------------------------------

    backend_dt = (
        backend.target.dt
    )

    if backend_dt is None:

        raise RuntimeError(
            "Backend dt unavailable."
        )

    print()
    print(
        f"dt: {backend_dt:.12e} s"
    )

    # --------------------------------------------------------
    # Native RX duration
    # --------------------------------------------------------

    (
        rx_duration_seconds,
        rx_duration_dt,
    ) = get_rx_duration(
        backend,
        physical_chain,
    )

    rx_duration_ns = (
        rx_duration_seconds
        * 1e9
    )

    print(
        f"Fractional RX duration: "
        f"{rx_duration_ns:.3f} ns"
    )

    print(
        f"Fractional RX duration: "
        f"{rx_duration_dt} dt"
    )

    # --------------------------------------------------------
    # Window representation
    # --------------------------------------------------------

    window_dt = ns_to_dt(
        backend,
        IDLE_WINDOW_NS,
    )

    represented_window_ns = (
        window_dt
        * backend_dt
        * 1e9
    )

    print(
        f"Requested window: "
        f"{IDLE_WINDOW_NS:.3f} ns"
    )

    print(
        f"Representable window: "
        f"{represented_window_ns:.3f} ns"
    )

    # --------------------------------------------------------
    # Fixed Trotter step
    # --------------------------------------------------------

    step_circuit = (
        build_trotter_step()
    )

    print()
    print(
        "Fixed Lie-Trotter step:"
    )

    print(
        f"  depth = {step_circuit.depth()}"
    )

    print(
        f"  size  = {step_circuit.size()}"
    )

    print(
        f"  ops   = {dict(step_circuit.count_ops())}"
    )

    # --------------------------------------------------------
    # Ideal reference
    # --------------------------------------------------------

    reference = (
        compute_ideal_reference(
            step_circuit
        )
    )

    write_json(
        REFERENCE_FILE,
        reference,
    )

    print()
    print(
        f"Ideal reference saved: "
        f"{REFERENCE_FILE}"
    )

    print(
        f"Reference points: "
        f"{len(reference)}"
    )

    # --------------------------------------------------------
    # Build all raw circuits
    # --------------------------------------------------------

    print()
    print(
        "Building raw circuits..."
    )

    raw_circuits = []

    for condition in CONDITIONS:

        method = condition[
            "method"
        ]

        delta = float(
            condition["delta"]
        )

        for step in SAMPLE_STEPS:

            qc = QuantumCircuit(
                NQ,
                name=(
                    f"{method}_"
                    f"d{delta:+.2f}_"
                    f"k{step}"
                ),
            )

            for _ in range(
                step
            ):

                # Exact same fixed Trotter step.
                qc.compose(
                    step_circuit,
                    qubits=range(NQ),
                    inplace=True,
                )

                if method == "bare":

                    append_bare_window(
                        qc,
                        backend,
                    )

                else:

                    append_dd_window(
                        qc,
                        backend,
                        rx_duration_dt,
                        method,
                        delta,
                    )

            qc.metadata = {
                "method": method,
                "delta": delta,
                "rq": condition[
                    "rq"
                ],
                "step": int(
                    step
                ),
                "time": float(
                    step * DT
                ),
                "target_window_ns": (
                    IDLE_WINDOW_NS
                ),
                "physical_chain": (
                    physical_chain
                ),
                "fractional_gates": True,
                "delta_definition": (
                    "RX((1+delta)*pi)"
                ),
            }

            raw_circuits.append(
                qc
            )

    expected_circuits = (
        len(CONDITIONS)
        * len(SAMPLE_STEPS)
    )

    if len(raw_circuits) != (
        expected_circuits
    ):

        raise RuntimeError(
            f"Expected "
            f"{expected_circuits} circuits, "
            f"built {len(raw_circuits)}."
        )

    print(
        f"Conditions:   {len(CONDITIONS)}"
    )

    print(
        f"Time points:  {len(SAMPLE_STEPS)}"
    )

    print(
        f"Raw circuits: {len(raw_circuits)}"
    )

    # --------------------------------------------------------
    # Preset pass manager
    # --------------------------------------------------------

    print()
    print(
        "Transpiling with fractional gates + ALAP scheduling..."
    )

    pass_manager = (
        generate_preset_pass_manager(
            optimization_level=(
                OPTIMIZATION_LEVEL
            ),
            backend=backend,
            initial_layout=(
                physical_chain
            ),
            scheduling_method="alap",
            seed_transpiler=(
                SEED_TRANSPILER
            ),
        )
    )

    # --------------------------------------------------------
    # Transpile each circuit
    # --------------------------------------------------------

    isa_circuits = []

    schedule_rows = []

    for index, raw in enumerate(
        raw_circuits,
        start=1,
    ):

        isa = pass_manager.run(
            raw
        )

        metadata = dict(
            raw.metadata or {}
        )

        metadata[
            "transpiled_depth"
        ] = int(
            isa.depth()
        )

        metadata[
            "transpiled_size"
        ] = int(
            isa.size()
        )

        metadata[
            "transpiled_ops"
        ] = dict(
            isa.count_ops()
        )

        # ----------------------------------------------------
        # Native fractional RX verification
        # ----------------------------------------------------

        if (
            abs(
                float(
                    metadata["delta"]
                )
            ) > 1e-15
        ):

            if (
                "rx"
                not in isa.count_ops()
            ):

                raise RuntimeError(
                    f"{isa.name}: nonzero delta "
                    f"lost native RX after transpilation."
                )

        # ----------------------------------------------------
        # Schedule verification
        # ----------------------------------------------------

        windows = verify_schedule(
            isa,
            backend,
        )

        metadata[
            "schedule_windows"
        ] = windows

        metadata[
            "number_windows"
        ] = len(
            windows
        )

        metadata[
            "max_window_error_ns"
        ] = max(
            (
                abs(
                    item[
                        "error_ns"
                    ]
                )
                for item in windows
            ),
            default=None,
        )

        # ----------------------------------------------------
        # Store
        # ----------------------------------------------------

        isa.metadata = metadata

        isa_circuits.append(
            isa
        )

        for window in windows:

            schedule_rows.append(
                {
                    "circuit_index": int(
                        index
                    ),
                    "method": metadata[
                        "method"
                    ],
                    "delta": metadata[
                        "delta"
                    ],
                    "step": metadata[
                        "step"
                    ],
                    **window,
                }
            )

        # ----------------------------------------------------
        # Progress
        # ----------------------------------------------------

        if (
            index <= 10
            or index
            in (
                20,
                40,
                60,
                80,
            )
        ):

            print(
                f"[{index:03d}/"
                f"{len(raw_circuits):03d}] "
                f"{metadata['method']:>4s} "
                f"delta="
                f"{metadata['delta']:+.2f} "
                f"k="
                f"{metadata['step']:02d} "
                f"depth="
                f"{metadata['transpiled_depth']:4d} "
                f"windows="
                f"{metadata['number_windows']:02d}"
            )

    # --------------------------------------------------------
    # Total expected windows
    # --------------------------------------------------------

    expected_total_windows = sum(
        2 * int(
            condition["step"]
        )
        * 0
        for condition in []
    )

    # The previous expression is intentionally not used.
    # Calculate directly from the actual circuit sampling.
    expected_total_windows = (
        len(CONDITIONS)
        * sum(
            SAMPLE_STEPS
        )
    )

    actual_total_windows = (
        len(schedule_rows)
    )

    print()
    print(
        "Schedule-window count:"
    )

    print(
        f"  Expected: {expected_total_windows}"
    )

    print(
        f"  Actual:   {actual_total_windows}"
    )

    # For each circuit there is exactly one preservation
    # window for each Trotter step.
    if actual_total_windows != (
        expected_total_windows
    ):

        raise RuntimeError(
            "Total schedule-window count mismatch."
        )

    # --------------------------------------------------------
    # Timing errors
    # --------------------------------------------------------

    max_window_error = max(
        (
            abs(
                row["error_ns"]
            )
            for row in schedule_rows
        ),
        default=0.0,
    )

    timing_tolerance = (
        backend_dt
        * 1e9
        * 1.5
    )

    print()
    print(
        "Schedule verification:"
    )

    print(
        f"  Windows checked: "
        f"{actual_total_windows}"
    )

    print(
        f"  Maximum |window error|: "
        f"{max_window_error:.9f} ns"
    )

    print(
        f"  Allowed tolerance: "
        f"{timing_tolerance:.9f} ns"
    )

    if max_window_error > (
        timing_tolerance
    ):

        raise RuntimeError(
            "800-ns preservation-window verification FAILED."
        )

    print(
        "  800-ns preservation-window verification: PASS"
    )

    # --------------------------------------------------------
    # Global operation-set check
    # --------------------------------------------------------

    all_ops = set()

    for circuit in (
        isa_circuits
    ):

        all_ops.update(
            circuit.count_ops().keys()
        )

    print()
    print(
        "Transpiled operation set:"
    )

    print(
        sorted(all_ops)
    )

    # --------------------------------------------------------
    # Fractional RX check
    # --------------------------------------------------------

    nonzero_delta_circuits = [
        c
        for c in isa_circuits
        if abs(
            float(
                c.metadata["delta"]
            )
        ) > 1e-15
    ]

    for circuit in (
        nonzero_delta_circuits
    ):

        if (
            "rx"
            not in circuit.count_ops()
        ):

            raise RuntimeError(
                f"{circuit.name}: native RX was not retained."
            )

    print()
    print(
        "Nonzero-delta native RX preservation: PASS"
    )

    # --------------------------------------------------------
    # Required Trotter operations
    # --------------------------------------------------------

    # Because fractional gates are enabled, the ideal Trotter
    # workload is expected to retain native RX/RZZ where
    # supported by the backend target.

    if "rzz" not in all_ops:

        raise RuntimeError(
            "No native RZZ operation remains in the transpiled "
            "workload. Fractional Trotter evolution was not "
            "preserved as expected."
        )

    print(
        "Native RZZ preservation: PASS"
    )

    # --------------------------------------------------------
    # Observable PUBs
    # --------------------------------------------------------

    energy, mz, cij = (
        build_observables()
    )

    pubs = []

    for circuit in (
        isa_circuits
    ):

        if circuit.layout is None:

            raise RuntimeError(
                "Transpiled circuit has no layout."
            )

        energy_hw = (
            energy.apply_layout(
                circuit.layout
            )
        )

        mz_hw = (
            mz.apply_layout(
                circuit.layout
            )
        )

        cij_hw = (
            cij.apply_layout(
                circuit.layout
            )
        )

        pubs.append(
            (
                circuit,
                [
                    energy_hw,
                    mz_hw,
                    cij_hw,
                ],
            )
        )

    if len(pubs) != (
        len(isa_circuits)
    ):

        raise RuntimeError(
            "PUB count mismatch."
        )

    # --------------------------------------------------------
    # Schedule CSV
    # --------------------------------------------------------

    if schedule_rows:

        fields = list(
            schedule_rows[0].keys()
        )

        with SCHEDULE_FILE.open(
            "w",
            newline="",
        ) as f:

            writer = csv.DictWriter(
                f,
                fieldnames=fields,
            )

            writer.writeheader()

            writer.writerows(
                schedule_rows
            )

    # --------------------------------------------------------
    # Approximate local duration information
    # --------------------------------------------------------

    scheduled_durations = []

    for circuit in (
        isa_circuits
    ):

        try:

            duration_seconds = (
                float(
                    circuit.duration
                )
                * backend_dt
            )

            scheduled_durations.append(
                duration_seconds
            )

        except Exception:

            pass

    if scheduled_durations:

        max_circuit_seconds = max(
            scheduled_durations
        )

        print()
        print(
            f"Maximum scheduled circuit duration: "
            f"{max_circuit_seconds:.9f} s"
        )

    # --------------------------------------------------------
    # Manifest
    # --------------------------------------------------------

    manifest = {
        "experiment": (
            "IBM Heron T2n fractional RX "
            "RQ1 RQ2"
        ),

        "backend": BACKEND_NAME,

        "backend_num_qubits": int(
            backend.num_qubits
        ),

        "physical_chain": [
            int(q)
            for q in physical_chain
        ],

        "fractional_gates": True,

        "fractional_rx": True,

        "fractional_rzz": True,

        "hamiltonian": {
            "J": J,
            "HX": HX,
            "HZ": HZ,
        },

        "trotter": {
            "formula": (
                "first-order Lie-Trotter"
            ),
            "dt": DT,
            "steps": NSTEPS,
            "total_time": TOTAL_TIME,
        },

        "sampling": {
            "steps": [
                int(x)
                for x in SAMPLE_STEPS
            ],
            "times": [
                float(
                    x * DT
                )
                for x in SAMPLE_STEPS
            ],
        },

        "dd": {
            "window_ns": IDLE_WINDOW_NS,
            "rx_duration_ns": rx_duration_ns,
            "rx_duration_dt": rx_duration_dt,
            "xy4_phases": dd_phases(
                "xy4"
            ),
            "t4_phases": dd_phases(
                "t4"
            ),
            "t8_phases": dd_phases(
                "t8"
            ),
        },

        "RQ1": {
            "methods": [
                "bare",
                "xy4",
                "t4",
                "t8",
            ],
            "delta": 0.0,
        },

        "RQ2": {
            "method": "t4",
            "delta_values": [
                -0.20,
                -0.10,
                0.00,
                +0.10,
                +0.20,
            ],
            "formula": (
                "RX((1+delta)*pi)"
            ),
            "interpretation": (
                "fractional single-qubit "
                "rotation-angle perturbation"
            ),
        },

        "scheduling": {
            "method": "alap",
            "target_window_ns": (
                IDLE_WINDOW_NS
            ),
            "windows_verified": True,
            "total_windows_checked": (
                actual_total_windows
            ),
            "max_window_error_ns": (
                max_window_error
            ),
        },

        "runtime": {
            "shots": SHOTS,
            "resilience_level": 0,
            "runtime_dd": False,
            "twirling_gates": False,
            "twirling_measurement": False,
        },

        "circuits": {
            "conditions": len(
                CONDITIONS
            ),
            "time_points": len(
                SAMPLE_STEPS
            ),
            "total": len(
                isa_circuits
            ),
        },

        "qpu_submission": False,

        "account": {
            "credential_file": str(
                ENV_FILE
            ),
            "instance": instance,
            "save_account_called": False,
        },

        "software": {
            "python": platform.python_version(),
            "qiskit": qiskit.__version__,
        },

        "reproducibility": {
            "source_sha256": source_sha256(),
            "prepared_utc": utc_now(),
            "backend_provenance": backend_provenance(backend),
            "shots": int(SHOTS),
        },

        "scientific_note": (
            "delta is implemented using directly retained "
            "fractional RX rotation angle. It does not represent "
            "a direct user-controlled microwave pulse-amplitude "
            "perturbation."
        ),
    }

    write_json(
        MANIFEST_FILE,
        manifest,
    )

    # --------------------------------------------------------
    # QPY
    # --------------------------------------------------------

    with QPY_FILE.open(
        "wb"
    ) as f:

        qpy.dump(
            isa_circuits,
            f,
        )

    # --------------------------------------------------------
    # FINAL PREPARATION STATUS
    # --------------------------------------------------------

    print()
    print(
        "=" * 72
    )

    print(
        "FRACTIONAL-RX PREPARATION COMPLETE"
    )

    print(
        "=" * 72
    )

    print(
        f"Manifest : {MANIFEST_FILE}"
    )

    print(
        f"Reference: {REFERENCE_FILE}"
    )

    print(
        f"Schedule : {SCHEDULE_FILE}"
    )

    print(
        f"Circuits : {QPY_FILE}"
    )

    print(
        f"Count    : {len(isa_circuits)}"
    )

    print()
    print(
        "CHECKS:"
    )

    print(
        "  Fractional RX target .............. PASS"
    )

    print(
        "  Fractional RZZ target ............. PASS"
    )

    print(
        "  Native RX preservation ............ PASS"
    )

    print(
        "  Native RZZ preservation ........... PASS"
    )

    print(
        "  ALAP scheduling ................... PASS"
    )

    print(
        "  800-ns window verification ........ PASS"
    )

    print()
    print(
        "NO QPU JOB WAS SUBMITTED."
    )

    print()
    print(
        "Only after inspecting this output should"
    )

    print(
        "the experiment be submitted with:"
    )

    print()
    print(
        "    python hardware_rq1_rq2_fractional.py --submit"
    )

    print(
        "=" * 72
    )

    return {
        "service": service,
        "backend": backend,
        "pubs": pubs,
        "reference": reference,
        "isa_circuits": isa_circuits,
        "manifest": manifest,
    }


# ============================================================
# HARDWARE SUBMISSION
# ============================================================

def submit(
    prepared: Dict[str, Any]
) -> None:

    print()
    print(
        "=" * 72
    )

    print(
        "IBM HERON FRACTIONAL-RX QPU SUBMISSION"
    )

    print(
        "=" * 72
    )

    backend = prepared[
        "backend"
    ]

    pubs = prepared[
        "pubs"
    ]

    reference = prepared[
        "reference"
    ]

    # --------------------------------------------------------
    # EstimatorV2
    # --------------------------------------------------------

    estimator = EstimatorV2(
        mode=backend
    )

    # No error mitigation.
    estimator.options.resilience_level = 0

    estimator.options.default_shots = (
        SHOTS
    )

    # IBM Runtime DD OFF.
    #
    # The custom T2n sequence has already been inserted into
    # the circuit.
    estimator.options.dynamical_decoupling.enable = (
        False
    )

    # Twirling OFF.
    estimator.options.twirling.enable_gates = (
        False
    )

    estimator.options.twirling.enable_measure = (
        False
    )

    print(
        f"Backend: {backend.name}"
    )

    print(
        f"PUBs:    {len(pubs)}"
    )

    print(
        f"Shots:   {SHOTS}"
    )

    print(
        "Fractional gates: ENABLED"
    )

    print(
        "Runtime DD: OFF"
    )

    print(
        "Gate twirling: OFF"
    )

    print(
        "Measurement twirling: OFF"
    )

    print(
        "Resilience level: 0"
    )

    # --------------------------------------------------------
    # Submit
    # --------------------------------------------------------

    print()
    print(
        "Submitting..."
    )

    job = estimator.run(
        pubs
    )

    job_id = (
        job.job_id()
    )

    print()
    print(
        f"JOB ID: {job_id}"
    )

    print(
        f"STATUS: {job.status()}"
    )

    print()
    print(
        "Waiting for result..."
    )

    result = job.result()

    print(
        "Result received."
    )

    # --------------------------------------------------------
    # Provider accounting
    # --------------------------------------------------------

    provider_usage = {}

    try:

        provider_usage[
            "job_usage"
        ] = job.usage()

    except Exception as exc:

        provider_usage[
            "job_usage_error"
        ] = repr(exc)

    try:

        provider_usage[
            "job_metrics"
        ] = job.metrics()

    except Exception as exc:

        provider_usage[
            "job_metrics_error"
        ] = repr(exc)

    # --------------------------------------------------------
    # Extract trajectory results
    # --------------------------------------------------------

    rows = []

    for pub_index, pub_result in enumerate(
        result
    ):

        circuit = pubs[
            pub_index
        ][0]

        meta = dict(
            circuit.metadata
            or {}
        )

        evs = np.asarray(
            pub_result.data.evs,
            dtype=float,
        ).reshape(-1)

        stds = np.asarray(
            pub_result.data.stds,
            dtype=float,
        ).reshape(-1)

        if len(evs) != 3:

            raise RuntimeError(
                f"PUB {pub_index}: expected "
                f"3 observables."
            )

        if len(stds) != 3:

            raise RuntimeError(
                f"PUB {pub_index}: expected "
                f"3 standard errors."
            )

        step = int(
            meta[
                "step"
            ]
        )

        ref = reference[
            str(step)
        ]

        energy_hw = float(
            evs[0]
        )

        mz_hw = float(
            evs[1]
        )

        cij_hw = float(
            evs[2]
        )

        rows.append(
            {
                "job_id": job_id,
                "backend": backend.name,
                "pub_index": int(
                    pub_index
                ),
                "method": meta[
                    "method"
                ],
                "delta": float(
                    meta["delta"]
                ),
                "rq": meta[
                    "rq"
                ],
                "step": step,
                "time": float(
                    meta["time"]
                ),

                "energy_hw": energy_hw,
                "mz_hw": mz_hw,
                "cij_hw": cij_hw,

                "energy_stderr": float(
                    stds[0]
                ),
                "mz_stderr": float(
                    stds[1]
                ),
                "cij_stderr": float(
                    stds[2]
                ),

                "energy_ref": float(
                    ref["energy"]
                ),
                "mz_ref": float(
                    ref["mz"]
                ),
                "cij_ref": float(
                    ref["cij"]
                ),

                "energy_error": (
                    energy_hw
                    - ref["energy"]
                ),

                "mz_error": (
                    mz_hw
                    - ref["mz"]
                ),

                "cij_error": (
                    cij_hw
                    - ref["cij"]
                ),

                "transpiled_depth": (
                    meta.get(
                        "transpiled_depth"
                    )
                ),

                "transpiled_size": (
                    meta.get(
                        "transpiled_size"
                    )
                ),
            }
        )

    # --------------------------------------------------------
    # CSV
    # --------------------------------------------------------

    if rows:

        fields = list(
            rows[0].keys()
        )

        with RESULT_CSV.open(
            "w",
            newline="",
        ) as f:

            writer = csv.DictWriter(
                f,
                fieldnames=fields,
            )

            writer.writeheader()

            writer.writerows(
                rows
            )

    # --------------------------------------------------------
    # Aggregate RMSE
    # --------------------------------------------------------

    groups = {}

    for row in rows:

        key = (
            row["method"],
            row["delta"],
        )

        groups.setdefault(
            key,
            [],
        ).append(
            row
        )

    summaries = []

    for (
        method,
        delta,
    ), group in groups.items():

        energy_errors = np.asarray(
            [
                row[
                    "energy_error"
                ]
                for row in group
            ],
            dtype=float,
        )

        mz_errors = np.asarray(
            [
                row[
                    "mz_error"
                ]
                for row in group
            ],
            dtype=float,
        )

        cij_errors = np.asarray(
            [
                row[
                    "cij_error"
                ]
                for row in group
            ],
            dtype=float,
        )

        summaries.append(
            {
                "method": method,
                "delta": delta,
                "n_points": len(
                    group
                ),

                "rmse_energy": float(
                    np.sqrt(
                        np.mean(
                            energy_errors
                            ** 2
                        )
                    )
                ),

                "rmse_mz": float(
                    np.sqrt(
                        np.mean(
                            mz_errors
                            ** 2
                        )
                    )
                ),

                "rmse_cij": float(
                    np.sqrt(
                        np.mean(
                            cij_errors
                            ** 2
                        )
                    )
                ),
            }
        )

    # --------------------------------------------------------
    # Save result JSON
    # --------------------------------------------------------

    result_bundle = {
        "experiment": (
            "IBM Heron fractional RX T2n"
        ),

        "job_id": job_id,

        "backend": backend.name,

        "provider_usage": provider_usage,

        "reproducibility": {
            "source_sha256": source_sha256(),
            "completed_utc": utc_now(),
            "backend_provenance": backend_provenance(backend),
            "shots": int(SHOTS),
        },

        "runtime_configuration": {
            "shots": SHOTS,
            "resilience_level": 0,
            "runtime_dd": False,
            "twirling_gates": False,
            "twirling_measurement": False,
        },

        "trajectory_results": rows,

        "condition_summary": summaries,

        "scientific_definition": (
            "delta is a direct fractional RX "
            "rotation-angle perturbation."
        ),

        "reference": (
            "ideal fixed-dt first-order Lie-Trotter"
        ),
    }

    write_json(
        RESULT_JSON,
        result_bundle,
    )

    # --------------------------------------------------------
    # Final print
    # --------------------------------------------------------

    print()
    print(
        "=" * 72
    )

    print(
        "FRACTIONAL-RX HARDWARE RUN COMPLETE"
    )

    print(
        "=" * 72
    )

    print(
        f"Job ID: {job_id}"
    )

    print(
        f"CSV:    {RESULT_CSV}"
    )

    print(
        f"JSON:   {RESULT_JSON}"
    )

    print()
    print(
        "PROVIDER USAGE:"
    )

    print(
        json.dumps(
            provider_usage,
            indent=2,
            default=str,
        )
    )

    print()
    print(
        "CONDITION SUMMARY:"
    )

    for summary in (
        summaries
    ):

        print(
            f"{summary['method']:>4s} "
            f"delta="
            f"{summary['delta']:+.2f} "
            f"E="
            f"{summary['rmse_energy']:.6f} "
            f"Mz="
            f"{summary['rmse_mz']:.6f} "
            f"Cij="
            f"{summary['rmse_cij']:.6f}"
        )

    print(
        "=" * 72
    )


# ============================================================
# MAIN
# ============================================================

def main():
    args = configure_rerun()
    prepared = prepare()
    if args.submit:
        submit(prepared)

if __name__ == "__main__":
    main()
