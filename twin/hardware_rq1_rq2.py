#!/usr/bin/env python3
"""
hardware_rq1_rq2.py

IBM Heron hardware experiment for T2n dynamical decoupling
inside an active 4-qubit Trotterized transverse-field Ising workload.

============================================================
EXPERIMENT
============================================================

Hamiltonian:

    H = J * sum_i Z_i Z_{i+1}
        + HX * sum_i X_i
        + HZ * sum_i Z_i

Parameters:

    NQ       = 4
    J        = 0.2
    HX       = 1.0
    HZ       = 0.1

Fixed first-order Lie-Trotter:

    dt       = 0.25
    steps    = 40
    T        = 10

Observables:

    Energy = <H>
    Mz     = (1/N) sum_i <Zi>
    Cij    = mean_{i<j} <Zi Zj>

============================================================
RQ1
============================================================

At delta = 0:

    Bare
    XY4
    T4
    T8

============================================================
RQ2
============================================================

T4 logical RX-angle overrotation:

    delta = -0.20
    delta = -0.10
    delta =  0.00
    delta = +0.10
    delta = +0.20

IMPORTANT:
delta is a logical gate-angle perturbation:

    theta = (1 + delta) * pi

It is NOT a direct physical pulse-amplitude calibration
perturbation. Do not describe it as a physical pulse-area
calibration unless a separate low-level pulse experiment is
performed.

============================================================
HARDWARE
============================================================

Backend:

    ibm_fez

Expected current device:

    156 qubits / Heron

Credentials are read ONLY from:

    ~/uday/twin/.env

Possible supported names:

    IBM_TOKEN
    IBM_QUANTUM_TOKEN
    IBM_API_KEY
    IBM_QUANTUM_API_KEY

Instance:

    IBM_QUANTUM_INSTANCE
    or IBM_INSTANCE

Default:

    open-instance

NO save_account() is used.

============================================================
SAFE EXECUTION
============================================================

Prepare/transpile only:

    python hardware_rq1_rq2.py

Actual QPU submission:

    python hardware_rq1_rq2.py --submit

============================================================
OUTPUTS
============================================================

Preparation:

    hardware_rq1_rq2_manifest.json
    hardware_rq1_rq2_ideal_reference.json
    hardware_rq1_rq2_circuits.qpy

After hardware:

    hardware_rq1_rq2_results.csv
    hardware_rq1_rq2_results.json
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import os
import platform
from pathlib import Path
from typing import Dict, List, Tuple, Any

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
# GLOBAL CONFIGURATION
# ============================================================

NQ = 4

# Ising Hamiltonian
J = 0.2
HX = 1.0
HZ = 0.1

# Validated Phase-A/B Trotter choice
DT = 0.25
NSTEPS = 40
TOTAL_TIME = DT * NSTEPS

# Matched DD / bare preservation window
IDLE_WINDOW_NS = 800

# Hardware shots
SHOTS = 1024

# Primary backend
BACKEND_NAME = "ibm_fez"

# Transpiler
OPTIMIZATION_LEVEL = 1
SEED_TRANSPILER = 12345

# Ten sampled trajectory points:
# t = 1, 2, ..., 10
SAMPLE_STEPS = list(range(4, NSTEPS + 1, 4))

# RQ1 + RQ2 conditions.
#
# RQ1:
#   bare, XY4, T4, T8 at delta=0
#
# RQ2:
#   T4 delta sweep
#
# delta=0 T4 is shared by both RQs.
CONDITIONS = [
    {"method": "bare", "delta": 0.00, "rq": "RQ1"},
    {"method": "xy4", "delta": 0.00, "rq": "RQ1"},
    {"method": "t4", "delta": 0.00, "rq": "RQ1+RQ2"},
    {"method": "t8", "delta": 0.00, "rq": "RQ1"},
    {"method": "t4", "delta": -0.20, "rq": "RQ2"},
    {"method": "t4", "delta": -0.10, "rq": "RQ2"},
    {"method": "t4", "delta": +0.10, "rq": "RQ2"},
    {"method": "t4", "delta": +0.20, "rq": "RQ2"},
]

# Account-2 credential file
ENV_FILE = Path.home() / "uday" / "twin" / ".env"

# Output files
MANIFEST_FILE = Path("hardware_rq1_rq2_manifest.json")
REFERENCE_FILE = Path("hardware_rq1_rq2_ideal_reference.json")
QPY_FILE = Path("hardware_rq1_rq2_circuits.qpy")
CSV_FILE = Path("hardware_rq1_rq2_results.csv")
RESULT_JSON_FILE = Path("hardware_rq1_rq2_results.json")


# ============================================================
# GENERAL HELPERS
# ============================================================

def write_json(path: Path, data: Any) -> None:
    """Write JSON with support for numpy/provider objects."""
    with path.open("w") as f:
        json.dump(
            data,
            f,
            indent=2,
            default=str,
        )


def print_header(title: str) -> None:
    print()
    print("=" * 72)
    print(title)
    print("=" * 72)


def clean_float(value):
    """Convert numpy scalar to Python float where appropriate."""
    if value is None:
        return None

    try:
        return float(value)
    except Exception:
        return value


# ============================================================
# ACCOUNT 2 CREDENTIAL HANDLING
# ============================================================

def load_account2_credentials() -> Tuple[str, str]:
    """
    Read credentials DIRECTLY from ~/uday/twin/.env.

    We intentionally use dotenv_values() rather than relying on
    process environment variables so that a previously exported
    Account-1 IBM_TOKEN cannot silently override Account 2.
    """

    print_header("ACCOUNT 2 CREDENTIAL CHECK")

    print(f"Credential file: {ENV_FILE}")

    if not ENV_FILE.exists():
        raise FileNotFoundError(
            f"\nAccount-2 credential file was not found:\n"
            f"    {ENV_FILE}\n\n"
            f"Create/check it before continuing."
        )

    values = dotenv_values(ENV_FILE)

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

    for name in token_names:
        value = values.get(name)

        if value and str(value).strip():
            token = str(value).strip()
            token_source = name
            break

    if not token:
        visible_keys = sorted(
            str(k)
            for k, v in values.items()
            if v is not None
        )

        raise RuntimeError(
            "\nNo IBM token was found in .env.\n\n"
            "Accepted variable names:\n"
            "    IBM_TOKEN\n"
            "    IBM_QUANTUM_TOKEN\n"
            "    IBM_API_KEY\n"
            "    IBM_QUANTUM_API_KEY\n\n"
            f"Variables found in {ENV_FILE}:\n"
            f"    {visible_keys}\n"
        )

    instance = None
    instance_source = None

    for name in instance_names:
        value = values.get(name)

        if value and str(value).strip():
            instance = str(value).strip()
            instance_source = name
            break

    if not instance:
        instance = "open-instance"
        instance_source = "default"

    print(f"Token source:    {token_source}")
    print(f"Token status:    loaded")
    print(f"Instance source: {instance_source}")
    print(f"Instance:        {instance}")
    print("Token value is NOT printed.")

    return token, instance


# ============================================================
# HAMILTONIAN / OBSERVABLES
# ============================================================

def pauli_label(n: int, terms: Dict[int, str]) -> str:
    """
    Construct a Qiskit Pauli label.

    Qiskit Pauli strings are written in reverse qubit-index
    order relative to the logical q_0, q_1, ... indexing.
    """

    chars = ["I"] * n

    for qubit, operator in terms.items():
        chars[n - 1 - qubit] = operator

    return "".join(chars)


def build_hamiltonian() -> SparsePauliOp:
    """Construct the 4-qubit Ising Hamiltonian."""

    terms = []

    # Nearest-neighbour ZZ
    for i in range(NQ - 1):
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

    # Transverse X
    for i in range(NQ):
        terms.append(
            (
                pauli_label(
                    NQ,
                    {i: "X"},
                ),
                HX,
            )
        )

    # Longitudinal Z
    for i in range(NQ):
        terms.append(
            (
                pauli_label(
                    NQ,
                    {i: "Z"},
                ),
                HZ,
            )
        )

    return SparsePauliOp.from_list(terms)


def build_observables():
    """
    Returns:

        energy
        mz
        cij
    """

    energy = build_hamiltonian()

    # Mz
    mz_terms = []

    for i in range(NQ):
        mz_terms.append(
            (
                pauli_label(
                    NQ,
                    {i: "Z"},
                ),
                1.0 / NQ,
            )
        )

    mz = SparsePauliOp.from_list(mz_terms)

    # Mean Cij
    pair_terms = []

    pair_count = NQ * (NQ - 1) // 2

    for i in range(NQ):
        for j in range(i + 1, NQ):
            pair_terms.append(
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

    cij = SparsePauliOp.from_list(pair_terms)

    return energy, mz, cij


# ============================================================
# FIXED LIE-TROTTER STEP
# ============================================================

def build_trotter_step() -> QuantumCircuit:
    """
    Build ONE fixed dt first-order Lie-Trotter step.

    This is critical.

    We do NOT generate:
        PauliEvolutionGate(H, time=k*dt)

    for each step.

    Instead:
        U_Trotter(dt)^k

    is constructed by sequentially composing the SAME fixed
    dt Trotter step.
    """

    hamiltonian = build_hamiltonian()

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

    step = synthesizer.synthesize(evolution)

    if not isinstance(step, QuantumCircuit):
        raise TypeError(
            "LieTrotter synthesis did not return QuantumCircuit."
        )

    return step


# ============================================================
# PHYSICAL FOUR-QUBIT CHAIN
# ============================================================

def get_coupling_edges(backend) -> List[Tuple[int, int]]:
    """Obtain backend connectivity edges."""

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
        target = backend.target

        for instruction, qargs in target.instructions:

            if len(qargs) == 2:
                edges.append(
                    tuple(qargs)
                )

    # Deduplicate
    normalized = set()

    for a, b in edges:
        normalized.add(
            (int(a), int(b))
        )

    return sorted(normalized)


def find_linear_chain(
    backend,
    length: int = 4,
) -> List[int]:
    """
    Find a connected chain of exactly four physical qubits.
    """

    edges = get_coupling_edges(backend)

    if not edges:
        raise RuntimeError(
            "Backend coupling graph could not be obtained."
        )

    adjacency: Dict[int, set] = {}

    for a, b in edges:
        adjacency.setdefault(a, set()).add(b)
        adjacency.setdefault(b, set()).add(a)

    solutions = []

    def dfs(path: List[int]):

        if len(path) == length:
            solutions.append(path.copy())
            return

        last = path[-1]

        for nxt in sorted(
            adjacency.get(last, set())
        ):

            if nxt in path:
                continue

            path.append(nxt)
            dfs(path)
            path.pop()

            if solutions:
                return

    for start in sorted(adjacency):

        dfs([start])

        if solutions:
            break

    if not solutions:
        raise RuntimeError(
            f"No connected {length}-qubit chain found."
        )

    return solutions[0]


# ============================================================
# TIMING
# ============================================================

def get_x_duration_seconds(
    backend,
    physical_chain: List[int],
) -> float:
    """
    Obtain the maximum X duration across the selected physical
    qubits.
    """

    target = backend.target

    if "x" not in target:
        raise RuntimeError(
            "Backend Target has no X instruction."
        )

    durations = []

    for physical_q in physical_chain:

        props = target["x"].get(
            (physical_q,)
        )

        if props is None:
            raise RuntimeError(
                f"No X properties for physical qubit "
                f"{physical_q}."
            )

        if props.duration is None:
            raise RuntimeError(
                f"No X duration for physical qubit "
                f"{physical_q}."
            )

        durations.append(
            float(props.duration)
        )

    return max(durations)


def seconds_to_dt(
    backend,
    seconds: float,
) -> int:
    """Convert seconds to backend dt."""

    target = backend.target

    if target.dt is None:
        raise RuntimeError(
            "Backend target.dt is unavailable."
        )

    return int(
        round(
            seconds / target.dt
        )
    )


def ns_to_dt(
    backend,
    nanoseconds: float,
) -> int:
    return seconds_to_dt(
        backend,
        nanoseconds * 1e-9,
    )


def distribute_integer(
    total: int,
    pieces: int,
) -> List[int]:
    """
    Distribute integer duration into nearly equal pieces.
    """

    if pieces <= 0:
        raise ValueError(
            "pieces must be positive."
        )

    quotient, remainder = divmod(
        total,
        pieces,
    )

    values = [
        quotient
        for _ in range(pieces)
    ]

    for i in range(remainder):
        values[i] += 1

    return values


# ============================================================
# T2n / DD PHASES
# ============================================================

def t2n_phases(n: int) -> List[float]:
    """
    T2n phase sequence:

        phi_k =
            ((k-1)(n-k)/n) pi

    k = 1, ..., 2n
    """

    phases = []

    for k in range(1, 2 * n + 1):

        phi = (
            (k - 1)
            * (n - k)
            / n
            * math.pi
        )

        phases.append(
            phi % (2.0 * math.pi)
        )

    return phases


def get_dd_phases(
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
        return t2n_phases(2)

    if method == "t8":
        return t2n_phases(4)

    raise ValueError(
        f"Unsupported DD method: {method}"
    )


# ============================================================
# SINGLE EQUATORIAL PI PULSE
# ============================================================

def append_equatorial_pi(
    qc: QuantumCircuit,
    qubit: int,
    phase: float,
    delta: float,
):
    """
    Equatorial pi pulse:

        RZ(phi) RX(theta) RZ(-phi)

    where

        theta = (1 + delta) * pi

    delta=0:
        nominal pi pulse

    delta!=0:
        logical RX-angle overrotation
    """

    theta = (
        1.0 + delta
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
# BARE 800 ns WINDOW
# ============================================================

def append_bare_window(
    qc: QuantumCircuit,
    backend,
):
    """
    Insert an 800 ns preservation window.

    No pulse is inserted.
    """

    window_dt = ns_to_dt(
        backend,
        IDLE_WINDOW_NS,
    )

    qc.barrier(
        *range(NQ)
    )

    for qubit in range(NQ):
        qc.delay(
            window_dt,
            qubit,
            unit="dt",
        )

    qc.barrier(
        *range(NQ)
    )


# ============================================================
# DD 800 ns WINDOW
# ============================================================

def append_dd_window(
    qc: QuantumCircuit,
    backend,
    x_duration_dt: int,
    method: str,
    delta: float,
):
    """
    Construct a matched target DD window.

    The nominal window is 800 ns.

    The pulse-time estimate uses the backend's X duration.
    Free intervals are distributed around the pulse sequence.

    NOTE:
    For delta != 0, the RX operation is a logical overrotation.
    Its final hardware decomposition/timing is retained in the
    transpiled-circuit diagnostics.
    """

    phases = get_dd_phases(
        method
    )

    number_pulses = len(phases)

    target_window_dt = ns_to_dt(
        backend,
        IDLE_WINDOW_NS,
    )

    estimated_pulse_time_dt = (
        number_pulses
        * x_duration_dt
    )

    if estimated_pulse_time_dt >= target_window_dt:

        raise RuntimeError(
            f"{method}: estimated pulse time "
            f"{estimated_pulse_time_dt} dt is not smaller "
            f"than target window "
            f"{target_window_dt} dt."
        )

    total_free_dt = (
        target_window_dt
        - estimated_pulse_time_dt
    )

    # number of free intervals = pulses + 1
    gaps = distribute_integer(
        total_free_dt,
        number_pulses + 1,
    )

    qc.barrier(
        *range(NQ)
    )

    # Initial free interval
    for qubit in range(NQ):
        qc.delay(
            gaps[0],
            qubit,
            unit="dt",
        )

    # DD pulses and intervening free intervals
    for idx, phase in enumerate(phases):

        for qubit in range(NQ):

            append_equatorial_pi(
                qc,
                qubit=qubit,
                phase=phase,
                delta=delta,
            )

        # Keep the multi-qubit DD block explicitly ordered.
        qc.barrier(
            *range(NQ)
        )

        # Gap after pulse idx
        gap_dt = gaps[idx + 1]

        for qubit in range(NQ):
            qc.delay(
                gap_dt,
                qubit,
                unit="dt",
            )

    qc.barrier(
        *range(NQ)
    )


# ============================================================
# FULL PREFIX CIRCUIT
# ============================================================

def build_prefix_circuit(
    step_circuit: QuantumCircuit,
    backend,
    method: str,
    delta: float,
    stop_step: int,
) -> QuantumCircuit:
    """
    Build k fixed-dt Trotter steps plus one matched preservation
    window after each step.

    Since the hardware comparison is between Bare and DD, all
    methods receive the same target idle/preservation duration.
    """

    label = (
        f"{method}_d{delta:+.2f}_k{stop_step}"
        .replace("+", "p")
        .replace("-", "m")
    )

    qc = QuantumCircuit(
        NQ,
        name=label,
    )

    for step in range(
        1,
        stop_step + 1,
    ):

        # Same fixed dt Trotter step each time.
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
                x_duration_dt=None
                if False
                else get_x_duration_dt_safe(
                    backend
                ),
                method=method,
                delta=delta,
            )

    return qc


# ============================================================
# X DURATION DT HELPER
# ============================================================

def get_x_duration_dt_safe(
    backend,
) -> int:
    """
    Retrieve a conservative backend X duration in dt.

    We use the maximum physical-qubit X duration over the
    complete backend, because the initial circuit is later
    explicitly laid out to a selected physical chain.

    This avoids silently underestimating pulse time if a chain
    qubit has a longer X duration.
    """

    target = backend.target

    if "x" not in target:
        raise RuntimeError(
            "Backend does not expose X instruction."
        )

    values = []

    instruction_props = target["x"]

    for qargs, props in instruction_props.items():

        if props is None:
            continue

        if props.duration is None:
            continue

        if len(qargs) != 1:
            continue

        duration_dt = target.seconds_to_dt(
            props.duration
        )

        values.append(
            int(duration_dt)
        )

    if not values:
        raise RuntimeError(
            "No valid X durations found in backend Target."
        )

    return max(values)


# ============================================================
# IDEAL-TROTTER REFERENCE
# ============================================================

def compute_ideal_trotter_reference(
    step_circuit: QuantumCircuit,
) -> Dict[str, Dict[str, float]]:
    """
    Generate the ideal fixed-dt Trotter reference.

    This is conceptually equivalent to the validated GPU
    reference used in the preceding phases.

    It is NOT the exact-H reference.

    Hardware error should be measured against this ideal-Trotter
    trajectory, while exact-H can be used separately to quantify
    Trotterization error.
    """

    energy, mz, cij = build_observables()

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

        if step in SAMPLE_STEPS:

            e = np.real_if_close(
                state.expectation_value(
                    energy
                )
            )

            m = np.real_if_close(
                state.expectation_value(
                    mz
                )
            )

            c = np.real_if_close(
                state.expectation_value(
                    cij
                )
            )

            reference[str(step)] = {
                "step": int(step),
                "time": float(step * DT),
                "energy": float(np.real(e)),
                "mz": float(np.real(m)),
                "cij": float(np.real(c)),
            }

    return reference


# ============================================================
# TRANSPILED-DURATION ESTIMATION
# ============================================================

def estimate_circuit_seconds(
    circuit: QuantumCircuit,
    backend,
) -> float | None:
    """
    Estimate one-shot circuit duration using the backend Target.

    Qiskit 2.x provides QuantumCircuit.estimate_duration(target).

    Returns seconds or None if estimation is unavailable.
    """

    try:

        value = circuit.estimate_duration(
            backend.target,
            unit="s",
        )

        if value is None:
            return None

        return float(value)

    except Exception:

        return None


# ============================================================
# PREPARATION
# ============================================================

def prepare() -> Dict[str, Any]:

    print_header(
        "IBM HERON RQ1/RQ2 HARDWARE PREPARATION"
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
    # Backend
    # --------------------------------------------------------

    backend = service.backend(
        BACKEND_NAME
    )

    print()
    print(
        f"Backend: {backend.name}"
    )

    print(
        f"Qubits:  {backend.num_qubits}"
    )

    if backend.num_qubits != 156:

        raise RuntimeError(
            f"Expected ibm_fez to expose 156 qubits; "
            f"received {backend.num_qubits}."
        )

    backend_status = backend.status()

    print(
        f"Operational: {backend_status.operational}"
    )

    print(
        f"Pending jobs: {backend_status.pending_jobs}"
    )

    if not backend_status.operational:

        raise RuntimeError(
            f"{BACKEND_NAME} is currently not operational."
        )

    # --------------------------------------------------------
    # Physical chain
    # --------------------------------------------------------

    physical_chain = find_linear_chain(
        backend,
        length=NQ,
    )

    print()
    print(
        f"Selected physical 4-qubit chain: "
        f"{physical_chain}"
    )

    # --------------------------------------------------------
    # Backend timing
    # --------------------------------------------------------

    if backend.target.dt is None:

        raise RuntimeError(
            "Backend Target does not expose dt."
        )

    backend_dt = float(
        backend.target.dt
    )

    x_duration_seconds = (
        get_x_duration_seconds(
            backend,
            physical_chain,
        )
    )

    x_duration_dt = seconds_to_dt(
        backend,
        x_duration_seconds,
    )

    x_duration_ns = (
        x_duration_seconds
        * 1e9
    )

    target_window_dt = ns_to_dt(
        backend,
        IDLE_WINDOW_NS,
    )

    actual_window_ns = (
        target_window_dt
        * backend_dt
        * 1e9
    )

    print()
    print(
        f"Backend dt: {backend_dt:.12e} s"
    )

    print(
        f"Max X duration on selected chain: "
        f"{x_duration_ns:.3f} ns"
    )

    print(
        f"X duration: {x_duration_dt} dt"
    )

    print(
        f"Requested window: {IDLE_WINDOW_NS:.3f} ns"
    )

    print(
        f"Representable window: {actual_window_ns:.3f} ns"
    )

    # --------------------------------------------------------
    # Fixed Trotter step
    # --------------------------------------------------------

    step_circuit = build_trotter_step()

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
        compute_ideal_trotter_reference(
            step_circuit
        )
    )

    write_json(
        REFERENCE_FILE,
        reference,
    )

    print()
    print(
        f"Ideal-Trotter reference saved: "
        f"{REFERENCE_FILE}"
    )

    print(
        f"Reference points: "
        f"{len(reference)}"
    )

    # --------------------------------------------------------
    # Build circuit windows
    # --------------------------------------------------------

    print()
    print(
        "Building raw hardware circuits..."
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

            for _ in range(step):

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
                        x_duration_dt=seconds_to_dt(
                            backend,
                            x_duration_seconds,
                        ),
                        method=method,
                        delta=delta,
                    )

            qc.metadata = {
                "method": method,
                "delta": delta,
                "rq": condition["rq"],
                "step": int(step),
                "time": float(step * DT),
                "n_qubits": NQ,
                "dt": DT,
                "trotter_steps": int(step),
                "target_window_ns": IDLE_WINDOW_NS,
                "physical_chain": physical_chain,
                "delta_type": (
                    "logical_rx_angle_overrotation"
                    if abs(delta) > 1e-15
                    else "nominal"
                ),
            }

            raw_circuits.append(
                qc
            )

    expected_circuits = (
        len(CONDITIONS)
        * len(SAMPLE_STEPS)
    )

    if len(raw_circuits) != expected_circuits:

        raise RuntimeError(
            f"Expected {expected_circuits} circuits but "
            f"built {len(raw_circuits)}."
        )

    print(
        f"Conditions:   {len(CONDITIONS)}"
    )

    print(
        f"Time points:  {len(SAMPLE_STEPS)}"
    )

    print(
        f"Total circuits: {len(raw_circuits)}"
    )

    # --------------------------------------------------------
    # Transpile
    # --------------------------------------------------------

    print()
    print(
        "Transpiling for ibm_fez..."
    )

    pass_manager = generate_preset_pass_manager(
        optimization_level=OPTIMIZATION_LEVEL,
        backend=backend,
        initial_layout=physical_chain,
        seed_transpiler=SEED_TRANSPILER,
    )

    isa_circuits = []

    for idx, raw in enumerate(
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

        estimated_seconds = (
            estimate_circuit_seconds(
                isa,
                backend,
            )
        )

        metadata[
            "estimated_one_shot_seconds"
        ] = estimated_seconds

        if estimated_seconds is not None:

            metadata[
                "estimated_circuit_seconds_at_shots"
            ] = (
                estimated_seconds
                * SHOTS
            )

        else:

            metadata[
                "estimated_circuit_seconds_at_shots"
            ] = None

        isa.metadata = metadata

        isa_circuits.append(
            isa
        )

        print(
            f"[{idx:03d}/{len(raw_circuits):03d}] "
            f"{metadata['method']:>4s} "
            f"delta={metadata['delta']:+.2f} "
            f"k={metadata['step']:02d} "
            f"depth={metadata['transpiled_depth']:4d} "
            f"size={metadata['transpiled_size']:5d}"
        )

    # --------------------------------------------------------
    # Gate-set verification
    # --------------------------------------------------------

    all_ops = set()

    for circuit in isa_circuits:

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

    forbidden = {
        "PauliEvolutionGate",
        "PauliEvolution",
        "HamiltonianGate",
    }

    remaining_forbidden = (
        all_ops.intersection(
            forbidden
        )
    )

    if remaining_forbidden:

        raise RuntimeError(
            "High-level evolution gates remain after transpilation: "
            f"{sorted(remaining_forbidden)}"
        )

    # --------------------------------------------------------
    # Observable layout
    # --------------------------------------------------------

    energy, mz, cij = (
        build_observables()
    )

    print()
    print(
        "Building EstimatorV2 PUBs..."
    )

    pubs = []

    for circuit in isa_circuits:

        if circuit.layout is None:

            raise RuntimeError(
                "Transpiled circuit has no layout."
            )

        energy_hw = energy.apply_layout(
            circuit.layout
        )

        mz_hw = mz.apply_layout(
            circuit.layout
        )

        cij_hw = cij.apply_layout(
            circuit.layout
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

    if len(pubs) != len(isa_circuits):

        raise RuntimeError(
            "PUB/circuit count mismatch."
        )

    # --------------------------------------------------------
    # Timing diagnostics
    # --------------------------------------------------------

    estimated_total_one_shot = 0.0
    known_duration_count = 0

    for circuit in isa_circuits:

        value = circuit.metadata.get(
            "estimated_one_shot_seconds"
        )

        if value is not None:

            estimated_total_one_shot += (
                float(value)
            )

            known_duration_count += 1

    if known_duration_count:

        estimated_total_shot_time = (
            estimated_total_one_shot
            * SHOTS
        )

    else:

        estimated_total_shot_time = None

    print()
    print(
        "Resource estimate:"
    )

    print(
        f"  Circuits: {len(isa_circuits)}"
    )

    print(
        f"  Shots/circuit: {SHOTS}"
    )

    if estimated_total_shot_time is not None:

        print(
            f"  Estimated circuit-time × shots: "
            f"{estimated_total_shot_time:.3f} s"
        )

    else:

        print(
            "  Estimated circuit-time × shots: unavailable"
        )

    print(
        "  IMPORTANT: this is NOT provider quantum_seconds."
    )

    print(
        "  Actual provider usage will be read only after "
        "the submitted job completes."
    )

    # --------------------------------------------------------
    # Manifest
    # --------------------------------------------------------

    manifest = {
        "experiment": (
            "IBM Heron T2n active-multiqubit workload "
            "RQ1 RQ2"
        ),

        "backend": BACKEND_NAME,
        "backend_num_qubits": int(
            backend.num_qubits
        ),

        "physical_processor": (
            "Heron"
        ),

        "physical_chain": [
            int(x)
            for x in physical_chain
        ],

        "hamiltonian": {
            "J": J,
            "HX": HX,
            "HZ": HZ,
            "form": (
                "J sum_i ZiZi+1 + "
                "HX sum_i Xi + "
                "HZ sum_i Zi"
            ),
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
            "steps": SAMPLE_STEPS,
            "times": [
                step * DT
                for step in SAMPLE_STEPS
            ],
        },

        "observables": [
            "Energy",
            "Mz",
            "Cij",
        ],

        "dd": {
            "target_window_ns": IDLE_WINDOW_NS,
            "selected_chain_x_duration_ns": (
                x_duration_ns
            ),
            "xy4_phases": get_dd_phases(
                "xy4"
            ),
            "t4_phases": get_dd_phases(
                "t4"
            ),
            "t8_phases": get_dd_phases(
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
            "delta_definition": (
                "logical RX gate-angle overrotation: "
                "theta=(1+delta)*pi"
            ),
        },

        "runtime": {
            "shots": SHOTS,
            "resilience_level": 0,
            "runtime_dd": False,
            "twirling_gates": False,
            "twirling_measurement": False,
        },

        "number_of_circuits": (
            len(isa_circuits)
        ),

        "estimated_total_circuit_time_at_shots": (
            estimated_total_shot_time
        ),

        "qpu_budget_target_seconds": 180,

        "account_configuration": {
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

        "files": {
            "reference": str(
                REFERENCE_FILE
            ),
            "circuits": str(
                QPY_FILE
            ),
        },

        "methodological_note": (
            "Hardware observables are compared against the "
            "ideal fixed-dt Lie-Trotter reference, not directly "
            "against the exact-H trajectory. Exact-H is reserved "
            "for quantifying Trotterization error."
        ),
    }

    write_json(
        MANIFEST_FILE,
        manifest,
    )

    # --------------------------------------------------------
    # Save QPY
    # --------------------------------------------------------

    with QPY_FILE.open(
        "wb"
    ) as f:

        qpy.dump(
            isa_circuits,
            f,
        )

    # --------------------------------------------------------
    # Preparation summary
    # --------------------------------------------------------

    print_header(
        "PREPARATION COMPLETE"
    )

    print(
        f"Manifest : {MANIFEST_FILE}"
    )

    print(
        f"Reference: {REFERENCE_FILE}"
    )

    print(
        f"QPY      : {QPY_FILE}"
    )

    print(
        f"Circuits : {len(isa_circuits)}"
    )

    print()
    print(
        "NO QPU JOB WAS SUBMITTED."
    )

    print()
    print(
        "To perform the actual hardware run:"
    )

    print(
        "    python hardware_rq1_rq2.py --submit"
    )

    return {
        "service": service,
        "backend": backend,
        "pubs": pubs,
        "reference": reference,
        "manifest": manifest,
        "isa_circuits": isa_circuits,
    }


# ============================================================
# RUNTIME USAGE EXTRACTION
# ============================================================

def get_provider_usage(job) -> Dict[str, Any]:
    """
    Retrieve the actual provider usage/metrics.

    This is the authoritative accounting used in the paper.
    """

    information = {}

    try:

        information[
            "job_usage"
        ] = job.usage()

    except Exception as exc:

        information[
            "job_usage_error"
        ] = repr(exc)

    try:

        information[
            "job_metrics"
        ] = job.metrics()

    except Exception as exc:

        information[
            "job_metrics_error"
        ] = repr(exc)

    return information


# ============================================================
# RESULT EXTRACTION
# ============================================================

def safe_array(value) -> np.ndarray:

    return np.asarray(
        value,
        dtype=float,
    ).reshape(-1)


def submit(prepared: Dict[str, Any]) -> None:

    print_header(
        "IBM HERON QPU SUBMISSION"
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

    # Explicitly disable mitigation/suppression.
    estimator.options.resilience_level = 0

    estimator.options.default_shots = SHOTS

    # Runtime DD OFF:
    estimator.options.dynamical_decoupling.enable = (
        False
    )

    # Runtime twirling OFF:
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
        f"PUBs: {len(pubs)}"
    )

    print(
        f"Shots: {SHOTS}"
    )

    print(
        "Resilience level: 0"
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

    print()
    print(
        "Submitting hardware job..."
    )

    job = estimator.run(
        pubs
    )

    job_id = job.job_id()

    print()
    print(
        f"JOB ID: {job_id}"
    )

    print(
        f"Initial status: {job.status()}"
    )

    # --------------------------------------------------------
    # Wait
    # --------------------------------------------------------

    print()
    print(
        "Waiting for result..."
    )

    result = job.result()

    print(
        "Result received."
    )

    # --------------------------------------------------------
    # Provider usage
    # --------------------------------------------------------

    provider_usage = (
        get_provider_usage(job)
    )

    # --------------------------------------------------------
    # Parse PUB results
    # --------------------------------------------------------

    rows = []

    for pub_index, pub_result in enumerate(
        result
    ):

        circuit = pubs[
            pub_index
        ][0]

        metadata = dict(
            circuit.metadata or {}
        )

        evs = safe_array(
            pub_result.data.evs
        )

        stds = safe_array(
            pub_result.data.stds
        )

        if len(evs) != 3:

            raise RuntimeError(
                f"PUB {pub_index}: expected 3 "
                f"observables, received {len(evs)}."
            )

        if len(stds) != 3:

            raise RuntimeError(
                f"PUB {pub_index}: expected 3 standard "
                f"errors, received {len(stds)}."
            )

        step = int(
            metadata["step"]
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

        row = {
            "job_id": job_id,
            "backend": backend.name,
            "pub_index": int(pub_index),

            "method": metadata[
                "method"
            ],

            "delta": float(
                metadata["delta"]
            ),

            "rq": metadata[
                "rq"
            ],

            "step": step,

            "time": float(
                metadata["time"]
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
                - float(ref["energy"])
            ),

            "mz_error": (
                mz_hw
                - float(ref["mz"])
            ),

            "cij_error": (
                cij_hw
                - float(ref["cij"])
            ),

            "transpiled_depth": metadata.get(
                "transpiled_depth"
            ),

            "transpiled_size": metadata.get(
                "transpiled_size"
            ),

            "estimated_one_shot_seconds": metadata.get(
                "estimated_one_shot_seconds"
            ),
        }

        rows.append(
            row
        )

    # --------------------------------------------------------
    # CSV
    # --------------------------------------------------------

    if rows:

        fieldnames = list(
            rows[0].keys()
        )

        with CSV_FILE.open(
            "w",
            newline="",
        ) as f:

            writer = csv.DictWriter(
                f,
                fieldnames=fieldnames,
            )

            writer.writeheader()

            writer.writerows(
                rows
            )

    # --------------------------------------------------------
    # Group rows
    # --------------------------------------------------------

    grouped = {}

    for row in rows:

        key = (
            row["method"],
            float(
                row["delta"]
            ),
        )

        grouped.setdefault(
            key,
            [],
        ).append(row)

    # --------------------------------------------------------
    # RMSE summaries
    # --------------------------------------------------------

    summaries = []

    for (
        method,
        delta,
    ), group in grouped.items():

        energy_errors = np.asarray(
            [
                r["energy_error"]
                for r in group
            ],
            dtype=float,
        )

        mz_errors = np.asarray(
            [
                r["mz_error"]
                for r in group
            ],
            dtype=float,
        )

        cij_errors = np.asarray(
            [
                r["cij_error"]
                for r in group
            ],
            dtype=float,
        )

        summary = {
            "method": method,
            "delta": delta,
            "n_points": len(group),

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

        summaries.append(
            summary
        )

    lookup = {
        (
            item["method"],
            float(
                item["delta"]
            ),
        ): item
        for item in summaries
    }

    # --------------------------------------------------------
    # RQ1
    # --------------------------------------------------------

    rq1 = []

    bare = lookup.get(
        ("bare", 0.0)
    )

    if bare is not None:

        for method in [
            "xy4",
            "t4",
            "t8",
        ]:

            current = lookup.get(
                (
                    method,
                    0.0,
                )
            )

            if current is None:
                continue

            entry = {
                "method": method,
                "delta": 0.0,
            }

            for observable in [
                "energy",
                "mz",
                "cij",
            ]:

                base = float(
                    bare[
                        f"rmse_{observable}"
                    ]
                )

                candidate = float(
                    current[
                        f"rmse_{observable}"
                    ]
                )

                if abs(base) > 1e-15:

                    reduction = (
                        100.0
                        * (base - candidate)
                        / base
                    )

                else:

                    reduction = None

                entry[
                    f"rmse_{observable}"
                ] = candidate

                entry[
                    f"reduction_pct_{observable}"
                ] = reduction

            rq1.append(
                entry
            )

    # --------------------------------------------------------
    # RQ2
    # --------------------------------------------------------

    rq2 = []

    for delta in [
        -0.20,
        -0.10,
        0.00,
        +0.10,
        +0.20,
    ]:

        item = lookup.get(
            (
                "t4",
                delta,
            )
        )

        if item is not None:

            rq2.append(
                item
            )

    # --------------------------------------------------------
    # Result JSON
    # --------------------------------------------------------

    result_bundle = {
        "experiment": (
            "IBM Heron T2n active-multiqubit "
            "workload RQ1 RQ2"
        ),

        "job_id": job_id,

        "backend": backend.name,

        "backend_num_qubits": int(
            backend.num_qubits
        ),

        "shots": SHOTS,

        "runtime_configuration": {
            "resilience_level": 0,
            "default_shots": SHOTS,
            "dynamical_decoupling": False,
            "twirling_enable_gates": False,
            "twirling_enable_measure": False,
        },

        "number_of_circuits": len(
            pubs
        ),

        "provider_usage": provider_usage,

        "trajectory_rows": rows,

        "condition_summary": summaries,

        "RQ1": rq1,

        "RQ2": rq2,

        "reference_type": (
            "ideal_fixed_dt_first_order_Lie_Trotter"
        ),

        "delta_definition": (
            "logical RX gate-angle overrotation, "
            "not direct physical pulse-amplitude "
            "calibration"
        ),

        "methodological_note": (
            "Hardware error is calculated relative to the "
            "ideal fixed-dt Trotter trajectory. The exact-H "
            "trajectory is not used as the direct hardware "
            "error reference because doing so would mix "
            "Trotterization error with hardware error."
        ),
    }

    write_json(
        RESULT_JSON_FILE,
        result_bundle,
    )

    # --------------------------------------------------------
    # Print final report
    # --------------------------------------------------------

    print_header(
        "HARDWARE RUN COMPLETE"
    )

    print(
        f"Job ID: {job_id}"
    )

    print(
        f"CSV:    {CSV_FILE}"
    )

    print(
        f"JSON:   {RESULT_JSON_FILE}"
    )

    print()
    print(
        "PROVIDER USAGE / METRICS:"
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
        "RQ1 summaries:"
    )

    for item in rq1:

        print(
            json.dumps(
                item,
                indent=2,
            )
        )

    print()
    print(
        "RQ2 T4 delta sweep:"
    )

    for item in rq2:

        print(
            json.dumps(
                item,
                indent=2,
            )
        )

    print()
    print(
        "=" * 72
    )


# ============================================================
# MAIN
# ============================================================

def main():

    parser = argparse.ArgumentParser(
        description=(
            "Prepare or submit IBM Heron "
            "T2n RQ1/RQ2 experiment."
        )
    )

    parser.add_argument(
        "--submit",
        action="store_true",
        help=(
            "Actually submit the prepared experiment "
            "to IBM hardware."
        ),
    )

    args = parser.parse_args()

    prepared = prepare()

    if args.submit:

        submit(
            prepared
        )


if __name__ == "__main__":
    main()
