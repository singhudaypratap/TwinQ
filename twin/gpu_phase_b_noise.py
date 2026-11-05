#!/usr/bin/env python3
"""Phase B: controlled synthetic-noise validation for the T2n study.

Uses the validated dt=0.25 / 40-step sequential first-order Lie-Trotter
reference from trotter_convergence_results.json and compares Bare, XY4, T4,
and T8 under a controlled synthetic noise model.

No IBM Quantum hardware is used; QPU charge = 0 seconds.
"""

import csv
import json
import platform
import sys
import time

import numpy as np
import qiskit
import qiskit_aer
from qiskit import QuantumCircuit
from qiskit.circuit.library import PauliEvolutionGate
from qiskit.quantum_info import Operator, SparsePauliOp
from qiskit.synthesis import LieTrotter
from qiskit_aer import AerSimulator
from qiskit_aer.noise import (
    NoiseModel,
    depolarizing_error,
    thermal_relaxation_error,
)

# ============================================================
# 1. FIXED WORKLOAD / SYNTHETIC-NOISE PARAMETERS
# ============================================================

NQ = 4

J, HX, HZ = 0.2, 1.0, 0.1

DT = 0.25
STEPS = 40
FINAL_TIME = DT * STEPS

DELTA_VALUES = [
    -0.20,
    -0.10,
     0.00,
     0.10,
     0.20,
]

# Controlled synthetic transmon-inspired parameters.
# These are NOT ibm_fez calibration data.
T1 = 120e-6
T2 = 80e-6

P_DEPOL_1Q = 1e-3
P_DEPOL_2Q = 5e-3

GATE_TIME_1Q_NS = 30
GATE_TIME_2Q_NS = 100

# Same total idle window for Bare / XY4 / T4 / T8.
IDLE_WINDOW_NS = 800

# Common-mode quasi-static coherent detuning during free intervals.
DETUNING_HZ = 200_000.0

SEED_SIMULATOR = 20260920

REFERENCE_FILE = "trotter_convergence_results.json"


# ============================================================
# 2. HAMILTONIAN
#
# H = J * sum Z_i Z_(i+1)
#     + HX * sum X_i
#     + HZ * sum Z_i
# ============================================================

H_terms = (
    [
        ("ZZ", [i, i + 1], J)
        for i in range(NQ - 1)
    ]
    +
    [
        ("X", [i], HX)
        for i in range(NQ)
    ]
    +
    [
        ("Z", [i], HZ)
        for i in range(NQ)
    ]
)

H_op = SparsePauliOp.from_sparse_list(
    H_terms,
    num_qubits=NQ,
).simplify()

H_mat = H_op.to_matrix()


# ============================================================
# 3. OBSERVABLES
# ============================================================

Mz_op = (
    SparsePauliOp.from_sparse_list(
        [
            ("Z", [i], 1.0)
            for i in range(NQ)
        ],
        num_qubits=NQ,
    )
    / NQ
)

Mz_mat = Mz_op.to_matrix()
Energy_mat = H_mat


Pair_mats = {}

for i in range(NQ):

    for j in range(i + 1, NQ):

        key = f"C_{i}{j}"

        Pair_mats[key] = SparsePauliOp.from_sparse_list(
            [
                ("ZZ", [i, j], 1.0)
            ],
            num_qubits=NQ,
        ).to_matrix()


# ============================================================
# 4. LOAD VALIDATED IDEAL-TROTTER REFERENCE
# ============================================================

def load_reference():

    with open(
        REFERENCE_FILE,
        "r",
        encoding="utf-8",
    ) as f:

        data = json.load(f)

    matches = [
        row
        for row in data["results"]
        if np.isclose(
            row["dt"],
            DT,
            rtol=0.0,
            atol=1e-12,
        )
    ]

    if len(matches) != 1:

        raise RuntimeError(
            f"Expected exactly one reference for dt={DT}; "
            f"found {len(matches)}."
        )

    ref = matches[0]

    if ref["steps"] != STEPS:

        raise RuntimeError(
            f"Reference step mismatch: "
            f"expected {STEPS}, found {ref['steps']}."
        )

    if not np.isclose(
        ref["final_time"],
        FINAL_TIME,
        rtol=0.0,
        atol=1e-12,
    ):

        raise RuntimeError(
            "Reference final-time mismatch."
        )

    metadata = data.get(
        "metadata",
        {},
    )

    expected_parameters = {
        "n_qubits": NQ,
        "J": J,
        "HX": HX,
        "HZ": HZ,
    }

    for key, expected in expected_parameters.items():

        if key in metadata:

            if not np.isclose(
                metadata[key],
                expected,
                rtol=0.0,
                atol=1e-12,
            ):

                raise RuntimeError(
                    f"Reference parameter mismatch: {key}"
                )

    return ref


reference = load_reference()


mz_reference = np.asarray(
    reference["mz_ideal_trotter"],
    dtype=float,
)

energy_reference = np.asarray(
    reference["energy_ideal_trotter"],
    dtype=float,
)

correlation_reference = {
    key: np.asarray(
        value,
        dtype=float,
    )
    for key, value in reference[
        "correlations_ideal_trotter"
    ].items()
}


# ============================================================
# 5. ONE FIXED-dt FIRST-ORDER LIE-TROTTER STEP
# ============================================================

def build_trotter_step():

    synthesis = LieTrotter(
        reps=1
    )

    evolution = PauliEvolutionGate(
        H_op,
        time=DT,
        synthesis=synthesis,
    )

    step = synthesis.synthesize(
        evolution
    )

    # Defensive decomposition in case a high-level
    # PauliEvolution instruction remains.
    for _ in range(5):

        has_high_level = any(
            instruction.operation.name
            in {
                "PauliEvolution",
                "pauli_evolution",
            }
            for instruction in step.data
        )

        if not has_high_level:
            break

        step = step.decompose()

    if any(
        instruction.operation.name
        in {
            "PauliEvolution",
            "pauli_evolution",
        }
        for instruction in step.data
    ):

        raise RuntimeError(
            "PauliEvolution remains after Trotter synthesis."
        )

    return step


TROTTER_STEP = build_trotter_step()

ALGORITHM_GATES = sorted(
    {
        instruction.operation.name
        for instruction in TROTTER_STEP.data
    }
)


# ============================================================
# 6. SYNTHETIC GATE NOISE MODEL
#
# RZ is deliberately treated as virtual / zero-duration here.
# RX and RY receive 1Q noise.
# RZZ / CX / ECR / RXX / RYY receive 2Q noise if present.
# ============================================================

def build_noise_model():

    model = NoiseModel()

    # Single-qubit gate channel.
    relaxation_1q = thermal_relaxation_error(
        T1,
        T2,
        GATE_TIME_1Q_NS * 1e-9,
    )

    depolarizing_1q = depolarizing_error(
        P_DEPOL_1Q,
        1,
    )

    error_1q = relaxation_1q.compose(
        depolarizing_1q
    )

    # Two-qubit gate channel.
    relaxation_single_2q = thermal_relaxation_error(
        T1,
        T2,
        GATE_TIME_2Q_NS * 1e-9,
    )

    relaxation_2q = relaxation_single_2q.tensor(
        relaxation_single_2q
    )

    depolarizing_2q = depolarizing_error(
        P_DEPOL_2Q,
        2,
    )

    error_2q = relaxation_2q.compose(
        depolarizing_2q
    )

    # DD pulses use RX / RY.
    model.add_all_qubit_quantum_error(
        error_1q,
        ["rx", "ry"],
    )

    # Other possible physical single-qubit gates only if
    # generated by the actual Trotter step.
    for gate in ("x", "sx"):

        if gate in ALGORITHM_GATES:

            model.add_all_qubit_quantum_error(
                error_1q,
                [gate],
            )

    # Two-qubit algorithmic gates only when actually present.
    for gate in (
        "rzz",
        "cx",
        "ecr",
        "rxx",
        "ryy",
    ):

        if gate in ALGORITHM_GATES:

            model.add_all_qubit_quantum_error(
                error_2q,
                [gate],
            )

    return model


NOISE_MODEL = build_noise_model()


# ============================================================
# 7. GPU DENSITY-MATRIX SIMULATOR
# ============================================================

SIM_GPU = AerSimulator(
    method="density_matrix",
    device="GPU",
    noise_model=NOISE_MODEL,
    max_parallel_experiments=1,
)

available_devices = SIM_GPU.available_devices()

if "GPU" not in available_devices:

    raise RuntimeError(
        "GPU density-matrix device unavailable. "
        f"Available devices: {available_devices}"
    )


# ============================================================
# 8. NUMERICAL HELPERS
# ============================================================

def expectation(
    rho,
    operator_matrix,
):

    value = np.trace(
        rho @ operator_matrix
    )

    if abs(float(np.imag(value))) > 1e-9:

        raise RuntimeError(
            "Observable expectation contains a "
            f"non-negligible imaginary part: {value}"
        )

    return float(
        np.real(value)
    )


def rmse(
    reference_values,
    candidate_values,
):

    reference_values = np.asarray(
        reference_values,
        dtype=float,
    )

    candidate_values = np.asarray(
        candidate_values,
        dtype=float,
    )

    return float(
        np.sqrt(
            np.mean(
                (
                    candidate_values
                    - reference_values
                ) ** 2
            )
        )
    )


def reduction_percent(
    baseline,
    candidate,
):

    if np.isclose(
        baseline,
        0.0,
    ):

        return None

    return float(
        100.0
        * (
            baseline
            - candidate
        )
        / baseline
    )


# ============================================================
# 9. XY4 AND T2n PHASE DEFINITIONS
#
# T2n phase formula:
#
# phi_k = ((k-1)(n-k)/n) * pi
#
# for k = 1,...,2n.
# ============================================================

def xy4_phases():

    return [
        0.0,
        np.pi / 2.0,
        0.0,
        np.pi / 2.0,
    ]


def t2n_phases(n):

    return [
        (
            (
                (k - 1)
                * (n - k)
                / n
            )
            * np.pi
        )
        % (
            2.0 * np.pi
        )
        for k in range(
            1,
            2 * n + 1,
        )
    ]


def method_phases(method):

    if method == "XY4":
        return xy4_phases()

    if method == "T4":
        return t2n_phases(2)

    if method == "T8":
        return t2n_phases(4)

    raise ValueError(
        f"Unknown DD method: {method}"
    )


# ============================================================
# 10. IMPLEMENT PHASED PI PULSES
#
# T4/T8 phases are multiples of pi/2:
#
#   0       -> RX(+theta)
#   pi/2    -> RY(+theta)
#   pi      -> RX(-theta)
#   3pi/2   -> RY(-theta)
#
# theta = (1 + delta) * pi
# ============================================================

def apply_phase_pi_pulse(
    qc,
    qubit,
    phase,
    delta,
):

    theta = (
        1.0 + delta
    ) * np.pi

    p = float(
        phase
        % (
            2.0 * np.pi
        )
    )

    tol = 1e-10

    if np.isclose(
        p,
        0.0,
        atol=tol,
    ):

        qc.rx(
            theta,
            qubit,
        )

    elif np.isclose(
        p,
        np.pi / 2.0,
        atol=tol,
    ):

        qc.ry(
            theta,
            qubit,
        )

    elif np.isclose(
        p,
        np.pi,
        atol=tol,
    ):

        qc.rx(
            -theta,
            qubit,
        )

    elif np.isclose(
        p,
        3.0 * np.pi / 2.0,
        atol=tol,
    ):

        qc.ry(
            -theta,
            qubit,
        )

    else:

        raise ValueError(
            "Unsupported phase. "
            "T4/T8 require phases in multiples of pi/2."
        )


# ============================================================
# 11. T2n IDENTITY SELF-CHECK
#
# This must hold for T4/T8 under common-mode pulse-area
# error on exact resonance.
# ============================================================

def identity_error_up_to_global_phase(
    phases,
    delta,
):

    qc = QuantumCircuit(
        1
    )

    for phase in phases:

        apply_phase_pi_pulse(
            qc,
            0,
            phase,
            delta,
        )

    U = Operator(
        qc
    ).data

    phase_reference = np.angle(
        np.trace(U)
        / U.shape[0]
    )

    normalized_U = (
        U
        * np.exp(
            -1j * phase_reference
        )
    )

    return float(
        np.linalg.norm(
            normalized_U
            - np.eye(
                U.shape[0]
            ),
            ord="fro",
        )
    )


identity_checks = {}

for method in (
    "XY4",
    "T4",
    "T8",
):

    identity_checks[method] = {}

    for delta in DELTA_VALUES:

        identity_checks[method][
            str(delta)
        ] = identity_error_up_to_global_phase(
            method_phases(method),
            delta,
        )

    if (
        method in {"T4", "T8"}
        and max(
            identity_checks[method].values()
        ) > 1e-10
    ):

        raise RuntimeError(
            f"{method} pulse-area identity check failed."
        )


# ============================================================
# 12. IDLE WINDOW MODEL
# ============================================================

_IDLE_ERROR_CACHE = {}


def get_idle_error(
    duration_ns,
):

    key = int(
        round(duration_ns)
    )

    if key not in _IDLE_ERROR_CACHE:

        _IDLE_ERROR_CACHE[key] = (
            thermal_relaxation_error(
                T1,
                T2,
                key * 1e-9,
            )
        )

    return _IDLE_ERROR_CACHE[key]


def append_free_interval(
    qc,
    duration_ns,
):

    duration_ns = float(
        duration_ns
    )

    if duration_ns <= 1e-12:
        return

    # Explicit idle duration.
    for q in range(NQ):

        qc.delay(
            duration_ns,
            q,
            "ns",
        )

    # Exact duration-dependent relaxation channel.
    idle_error = get_idle_error(
        duration_ns
    )

    for q in range(NQ):

        qc.append(
            idle_error,
            [q],
        )

    # Coherent common-mode Z detuning.
    phase = (
        2.0
        * np.pi
        * DETUNING_HZ
        * duration_ns
        * 1e-9
    )

    for q in range(NQ):

        qc.rz(
            phase,
            q,
        )


def dd_timing(
    num_pulses,
):

    pulse_time_ns = (
        num_pulses
        * GATE_TIME_1Q_NS
    )

    free_time_ns = (
        IDLE_WINDOW_NS
        - pulse_time_ns
    )

    if free_time_ns <= 0:

        raise ValueError(
            f"Idle window {IDLE_WINDOW_NS} ns "
            f"is too short for {num_pulses} pulses."
        )

    tau_ns = (
        free_time_ns
        / num_pulses
    )

    return {
        "total_window_ns":
            IDLE_WINDOW_NS,

        "pulse_time_ns":
            pulse_time_ns,

        "free_time_ns":
            free_time_ns,

        "tau_ns":
            tau_ns,

        "edge_delay_ns":
            tau_ns / 2.0,
    }


# ============================================================
# 13. BUILD DD WINDOW
#
# tau/2 - pi_1 - tau - pi_2 - ... - tau - pi_m - tau/2
# ============================================================

def append_dd_window(
    qc,
    method,
    delta,
):

    phases = method_phases(
        method
    )

    timing = dd_timing(
        len(phases)
    )

    edge = timing[
        "edge_delay_ns"
    ]

    tau = timing[
        "tau_ns"
    ]

    # First half interval.
    append_free_interval(
        qc,
        edge,
    )

    # DD pulses + internal gaps.
    for pulse_index, phase in enumerate(
        phases
    ):

        for q in range(NQ):

            apply_phase_pi_pulse(
                qc,
                q,
                phase,
                delta,
            )

        if pulse_index < (
            len(phases) - 1
        ):

            append_free_interval(
                qc,
                tau,
            )

    # Final half interval.
    append_free_interval(
        qc,
        edge,
    )


# ============================================================
# 14. BUILD COMPLETE EXPERIMENT CIRCUITS
# ============================================================

def build_experiment_circuit(
    method,
    delta=0.0,
):

    qc = QuantumCircuit(
        NQ
    )

    for step in range(
        1,
        STEPS + 1,
    ):

        # Active multi-qubit algorithmic workload.
        qc.compose(
            TROTTER_STEP,
            inplace=True,
        )

        # Equal total idle window in every condition.
        if method == "Bare":

            append_free_interval(
                qc,
                IDLE_WINDOW_NS,
            )

        else:

            append_dd_window(
                qc,
                method,
                delta,
            )

        qc.save_density_matrix(
            label=f"rho_{step:03d}"
        )

    return qc


specs = [
    {
        "method": "Bare",
        "delta": None,
    }
]

for method in (
    "XY4",
    "T4",
    "T8",
):

    for delta in DELTA_VALUES:

        specs.append(
            {
                "method": method,
                "delta": delta,
            }
        )


circuits = [
    build_experiment_circuit(
        spec["method"],
        (
            0.0
            if spec["delta"] is None
            else spec["delta"]
        ),
    )
    for spec in specs
]


# ============================================================
# 15. HEADER / SANITY TESTS
# ============================================================

print()
print("=" * 72)
print(
    "GPU PHASE B: CONTROLLED SYNTHETIC-NOISE VALIDATION"
)
print("=" * 72)

print(
    f"Python              : "
    f"{sys.version.split()[0]}"
)

print(
    f"Qiskit              : "
    f"{qiskit.__version__}"
)

print(
    f"Qiskit Aer          : "
    f"{qiskit_aer.__version__}"
)

print(
    f"Platform            : "
    f"{platform.platform()}"
)

print(
    f"NQ                  : {NQ}"
)

print(
    f"DT                  : {DT}"
)

print(
    f"Steps               : {STEPS}"
)

print(
    f"Final time          : {FINAL_TIME}"
)

print(
    f"Idle window         : "
    f"{IDLE_WINDOW_NS} ns"
)

print(
    f"Detuning            : "
    f"{DETUNING_HZ} Hz"
)

print(
    f"T1                  : "
    f"{T1 * 1e6:.1f} us"
)

print(
    f"T2                  : "
    f"{T2 * 1e6:.1f} us"
)

print(
    "Algorithm gate set  :",
    ALGORITHM_GATES,
)

print(
    "GPU devices         :",
    SIM_GPU.available_devices(),
)

print(
    "QPU charge          : 0 seconds"
)

print()


# ------------------------------------------------------------
# GPU density-matrix + gate-noise smoke test
# ------------------------------------------------------------

smoke = QuantumCircuit(
    1
)

smoke.rx(
    np.pi / 3.0,
    0,
)

smoke.save_density_matrix()

smoke_result = SIM_GPU.run(
    smoke,
    seed_simulator=SEED_SIMULATOR,
).result()

smoke_rho = np.asarray(
    smoke_result.data(
        0
    )[
        "density_matrix"
    ]
)

smoke_trace = np.trace(
    smoke_rho
)

if not np.isclose(
    smoke_trace,
    1.0,
    rtol=0.0,
    atol=1e-10,
):

    raise RuntimeError(
        "GPU density-matrix gate-noise smoke test failed."
    )

print(
    "GPU density-matrix gate-noise smoke test: SUCCESS"
)

print(
    f"Smoke-test trace     : "
    f"{smoke_trace}"
)


# ------------------------------------------------------------
# Direct duration-specific idle QuantumError smoke test
# ------------------------------------------------------------

idle_smoke = QuantumCircuit(
    1
)

idle_smoke.delay(
    100.0,
    0,
    "ns",
)

idle_smoke.append(
    get_idle_error(
        100.0
    ),
    [0],
)

idle_smoke.save_density_matrix()

idle_result = SIM_GPU.run(
    idle_smoke,
    seed_simulator=SEED_SIMULATOR,
).result()

idle_rho = np.asarray(
    idle_result.data(
        0
    )[
        "density_matrix"
    ]
)

idle_trace = np.trace(
    idle_rho
)

if not np.isclose(
    idle_trace,
    1.0,
    rtol=0.0,
    atol=1e-10,
):

    raise RuntimeError(
        "Idle QuantumError smoke test failed."
    )

print(
    "Duration-specific idle QuantumError smoke test: SUCCESS"
)

print(
    f"Idle smoke trace      : "
    f"{idle_trace}"
)


# ------------------------------------------------------------
# T2n pulse identity diagnostics
# ------------------------------------------------------------

print()
print(
    "DD pulse-area identity diagnostics:"
)

for method in (
    "XY4",
    "T4",
    "T8",
):

    print(
        f"  {method}:"
    )

    for delta in DELTA_VALUES:

        error = identity_checks[method][
            str(delta)
        ]

        print(
            f"    delta={delta:+.2f}: "
            f"error={error:.9e}"
        )

print()


# ============================================================
# 16. RUN ALL 16 TRAJECTORIES ON RTX 8000
# ============================================================

start_time = time.perf_counter()

batch_result = SIM_GPU.run(
    circuits,
    seed_simulator=SEED_SIMULATOR,
).result()

batch_runtime = (
    time.perf_counter()
    - start_time
)

print(
    f"Completed {len(circuits)} "
    f"noisy trajectories in "
    f"{batch_runtime:.6f} s"
)


# ============================================================
# 17. EXTRACT OBSERVABLES AND RMSE
# ============================================================

results = []


for index, spec in enumerate(
    specs
):

    data = batch_result.data(
        index
    )

    mz_values = []
    energy_values = []

    correlations = {
        key: []
        for key in Pair_mats
    }

    trace_errors = []

    for step in range(
        1,
        STEPS + 1,
    ):

        rho = np.asarray(
            data[
                f"rho_{step:03d}"
            ]
        )

        trace_errors.append(
            abs(
                float(
                    np.real(
                        np.trace(rho)
                    )
                )
                - 1.0
            )
        )

        mz_values.append(
            expectation(
                rho,
                Mz_mat,
            )
        )

        energy_values.append(
            expectation(
                rho,
                Energy_mat,
            )
        )

        for key, matrix in Pair_mats.items():

            correlations[key].append(
                expectation(
                    rho,
                    matrix,
                )
            )

    # --------------------------------------------------------
    # RMSE
    # --------------------------------------------------------

    mz_rmse = rmse(
        mz_reference,
        mz_values,
    )

    energy_rmse = rmse(
        energy_reference,
        energy_values,
    )

    cij_rmse = {
        key: rmse(
            correlation_reference[key],
            correlations[key],
        )
        for key in Pair_mats
    }

    # --------------------------------------------------------
    # IMPORTANT:
    # The manuscript defines C_ij as the mean of all six
    # pair correlations at each time point.
    #
    # Compute the mean-Cij trajectory first, then its RMSE.
    # Do NOT flatten all six pair trajectories into one vector.
    # --------------------------------------------------------

    reference_cij_mean = np.mean(
        np.vstack(
            [
                correlation_reference[key]
                for key in Pair_mats
            ]
        ),
        axis=0,
    )

    candidate_cij_mean = np.mean(
        np.vstack(
            [
                np.asarray(
                    correlations[key],
                    dtype=float,
                )
                for key in Pair_mats
            ]
        ),
        axis=0,
    )

    cij_rmse_all = rmse(
        reference_cij_mean,
        candidate_cij_mean,
    )

    results.append(
        {
            "index":
                index,

            "method":
                spec["method"],

            "delta":
                spec["delta"],

            "mz":
                mz_values,

            "energy":
                energy_values,

            "correlations":
                correlations,

            "rmse_mz":
                mz_rmse,

            "rmse_energy":
                energy_rmse,

            "rmse_cij_all":
                cij_rmse_all,

            "rmse_cij_by_pair":
                cij_rmse,

            "max_density_matrix_trace_error":
                max(trace_errors),
        }
    )


# ============================================================
# 18. ERROR REDUCTION RELATIVE TO BARE
# ============================================================

bare_result = next(
    result
    for result in results
    if result["method"] == "Bare"
)


for result in results:

    result[
        "reduction_vs_bare_percent"
    ] = {

        "mz":
            reduction_percent(
                bare_result["rmse_mz"],
                result["rmse_mz"],
            ),

        "energy":
            reduction_percent(
                bare_result["rmse_energy"],
                result["rmse_energy"],
            ),

        "cij_all":
            reduction_percent(
                bare_result["rmse_cij_all"],
                result["rmse_cij_all"],
            ),
    }


# ============================================================
# 19. CONSOLE RESULTS
# ============================================================

print()
print("=" * 72)
print("PHASE B RESULTS")
print("=" * 72)

print(
    f"{'Method':<8} "
    f"{'delta':>9} "
    f"{'RMSE Mz':>14} "
    f"{'RMSE E':>14} "
    f"{'RMSE Cij':>14}"
)

print("-" * 72)


for result in results:

    delta_text = (
        "baseline"
        if result["delta"] is None
        else f"{result['delta']:+.2f}"
    )

    print(
        f"{result['method']:<8} "
        f"{delta_text:>9} "
        f"{result['rmse_mz']:14.8f} "
        f"{result['rmse_energy']:14.8f} "
        f"{result['rmse_cij_all']:14.8f}"
    )


print()
print(
    "Reduction relative to Bare:"
)

for result in results:

    if result["method"] == "Bare":
        continue

    reduction = result[
        "reduction_vs_bare_percent"
    ]

    print(
        f"  {result['method']} "
        f"delta={result['delta']:+.2f}: "
        f"Mz={reduction['mz']:+.2f}% | "
        f"E={reduction['energy']:+.2f}% | "
        f"Cij={reduction['cij_all']:+.2f}%"
    )


# ============================================================
# 20. SAVE FLAT CSV
# ============================================================

CSV_FILE = (
    "phase_b_noise_summary.csv"
)

csv_fields = [
    "method",
    "delta",
    "rmse_mz",
    "rmse_energy",
    "rmse_cij_all",
    "rmse_c01",
    "rmse_c02",
    "rmse_c03",
    "rmse_c12",
    "rmse_c13",
    "rmse_c23",
    "reduction_mz_percent",
    "reduction_energy_percent",
    "reduction_cij_percent",
    "max_density_matrix_trace_error",
]


with open(
    CSV_FILE,
    "w",
    newline="",
    encoding="utf-8",
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=csv_fields,
    )

    writer.writeheader()

    for result in results:

        reduction = result[
            "reduction_vs_bare_percent"
        ]

        pair_rmse = result[
            "rmse_cij_by_pair"
        ]

        writer.writerow(
            {

                "method":
                    result["method"],

                "delta":
                    result["delta"],

                "rmse_mz":
                    result["rmse_mz"],

                "rmse_energy":
                    result["rmse_energy"],

                "rmse_cij_all":
                    result["rmse_cij_all"],

                "rmse_c01":
                    pair_rmse["C_01"],

                "rmse_c02":
                    pair_rmse["C_02"],

                "rmse_c03":
                    pair_rmse["C_03"],

                "rmse_c12":
                    pair_rmse["C_12"],

                "rmse_c13":
                    pair_rmse["C_13"],

                "rmse_c23":
                    pair_rmse["C_23"],

                "reduction_mz_percent":
                    reduction["mz"],

                "reduction_energy_percent":
                    reduction["energy"],

                "reduction_cij_percent":
                    reduction["cij_all"],

                "max_density_matrix_trace_error":
                    result[
                        "max_density_matrix_trace_error"
                    ],
            }
        )


# ============================================================
# 21. SAVE FULL JSON
# ============================================================

JSON_FILE = (
    "phase_b_noise_results.json"
)


json_output = {

    "metadata": {

        "phase":
            "B",

        "description":
            "Controlled synthetic-noise validation",

        "n_qubits":
            NQ,

        "J":
            J,

        "HX":
            HX,

        "HZ":
            HZ,

        "dt":
            DT,

        "steps":
            STEPS,

        "final_time":
            FINAL_TIME,

        "reference_file":
            REFERENCE_FILE,

        "trotter_formula":
            "first-order Lie-Trotter",

        "trotter_implementation":
            "sequential fixed-dt",

        "initial_state":
            "|0000>",

        "aer_method":
            "density_matrix",

        "aer_device":
            "GPU",

        "python_version":
            sys.version.split()[0],

        "qiskit_version":
            qiskit.__version__,

        "qiskit_aer_version":
            qiskit_aer.__version__,

        "platform":
            platform.platform(),

        "qpu_charge_seconds":
            0,

        "algorithm_gate_names":
            ALGORITHM_GATES,

        "delta_values":
            DELTA_VALUES,

        "noise_model": {

            "T1_seconds":
                T1,

            "T2_seconds":
                T2,

            "depolarizing_1q":
                P_DEPOL_1Q,

            "depolarizing_2q":
                P_DEPOL_2Q,

            "gate_time_1q_ns":
                GATE_TIME_1Q_NS,

            "gate_time_2q_ns":
                GATE_TIME_2Q_NS,

            "idle_window_ns":
                IDLE_WINDOW_NS,

            "detuning_hz":
                DETUNING_HZ,

            "readout_noise_included":
                False,

            "description":
                "Controlled nominal transmon-inspired parameters; "
                "not ibm_fez calibration data.",
        },
    },

    "idle_timing": {

        "Bare":
            {
                "total_window_ns":
                    IDLE_WINDOW_NS
            },

        "XY4":
            dd_timing(4),

        "T4":
            dd_timing(4),

        "T8":
            dd_timing(8),
    },

    "dd_phase_definitions": {

        "XY4":
            xy4_phases(),

        "T4":
            t2n_phases(2),

        "T8":
            t2n_phases(4),
    },

    "dd_identity_checks":
        identity_checks,

    "reference_metrics": {

        "ideal_trotter_vs_exact_H_mz":
            reference["rmse_mz"],

        "ideal_trotter_vs_exact_H_energy":
            reference["rmse_energy"],

        "ideal_trotter_vs_exact_H_cij_all":
            reference["rmse_cij_all"],
    },

    "execution": {

        "num_trajectories":
            len(circuits),

        "runtime_seconds":
            batch_runtime,
    },

    "results":
        results,
}


with open(
    JSON_FILE,
    "w",
    encoding="utf-8",
) as f:

    json.dump(
        json_output,
        f,
        indent=2,
    )


# ============================================================
# 22. FINAL STATUS
# ============================================================

print()
print("=" * 72)
print("PHASE B COMPLETE")
print("=" * 72)

print(
    f"Trajectories simulated : "
    f"{len(circuits)}"
)

print(
    "QPU charge             : 0 seconds"
)

print(
    f"CSV output             : "
    f"{CSV_FILE}"
)

print(
    f"JSON output            : "
    f"{JSON_FILE}"
)

print("=" * 72)
