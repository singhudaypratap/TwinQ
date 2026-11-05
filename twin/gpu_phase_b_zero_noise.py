#!/usr/bin/env python3

"""
Phase B Zero-Noise End-to-End Equivalence Test

Purpose
-------
Verify that inserting Bare / XY4 / T4 / T8 idle-window sequences
does NOT change the ideal algorithmic Trotter trajectory when all
noise mechanisms are disabled.

Reference
---------
Uses the validated 4-qubit, dt=0.25, 40-step sequential
first-order Lie-Trotter reference from:

    trotter_convergence_results.json

Conditions
----------
delta = 0
No T1/T2 relaxation
No depolarizing noise
No detuning
No readout noise

Expected result
---------------
Bare, XY4, T4, and T8 should agree to numerical precision.

Outputs
-------
zero_noise_equivalence_results.json
zero_noise_equivalence_summary.csv

QPU charge = 0 seconds.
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
from qiskit.quantum_info import SparsePauliOp
from qiskit.synthesis import LieTrotter

from qiskit_aer import AerSimulator


# ============================================================
# 1. PARAMETERS
# ============================================================

NQ = 4

J = 0.2
HX = 1.0
HZ = 0.1

DT = 0.25
STEPS = 40
FINAL_TIME = DT * STEPS

DELTA = 0.0

IDLE_WINDOW_NS = 800

REFERENCE_FILE = (
    "trotter_convergence_results.json"
)

METHODS = (
    "Bare",
    "XY4",
    "T4",
    "T8",
)


# ============================================================
# 2. HAMILTONIAN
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

        Pair_mats[key] = (
            SparsePauliOp.from_sparse_list(
                [
                    ("ZZ", [i, j], 1.0)
                ],
                num_qubits=NQ,
            )
            .to_matrix()
        )


# ============================================================
# 4. LOAD VALIDATED REFERENCE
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
        if (
            np.isclose(
                row["dt"],
                DT,
                rtol=0.0,
                atol=1e-12,
            )
            and row["steps"] == STEPS
        )
    ]

    if len(matches) != 1:

        raise RuntimeError(
            "Could not uniquely identify the "
            f"dt={DT}, steps={STEPS} reference."
        )

    return matches[0]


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
        values,
        dtype=float,
    )
    for key, values in reference[
        "correlations_ideal_trotter"
    ].items()
}


# ============================================================
# 5. BUILD ONE FIXED TROTTER STEP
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

    remaining = {
        instruction.operation.name
        for instruction in step.data
    }

    if remaining.intersection(
        {
            "PauliEvolution",
            "pauli_evolution",
        }
    ):

        raise RuntimeError(
            "PauliEvolution remains after synthesis."
        )

    return step


TROTTER_STEP = build_trotter_step()


# ============================================================
# 6. DD PHASES
# ============================================================

def xy4_phases():

    return [
        0.0,
        np.pi / 2.0,
        0.0,
        np.pi / 2.0,
    ]


def t2n_phases(n):

    phases = []

    for k in range(
        1,
        2 * n + 1,
    ):

        phase = (
            (
                (k - 1)
                * (n - k)
                / n
            )
            * np.pi
        )

        phase = phase % (
            2.0 * np.pi
        )

        phases.append(
            phase
        )

    return phases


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
# 7. PHASED PI PULSE
# ============================================================

def apply_phase_pi_pulse(
    qc,
    qubit,
    phase,
    delta=0.0,
):

    theta = (
        1.0 + delta
    ) * np.pi

    phase = phase % (
        2.0 * np.pi
    )

    tol = 1e-10

    if np.isclose(
        phase,
        0.0,
        atol=tol,
    ):

        qc.rx(
            theta,
            qubit,
        )

    elif np.isclose(
        phase,
        np.pi / 2.0,
        atol=tol,
    ):

        qc.ry(
            theta,
            qubit,
        )

    elif np.isclose(
        phase,
        np.pi,
        atol=tol,
    ):

        qc.rx(
            -theta,
            qubit,
        )

    elif np.isclose(
        phase,
        3.0 * np.pi / 2.0,
        atol=tol,
    ):

        qc.ry(
            -theta,
            qubit,
        )

    else:

        raise ValueError(
            f"Unsupported phase: {phase}"
        )


# ============================================================
# 8. IDEAL DD WINDOW
#
# In the zero-noise experiment, the idle interval is represented
# by explicit delays. Delays have no unitary effect in an ideal
# statevector simulation.
#
# All methods occupy the same total 800 ns window.
# ============================================================

def append_ideal_delay(
    qc,
    duration_ns,
):

    if duration_ns <= 0:
        return

    for q in range(NQ):

        qc.delay(
            duration_ns,
            q,
            "ns",
        )


def dd_timing(
    number_of_pulses,
):

    pulse_time = (
        number_of_pulses
        * 30.0
    )

    free_time = (
        IDLE_WINDOW_NS
        - pulse_time
    )

    if free_time <= 0:

        raise ValueError(
            "Idle window is too short for DD sequence."
        )

    tau = (
        free_time
        / number_of_pulses
    )

    return (
        tau,
        tau / 2.0,
    )


def append_dd_window(
    qc,
    method,
):

    phases = method_phases(
        method
    )

    tau, edge = dd_timing(
        len(phases)
    )

    # First half interval.
    append_ideal_delay(
        qc,
        edge,
    )

    # Pulses and internal free intervals.
    for index, phase in enumerate(
        phases
    ):

        for q in range(NQ):

            apply_phase_pi_pulse(
                qc,
                q,
                phase,
                DELTA,
            )

        if index < (
            len(phases) - 1
        ):

            append_ideal_delay(
                qc,
                tau,
            )

    # Final half interval.
    append_ideal_delay(
        qc,
        edge,
    )


# ============================================================
# 9. BUILD TRAJECTORY CIRCUIT
# ============================================================

def build_circuit(
    method,
):

    qc = QuantumCircuit(
        NQ
    )

    for step in range(
        1,
        STEPS + 1,
    ):

        # Actual algorithmic workload.
        qc.compose(
            TROTTER_STEP,
            inplace=True,
        )

        # Same physical idle-window duration.
        if method == "Bare":

            append_ideal_delay(
                qc,
                IDLE_WINDOW_NS,
            )

        else:

            append_dd_window(
                qc,
                method,
            )

        qc.save_statevector(
            label=f"sv_{step:03d}"
        )

    return qc


# ============================================================
# 10. OBSERVABLE EXPECTATION
# ============================================================

def expectation(
    state,
    operator_matrix,
):

    value = np.vdot(
        state,
        operator_matrix @ state,
    )

    value = np.real_if_close(
        value,
        tol=1000,
    )

    return float(
        np.real(value)
    )


def rmse(
    reference_values,
    candidate_values,
):

    a = np.asarray(
        reference_values,
        dtype=float,
    )

    b = np.asarray(
        candidate_values,
        dtype=float,
    )

    return float(
        np.sqrt(
            np.mean(
                (a - b) ** 2
            )
        )
    )


# ============================================================
# 11. GPU IDEAL STATEVECTOR SIMULATOR
# ============================================================

sim_gpu = AerSimulator(
    method="statevector",
    device="GPU",
)

if "GPU" not in (
    sim_gpu.available_devices()
):

    raise RuntimeError(
        "Aer GPU statevector device unavailable."
    )


# ============================================================
# 12. HEADER
# ============================================================

print()
print("=" * 72)
print("PHASE B ZERO-NOISE END-TO-END EQUIVALENCE TEST")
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

print()
print(f"NQ                  : {NQ}")
print(f"DT                  : {DT}")
print(f"Steps               : {STEPS}")
print(f"Final time          : {FINAL_TIME}")
print(f"delta               : {DELTA}")
print(f"Idle window         : {IDLE_WINDOW_NS} ns")
print(
    "Noise               : DISABLED"
)

print(
    "GPU devices         :",
    sim_gpu.available_devices(),
)

print(
    "QPU charge          : 0 seconds"
)

print()


# ============================================================
# 13. BUILD CIRCUITS
# ============================================================

circuits = {
    method: build_circuit(method)
    for method in METHODS
}

for method, circuit in circuits.items():

    print(
        f"{method:<6} "
        f"depth={circuit.depth():4d} "
        f"size={circuit.size():4d}"
    )

print()


# ============================================================
# 14. EXECUTE ALL TRAJECTORIES
# ============================================================

start_time = time.perf_counter()

results_gpu = {}

for method in METHODS:

    results_gpu[method] = (
        sim_gpu.run(
            circuits[method]
        ).result()
    )

runtime = (
    time.perf_counter()
    - start_time
)

print(
    f"GPU execution time: "
    f"{runtime:.6f} s"
)

print()


# ============================================================
# 15. EXTRACT OBSERVABLES
# ============================================================

trajectories = {}


for method in METHODS:

    result = results_gpu[
        method
    ]

    mz_values = []
    energy_values = []

    correlations = {
        key: []
        for key in Pair_mats
    }

    norm_errors = []

    for step in range(
        1,
        STEPS + 1,
    ):

        state = np.asarray(
            result.data(0)[
                f"sv_{step:03d}"
            ]
        )

        norm = np.vdot(
            state,
            state,
        ).real

        norm_errors.append(
            abs(norm - 1.0)
        )

        mz_values.append(
            expectation(
                state,
                Mz_mat,
            )
        )

        energy_values.append(
            expectation(
                state,
                Energy_mat,
            )
        )

        for key, matrix in Pair_mats.items():

            correlations[key].append(
                expectation(
                    state,
                    matrix,
                )
            )

    trajectories[method] = {

        "mz":
            mz_values,

        "energy":
            energy_values,

        "correlations":
            correlations,

        "max_norm_error":
            max(norm_errors),
    }


# ============================================================
# 16. COMPARE AGAINST VALIDATED IDEAL-TROTTER REFERENCE
# ============================================================

summary_rows = []


bare = trajectories[
    "Bare"
]


for method in METHODS:

    data = trajectories[
        method
    ]

    # Against Phase-A ideal-Trotter reference.
    rmse_mz = rmse(
        mz_reference,
        data["mz"],
    )

    rmse_energy = rmse(
        energy_reference,
        data["energy"],
    )

    cij_rmse = {}

    for key in Pair_mats:

        cij_rmse[key] = rmse(
            correlation_reference[key],
            data["correlations"][key],
        )

    all_ref = np.concatenate(
        [
            correlation_reference[key]
            for key in Pair_mats
        ]
    )

    all_candidate = np.concatenate(
        [
            np.asarray(
                data["correlations"][key],
                dtype=float,
            )
            for key in Pair_mats
        ]
    )

    rmse_cij = rmse(
        all_ref,
        all_candidate,
    )

    # --------------------------------------------------------
    # Direct equality with Bare
    # --------------------------------------------------------

    direct_mz_difference = float(
        np.max(
            np.abs(
                np.asarray(
                    data["mz"]
                )
                -
                np.asarray(
                    bare["mz"]
                )
            )
        )
    )

    direct_energy_difference = float(
        np.max(
            np.abs(
                np.asarray(
                    data["energy"]
                )
                -
                np.asarray(
                    bare["energy"]
                )
            )
        )
    )

    direct_cij_difference = float(
        max(
            np.max(
                np.abs(
                    np.asarray(
                        data[
                            "correlations"
                        ][key]
                    )
                    -
                    np.asarray(
                        bare[
                            "correlations"
                        ][key]
                    )
                )
            )
            for key in Pair_mats
        )
    )

    summary_rows.append(
        {
            "method":
                method,

            "rmse_mz_vs_reference":
                rmse_mz,

            "rmse_energy_vs_reference":
                rmse_energy,

            "rmse_cij_vs_reference":
                rmse_cij,

            "max_difference_mz_vs_bare":
                direct_mz_difference,

            "max_difference_energy_vs_bare":
                direct_energy_difference,

            "max_difference_cij_vs_bare":
                direct_cij_difference,

            "max_norm_error":
                data[
                    "max_norm_error"
                ],
        }
    )


# ============================================================
# 17. PASS/FAIL CRITERION
# ============================================================

# Numerical tolerance deliberately chosen well above typical
# floating-point roundoff, but far below any physical error.
EQUIVALENCE_TOL = 1e-10

dd_methods = (
    "XY4",
    "T4",
    "T8",
)

equivalence_pass = True

for row in summary_rows:

    if row["method"] not in dd_methods:
        continue

    if (
        row["max_difference_mz_vs_bare"]
        > EQUIVALENCE_TOL
    ):

        equivalence_pass = False

    if (
        row["max_difference_energy_vs_bare"]
        > EQUIVALENCE_TOL
    ):

        equivalence_pass = False

    if (
        row["max_difference_cij_vs_bare"]
        > EQUIVALENCE_TOL
    ):

        equivalence_pass = False


# ============================================================
# 18. PRINT RESULTS
# ============================================================

print("=" * 72)
print("ZERO-NOISE RESULTS")
print("=" * 72)

print(
    f"{'Method':<8} "
    f"{'RMSE Mz':>14} "
    f"{'RMSE E':>14} "
    f"{'RMSE Cij':>14}"
)

print("-" * 72)

for row in summary_rows:

    print(
        f"{row['method']:<8} "
        f"{row['rmse_mz_vs_reference']:14.10f} "
        f"{row['rmse_energy_vs_reference']:14.10f} "
        f"{row['rmse_cij_vs_reference']:14.10f}"
    )


print()
print("Maximum trajectory difference from Bare:")

for row in summary_rows:

    print(
        f"  {row['method']:<6} "
        f"M_z={row['max_difference_mz_vs_bare']:.3e}  "
        f"E={row['max_difference_energy_vs_bare']:.3e}  "
        f"Cij={row['max_difference_cij_vs_bare']:.3e}"
    )


print()

if equivalence_pass:

    print(
        "ZERO-NOISE DD EQUIVALENCE: PASS"
    )

else:

    print(
        "ZERO-NOISE DD EQUIVALENCE: FAIL"
    )

print()


# ============================================================
# 19. SAVE CSV
# ============================================================

CSV_FILE = (
    "zero_noise_equivalence_summary.csv"
)

with open(
    CSV_FILE,
    "w",
    newline="",
    encoding="utf-8",
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=[
            "method",
            "rmse_mz_vs_reference",
            "rmse_energy_vs_reference",
            "rmse_cij_vs_reference",
            "max_difference_mz_vs_bare",
            "max_difference_energy_vs_bare",
            "max_difference_cij_vs_bare",
            "max_norm_error",
        ],
    )

    writer.writeheader()

    writer.writerows(
        summary_rows
    )


# ============================================================
# 20. SAVE JSON
# ============================================================

JSON_FILE = (
    "zero_noise_equivalence_results.json"
)

json_output = {

    "metadata": {

        "test":
            "Phase B zero-noise end-to-end equivalence",

        "n_qubits":
            NQ,

        "dt":
            DT,

        "steps":
            STEPS,

        "final_time":
            FINAL_TIME,

        "delta":
            DELTA,

        "idle_window_ns":
            IDLE_WINDOW_NS,

        "noise":
            "disabled",

        "aer_method":
            "statevector",

        "aer_device":
            "GPU",

        "reference_file":
            REFERENCE_FILE,

        "qpu_charge_seconds":
            0,

        "equivalence_tolerance":
            EQUIVALENCE_TOL,

        "python_version":
            sys.version.split()[0],

        "qiskit_version":
            qiskit.__version__,

        "qiskit_aer_version":
            qiskit_aer.__version__,

        "platform":
            platform.platform(),
    },

    "dd_phase_definitions": {

        "XY4":
            xy4_phases(),

        "T4":
            t2n_phases(2),

        "T8":
            t2n_phases(4),
    },

    "summary":
        summary_rows,

    "equivalence_pass":
        equivalence_pass,

    "trajectories":
        trajectories,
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
# 21. FINAL STATUS
# ============================================================

print("=" * 72)
print("ZERO-NOISE TEST COMPLETE")
print("=" * 72)

print(
    f"CSV  : {CSV_FILE}"
)

print(
    f"JSON : {JSON_FILE}"
)

print(
    "QPU charge: 0 seconds"
)

print("=" * 72)
