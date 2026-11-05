#!/usr/bin/env python3

"""
GPU Trotter-step convergence test for the T2n study.

Purpose
-------
Determine whether the chosen first-order Lie-Trotter step size is
sufficiently converged before introducing a noise model or using IBM QPU.

For a common final physical time:

    dt = 0.50  -> 20 steps
    dt = 0.25  -> 40 steps
    dt = 0.125 -> 80 steps

For every dt:

1. Compute exact Hamiltonian evolution:
       U(t) = exp(-i H t)

2. Compute sequential fixed-dt first-order Lie-Trotter evolution:
       U_Trotter(dt)^k

3. Evaluate:
       E(t)       = <H>
       M_z(t)     = (1/N) sum_i <Z_i>
       C_ij(t)    = <Z_i Z_j>

4. Compute RMSE between ideal-Trotter and exact-H trajectories.

5. Estimate observed convergence order when dt is halved.

Outputs
-------
trotter_convergence_results.json
trotter_convergence_summary.csv

IBM Quantum hardware is NOT used.
QPU charge = 0 seconds.
"""


# ============================================================
# IMPORTS
# ============================================================
import json
import csv
import math
import platform
import sys
import time

import numpy as np
from scipy.linalg import expm

import qiskit
import qiskit_aer

from qiskit import QuantumCircuit
from qiskit.circuit.library import PauliEvolutionGate
from qiskit.quantum_info import SparsePauliOp
from qiskit.synthesis import LieTrotter

from qiskit_aer import AerSimulator


# ============================================================
# 1. PHYSICAL MODEL
# ============================================================

NQ = 4

J = 0.2
HX = 1.0
HZ = 0.1

FINAL_TIME = 10.0

# Same final time, successively smaller dt.
DT_VALUES = [0.50, 0.25, 0.125]


# ============================================================
# 2. HAMILTONIAN
#
# H = J * sum_i Z_i Z_(i+1)
#     + HX * sum_i X_i
#     + HZ * sum_i Z_i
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

# ------------------------------------------------------------
# M_z = (1/N) sum_i Z_i
# ------------------------------------------------------------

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


# ------------------------------------------------------------
# E(t) = <H>
# ------------------------------------------------------------

Energy_mat = H_mat


# ------------------------------------------------------------
# C_ij(t) = <Z_i Z_j>
# all unique pairs i < j
# ------------------------------------------------------------

Pair_mats = {}

for i in range(NQ):

    for j in range(i + 1, NQ):

        key = f"C_{i}{j}"

        pair_op = SparsePauliOp.from_sparse_list(
            [
                ("ZZ", [i, j], 1.0)
            ],
            num_qubits=NQ,
        )

        Pair_mats[key] = pair_op.to_matrix()


# ============================================================
# 4. INITIAL STATE
#
# |psi(0)> = |0000>
# ============================================================

psi0 = np.zeros(
    2**NQ,
    dtype=complex,
)

psi0[0] = 1.0


# ============================================================
# 5. GPU SIMULATOR
# ============================================================

sim_gpu = AerSimulator(
    method="statevector",
    device="GPU",
)

available_devices = sim_gpu.available_devices()

if "GPU" not in available_devices:

    raise RuntimeError(
        "Aer GPU device is unavailable. "
        f"Available devices: {available_devices}"
    )


# ============================================================
# 6. HELPER FUNCTIONS
# ============================================================

def expectation(
    state,
    operator_matrix,
):
    """
    Compute <psi|O|psi>.
    """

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
    reference,
    candidate,
):
    """
    Root-mean-square error.
    """

    reference = np.asarray(
        reference,
        dtype=float,
    )

    candidate = np.asarray(
        candidate,
        dtype=float,
    )

    return float(
        np.sqrt(
            np.mean(
                (candidate - reference) ** 2
            )
        )
    )


def build_trotter_step(dt):
    """
    Construct exactly ONE fixed-dt first-order
    Lie-Trotter step.

    The resulting circuit must not contain a
    high-level PauliEvolution instruction.
    """

    synthesis = LieTrotter(
        reps=1
    )

    evolution = PauliEvolutionGate(
        H_op,
        time=dt,
        synthesis=synthesis,
    )

    # Explicit synthesis into an executable circuit.
    step = synthesis.synthesize(
        evolution
    )

    # Defensive decomposition.
    for _ in range(5):

        has_high_level_evolution = any(
            instruction.operation.name
            in {
                "PauliEvolution",
                "pauli_evolution",
            }
            for instruction in step.data
        )

        if not has_high_level_evolution:
            break

        step = step.decompose()

    remaining_names = {
        instruction.operation.name
        for instruction in step.data
    }

    if remaining_names.intersection(
        {
            "PauliEvolution",
            "pauli_evolution",
        }
    ):

        raise RuntimeError(
            "PauliEvolution instruction remains "
            "after synthesis/decomposition."
        )

    return step


def exact_trajectory(times):
    """
    Generate exact Hamiltonian reference at
    the supplied time points.
    """

    mz_values = []
    energy_values = []

    correlations = {
        key: []
        for key in Pair_mats
    }

    for t in times:

        U_exact = expm(
            -1j * H_mat * t
        )

        psi_t = U_exact @ psi0

        # M_z
        mz_values.append(
            expectation(
                psi_t,
                Mz_mat,
            )
        )

        # Energy
        energy_values.append(
            expectation(
                psi_t,
                Energy_mat,
            )
        )

        # C_ij
        for key, matrix in Pair_mats.items():

            correlations[key].append(
                expectation(
                    psi_t,
                    matrix,
                )
            )

    return {
        "mz": mz_values,
        "energy": energy_values,
        "correlations": correlations,
    }


def run_trotter_trajectory(
    dt,
    steps,
):
    """
    Build and execute one sequential fixed-dt
    Trotter trajectory on the GPU.

    Statevector is saved after every Trotter step.
    """

    trotter_step = build_trotter_step(
        dt
    )

    qc = QuantumCircuit(
        NQ
    )

    # --------------------------------------------------------
    # Sequential evolution
    #
    # U(dt)^1
    # U(dt)^2
    # ...
    # U(dt)^steps
    # --------------------------------------------------------

    for step_index in range(
        1,
        steps + 1,
    ):

        qc.compose(
            trotter_step,
            inplace=True,
        )

        qc.save_statevector(
            label=f"sv_{step_index:03d}"
        )

    # --------------------------------------------------------
    # Execute on RTX 8000 GPU
    # --------------------------------------------------------

    start_time = time.perf_counter()

    result = sim_gpu.run(
        qc
    ).result()

    runtime = (
        time.perf_counter()
        - start_time
    )

    # --------------------------------------------------------
    # Extract trajectories
    # --------------------------------------------------------

    mz_values = []
    energy_values = []

    correlations = {
        key: []
        for key in Pair_mats
    }

    norm_errors = []

    for step_index in range(
        1,
        steps + 1,
    ):

        label = (
            f"sv_{step_index:03d}"
        )

        sv = np.asarray(
            result.data(0)[label]
        )

        # State normalization
        norm = float(
            np.vdot(
                sv,
                sv,
            ).real
        )

        norm_errors.append(
            abs(norm - 1.0)
        )

        # M_z
        mz_values.append(
            expectation(
                sv,
                Mz_mat,
            )
        )

        # Energy
        energy_values.append(
            expectation(
                sv,
                Energy_mat,
            )
        )

        # Correlations
        for key, matrix in Pair_mats.items():

            correlations[key].append(
                expectation(
                    sv,
                    matrix,
                )
            )

    return {

        "mz": mz_values,

        "energy": energy_values,

        "correlations":
            correlations,

        "runtime_seconds":
            runtime,

        "max_norm_error":
            max(norm_errors),

        "trotter_step_depth":
            trotter_step.depth(),

        "trotter_step_size":
            trotter_step.size(),

        "full_circuit_depth":
            qc.depth(),

        "full_circuit_size":
            qc.size(),
    }


def observed_order(
    coarse_error,
    fine_error,
):
    """
    Estimate convergence order p for dt -> dt/2:

        error(dt) / error(dt/2) = 2^p

        p = log2(error_coarse / error_fine)

    For an asymptotic first-order method, p should
    approach approximately 1.
    """

    if (
        coarse_error <= 0.0
        or fine_error <= 0.0
    ):
        return None

    return float(
        math.log(
            coarse_error / fine_error,
            2.0,
        )
    )


# ============================================================
# 7. PRINT ENVIRONMENT
# ============================================================

print()
print("=" * 72)
print("GPU TROTTER-STEP CONVERGENCE TEST")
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
print(f"J                   : {J}")
print(f"HX                  : {HX}")
print(f"HZ                  : {HZ}")
print(f"Final physical time : {FINAL_TIME}")
print(f"dt values           : {DT_VALUES}")

print()
print(
    f"Aer method          : "
    f"statevector"
)

print(
    f"Aer device          : "
    f"GPU"
)

print(
    f"GPU devices         : "
    f"{available_devices}"
)

print()
print(
    "QPU charge          : 0 seconds"
)

print()


# ============================================================
# 8. RUN CONVERGENCE TEST
# ============================================================

results = []


for dt in DT_VALUES:

    steps_float = (
        FINAL_TIME / dt
    )

    steps = int(
        round(steps_float)
    )

    # Ensure exact integer number of steps.
    if not np.isclose(
        steps * dt,
        FINAL_TIME,
        rtol=0.0,
        atol=1e-12,
    ):

        raise ValueError(
            f"FINAL_TIME={FINAL_TIME} "
            f"is not an integer multiple "
            f"of dt={dt}"
        )

    times = [
        k * dt
        for k in range(
            1,
            steps + 1,
        )
    ]

    print("-" * 72)

    print(
        f"dt={dt:.6f} | "
        f"steps={steps} | "
        f"final time={steps * dt:.6f}"
    )

    # --------------------------------------------------------
    # Exact reference
    # --------------------------------------------------------

    exact_start = (
        time.perf_counter()
    )

    exact = exact_trajectory(
        times
    )

    exact_runtime = (
        time.perf_counter()
        - exact_start
    )

    # --------------------------------------------------------
    # Ideal sequential Trotter
    # --------------------------------------------------------

    trotter = run_trotter_trajectory(
        dt,
        steps,
    )

    # --------------------------------------------------------
    # Correlation RMSE
    # --------------------------------------------------------

    correlation_rmse = {}

    for key in Pair_mats:

        correlation_rmse[key] = rmse(
            exact["correlations"][key],
            trotter["correlations"][key],
        )

    # --------------------------------------------------------
    # IMPORTANT:
    # The manuscript defines C_ij as the mean of all six
    # pair correlations at each time point:
    #
    # C_ij(t) = (1/6) * sum_{i<j} <Z_i Z_j>
    #
    # Therefore the reported aggregate RMSE must compare
    # the two mean-Cij trajectories, not six flattened
    # pair trajectories.
    # --------------------------------------------------------

    exact_cij_mean = np.mean(
        np.vstack(
            [
                exact["correlations"][key]
                for key in Pair_mats
            ]
        ),
        axis=0,
    )

    trotter_cij_mean = np.mean(
        np.vstack(
            [
                trotter["correlations"][key]
                for key in Pair_mats
            ]
        ),
        axis=0,
    )

    correlation_rmse_all = rmse(
        exact_cij_mean,
        trotter_cij_mean,
    )

    # --------------------------------------------------------
    # Main metrics
    # --------------------------------------------------------

    rmse_mz = rmse(
        exact["mz"],
        trotter["mz"],
    )

    rmse_energy = rmse(
        exact["energy"],
        trotter["energy"],
    )

    # --------------------------------------------------------
    # Store result
    # --------------------------------------------------------

    row = {

        "dt":
            dt,

        "steps":
            steps,

        "final_time":
            FINAL_TIME,

        "rmse_mz":
            rmse_mz,

        "rmse_energy":
            rmse_energy,

        "rmse_cij_all":
            correlation_rmse_all,

        "rmse_c01":
            correlation_rmse["C_01"],

        "rmse_c02":
            correlation_rmse["C_02"],

        "rmse_c03":
            correlation_rmse["C_03"],

        "rmse_c12":
            correlation_rmse["C_12"],

        "rmse_c13":
            correlation_rmse["C_13"],

        "rmse_c23":
            correlation_rmse["C_23"],

        "gpu_runtime_seconds":
            trotter["runtime_seconds"],

        "exact_runtime_seconds":
            exact_runtime,

        "max_norm_error":
            trotter["max_norm_error"],

        "trotter_step_depth":
            trotter["trotter_step_depth"],

        "trotter_step_size":
            trotter["trotter_step_size"],

        "full_circuit_depth":
            trotter["full_circuit_depth"],

        "full_circuit_size":
            trotter["full_circuit_size"],

        # Full trajectories retained in JSON.
        "times":
            times,

        "mz_exact_H":
            exact["mz"],

        "mz_ideal_trotter":
            trotter["mz"],

        "energy_exact_H":
            exact["energy"],

        "energy_ideal_trotter":
            trotter["energy"],

        "correlations_exact_H":
            exact["correlations"],

        "correlations_ideal_trotter":
            trotter["correlations"],
    }

    results.append(
        row
    )

    # --------------------------------------------------------
    # Console report
    # --------------------------------------------------------

    print(
        f"Trotter step depth  : "
        f"{trotter['trotter_step_depth']}"
    )

    print(
        f"Trotter step size   : "
        f"{trotter['trotter_step_size']}"
    )

    print(
        f"Full circuit depth  : "
        f"{trotter['full_circuit_depth']}"
    )

    print(
        f"Full circuit size   : "
        f"{trotter['full_circuit_size']}"
    )

    print(
        f"Exact-H runtime     : "
        f"{exact_runtime:.6f} s"
    )

    print(
        f"GPU runtime         : "
        f"{trotter['runtime_seconds']:.6f} s"
    )

    print(
        f"Max norm error      : "
        f"{trotter['max_norm_error']:.3e}"
    )

    print(
        f"RMSE M_z            : "
        f"{rmse_mz:.10f}"
    )

    print(
        f"RMSE Energy         : "
        f"{rmse_energy:.10f}"
    )

    print(
        f"RMSE C_ij (all)     : "
        f"{correlation_rmse_all:.10f}"
    )

    print()


# ============================================================
# 9. OBSERVED CONVERGENCE ORDER
# ============================================================

for i in range(
    len(results) - 1
):

    coarse = results[i]
    fine = results[i + 1]

    coarse[
        "order_to_next_mz"
    ] = observed_order(
        coarse["rmse_mz"],
        fine["rmse_mz"],
    )

    coarse[
        "order_to_next_energy"
    ] = observed_order(
        coarse["rmse_energy"],
        fine["rmse_energy"],
    )

    coarse[
        "order_to_next_cij"
    ] = observed_order(
        coarse["rmse_cij_all"],
        fine["rmse_cij_all"],
    )


# Last resolution has no finer comparison.
results[-1][
    "order_to_next_mz"
] = None

results[-1][
    "order_to_next_energy"
] = None

results[-1][
    "order_to_next_cij"
] = None


# ============================================================
# 10. CONVERGENCE SUMMARY
# ============================================================

print()
print("=" * 72)
print("CONVERGENCE SUMMARY")
print("=" * 72)

print(
    f"{'dt':>8} "
    f"{'steps':>8} "
    f"{'RMSE Mz':>14} "
    f"{'RMSE E':>14} "
    f"{'RMSE Cij':>14}"
)

print("-" * 72)

for row in results:

    print(
        f"{row['dt']:8.4f} "
        f"{row['steps']:8d} "
        f"{row['rmse_mz']:14.8f} "
        f"{row['rmse_energy']:14.8f} "
        f"{row['rmse_cij_all']:14.8f}"
    )


print()
print(
    "Observed order for each dt halving:"
)

for row in results[:-1]:

    print(
        f"dt={row['dt']:.4f} -> "
        f"dt={row['dt'] / 2:.4f}: "
        f"p(Mz)="
        f"{row['order_to_next_mz']:.4f}, "
        f"p(E)="
        f"{row['order_to_next_energy']:.4f}, "
        f"p(Cij)="
        f"{row['order_to_next_cij']:.4f}"
    )


# ============================================================
# 11. SAVE FLAT CSV
# ============================================================

csv_fields = [

    "dt",
    "steps",
    "final_time",

    "rmse_mz",
    "rmse_energy",
    "rmse_cij_all",

    "rmse_c01",
    "rmse_c02",
    "rmse_c03",
    "rmse_c12",
    "rmse_c13",
    "rmse_c23",

    "gpu_runtime_seconds",
    "exact_runtime_seconds",

    "max_norm_error",

    "trotter_step_depth",
    "trotter_step_size",

    "full_circuit_depth",
    "full_circuit_size",

    "order_to_next_mz",
    "order_to_next_energy",
    "order_to_next_cij",
]


with open(
    "trotter_convergence_summary.csv",
    "w",
    newline="",
    encoding="utf-8",
) as f:

    writer = csv.DictWriter(
        f,
        fieldnames=csv_fields,
    )

    writer.writeheader()

    for row in results:

        writer.writerow(
            {
                field: row.get(field)
                for field in csv_fields
            }
        )


# ============================================================
# 12. SAVE FULL JSON
# ============================================================

output = {

    "metadata": {

        "test":
            "Trotter-step convergence",

        "n_qubits":
            NQ,

        "J":
            J,

        "HX":
            HX,

        "HZ":
            HZ,

        "final_time":
            FINAL_TIME,

        "dt_values":
            DT_VALUES,

        "initial_state":
            "|0000>",

        "trotter_formula":
            "first-order Lie-Trotter",

        "trotter_repetitions_per_step":
            1,

        "exact_reference":
            "exp(-iHt)",

        "observables": {

            "energy":
                "E(t)=<H>",

            "magnetization":
                "M_z(t)=(1/N)sum_i <Z_i>",

            "correlations":
                "C_ij(t)=<Z_i Z_j>, i<j",
        },

        "aer_method":
            "statevector",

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
    },

    "results":
        results,
}


with open(
    "trotter_convergence_results.json",
    "w",
    encoding="utf-8",
) as f:

    json.dump(
        output,
        f,
        indent=2,
    )


# ============================================================
# 13. FINAL STATUS
# ============================================================

print()
print("=" * 72)
print("TROTTER CONVERGENCE TEST COMPLETE")
print("=" * 72)

print(
    "Saved:"
)

print(
    "  trotter_convergence_results.json"
)

print(
    "  trotter_convergence_summary.csv"
)

print(
    "QPU charge: 0 seconds"
)

print("=" * 72)
