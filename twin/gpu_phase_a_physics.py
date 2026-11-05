#!/usr/bin/env python3

"""
Phase A: Local GPU Ideal Reference Generation

Purpose
-------
Generate Layer 1 of the Three-Layer Reference Framework:

1. O_exact-H(t)
   Exact Hamiltonian evolution:
       U(t) = exp(-i H t)

2. O_ideal-Trotter(t)
   Sequential noiseless fixed-dt first-order Lie-Trotter evolution:
       U_Trotter(dt)^k

Observables
-----------
E(t)       = <H>
M_z(t)     = (1/N) * sum_i <Z_i>
C_ij(t)    = <Z_i Z_j>, for all unique i < j

Outputs
-------
phase_a_ideal_references.json

Important
---------
The exact-H reference uses scipy.linalg.expm() on CPU.
The ideal-Trotter trajectory is executed on the NVIDIA GPU
through Qiskit Aer.

No IBM Quantum hardware is used by this script.
QPU charge = 0 seconds.
"""

import json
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
# 1. SYSTEM PARAMETERS
# ============================================================

NQ = 4

J = 0.2
HX = 1.0
HZ = 0.1

DT = 0.5
STEPS = 20


# ============================================================
# 2. HAMILTONIAN
#
# H = J * sum_i Z_i Z_(i+1)
#     + HX * sum_i X_i
#     + HZ * sum_i Z_i
# ============================================================

def build_ising_hamiltonian(n_qubits, j, hx, hz):

    zz_terms = [
        ("ZZ", [i, i + 1], j)
        for i in range(n_qubits - 1)
    ]

    x_terms = [
        ("X", [i], hx)
        for i in range(n_qubits)
    ]

    z_terms = [
        ("Z", [i], hz)
        for i in range(n_qubits)
    ]

    return SparsePauliOp.from_sparse_list(
        zz_terms + x_terms + z_terms,
        num_qubits=n_qubits,
    ).simplify()


H_op = build_ising_hamiltonian(
    NQ,
    J,
    HX,
    HZ,
)

H_mat = H_op.to_matrix()


# ============================================================
# 3. OBSERVABLES
# ============================================================

# ------------------------------------------------------------
# M_z = (1/N) sum_i Z_i
# ------------------------------------------------------------

mz_op = (
    SparsePauliOp.from_sparse_list(
        [
            ("Z", [i], 1.0)
            for i in range(NQ)
        ],
        num_qubits=NQ,
    )
    / NQ
)

Mz_mat = mz_op.to_matrix()


# ------------------------------------------------------------
# Energy E = <H>
# ------------------------------------------------------------

Energy_mat = H_op.to_matrix()


# ------------------------------------------------------------
# Pair correlations
#
# C_ij = <Z_i Z_j>
#
# All unique pairs i < j are retained.
# ------------------------------------------------------------

pair_ops = {}
pair_mats = {}

for i in range(NQ):

    for j in range(i + 1, NQ):

        key = f"C_{i}{j}"

        op = SparsePauliOp.from_sparse_list(
            [
                ("ZZ", [i, j], 1.0)
            ],
            num_qubits=NQ,
        )

        pair_ops[key] = op
        pair_mats[key] = op.to_matrix()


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
# 5. GPU AER SIMULATOR
# ============================================================

sim_gpu = AerSimulator(
    method="statevector",
    device="GPU",
)

available_devices = sim_gpu.available_devices()

if "GPU" not in available_devices:

    raise RuntimeError(
        "Aer GPU device is not available. "
        f"Available devices: {available_devices}"
    )


# ============================================================
# 6. UTILITY FUNCTIONS
# ============================================================

def expectation(state, operator_matrix):
    """
    Compute <psi|O|psi> for a Hermitian operator O.
    """

    value = np.vdot(
        state,
        operator_matrix @ state,
    )

    value = np.real_if_close(
        value,
        tol=1000,
    )

    return float(np.real(value))


def rmse(reference, observed):
    """
    Root-mean-square error between two trajectories.
    """

    reference = np.asarray(
        reference,
        dtype=float,
    )

    observed = np.asarray(
        observed,
        dtype=float,
    )

    return float(
        np.sqrt(
            np.mean(
                (observed - reference) ** 2
            )
        )
    )


# ============================================================
# 7. PRINT ENVIRONMENT
# ============================================================

print()
print("=" * 68)
print("GPU PHASE A: LOCAL IDEAL REFERENCE GENERATION")
print("=" * 68)

print(f"Python              : {sys.version.split()[0]}")
print(f"Qiskit              : {qiskit.__version__}")
print(f"Qiskit Aer          : {qiskit_aer.__version__}")
print(f"Platform             : {platform.platform()}")

print()
print(f"NQ                   : {NQ}")
print(f"J                    : {J}")
print(f"HX                   : {HX}")
print(f"HZ                   : {HZ}")
print(f"DT                   : {DT}")
print(f"Number of steps      : {STEPS}")
print(f"Final physical time  : {STEPS * DT}")

print()
print(f"Aer method           : statevector")
print(f"Aer device           : GPU")
print(f"Available devices    : {available_devices}")

print()


# ============================================================
# 8. LAYER 1a
#
# EXACT HAMILTONIAN REFERENCE
#
# O_exact-H(t)
# =
# <psi0| exp(+iHt) O exp(-iHt) |psi0>
#
# scipy.linalg.expm is used here.
# ============================================================

print("=" * 68)
print("LAYER 1a: EXACT HAMILTONIAN REFERENCE")
print("=" * 68)

t_start_exact = time.perf_counter()

mz_exact_H = []
energy_exact_H = []

correlations_exact_H = {
    key: []
    for key in pair_ops
}


for step in range(1, STEPS + 1):

    t_val = step * DT

    # Exact Hamiltonian propagator
    U_exact = expm(
        -1j * H_mat * t_val
    )

    # Exact state
    psi_t = U_exact @ psi0

    # M_z
    mz_exact_H.append(
        expectation(
            psi_t,
            Mz_mat,
        )
    )

    # Energy
    energy_exact_H.append(
        expectation(
            psi_t,
            Energy_mat,
        )
    )

    # Pair correlations
    for key, matrix in pair_mats.items():

        correlations_exact_H[key].append(
            expectation(
                psi_t,
                matrix,
            )
        )


exact_runtime = (
    time.perf_counter()
    - t_start_exact
)


print(
    f"Exact-H trajectory generated: "
    f"{STEPS} points"
)

print(
    f"Exact-H runtime: "
    f"{exact_runtime:.6f} s"
)

print()


# ============================================================
# 9. LAYER 1b
#
# SEQUENTIAL FIXED-dt LIE-TROTTER REFERENCE
#
# Construct ONE Trotter step:
#
#       U_T(dt)
#
# Then repeat it:
#
#       U_T(dt)^1
#       U_T(dt)^2
#       ...
#       U_T(dt)^20
#
# This is the correct sequential 20-step trajectory.
# ============================================================

print("=" * 68)
print("LAYER 1b: IDEAL SEQUENTIAL TROTTER REFERENCE")
print("=" * 68)


# ------------------------------------------------------------
# Fixed first-order Lie-Trotter formula
# ------------------------------------------------------------

trotter_formula = LieTrotter(
    reps=1,
)


evolution_step = PauliEvolutionGate(
    H_op,
    time=DT,
    synthesis=trotter_formula,
)


# Explicitly synthesize the evolution gate.
# This avoids passing a high-level PauliEvolution instruction
# to Aer.
trotter_step = trotter_formula.synthesize(
    evolution_step
)


# ------------------------------------------------------------
# Safety check
# ------------------------------------------------------------

remaining_instruction_names = {
    instruction.operation.name
    for instruction in trotter_step.data
}


high_level_evolution_names = {
    "PauliEvolution",
    "pauli_evolution",
}


if remaining_instruction_names.intersection(
    high_level_evolution_names
):

    trotter_step = trotter_step.decompose()


remaining_instruction_names = {
    instruction.operation.name
    for instruction in trotter_step.data
}


if remaining_instruction_names.intersection(
    high_level_evolution_names
):

    raise RuntimeError(
        "Trotter synthesis still contains "
        "a PauliEvolution instruction."
    )


print(
    f"Single Trotter-step depth : "
    f"{trotter_step.depth()}"
)

print(
    f"Single Trotter-step size  : "
    f"{trotter_step.size()}"
)

print()


# ============================================================
# 10. BUILD COMPLETE SEQUENTIAL TRAJECTORY
#
# A single circuit is used.
#
# After every fixed-dt Trotter step, a uniquely labelled
# statevector is saved.
# ============================================================

qc_trotter = QuantumCircuit(
    NQ
)


for step in range(
    1,
    STEPS + 1
):

    qc_trotter.compose(
        trotter_step,
        inplace=True,
    )

    qc_trotter.save_statevector(
        label=f"sv_{step:02d}"
    )


print(
    f"Complete Trotter circuit depth : "
    f"{qc_trotter.depth()}"
)

print(
    f"Complete Trotter circuit size  : "
    f"{qc_trotter.size()}"
)

print()


# ============================================================
# 11. EXECUTE COMPLETE TROTTER TRAJECTORY ON GPU
# ============================================================

print("=" * 68)
print("EXECUTING IDEAL TROTTER TRAJECTORY ON GPU")
print("=" * 68)

t_start_gpu = time.perf_counter()

result = sim_gpu.run(
    qc_trotter
).result()

gpu_runtime = (
    time.perf_counter()
    - t_start_gpu
)

print(
    f"GPU execution completed in "
    f"{gpu_runtime:.6f} s"
)

print()


# ============================================================
# 12. EXTRACT TROTTER OBSERVABLE TRAJECTORIES
# ============================================================

mz_ideal_trotter = []
energy_ideal_trotter = []

correlations_ideal_trotter = {
    key: []
    for key in pair_ops
}

norm_errors = []


for step in range(
    1,
    STEPS + 1
):

    label = f"sv_{step:02d}"

    sv = np.asarray(
        result.data(0)[label]
    )

    # --------------------------------------------------------
    # State normalization check
    # --------------------------------------------------------

    norm = np.vdot(
        sv,
        sv,
    ).real

    norm_errors.append(
        abs(norm - 1.0)
    )

    # --------------------------------------------------------
    # M_z
    # --------------------------------------------------------

    mz_ideal_trotter.append(
        expectation(
            sv,
            Mz_mat,
        )
    )

    # --------------------------------------------------------
    # Energy
    # --------------------------------------------------------

    energy_ideal_trotter.append(
        expectation(
            sv,
            Energy_mat,
        )
    )

    # --------------------------------------------------------
    # Correlations
    # --------------------------------------------------------

    for key, matrix in pair_mats.items():

        correlations_ideal_trotter[key].append(
            expectation(
                sv,
                matrix,
            )
        )


# ============================================================
# 13. NUMERICAL VALIDATION
#
# Compare ideal-Trotter against exact-H.
#
# This measures algorithmic Trotterization error,
# not hardware error.
# ============================================================

print("=" * 68)
print("REFERENCE-LEVEL VALIDATION")
print("=" * 68)


rmse_mz = rmse(
    mz_exact_H,
    mz_ideal_trotter,
)


rmse_energy = rmse(
    energy_exact_H,
    energy_ideal_trotter,
)


rmse_correlations_by_pair = {}

for key in pair_ops:

    rmse_correlations_by_pair[key] = rmse(
        correlations_exact_H[key],
        correlations_ideal_trotter[key],
    )


# Aggregate C_ij RMSE over all pairs and time points.

all_corr_exact = np.concatenate(
    [
        np.asarray(
            correlations_exact_H[key],
            dtype=float,
        )
        for key in pair_ops
    ]
)


all_corr_trotter = np.concatenate(
    [
        np.asarray(
            correlations_ideal_trotter[key],
            dtype=float,
        )
        for key in pair_ops
    ]
)


rmse_correlations_all = rmse(
    all_corr_exact,
    all_corr_trotter,
)


max_norm_error = max(
    norm_errors
)


print(
    f"M_z Trotter RMSE              : "
    f"{rmse_mz:.10f}"
)

print(
    f"Energy Trotter RMSE           : "
    f"{rmse_energy:.10f}"
)

print(
    f"C_ij Trotter RMSE (all pairs) : "
    f"{rmse_correlations_all:.10f}"
)

print(
    f"Maximum norm error            : "
    f"{max_norm_error:.3e}"
)

print()


# ============================================================
# 14. PREPARE JSON SERIALIZATION
# ============================================================

reference_data = {

    "metadata": {

        "phase":
            "A",

        "description":
            "Local ideal reference generation",

        "n_qubits":
            NQ,

        "hamiltonian":
            "H = J*sum_i Z_i Z_(i+1) "
            "+ HX*sum_i X_i "
            "+ HZ*sum_i Z_i",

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
            STEPS * DT,

        "initial_state":
            "|0000>",

        "exact_reference":
            "U(t)=exp(-iHt) "
            "computed with scipy.linalg.expm",

        "ideal_trotter_reference":
            "Sequential fixed-dt "
            "first-order Lie-Trotter",

        "trotter_formula":
            "LieTrotter",

        "trotter_repetitions_per_step":
            1,

        "observable_energy":
            "E(t)=<H>",

        "observable_magnetization":
            "M_z(t)=(1/N)sum_i <Z_i>",

        "observable_correlations":
            "C_ij(t)=<Z_i Z_j>, all unique i<j",

        "simulation_method":
            "statevector",

        "simulation_device":
            "GPU",

        "python_version":
            sys.version.split()[0],

        "qiskit_version":
            qiskit.__version__,

        "qiskit_aer_version":
            qiskit_aer.__version__,

        "platform":
            platform.platform(),

    },


    "trajectory": {

        "step":
            list(
                range(
                    1,
                    STEPS + 1,
                )
            ),

        "time":
            [
                step * DT
                for step in range(
                    1,
                    STEPS + 1,
                )
            ],

        "mz_exact_H":
            mz_exact_H,

        "mz_ideal_trotter":
            mz_ideal_trotter,

        "energy_exact_H":
            energy_exact_H,

        "energy_ideal_trotter":
            energy_ideal_trotter,

        "correlations_exact_H":
            correlations_exact_H,

        "correlations_ideal_trotter":
            correlations_ideal_trotter,

    },


    "metrics": {

        "rmse_mz_ideal_trotter_vs_exact_H":
            rmse_mz,

        "rmse_energy_ideal_trotter_vs_exact_H":
            rmse_energy,

        "rmse_correlations_by_pair_ideal_trotter_vs_exact_H":
            rmse_correlations_by_pair,

        "rmse_correlations_all_pairs_ideal_trotter_vs_exact_H":
            rmse_correlations_all,

        "max_statevector_norm_error":
            max_norm_error,

        "exact_reference_runtime_seconds":
            exact_runtime,

        "gpu_trotter_runtime_seconds":
            gpu_runtime,

    },

}


# ============================================================
# 15. SAVE REFERENCE FILE
# ============================================================

OUTPUT_FILE = (
    "phase_a_ideal_references.json"
)


with open(
    OUTPUT_FILE,
    "w",
    encoding="utf-8",
) as f:

    json.dump(
        reference_data,
        f,
        indent=2,
    )


# ============================================================
# 16. FINAL SUMMARY
# ============================================================

print("=" * 68)
print("PHASE A COMPLETE")
print("=" * 68)

print(
    f"Exact-H trajectory points       : {STEPS}"
)

print(
    f"Ideal-Trotter trajectory points : {STEPS}"
)

print(
    f"M_z RMSE                        : "
    f"{rmse_mz:.10f}"
)

print(
    f"Energy RMSE                     : "
    f"{rmse_energy:.10f}"
)

print(
    f"C_ij RMSE (all pairs)           : "
    f"{rmse_correlations_all:.10f}"
)

print(
    f"Maximum norm error              : "
    f"{max_norm_error:.3e}"
)

print(
    f"Exact-H runtime (CPU)           : "
    f"{exact_runtime:.6f} s"
)

print(
    f"Ideal-Trotter runtime (GPU)     : "
    f"{gpu_runtime:.6f} s"
)

print(
    f"Output file                     : "
    f"{OUTPUT_FILE}"
)

print("=" * 68)
