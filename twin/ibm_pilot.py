#!/usr/bin/env python3

import os
import json

from dotenv import load_dotenv

from qiskit import QuantumCircuit
from qiskit.circuit.library import PauliEvolutionGate
from qiskit.quantum_info import SparsePauliOp
from qiskit.transpiler import generate_preset_pass_manager

from qiskit_ibm_runtime import (
    QiskitRuntimeService,
    EstimatorV2 as Estimator,
)


# ============================================================
# 1. PROJECT-LOCAL ACCOUNT 2 CONFIGURATION
# ============================================================

PROJECT_DIR = os.path.dirname(os.path.abspath(__file__))
ENV_FILE = os.path.join(PROJECT_DIR, ".env")

if not os.path.exists(ENV_FILE):
    raise FileNotFoundError(
        f"Project .env file not found: {ENV_FILE}"
    )

load_dotenv(ENV_FILE)

IBM_TOKEN = os.environ.get("IBM_QUANTUM_TOKEN")
IBM_INSTANCE = os.environ.get("IBM_QUANTUM_INSTANCE")

if not IBM_TOKEN:
    raise RuntimeError(
        "IBM_QUANTUM_TOKEN is missing from ~/uday/twin/.env"
    )

if not IBM_INSTANCE:
    raise RuntimeError(
        "IBM_QUANTUM_INSTANCE is missing from ~/uday/twin/.env"
    )


# ============================================================
# 2. CONNECT TO ACCOUNT 2
# ============================================================
#
# IMPORTANT:
# We intentionally DO NOT call save_account().
#
# Therefore the saved credentials for Account 1 remain
# untouched and existing applications continue using Account 1.
#
# This project explicitly supplies Account 2's token.
# ============================================================

service = QiskitRuntimeService(
    channel="ibm_quantum_platform",
    token=IBM_TOKEN,
    instance=IBM_INSTANCE,
)


# ============================================================
# 3. SELECT IBM HERON BACKEND
# ============================================================

BACKEND_NAME = "ibm_fez"

backend = service.backend(BACKEND_NAME)

print()
print("==============================================")
print("IBM QUANTUM ACCOUNT 2")
print("==============================================")
print("Instance:", IBM_INSTANCE)
print("Backend:", backend.name)
print("Num qubits:", backend.num_qubits)
print()


# ============================================================
# 4. EXPERIMENT PARAMETERS
# ============================================================

N_QUBITS = 4
N_PILOT_CIRCUITS = 5
SHOTS = 1024

J = 0.50
H_X = 0.80
H_Z = 0.20

DT = 0.10


# ============================================================
# 5. BUILD TRANSVERSE-FIELD ISING HAMILTONIAN
# ============================================================

def build_ising_hamiltonian(n_qubits, J, h_x, h_z):
    """
    H = J * sum_i Z_i Z_{i+1}
        + h_x * sum_i X_i
        + h_z * sum_i Z_i
    """

    terms = []

    # --------------------------------------------------------
    # ZZ interactions
    # --------------------------------------------------------

    for i in range(n_qubits - 1):

        label = ["I"] * n_qubits

        label[n_qubits - 1 - i] = "Z"
        label[n_qubits - 1 - (i + 1)] = "Z"

        terms.append(
            ("".join(label), J)
        )

    # --------------------------------------------------------
    # X field
    # --------------------------------------------------------

    for i in range(n_qubits):

        label = ["I"] * n_qubits
        label[n_qubits - 1 - i] = "X"

        terms.append(
            ("".join(label), h_x)
        )

    # --------------------------------------------------------
    # Z field
    # --------------------------------------------------------

    for i in range(n_qubits):

        label = ["I"] * n_qubits
        label[n_qubits - 1 - i] = "Z"

        terms.append(
            ("".join(label), h_z)
        )

    return SparsePauliOp.from_list(terms)


H = build_ising_hamiltonian(
    N_QUBITS,
    J,
    H_X,
    H_Z,
)


# ============================================================
# 6. BUILD PILOT CIRCUITS
# ============================================================

circuits = []

for step in range(1, N_PILOT_CIRCUITS + 1):

    t = step * DT

    qc = QuantumCircuit(N_QUBITS)

    # Initial |++++> state
    for q in range(N_QUBITS):
        qc.h(q)

    # Hamiltonian evolution
    evolution = PauliEvolutionGate(
        H,
        time=t,
    )

    qc.append(
        evolution,
        range(N_QUBITS),
    )

    qc.measure_all()

    circuits.append(qc)


# ============================================================
# 7. TRANSPILATION
# ============================================================

pm = generate_preset_pass_manager(
    backend=backend,
    optimization_level=3,
)

isa_circuits = []

for i, circuit in enumerate(circuits):

    isa_circuit = pm.run(circuit)

    isa_circuits.append(isa_circuit)

    print(
        f"Pilot circuit {i + 1}: "
        f"depth={isa_circuit.depth()}, "
        f"size={isa_circuit.size()}"
    )


# ============================================================
# 8. DEFINE M_z OBSERVABLE
# ============================================================

mz_terms = []

for q in range(N_QUBITS):

    label = ["I"] * N_QUBITS

    label[N_QUBITS - 1 - q] = "Z"

    mz_terms.append(
        (
            "".join(label),
            1.0 / N_QUBITS,
        )
    )

mz_op = SparsePauliOp.from_list(mz_terms)


# ============================================================
# 9. MAP OBSERVABLES TO ISA CIRCUIT LAYOUT
# ============================================================

pubs = []

for circuit in isa_circuits:

    mapped_mz = mz_op.apply_layout(
        circuit.layout
    )

    pubs.append(
        (
            circuit,
            mapped_mz,
        )
    )


# ============================================================
# 10. CONFIGURE ESTIMATOR
# ============================================================

estimator = Estimator(
    mode=backend
)

estimator.options.default_shots = SHOTS

# ------------------------------------------------------------
# Raw baseline
# ------------------------------------------------------------

estimator.options.resilience_level = 0

# ------------------------------------------------------------
# Dynamical decoupling OFF
# ------------------------------------------------------------

estimator.options.dynamical_decoupling.enable = False

# ------------------------------------------------------------
# Gate twirling OFF
# ------------------------------------------------------------

estimator.options.twirling.enable_gates = False

# ------------------------------------------------------------
# Measurement twirling OFF
# ------------------------------------------------------------

estimator.options.twirling.enable_measure = False


print()
print("Estimator configuration:")
print("shots =", SHOTS)
print(
    "resilience_level =",
    estimator.options.resilience_level
)
print(
    "DD =",
    estimator.options.dynamical_decoupling.enable
)
print(
    "gate twirling =",
    estimator.options.twirling.enable_gates
)
print(
    "measurement twirling =",
    estimator.options.twirling.enable_measure
)
print()


# ============================================================
# 11. SUBMIT PILOT
# ============================================================

print("Submitting pilot...")

job = estimator.run(pubs)

print()
print("Pilot submitted.")
print("Job ID:", job.job_id())
print()
print("Waiting for completion...")


# ============================================================
# 12. WAIT FOR RESULT
# ============================================================

result = job.result()

print()
print("Pilot completed.")
print()


# ============================================================
# 13. READ RESULTS
# ============================================================

for i, pub_result in enumerate(result):

    try:
        mz_value = float(pub_result.data.evs)
    except Exception:
        mz_value = pub_result.data.evs

    print(
        f"Circuit {i + 1}: "
        f"M_z = {mz_value}"
    )

    print(
        f"Circuit {i + 1}: "
        f"shots = {SHOTS}"
    )


# ============================================================
# 14. RESOURCE ACCOUNTING
# ============================================================

print()
print("==============================================")
print("RESOURCE ACCOUNTING")
print("==============================================")

try:

    metrics = job.metrics()

    print("Full metrics:")

    print(
        json.dumps(
            metrics,
            indent=2,
            default=str,
        )
    )

    usage = metrics.get("usage", {})

    qpu_charge_time = usage.get(
        "qpu_charge_time_seconds"
    )

    if qpu_charge_time is not None:

        print()
        print(
            "Measured QPU charge time:",
            qpu_charge_time,
            "seconds",
        )

    else:

        print()
        print(
            "qpu_charge_time_seconds "
            "not found in metrics."
        )

except Exception as exc:

    print(
        "Could not retrieve job.metrics():",
        repr(exc),
    )


# ============================================================
# 15. JOB USAGE
# ============================================================

try:

    job_usage = job.usage()

    print(
        "job.usage():",
        job_usage,
    )

except Exception as exc:

    print(
        "Could not retrieve job.usage():",
        repr(exc),
    )


# ============================================================
# 16. FINAL STATUS
# ============================================================

print()
print("==============================================")
print("PILOT FINISHED SUCCESSFULLY")
print("==============================================")
print("Account: 2")
print("Instance:", IBM_INSTANCE)
print("Backend:", backend.name)
print("Qubits:", backend.num_qubits)
print("Shots per circuit:", SHOTS)
print("Circuits:", N_PILOT_CIRCUITS)
print("==============================================")
