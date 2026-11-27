#!/usr/bin/env python3
"""
a17: identify the transpiler pass that rewrites the DD windows (offline).

Builds one 800-ns-style window per sequence (pulses R_phi(theta) = RZ(-phi) RX(theta) RZ(phi),
separated by delays), transpiles it with the Qiskit preset pass manager at optimization level 1
on the fake ibm_fez target (fractional RX added, as in the hardware drivers), and records every
pass that changes the gate list. Prints the executed RX angles for delta = 0 and 0.001.
Expected with Qiskit 2.5.0: only Optimize1qGatesDecomposition changes the windows; T4 at delta = 0
becomes four identical RX(pi) pulses, while at delta = 0.001 the twin signs are kept.
Run from the repository root:  python3 revision/analysis/a17_identify_rewrite_pass.py
"""
import numpy as np
from qiskit import QuantumCircuit
from qiskit.circuit import Parameter
from qiskit.circuit.library import RXGate
from qiskit.converters import dag_to_circuit
from qiskit.transpiler import InstructionProperties, generate_preset_pass_manager
import qiskit
import qiskit_ibm_runtime.fake_provider as fp

backend = fp.FakeFez()
target = backend.target
if "rx" not in target.operation_names:
    th = Parameter("theta")
    target.add_instruction(RXGate(th), {(q,): InstructionProperties(duration=24e-9, error=3e-4)
                                        for q in range(backend.num_qubits)})
SEQS = {"T4": [0, 0, np.pi, np.pi],
        "T8": [0, np.pi / 2, np.pi / 2, 0, np.pi, 3 * np.pi / 2, 3 * np.pi / 2, np.pi],
        "XY4": [0, np.pi / 2, 0, np.pi / 2]}


def window(phases, delta):
    qc = QuantumCircuit(1)
    qc.delay(100, 0, unit="dt")
    for ph in phases:
        qc.rz(-ph, 0); qc.rx((1 + delta) * np.pi, 0); qc.rz(ph, 0)
        qc.delay(200, 0, unit="dt")
    return qc


def gates(c):
    return [(i.operation.name, tuple(round(float(p), 4) for p in i.operation.params))
            for i in c.data if i.operation.name != "delay"]


print(f"Qiskit {qiskit.__version__}, target {backend.name}, optimization level 1")
for name, ph in SEQS.items():
    for delta in (0.0, 0.001):
        qc = window(ph, delta)
        pm = generate_preset_pass_manager(optimization_level=1, target=target, initial_layout=[0],
                                          seed_transpiler=12345)
        changed, prev = [], [gates(qc)]

        def cb(pass_, dag, time, property_set, count):
            g = gates(dag_to_circuit(dag))
            if g != prev[0]:
                changed.append(type(pass_).__name__)
                prev[0] = g

        out = pm.run(qc, callback=cb)
        rx = [p[0] for n, p in gates(out) if n == "rx"]
        print(f"{name:3s} delta={delta:<6} RX angles {rx}  changed by {sorted(set(changed))}")
