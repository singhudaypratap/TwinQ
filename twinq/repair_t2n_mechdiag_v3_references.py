#!/usr/bin/env python3

import importlib.util
import json
from pathlib import Path
import numpy as np
from qiskit.quantum_info import SparsePauliOp, Statevector

V3 = Path("hardware_t2n_mechanism_diag_v3.py").resolve()
DRIVER = Path("hardware_rq1_rq2_fractional_v2.py").resolve()

def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load {path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

v3 = load_module(V3, "t2n_mechdiag_v3")
driver = load_module(DRIVER, "t2n_driver")

prefix = "hardware_t2n_rep05_ibm_fez_2048shots_mechdiag_v3"

labels, names = v3.observable_catalog(driver)

observables = [
    SparsePauliOp.from_list([(lab, 1.0)])
    for lab in labels
]

if len(observables) != 18:
    raise RuntimeError(f"Expected 18 observables, got {len(observables)}")

def get_observables(state):
    vals = [
        float(np.real(state.expectation_value(obs)))
        for obs in observables
    ]
    return dict(zip(names, vals))

# Target ideal reference
step_circuit = driver.build_trotter_step()

state = Statevector.from_label("0" * v3.NQ)
target = {}

for step in range(1, v3.NSTEPS + 1):
    state = state.evolve(step_circuit)

    if step in v3.SAMPLE_STEPS:
        target[str(step)] = {
            "step": int(step),
            "time": float(step * v3.DT),
            "observables": get_observables(state),
        }

# Conditioned ideal references
conditions = v3.condition_list(v3.DEFAULT_OFFSET_DELTA)
conditioned = {}

for cond in conditions:
    method = cond["method"]
    delta = float(cond["delta"])
    key = v3.condition_key(method, delta)

    logical_step = v3.build_condition_logical_step(
        driver,
        step_circuit,
        method,
        delta,
    )

    state = Statevector.from_label("0" * v3.NQ)
    conditioned[key] = {}

    for step in range(1, v3.NSTEPS + 1):
        state = state.evolve(logical_step)

        if step in v3.SAMPLE_STEPS:
            conditioned[key][str(step)] = {
                "step": int(step),
                "time": float(step * v3.DT),
                "observables": get_observables(state),
            }

# Validation
expected_steps = {str(x) for x in v3.SAMPLE_STEPS}

if set(target.keys()) != expected_steps:
    raise RuntimeError("Target sampled-step mismatch.")

if len(conditioned) != 8:
    raise RuntimeError(
        f"Expected 8 conditioned references, got {len(conditioned)}"
    )

for key, steps in conditioned.items():
    if set(steps.keys()) != expected_steps:
        raise RuntimeError(f"{key}: sampled-step mismatch")

    for step, row in steps.items():
        if len(row["observables"]) != 18:
            raise RuntimeError(
                f"{key}, step {step}: expected 18 observables"
            )

target_file = Path(prefix + "_target_ideal_reference.json")
conditioned_file = Path(prefix + "_conditioned_ideal_reference.json")

target_file.write_text(json.dumps(target, indent=2))
conditioned_file.write_text(json.dumps(conditioned, indent=2))

print("=" * 72)
print("T2n MECHANISM IDEAL REFERENCE REPAIR")
print("=" * 72)
print("QPU submission : NONE")
print("Target points  :", len(target))
print("Conditions     :", len(conditioned))
print("Observables    : 18")
print()
print("Target reference      :", target_file)
print("Conditioned reference :", conditioned_file)
print()
print("REPAIR SUCCESS")
