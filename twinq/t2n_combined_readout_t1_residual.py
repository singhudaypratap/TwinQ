#!/usr/bin/env python3
"""
T2n combined readout + lumped-T1 residual analysis.

Purpose
-------
Quantify, offline and without a QPU submission:

1. measured hardware-vs-ideal error;
2. forward-predicted independent readout assignment contribution;
3. forward-predicted effect after a lumped amplitude-damping/T1 exposure model;
4. residual after subtracting those two modeled contributions.

IMPORTANT
---------
The T1 model is deliberately a lumped end-of-circuit exposure model. It is NOT a
pulse-by-pulse master-equation simulation. Therefore the residual is interpreted
as "unexplained by this simple readout + lumped-T1 model", not as a uniquely
identified physical mechanism.

Readout model
-------------
For each measured Pauli expectation on support S, independent assignment errors
are modeled through the affine bit-value map:

    m'_i = c_i m_i + b_i
    c_i = 1 - p01_i - p10_i
    b_i = p10_i - p01_i

For single-qubit Pauli P_i:
    <P_i>' = c_i <P_i> + b_i

For ZZ_ij:
    <Z_i Z_j>' =
        c_i c_j <Z_i Z_j>
        + b_i c_j <Z_j>
        + b_j c_i <Z_i>
        + b_i b_j

The same forward assignment model is used for X/Y as a basis-rotated Pauli
measurement. This is an independent-assignment approximation; correlated
multi-qubit readout crosstalk is not modeled.

T1 model
--------
For each qubit q, use the total scheduled exposure time reconstructed from the
QPY plus contemporaneous calibrated gate lengths:

    gamma_q = 1 - exp(-T_exposure_q / T1_q)

and apply the amplitude-damping channel to the ideal conditioned state before
the readout model.

Outputs
-------
<base>_combined_residual/
    condition_summary.csv
    term_summary.csv
    step4_summary.csv
    all_rows.csv
    audit.json
"""

import csv
import importlib.util
import json
import math
from pathlib import Path

import numpy as np
from qiskit import qpy
from qiskit.quantum_info import SparsePauliOp, Statevector, DensityMatrix, Kraus


PREFIX = "hardware_t2n_rep05_ibm_fez_2048shots_mechdiag_v3"
JOB_ID = "daqok4qkqcdc73ab2080"

QPY_FILE = Path(PREFIX + "_circuits.qpy")
RAW_FILE = Path(PREFIX + f"_job_{JOB_ID}_raw_recovered.json")
REF_FILE = Path(PREFIX + "_conditioned_ideal_reference.json")
CAL_FILE = Path(PREFIX + "_calibration_snapshot.json")
V3_FILE = Path("hardware_t2n_mechanism_diag_v3.py")
DRIVER_FILE = Path("hardware_rq1_rq2_fractional_v2.py")

OUTDIR = Path(PREFIX + "_combined_residual")

# Validated observable order from the experiment.
OBS_NAMES = [
    "X0", "X1", "X2", "X3",
    "Y0", "Y1", "Y2", "Y3",
    "Z0", "Z1", "Z2", "Z3",
    "ZZ01", "ZZ12", "ZZ23", "ZZ02", "ZZ13", "ZZ03",
]

def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load {path}")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod

def pearson(x, y):
    x = np.asarray(x, dtype=float)
    y = np.asarray(y, dtype=float)
    if len(x) < 2 or np.std(x) == 0 or np.std(y) == 0:
        return float("nan")
    return float(np.corrcoef(x, y)[0, 1])

def rmse(a, b):
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    return float(np.sqrt(np.mean((a - b) ** 2)))

def csv_write(path, rows, fieldnames):
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)

def load_calibration():
    cal = json.loads(CAL_FILE.read_text())
    props = cal["properties"]

    t1 = {}
    readout = {}
    gate_lengths_ns = {}

    for q in range(4):
        vals = {
            x["name"]: x["value"]
            for x in props["qubits"][q]
            if isinstance(x, dict) and "name" in x and "value" in x
        }

        t1[q] = float(vals["T1"])

        p01 = float(vals["prob_meas0_prep1"])
        p10 = float(vals["prob_meas1_prep0"])

        readout[q] = {
            "p01": p01,
            "p10": p10,
            "c": 1.0 - p01 - p10,
            "b": p10 - p01,
        }

    for g in props["gates"]:
        gate = g.get("gate")
        qubits = tuple(g.get("qubits", []))
        if not gate or not qubits:
            continue

        for p in g.get("parameters", []):
            if p.get("name") == "gate_length":
                gate_lengths_ns[(gate, qubits)] = float(p["value"])

    return cal, t1, readout, gate_lengths_ns

def q0like_total_exposure_us(circuit, gate_lengths_ns, num_qubits=4):
    """
    Reconstruct per-qubit sequential exposure time from QPY operations.

    Delays contribute their explicit duration.
    RZ and barriers are treated as zero physical-duration operations.
    RX/RZZ/etc. use contemporaneous backend gate_length calibration.
    """
    exposure_ns = [0.0] * num_qubits
    unknown = []

    for inst in circuit.data:
        op = inst.operation
        name = op.name
        qindices = tuple(circuit.find_bit(q).index for q in inst.qubits)

        if not qindices:
            continue

        if name == "barrier":
            continue

        if name == "delay":
            dur = float(op.params[0]) * 4.0  # dt = 4 ns
            for q in qindices:
                if q < num_qubits:
                    exposure_ns[q] += dur
            continue

        if name == "rz":
            # Virtual frame update; no physical pulse duration.
            continue

        key = (name, qindices)
        if key in gate_lengths_ns:
            dur = gate_lengths_ns[key]
            for q in qindices:
                if q < num_qubits:
                    exposure_ns[q] += dur
            continue

        unknown.append((name, qindices))

    if unknown:
        raise RuntimeError(
            f"{circuit.name}: unknown physical gate durations: {unknown[:10]}"
        )

    return [x / 1000.0 for x in exposure_ns]  # microseconds

def pauli_label_for(name):
    n = 4

    # Two-qubit ZZ observables must be checked BEFORE single-qubit Z*
    # because ZZ01 also starts with the character "Z".
    if name.startswith("ZZ") and len(name) == 4:
        i = int(name[2])
        j = int(name[3])

        chars = ["I"] * n
        chars[n - 1 - i] = "Z"
        chars[n - 1 - j] = "Z"
        return "".join(chars)

    # Single-qubit X/Y/Z observables.
    if len(name) == 2 and name[0] in "XYZ" and name[1].isdigit():
        axis = name[0]
        q = int(name[1])

        chars = ["I"] * n
        chars[n - 1 - q] = axis
        return "".join(chars)

    raise ValueError(f"Unsupported observable name: {name}")

def observable_from_name(name):
    return SparsePauliOp.from_list([(pauli_label_for(name), 1.0)])

def apply_amplitude_damping(rho, exposures_us, t1_us):
    for q in range(4):
        gamma = 1.0 - math.exp(-exposures_us[q] / t1_us[q])

        k0 = np.array(
            [[1.0, 0.0],
             [0.0, math.sqrt(max(0.0, 1.0 - gamma))]],
            dtype=complex
        )
        k1 = np.array(
            [[0.0, math.sqrt(max(0.0, gamma))],
             [0.0, 0.0]],
            dtype=complex
        )

        rho = rho.evolve(Kraus([k0, k1]), qargs=[q])

    return rho

def expectation_map(state_or_rho, observables):
    out = {}
    for name, obs in observables.items():
        out[name] = float(np.real(state_or_rho.expectation_value(obs)))
    return out

def readout_forward(values, cal):
    """
    Forward independent assignment model.

    For single Pauli:
        P_obs = c_i P_true + b_i

    For ZZ:
        ZZ_obs = c_i c_j ZZ + b_i c_j Z_j + b_j c_i Z_i + b_i b_j
    """
    out = {}

    for name in OBS_NAMES:
        if name[0] in "XYZ" and len(name) == 2:
            q = int(name[1])
            c = cal[q]["c"]
            b = cal[q]["b"]
            out[name] = c * values[name] + b

        elif name.startswith("ZZ"):
            i = int(name[2])
            j = int(name[3])

            ci = cal[i]["c"]
            cj = cal[j]["c"]
            bi = cal[i]["b"]
            bj = cal[j]["b"]

            out[name] = (
                ci * cj * values[name]
                + bi * cj * values[f"Z{j}"]
                + bj * ci * values[f"Z{i}"]
                + bi * bj
            )

        else:
            raise RuntimeError(f"Unsupported observable: {name}")

    return out

# -------------------------------------------------------------------
# Main
# -------------------------------------------------------------------
def main():

    if not QPY_FILE.exists():
        raise FileNotFoundError(QPY_FILE)
    if not RAW_FILE.exists():
        raise FileNotFoundError(RAW_FILE)
    if not REF_FILE.exists():
        raise FileNotFoundError(REF_FILE)
    if not CAL_FILE.exists():
        raise FileNotFoundError(CAL_FILE)

    v3 = load_module(V3_FILE, "t2n_v3")
    driver = load_module(DRIVER_FILE, "t2n_driver")

    with open(QPY_FILE, "rb") as f:
        circuits = list(qpy.load(f))

    raw = json.loads(RAW_FILE.read_text())
    refs = json.loads(REF_FILE.read_text())
    cal_snapshot, t1_us, ro, gate_lengths = load_calibration()

    if len(circuits) != 80:
        raise RuntimeError(f"Expected 80 circuits, got {len(circuits)}")
    if len(raw["results"]) != 80:
        raise RuntimeError(f"Expected 80 results, got {len(raw['results'])}")

    observables = {
        name: observable_from_name(name)
        for name in OBS_NAMES
    }

    # Build exact ideal logical step for each condition.
    step_circuit = driver.build_trotter_step()
    conditions = v3.condition_list(v3.DEFAULT_OFFSET_DELTA)

    condition_steps = {}
    for cond in conditions:
        method = str(cond["method"])
        delta = float(cond["delta"])
        key = v3.condition_key(method, delta)

        logical_step = v3.build_condition_logical_step(
            driver,
            step_circuit,
            method,
            delta,
        )

        state = Statevector.from_label("0" * v3.NQ)
        condition_steps[key] = {}

        for step in range(1, v3.NSTEPS + 1):
            state = state.evolve(logical_step)

            if step in v3.SAMPLE_STEPS:
                condition_steps[key][step] = state

    rows = []

    for idx, (circuit, result) in enumerate(zip(circuits, raw["results"])):

        md = circuit.metadata or {}
        method = str(md["method"])
        delta = float(md["delta"])
        step = int(md["step"])
        time = float(md["time"])

        cond_key = v3.condition_key(method, delta)

        hw = {
            name: float(result["evs"][k])
            for k, name in enumerate(OBS_NAMES)
        }

        ideal_state = condition_steps[cond_key][step]

        ideal = expectation_map(ideal_state, observables)

        # Readout-only forward model.
        ro_only = readout_forward(ideal, ro)

        # Reconstruct total exposure for each qubit.
        exposure = q0like_total_exposure_us(
            circuit,
            gate_lengths,
            num_qubits=4
        )

        # Lumped T1 model.
        rho = DensityMatrix(ideal_state)
        rho_t1 = apply_amplitude_damping(rho, exposure, t1_us)

        t1_values = expectation_map(rho_t1, observables)
        ro_t1 = readout_forward(t1_values, ro)

        for name in OBS_NAMES:
            rows.append({
                "pub": idx,
                "condition": cond_key,
                "method": method,
                "delta": delta,
                "step": step,
                "time": time,
                "observable": name,
                "hardware": hw[name],
                "ideal": ideal[name],
                "readout_only": ro_only[name],
                "t1_lumped": t1_values[name],
                "readout_plus_t1": ro_t1[name],
                "residual_after_readout": hw[name] - ro_only[name],
                "residual_after_readout_t1": hw[name] - ro_t1[name],
                "q0_exposure_us": exposure[0],
                "q1_exposure_us": exposure[1],
                "q2_exposure_us": exposure[2],
                "q3_exposure_us": exposure[3],
                "gamma_q0": 1.0 - math.exp(-exposure[0] / t1_us[0]),
                "gamma_q1": 1.0 - math.exp(-exposure[1] / t1_us[1]),
                "gamma_q2": 1.0 - math.exp(-exposure[2] / t1_us[2]),
                "gamma_q3": 1.0 - math.exp(-exposure[3] / t1_us[3]),
            })

    OUTDIR.mkdir(exist_ok=True)

    # ---------------------------------------------------------------
    # Condition summary
    # ---------------------------------------------------------------
    condition_summary = []

    for cond in sorted({r["condition"] for r in rows}):

        for sector, names in {
            "Z": ["Z0","Z1","Z2","Z3"],
            "ZZ_NN": ["ZZ01","ZZ12","ZZ23"],
            "ZZ_nonNN": ["ZZ02","ZZ13","ZZ03"],
        }.items():

            rr = [
                r for r in rows
                if r["condition"] == cond
                and r["observable"] in names
            ]

            hw = [r["hardware"] for r in rr]
            ideal = [r["ideal"] for r in rr]
            ro_pred = [r["readout_only"] for r in rr]
            rt_pred = [r["readout_plus_t1"] for r in rr]

            condition_summary.append({
                "condition": cond,
                "sector": sector,
                "hardware_vs_ideal_RMSE": rmse(hw, ideal),
                "hardware_vs_readout_RMSE": rmse(hw, ro_pred),
                "hardware_vs_readout_T1_RMSE": rmse(hw, rt_pred),
                "readout_model_shift_RMSE": rmse(ro_pred, ideal),
                "T1_model_shift_RMSE": rmse(rt_pred, ro_pred),
                "mean_residual_after_readout": float(np.mean(np.array(hw)-np.array(ro_pred))),
                "mean_residual_after_readout_T1": float(np.mean(np.array(hw)-np.array(rt_pred))),
            })

    # ---------------------------------------------------------------
    # Term summary
    # ---------------------------------------------------------------
    term_summary = []

    for cond in sorted({r["condition"] for r in rows}):
        for name in OBS_NAMES:

            rr = [
                r for r in rows
                if r["condition"] == cond
                and r["observable"] == name
            ]

            hw = np.array([r["hardware"] for r in rr])
            ideal = np.array([r["ideal"] for r in rr])
            ro_pred = np.array([r["readout_only"] for r in rr])
            rt_pred = np.array([r["readout_plus_t1"] for r in rr])

            term_summary.append({
                "condition": cond,
                "observable": name,
                "hardware_vs_ideal_RMSE": rmse(hw, ideal),
                "hardware_vs_readout_RMSE": rmse(hw, ro_pred),
                "hardware_vs_readout_T1_RMSE": rmse(hw, rt_pred),
                "readout_shift_RMSE": rmse(ro_pred, ideal),
                "combined_model_shift_RMSE": rmse(rt_pred, ideal),
                "bias_hardware_ideal": float(np.mean(hw - ideal)),
                "bias_hardware_readout": float(np.mean(hw - ro_pred)),
                "bias_hardware_readout_T1": float(np.mean(hw - rt_pred)),
                "corr_hardware_ideal": pearson(hw, ideal),
                "corr_hardware_readout_T1": pearson(hw, rt_pred),
            })

    # ---------------------------------------------------------------
    # Step-4 focus
    # ---------------------------------------------------------------
    step4 = [
        r for r in rows
        if r["step"] == 4
        and r["observable"] in {
            "Z0","Z1","Z2","Z3",
            "ZZ01","ZZ12","ZZ23","ZZ02","ZZ13","ZZ03"
        }
    ]

    step4_summary = []
    for r in step4:
        step4_summary.append({
            "condition": r["condition"],
            "observable": r["observable"],
            "hardware": r["hardware"],
            "ideal": r["ideal"],
            "readout_only": r["readout_only"],
            "readout_plus_t1": r["readout_plus_t1"],
            "residual_after_readout": r["residual_after_readout"],
            "residual_after_readout_t1": r["residual_after_readout_t1"],
            "q0_exposure_us": r["q0_exposure_us"],
            "q1_exposure_us": r["q1_exposure_us"],
            "q2_exposure_us": r["q2_exposure_us"],
            "q3_exposure_us": r["q3_exposure_us"],
        })

    # ---------------------------------------------------------------
    # Audit
    # ---------------------------------------------------------------
    audit = {
        "job_id": JOB_ID,
        "circuits": len(circuits),
        "observables_per_circuit": len(OBS_NAMES),
        "total_expectations": len(circuits) * len(OBS_NAMES),
        "model": {
            "readout": "independent single-qubit assignment model",
            "readout_crosstalk": "not modeled",
            "t1": "lumped amplitude-damping exposure model",
            "t1_not": "not a pulse-by-pulse master-equation simulation",
            "t2": "not included in this T1-focused residual calculation",
        },
        "calibration": {
            "backend": cal_snapshot.get("backend"),
            "captured_utc": cal_snapshot.get("captured_utc"),
            "properties_last_update_date": cal_snapshot.get(
                "properties_last_update_date"
            ),
            "T1_us": t1_us,
            "readout": ro,
        },
        "condition_count": len(set(r["condition"] for r in rows)),
        "row_count": len(rows),
        "qpu_submission": "NONE",
    }

    # ---------------------------------------------------------------
    # Write files
    # ---------------------------------------------------------------
    csv_write(
        OUTDIR / "all_rows.csv",
        rows,
        list(rows[0].keys())
    )

    csv_write(
        OUTDIR / "condition_summary.csv",
        condition_summary,
        list(condition_summary[0].keys())
    )

    csv_write(
        OUTDIR / "term_summary.csv",
        term_summary,
        list(term_summary[0].keys())
    )

    csv_write(
        OUTDIR / "step4_summary.csv",
        step4_summary,
        list(step4_summary[0].keys())
    )

    (OUTDIR / "audit.json").write_text(
        json.dumps(audit, indent=2)
    )

    # ---------------------------------------------------------------
    # Terminal report
    # ---------------------------------------------------------------
    print("=" * 110)
    print("T2n COMBINED READOUT + LUMPED-T1 RESIDUAL ANALYSIS")
    print("=" * 110)
    print("JOB       :", JOB_ID)
    print("CIRCUITS  :", len(circuits))
    print("OBS/CIRC  :", len(OBS_NAMES))
    print("TOTAL EVS :", len(circuits) * len(OBS_NAMES))
    print("QPU       : NONE")
    print()

    print("QUBIT CALIBRATION")
    for q in range(4):
        print(
            f"q{q}: T1={t1_us[q]:.6f} us, "
            f"readout_error={ro[q]['p01'] + ro[q]['p10']:.9f} "
            f"(avg), c={ro[q]['c']:.9f}, b={ro[q]['b']:.9f}"
        )

    print()
    print("STEP 4: Z0 FOCUS")
    print(
        f"{'condition':28s}"
        f"{'exposure_q0':>14s}"
        f"{'HW':>10s}"
        f"{'ideal':>10s}"
        f"{'readout':>12s}"
        f"{'RO+T1':>12s}"
        f"{'resid_RO':>12s}"
        f"{'resid_RO+T1':>14s}"
    )

    for r in step4:
        if r["observable"] != "Z0":
            continue

        print(
            f"{r['condition']:28s}"
            f"{r['q0_exposure_us']:14.6f}"
            f"{r['hardware']:10.6f}"
            f"{r['ideal']:10.6f}"
            f"{r['readout_only']:12.6f}"
            f"{r['readout_plus_t1']:12.6f}"
            f"{r['residual_after_readout']:12.6f}"
            f"{r['residual_after_readout_t1']:14.6f}"
        )

    print()
    print("OUTPUT:", OUTDIR)
    print("  condition_summary.csv")
    print("  term_summary.csv")
    print("  step4_summary.csv")
    print("  all_rows.csv")
    print("  audit.json")

    print()
    print("ANALYSIS COMPLETE.")
    print("Interpret residuals as unexplained by the stated readout + lumped-T1 model;")
    print("do NOT interpret them as a unique ZZ or DD mechanism.")
    print("=" * 110)

if __name__ == "__main__":
    main()
