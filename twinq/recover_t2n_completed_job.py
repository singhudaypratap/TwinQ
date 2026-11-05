#!/usr/bin/env python3
"""
Recover and post-process an already completed IBM Runtime T2n job.

This script DOES NOT submit anything to IBM.
It only:
  1. Fetches an existing completed job by ID.
  2. Loads the exact prepared QPY and ideal reference.
  3. Validates 80 PUB results with 3 observables each.
  4. Writes trajectory CSV + JSON + audit text.

Expected files:
  hardware_rq1_rq2_fractional_rep04_ibm_fez_2048shots_circuits.qpy
  hardware_rq1_rq2_fractional_rep04_ibm_fez_2048shots_ideal_reference.json
"""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from qiskit import qpy
from qiskit_ibm_runtime import QiskitRuntimeService


EXPECTED_CONDITIONS = 8
EXPECTED_TIMES = 10
EXPECTED_PUBS = EXPECTED_CONDITIONS * EXPECTED_TIMES


def load_json(path: Path):
    with path.open() as f:
        return json.load(f)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--job", required=True)
    parser.add_argument("--backend", default="ibm_fez")
    parser.add_argument("--replicate", default="04")
    parser.add_argument("--shots", type=int, default=2048)
    args = parser.parse_args()

    prefix = (
        f"hardware_rq1_rq2_fractional_rep{args.replicate}_"
        f"{args.backend}_{args.shots}shots"
    )

    qpy_file = Path(prefix + "_circuits.qpy")
    ref_file = Path(prefix + "_ideal_reference.json")
    out_csv = Path(prefix + "_results_recovered.csv")
    out_json = Path(prefix + "_results_recovered.json")
    out_audit = Path(prefix + "_recovery_audit.txt")

    for p in (qpy_file, ref_file):
        if not p.exists():
            raise FileNotFoundError(f"Missing required file: {p}")

    print("=" * 72)
    print("T2n COMPLETED-JOB RECOVERY")
    print("=" * 72)
    print("Job ID :", args.job)
    print("Backend:", args.backend)
    print("QPY   :", qpy_file)
    print("REF   :", ref_file)
    print()

    service = QiskitRuntimeService(
        channel="ibm_quantum_platform",
        instance="open-instance",
    )
    job = service.job(args.job)

    print("Remote status:", job.status())
    print("Remote backend:", job.backend())
    print("Remote error :", job.error_message())

    if str(job.status()) != "DONE":
        raise RuntimeError(
            f"Job is not DONE; recovery requires completed job. "
            f"Status={job.status()}"
        )

    with qpy_file.open("rb") as f:
        circuits = list(qpy.load(f))

    reference = load_json(ref_file)
    result = job.result()
    pub_results = list(result)

    print()
    print("Prepared circuits:", len(circuits))
    print("Returned PUBs    :", len(pub_results))
    print("Reference points :", len(reference))

    if len(circuits) != EXPECTED_PUBS:
        raise RuntimeError(
            f"Expected {EXPECTED_PUBS} prepared circuits, got {len(circuits)}"
        )

    if len(pub_results) != EXPECTED_PUBS:
        raise RuntimeError(
            f"Expected {EXPECTED_PUBS} returned PUBs, got {len(pub_results)}"
        )

    if len(reference) != EXPECTED_TIMES:
        raise RuntimeError(
            f"Expected {EXPECTED_TIMES} reference points, got {len(reference)}"
        )

    rows = []
    errors = []

    for pub_index, pub_result in enumerate(pub_results):
        circuit = circuits[pub_index]
        meta = dict(circuit.metadata or {})

        evs = np.asarray(pub_result.data.evs, dtype=float).reshape(-1)
        stds = np.asarray(pub_result.data.stds, dtype=float).reshape(-1)

        if len(evs) != 3:
            raise RuntimeError(
                f"PUB {pub_index}: expected 3 observables, got {len(evs)}"
            )
        if len(stds) != 3:
            raise RuntimeError(
                f"PUB {pub_index}: expected 3 standard errors, got {len(stds)}"
            )

        required = ("method", "delta", "step", "time")
        missing = [x for x in required if x not in meta]
        if missing:
            raise RuntimeError(
                f"PUB {pub_index}: missing metadata fields {missing}"
            )

        step = int(meta["step"])
        ref = reference[str(step)]

        energy_hw = float(evs[0])
        mz_hw = float(evs[1])
        cij_hw = float(evs[2])

        row = {
            "job_id": args.job,
            "backend": args.backend,
            "pub_index": int(pub_index),
            "method": str(meta["method"]),
            "delta": float(meta["delta"]),
            "rq": str(meta.get("rq", "")),
            "step": step,
            "time": float(meta["time"]),
            "energy_hw": energy_hw,
            "mz_hw": mz_hw,
            "cij_hw": cij_hw,
            "energy_stderr": float(stds[0]),
            "mz_stderr": float(stds[1]),
            "cij_stderr": float(stds[2]),
            "energy_ref": float(ref["energy"]),
            "mz_ref": float(ref["mz"]),
            "cij_ref": float(ref["cij"]),
            "energy_error": energy_hw - float(ref["energy"]),
            "mz_error": mz_hw - float(ref["mz"]),
            "cij_error": cij_hw - float(ref["cij"]),
            "transpiled_depth": meta.get("transpiled_depth"),
            "transpiled_size": meta.get("transpiled_size"),
        }
        rows.append(row)

    # Structural checks
    keys = {(r["method"], r["delta"]) for r in rows}
    expected_keys = {
        ("bare", 0.0),
        ("xy4", 0.0),
        ("t4", 0.0),
        ("t8", 0.0),
        ("t4", -0.2),
        ("t4", -0.1),
        ("t4", 0.1),
        ("t4", 0.2),
    }

    if keys != expected_keys:
        raise RuntimeError(
            f"Condition mismatch.\nExpected={expected_keys}\nGot={keys}"
        )

    counts = {}
    for r in rows:
        key = (r["method"], r["delta"])
        counts[key] = counts.get(key, 0) + 1

    bad_counts = {k: v for k, v in counts.items() if v != EXPECTED_TIMES}
    if bad_counts:
        raise RuntimeError(
            f"Each condition must have {EXPECTED_TIMES} time points: {bad_counts}"
        )

    steps_expected = list(range(4, 41, 4))
    for key in expected_keys:
        got_steps = [r["step"] for r in rows if (r["method"], r["delta"]) == key]
        if sorted(got_steps) != steps_expected:
            raise RuntimeError(
                f"{key}: unexpected steps {got_steps}"
            )

    # Condition summaries: RMSE is over the 10 time points for each scalar
    # observable as defined by the hardware Estimator result.
    summaries = []
    for key in sorted(keys, key=lambda x: (x[0], x[1])):
        method, delta = key
        group = [r for r in rows if (r["method"], r["delta"]) == key]

        def rmse(field):
            x = np.asarray([r[field] for r in group], dtype=float)
            return float(np.sqrt(np.mean(x**2)))

        summaries.append({
            "method": method,
            "delta": float(delta),
            "n_points": len(group),
            "rmse_energy": rmse("energy_error"),
            "rmse_mz": rmse("mz_error"),
            "rmse_cij": rmse("cij_error"),
        })

    provider_usage = {}
    try:
        provider_usage["job_usage"] = job.usage()
    except Exception as exc:
        provider_usage["job_usage_error"] = repr(exc)

    try:
        provider_usage["job_metrics"] = job.metrics()
    except Exception as exc:
        provider_usage["job_metrics_error"] = repr(exc)

    fields = list(rows[0].keys())
    with out_csv.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)

    bundle = {
        "experiment": "IBM Heron fractional RX T2n",
        "recovery": True,
        "job_id": args.job,
        "backend": args.backend,
        "shots": args.shots,
        "prepared_circuits": len(circuits),
        "returned_pubs": len(pub_results),
        "reference_points": len(reference),
        "provider_usage": provider_usage,
        "trajectory_results": rows,
        "condition_summary": summaries,
        "scientific_note": (
            "delta is a direct fractional RX rotation-angle perturbation."
        ),
        "reference": "ideal fixed-dt first-order Lie-Trotter",
    }

    with out_json.open("w") as f:
        json.dump(bundle, f, indent=2, default=str)

    audit_lines = [
        "T2n COMPLETED-JOB RECOVERY AUDIT",
        f"job_id={args.job}",
        f"backend={args.backend}",
        f"status={job.status()}",
        f"error={job.error_message()}",
        f"prepared_circuits={len(circuits)}",
        f"returned_pubs={len(pub_results)}",
        f"reference_points={len(reference)}",
        f"expected_pubs={EXPECTED_PUBS}",
        f"all_pubs_have_3_observables=True",
        f"all_pubs_have_3_standard_errors=True",
        f"condition_count={len(keys)}",
        f"all_conditions_have_10_points={all(v == EXPECTED_TIMES for v in counts.values())}",
        "result_recovery=PASS",
    ]

    out_audit.write_text("\n".join(audit_lines) + "\n")

    print()
    print("=" * 72)
    print("RECOVERY COMPLETE")
    print("=" * 72)
    print("CSV  :", out_csv)
    print("JSON :", out_json)
    print("Audit:", out_audit)
    print()
    print("CONDITION SUMMARY")
    for s in summaries:
        print(
            f"{s['method']:>4s} "
            f"delta={s['delta']:+.2f} "
            f"E={s['rmse_energy']:.6f} "
            f"Mz={s['rmse_mz']:.6f} "
            f"Cij={s['rmse_cij']:.6f} "
            f"n={s['n_points']}"
        )


if __name__ == "__main__":
    main()
