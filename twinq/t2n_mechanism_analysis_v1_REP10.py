#!/usr/bin/env python3
"""Offline analysis of the completed rep10 T2n mechanism-diagnostic QPU job
(9 conditions, including t6, vs the 8-condition rep05/rep06 jobs).

Unlike the rep05/rep06 analysis script, this one does NOT need the raw QPU
recovery JSON, the QPY file, or separate ideal-reference JSON files: the
rep10 submit pipeline already attaches target_ideal, conditioned_ideal and
stderr to every observable in results.json's trajectory_results, and even
ships a pre-computed condition_summary. This script:

  1. Dumps condition_summary as-is into condition_summary_native.csv
     (the pipeline's own RMSE-vs-target and RMSE-vs-conditioned numbers,
     including control_action_rmse -- the residual DD-pulse compilation
     artifact signal).
  2. Rebuilds a condition_sector_summary.csv in the SAME column layout as
     the rep05/rep06 analysis (Xmean/Ymean/Zmean/ZZ_NN/ZZ_nonNN/Energy
     RMSE/MAE/bias/corr + max_abs_term_z) against the conditioned ideal,
     for direct side-by-side comparison in the paper's tables.
  3. term_level_summary.csv -- per-observable RMSE/MAE/bias/corr/max_abs_z.
  4. time_resolved_sector_data.csv -- hw vs ideal per condition/step.
  5. t4_symmetry_response.csv -- same paired-delta symmetry check as
     rep05/rep06 (t6/t8/xy4/bare have no delta family, so excluded there).
  6. analysis_audit.json -- counts updated for 90 circuits / 9 conditions.

No QPU submission. No external API calls. Input: results.json only.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np

PREFIX = "hardware_t2n_rep10_ibm_fez_2048shots_mechdiag_v3"

OBS_NAMES = [
    "X0", "X1", "X2", "X3",
    "Y0", "Y1", "Y2", "Y3",
    "Z0", "Z1", "Z2", "Z3",
    "ZZ01", "ZZ12", "ZZ23", "ZZ02", "ZZ13", "ZZ03",
]
X = OBS_NAMES[0:4]
Y = OBS_NAMES[4:8]
Z = OBS_NAMES[8:12]
ZZ = OBS_NAMES[12:18]
ZZ_NN = ["ZZ01", "ZZ12", "ZZ23"]
ZZ_NONNN = ["ZZ02", "ZZ13", "ZZ03"]

EXPECTED_CONDITIONS = 9
EXPECTED_CIRCUITS = 90
EXPECTED_POINTS = 10


def rmse(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(np.sqrt(np.mean((a - b) ** 2)))


def mae(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(np.mean(np.abs(a - b)))


def bias(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return float(np.mean(a - b))


def corr(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    if np.std(a) == 0 or np.std(b) == 0:
        return float("nan")
    return float(np.corrcoef(a, b)[0, 1])


def mean_group_hw(row, names):
    return float(np.mean([row[f"{n}_hw"] for n in names]))


def mean_group_ideal(row, names):
    return float(np.mean([row[f"{n}_conditioned_ideal"] for n in names]))


def condition_key(method, delta):
    return f"{method}:delta={delta:+.6f}"


def write_csv(path: Path, rows):
    import csv
    if not rows:
        return
    fields = list(rows[0].keys())
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def main():
    base = Path(".")
    results_path = base / f"{PREFIX}_results.json"
    if not results_path.exists():
        raise FileNotFoundError(results_path)

    data = json.loads(results_path.read_text())
    tr = data["trajectory_results"]

    if len(tr) != EXPECTED_CIRCUITS:
        raise RuntimeError(f"Expected {EXPECTED_CIRCUITS} trajectory records, got {len(tr)}")
    for r in tr:
        for n in OBS_NAMES:
            if f"{n}_hw" not in r or f"{n}_conditioned_ideal" not in r:
                raise RuntimeError(f"Missing {n} fields in pub_index {r['pub_index']}")

    by_cond = {}
    for r in tr:
        k = condition_key(r["method"], r["delta"])
        by_cond.setdefault(k, []).append(r)
    if len(by_cond) != EXPECTED_CONDITIONS:
        raise RuntimeError(f"Expected {EXPECTED_CONDITIONS} conditions, got {len(by_cond)}: {sorted(by_cond)}")
    for k, rows in by_cond.items():
        rows.sort(key=lambda r: r["step"])
        if len(rows) != EXPECTED_POINTS:
            raise RuntimeError(f"{k}: expected {EXPECTED_POINTS} points, got {len(rows)}")

    # --- 1. native condition_summary passthrough ---
    write_csv(base / "condition_summary_native.csv", data["condition_summary"])

    # --- 2/3/4. rebuilt sector/term/time tables, rep05/rep06-compatible layout ---
    sector_defs = {
        "Xmean": X, "Ymean": Y, "Zmean": Z,
        "ZZmean": ZZ, "ZZ_NN": ZZ_NN, "ZZ_nonNN": ZZ_NONNN,
    }

    summary = []
    term_summary = []
    time_rows = []

    for k, rows in sorted(by_cond.items()):
        s = {"condition": k, "method": rows[0]["method"], "delta": rows[0]["delta"], "points": len(rows)}
        for name, defs in sector_defs.items():
            hw = [mean_group_hw(r, defs) for r in rows]
            ii = [mean_group_ideal(r, defs) for r in rows]
            s[f"{name}_RMSE"] = rmse(hw, ii)
            s[f"{name}_MAE"] = mae(hw, ii)
            s[f"{name}_bias"] = bias(hw, ii)
            s[f"{name}_corr"] = corr(hw, ii)

        hwE = [r["energy_reconstructed_hw"] for r in rows]
        idE = [r["energy_reconstructed_conditioned_ideal"] for r in rows]
        s["Energy_RMSE"] = rmse(hwE, idE)
        s["Energy_MAE"] = mae(hwE, idE)
        s["Energy_bias"] = bias(hwE, idE)
        s["Energy_corr"] = corr(hwE, idE)

        zmax_all = []
        for n in OBS_NAMES:
            d = np.array([r[f"{n}_hw"] for r in rows]) - np.array([r[f"{n}_conditioned_ideal"] for r in rows])
            se = np.array([r[f"{n}_stderr"] for r in rows])
            zmax_all.append(np.max(np.abs(d) / np.maximum(se, 1e-12)))
        s["max_abs_term_z"] = float(np.max(zmax_all))
        summary.append(s)

        for n in OBS_NAMES:
            hw = np.array([r[f"{n}_hw"] for r in rows], float)
            ii = np.array([r[f"{n}_conditioned_ideal"] for r in rows], float)
            se = np.array([r[f"{n}_stderr"] for r in rows], float)
            d = hw - ii
            term_summary.append({
                "condition": k,
                "observable": n,
                "rmse": rmse(hw, ii),
                "mae": mae(hw, ii),
                "bias": bias(hw, ii),
                "corr_hw_ideal": corr(hw, ii),
                "max_abs_error": float(np.max(np.abs(d))),
                "mean_reported_se": float(np.mean(se)),
                "max_abs_z": float(np.max(np.abs(d) / np.maximum(se, 1e-12))),
            })

        for r in rows:
            time_rows.append({
                "condition": k, "method": r["method"], "delta": r["delta"],
                "step": r["step"], "time": r["time"],
                "Xmean_hw": mean_group_hw(r, X), "Xmean_ideal": mean_group_ideal(r, X),
                "Ymean_hw": mean_group_hw(r, Y), "Ymean_ideal": mean_group_ideal(r, Y),
                "Zmean_hw": mean_group_hw(r, Z), "Zmean_ideal": mean_group_ideal(r, Z),
                "ZZmean_hw": mean_group_hw(r, ZZ), "ZZmean_ideal": mean_group_ideal(r, ZZ),
                "ZZ_NN_hw": mean_group_hw(r, ZZ_NN), "ZZ_NN_ideal": mean_group_ideal(r, ZZ_NN),
                "ZZ_nonNN_hw": mean_group_hw(r, ZZ_NONNN), "ZZ_nonNN_ideal": mean_group_ideal(r, ZZ_NONNN),
                "Energy_hw": r["energy_reconstructed_hw"], "Energy_ideal": r["energy_reconstructed_conditioned_ideal"],
            })

    # --- 5. t4 symmetry response (unchanged from rep05/rep06; t6 has no delta family) ---
    def get_traj(key):
        if key not in by_cond:
            raise RuntimeError(f"Missing condition {key}")
        return by_cond[key]

    t4m20 = get_traj("t4:delta=-0.200000")
    t4m001 = get_traj("t4:delta=-0.001000")
    t40 = get_traj("t4:delta=+0.000000")
    t4p001 = get_traj("t4:delta=+0.001000")
    t4p20 = get_traj("t4:delta=+0.200000")

    symmetry_rows = []
    for i in range(EXPECTED_POINTS):
        for sector, names in [("Xmean", X), ("Ymean", Y), ("Zmean", Z),
                               ("ZZ_NN", ZZ_NN), ("ZZ_nonNN", ZZ_NONNN)]:
            vals = {}
            for label, traj in [("m20", t4m20), ("m001", t4m001), ("zero", t40),
                                 ("p001", t4p001), ("p20", t4p20)]:
                vals[label] = mean_group_hw(traj[i], names)
            symmetry_rows.append({
                "time": t40[i]["time"], "step": t40[i]["step"], "sector": sector,
                **vals,
                "odd_001": 0.5 * (vals["p001"] - vals["m001"]),
                "even_001": 0.5 * (vals["p001"] + vals["m001"]) - vals["zero"],
                "odd_20": 0.5 * (vals["p20"] - vals["m20"]),
                "even_20": 0.5 * (vals["p20"] + vals["m20"]) - vals["zero"],
            })

    out_dir = base / f"{PREFIX}_analysis"
    out_dir.mkdir(exist_ok=True)
    write_csv(out_dir / "condition_summary_native.csv", data["condition_summary"])
    write_csv(out_dir / "condition_sector_summary.csv", summary)
    write_csv(out_dir / "term_level_summary.csv", term_summary)
    write_csv(out_dir / "time_resolved_sector_data.csv", time_rows)
    write_csv(out_dir / "t4_symmetry_response.csv", symmetry_rows)

    audit = {
        "job_id": data["job_id"],
        "backend": data["backend"],
        "shots": data["shots"],
        "circuits": len(tr),
        "observables_per_circuit": 18,
        "expected_expectation_values": len(tr) * 18,
        "conditions": sorted(by_cond.keys()),
        "checks": {
            "hardware_pubs_90": len(tr) == EXPECTED_CIRCUITS,
            "conditions_9x10": all(len(v) == EXPECTED_POINTS for v in by_cond.values()),
        },
        "notes": [
            "t6 (n=3) is the new non-degenerate T2n family member added this replicate; "
            "verified pre-hardware to be physically distinct from t4/t8/xy4 at delta=0 "
            "(see t2n_family_check_t6.py).",
            "t4(delta=0) remains the exact-pi XXXX-equivalent control, consistent with rep05/rep06.",
            "Metrics here are computed against conditioned_ideal (matches rep05/rep06 tables); "
            "condition_summary_native.csv additionally carries the pipeline's own rmse_target "
            "and control_action_rmse columns not present in the rep05/rep06 script's output.",
        ],
    }
    (out_dir / "analysis_audit.json").write_text(json.dumps(audit, indent=2))

    print("=" * 78)
    print("T2n MECHANISM ANALYSIS v1 -- REP09 (9 conditions incl. t6)")
    print("=" * 78)
    print("JOB       :", data["job_id"])
    print("CIRCUITS  :", len(tr))
    print("CONDITIONS:", len(by_cond))
    print()
    cols = ["condition", "Xmean_RMSE", "Ymean_RMSE", "Zmean_RMSE", "ZZ_NN_RMSE", "ZZ_nonNN_RMSE", "Energy_RMSE", "max_abs_term_z"]
    print(" | ".join(f"{c:>18s}" for c in cols))
    for row in summary:
        print(" | ".join(
            f"{row[c]:18.6f}" if isinstance(row[c], (int, float)) and c != "condition" else f"{str(row[c]):18s}"
            for c in cols
        ))
    print()
    print("OUTPUT DIRECTORY:", out_dir)
    for f in ["condition_summary_native.csv", "condition_sector_summary.csv", "term_level_summary.csv",
              "time_resolved_sector_data.csv", "t4_symmetry_response.csv", "analysis_audit.json"]:
        print(" ", f)
    print()
    print("ANALYSIS: PASS")


if __name__ == "__main__":
    main()
