#!/usr/bin/env python3
"""Offline analysis of the completed T2n mechanism-diagnostic QPU job.

Inputs (same directory):
  hardware_t2n_rep05_ibm_fez_2048shots_mechdiag_v3_circuits.qpy
  hardware_t2n_rep05_ibm_fez_2048shots_mechdiag_v3_job_daqok4qkqcdc73ab2080_raw_recovered.json
  hardware_t2n_rep05_ibm_fez_2048shots_mechdiag_v3_target_ideal_reference.json
  hardware_t2n_rep05_ibm_fez_2048shots_mechdiag_v3_conditioned_ideal_reference.json

No QPU submission. No external API calls.
"""
from __future__ import annotations

import json
import math
import re
from pathlib import Path

import numpy as np
from qiskit import qpy

PREFIX = "hardware_t2n_rep06_ibm_fez_2048shots_mechdiag_v3"
JOB = "dar1q9db46qs73a1vvdg"
SHOTS = 2048
N = 4
J = 0.2
HX = 1.0
HZ = 0.1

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

CIRCUIT_RE = re.compile(
    r"^mech_(?P<method>bare|xy4|t4|t8)_d(?P<delta>[+-]\d+(?:\.\d+)?)_k(?P<step>\d+)$"
)


def load_json(path: Path):
    return json.loads(path.read_text())


def rmse(a, b):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    return float(np.sqrt(np.mean((a - b) ** 2)))


def mae(a, b):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    return float(np.mean(np.abs(a - b)))


def bias(a, b):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    return float(np.mean(a - b))


def corr(a, b):
    a = np.asarray(a, float)
    b = np.asarray(b, float)
    if np.std(a) == 0 or np.std(b) == 0:
        return float("nan")
    return float(np.corrcoef(a, b)[0, 1])


def mean_group(row, names):
    return float(np.mean([row[n] for n in names]))


def energy_from_obs(row):
    return float(
        J * sum(row[n] for n in ZZ_NN)
        + HX * sum(row[n] for n in X)
        + HZ * sum(row[n] for n in Z)
    )


def parse_condition(name):
    m = CIRCUIT_RE.match(name)
    if not m:
        raise RuntimeError(f"Cannot parse circuit name: {name}")
    return m.group("method"), float(m.group("delta")), int(m.group("step"))


def condition_key(method, delta):
    return f"{method}:delta={delta:+.6f}"


def group_rmse(rows, ideal_rows, names):
    hw = [mean_group(r["obs"], names) for r in rows]
    ii = [mean_group(r, names) for r in ideal_rows]
    return rmse(hw, ii), mae(hw, ii), bias(hw, ii), corr(hw, ii)


def term_rows(rows, ideal_rows):
    out = []
    for name in OBS_NAMES:
        hw = np.array([r["obs"][name] for r in rows], float)
        ii = np.array([r[name] for r in ideal_rows], float)
        se = np.array([r["std"][OBS_NAMES.index(name)] for r in rows], float)
        d = hw - ii
        out.append({
            "observable": name,
            "rmse": rmse(hw, ii),
            "mae": mae(hw, ii),
            "bias": bias(hw, ii),
            "corr_hw_ideal": corr(hw, ii),
            "max_abs_error": float(np.max(np.abs(d))),
            "mean_reported_se": float(np.mean(se)),
            "max_abs_z": float(np.max(np.abs(d) / np.maximum(se, 1e-12))),
        })
    return out


def sector_series(rows, names):
    return np.array([mean_group(r["obs"], names) for r in rows], float)


def ideal_sector_series(ideal_rows, names):
    return np.array([mean_group(r, names) for r in ideal_rows], float)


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
    raw_path = base / f"{PREFIX}_job_{JOB}_raw_recovered.json"
    qpy_path = base / f"{PREFIX}_circuits.qpy"
    target_path = base / f"{PREFIX}_target_ideal_reference.json"
    cond_path = base / f"{PREFIX}_conditioned_ideal_reference.json"

    for p in [raw_path, qpy_path, target_path, cond_path]:
        if not p.exists():
            raise FileNotFoundError(p)

    raw = load_json(raw_path)
    target = load_json(target_path)
    conditioned = load_json(cond_path)

    with qpy_path.open("rb") as f:
        circuits = list(qpy.load(f))

    if len(circuits) != 80:
        raise RuntimeError(f"Expected 80 circuits, got {len(circuits)}")
    if raw.get("pub_count") != 80:
        raise RuntimeError(f"Raw JSON PUB count is {raw.get('pub_count')}, expected 80")

    # QPY order is the PUB order used in the submitted job.
    records = []
    for i, (circ, rawrow) in enumerate(zip(circuits, raw["results"])):
        if rawrow["pub_index"] != i:
            raise RuntimeError(f"PUB index mismatch at {i}")
        evs = list(map(float, rawrow["evs"]))
        stds = list(map(float, rawrow["stds"]))
        if len(evs) != 18 or len(stds) != 18:
            raise RuntimeError(f"PUB {i}: expected 18 evs/stds")
        method, delta, step = parse_condition(circ.name)
        records.append({
            "pub_index": i,
            "name": circ.name,
            "method": method,
            "delta": delta,
            "step": step,
            "time": step * 0.25,
            "obs": dict(zip(OBS_NAMES, evs)),
            "std": stds,
        })

    # Validate uniqueness and coverage.
    keys = [(r["method"], r["delta"], r["step"]) for r in records]
    if len(set(keys)) != 80:
        raise RuntimeError("Duplicate or missing condition/step records detected.")

    records_by_cond = {}
    for r in records:
        records_by_cond.setdefault(condition_key(r["method"], r["delta"]), []).append(r)
    for k in records_by_cond:
        records_by_cond[k].sort(key=lambda r: r["step"])
        if len(records_by_cond[k]) != 10:
            raise RuntimeError(f"{k}: expected 10 points")

    # Build ideal conditioned rows in step order.
    cond_ideal_by_key = {}
    for k, traj in conditioned.items():
        rows = [traj[str(s)] ["observables"] for s in sorted(map(int, traj.keys()))]
        cond_ideal_by_key[k] = rows
    if len(cond_ideal_by_key) != 8:
        raise RuntimeError("Expected 8 conditioned ideal trajectories")

    # Target ideal energy trajectory.
    target_rows = [target[str(s)]["observables"] for s in sorted(map(int, target.keys()))]

    summary = []
    term_summary = []
    time_rows = []

    for k, rows in sorted(records_by_cond.items()):
        ideal_rows = cond_ideal_by_key[k]
        if len(ideal_rows) != len(rows):
            raise RuntimeError(f"{k}: hardware/ideal length mismatch")

        sector_defs = {
            "Xmean": X,
            "Ymean": Y,
            "Zmean": Z,
            "ZZmean": ZZ,
            "ZZ_NN": ZZ_NN,
            "ZZ_nonNN": ZZ_NONNN,
        }
        s = {
            "condition": k,
            "method": rows[0]["method"],
            "delta": rows[0]["delta"],
            "points": len(rows),
        }
        for name, defs in sector_defs.items():
            r, a, b, c = group_rmse(rows, ideal_rows, defs)
            s[f"{name}_RMSE"] = r
            s[f"{name}_MAE"] = a
            s[f"{name}_bias"] = b
            s[f"{name}_corr"] = c

        hwE = np.array([energy_from_obs(r["obs"]) for r in rows])
        idE = np.array([energy_from_obs(r) for r in ideal_rows])
        s["Energy_RMSE"] = rmse(hwE, idE)
        s["Energy_MAE"] = mae(hwE, idE)
        s["Energy_bias"] = bias(hwE, idE)
        s["Energy_corr"] = corr(hwE, idE)

        # Shot-noise diagnostic using the reported per-observable SE.
        zmax_all = []
        for name in OBS_NAMES:
            idx = OBS_NAMES.index(name)
            d = np.array([r["obs"][name] for r in rows]) - np.array([r[name] for r in ideal_rows])
            se = np.array([r["std"][idx] for r in rows])
            zmax_all.append(np.max(np.abs(d) / np.maximum(se, 1e-12)))
        s["max_abs_term_z"] = float(np.max(zmax_all))
        summary.append(s)

        term_summary.extend([
            {**{"condition": k}, **x} for x in term_rows(rows, ideal_rows)
        ])

        # Time-resolved sectors and energy.
        for r, ideal in zip(rows, ideal_rows):
            time_rows.append({
                "condition": k,
                "method": r["method"],
                "delta": r["delta"],
                "step": r["step"],
                "time": r["time"],
                "Xmean_hw": mean_group(r["obs"], X),
                "Ymean_hw": mean_group(r["obs"], Y),
                "Zmean_hw": mean_group(r["obs"], Z),
                "ZZmean_hw": mean_group(r["obs"], ZZ),
                "ZZ_NN_hw": mean_group(r["obs"], ZZ_NN),
                "ZZ_nonNN_hw": mean_group(r["obs"], ZZ_NONNN),
                "Energy_hw": energy_from_obs(r["obs"]),
                "Xmean_ideal": mean_group(ideal, X),
                "Ymean_ideal": mean_group(ideal, Y),
                "Zmean_ideal": mean_group(ideal, Z),
                "ZZmean_ideal": mean_group(ideal, ZZ),
                "ZZ_NN_ideal": mean_group(ideal, ZZ_NN),
                "ZZ_nonNN_ideal": mean_group(ideal, ZZ_NONNN),
                "Energy_ideal": energy_from_obs(ideal),
            })

    # T4 perturbation symmetry: paired differences relative to T4(0) at matched time.
    def get_traj(key):
        if key not in records_by_cond:
            raise RuntimeError(f"Missing condition {key}")
        return records_by_cond[key]

    t4m20 = get_traj("t4:delta=-0.200000")
    t4m001 = get_traj("t4:delta=-0.001000")
    t40 = get_traj("t4:delta=+0.000000")
    t4p001 = get_traj("t4:delta=+0.001000")
    t4p20 = get_traj("t4:delta=+0.200000")

    symmetry_rows = []
    for i in range(10):
        for sector, names in [
            ("Xmean", X), ("Ymean", Y), ("Zmean", Z),
            ("ZZ_NN", ZZ_NN), ("ZZ_nonNN", ZZ_NONNN),
        ]:
            vals = {}
            for label, traj in [
                ("m20", t4m20), ("m001", t4m001), ("zero", t40),
                ("p001", t4p001), ("p20", t4p20)
            ]:
                vals[label] = mean_group(traj[i]["obs"], names)
            symmetry_rows.append({
                "time": t40[i]["time"],
                "step": t40[i]["step"],
                "sector": sector,
                **vals,
                "odd_001": 0.5 * (vals["p001"] - vals["m001"]),
                "even_001": 0.5 * (vals["p001"] + vals["m001"]) - vals["zero"],
                "odd_20": 0.5 * (vals["p20"] - vals["m20"]),
                "even_20": 0.5 * (vals["p20"] + vals["m20"]) - vals["zero"],
            })

    # Session-level common-mode comparison is not possible here because this job is a single session;
    # keep the output focused on matched-condition mechanism signatures.
    out_dir = base / f"{PREFIX}_analysis"
    out_dir.mkdir(exist_ok=True)

    write_csv(out_dir / "condition_sector_summary.csv", summary)
    write_csv(out_dir / "term_level_summary.csv", term_summary)
    write_csv(out_dir / "time_resolved_sector_data.csv", time_rows)
    write_csv(out_dir / "t4_symmetry_response.csv", symmetry_rows)

    # A compact JSON audit summary.
    audit = {
        "job_id": JOB,
        "backend": "ibm_fez",
        "shots": SHOTS,
        "circuits": 80,
        "observables_per_circuit": 18,
        "expected_expectation_values": 1440,
        "conditions": sorted(records_by_cond.keys()),
        "checks": {
            "hardware_pubs_80": len(records) == 80,
            "all_pubs_18_observables": all(len(r["obs"]) == 18 for r in records),
            "conditions_8x10": all(len(v) == 10 for v in records_by_cond.values()),
            "conditioned_reference_8x10x18": len(conditioned) == 8 and all(
                len(traj) == 10 and all(len(row["observables"]) == 18 for row in traj.values())
                for traj in conditioned.values()
            ),
        },
        "notes": [
            "T4(delta=0) is treated as the exact-pi XXXX-equivalent control; it is not interpreted as a physically distinct +pi,+pi,-pi,-pi sequence.",
            "T4(delta=+/-0.001) are the experimentally distinguishable signed fractional-T4 discriminator conditions.",
            "Group standard errors are not combined here because observables are estimated from shared shots and may be correlated; term-level reported SEs and max term z are retained instead.",
            "Energy is reconstructed exactly from the four X terms, four Z terms, and the three nearest-neighbour ZZ terms using J=0.2, HX=1.0, HZ=0.1.",
        ],
    }
    (out_dir / "analysis_audit.json").write_text(json.dumps(audit, indent=2))

    print("=" * 78)
    print("T2n MECHANISM ANALYSIS v1")
    print("=" * 78)
    print("JOB       :", JOB)
    print("CIRCUITS  :", len(records))
    print("OBS/CIRC  : 18")
    print("EV TOTAL  :", len(records) * 18)
    print("CONDITIONS:", len(records_by_cond))
    print()
    print("CONDITION-LEVEL SECTOR RMSE (hardware vs conditioned ideal)")
    cols = ["condition", "Xmean_RMSE", "Ymean_RMSE", "Zmean_RMSE", "ZZ_NN_RMSE", "ZZ_nonNN_RMSE", "Energy_RMSE", "max_abs_term_z"]
    print(" | ".join(f"{c:>18s}" for c in cols))
    for row in summary:
        print(" | ".join(
            f"{row[c]:18.6f}" if isinstance(row[c], (int, float)) and c != "condition" else f"{str(row[c]):18s}"
            for c in cols
        ))
    print()
    print("OUTPUT DIRECTORY:", out_dir)
    print("  condition_sector_summary.csv")
    print("  term_level_summary.csv")
    print("  time_resolved_sector_data.csv")
    print("  t4_symmetry_response.csv")
    print("  analysis_audit.json")
    print()
    print("ANALYSIS PREPARATION: PASS")


if __name__ == "__main__":
    main()
