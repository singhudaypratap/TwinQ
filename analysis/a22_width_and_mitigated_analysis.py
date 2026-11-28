#!/usr/bin/env python3
"""
a22: analysis of the width test (hardware_t2n_width_v1.py) and the mitigated arm
(hardware_t2n_mitigated_v1.py). Offline, from the archived result CSVs.

Width test: per block (A, B) and averaged over blocks, trajectory RMSE over the 5 steps of
  Mz  = mean_i <Z_i>,  Cij = mean over all pairs <Z_i Z_j>,  E = <H>,
raw and with tensored per-qubit readout correction (from the all-0 / all-1 calibration circuits;
the alternating patterns give a check of readout crosstalk). Pulse trains: rotation angle
|atan2(-<Y_i>, <Z_i>)| after K pulses, readout-corrected, as in the four-qubit executions.
Then the pre-specified tests W1-W5 are evaluated exactly as written in the PREDICTIONS file.
Mitigated arm: Mz/Cij/E RMSE for --mode raw and --mode zne, tests M1-M4.

Usage:  python3 analysis/a22_width_and_mitigated_analysis.py --width-stem <stem> [--mitigated-stem <stem>]
  <stem> = path prefix up to and excluding '_results_main.csv' / '_raw_results_main.csv'
"""
import argparse
import csv
import itertools
import json
import re
from pathlib import Path

import numpy as np
import pandas as pd

J, HX, HZ = 0.2, 1.0, 0.1


def nq_from(df):
    return 1 + max(int(m.group(1)) for c in df.columns for m in [re.match(r"Z_(\d+)_hw$", c)] if m)


def readout_params(ro, n):
    a, b = np.ones(n), np.zeros(n)
    r0 = ro[ro.variant == "all0"].iloc[0]; r1 = ro[ro.variant == "all1"].iloc[0]
    for i in range(n):
        m0, m1 = r0[f"Z_{i}_hw"], r1[f"Z_{i}_hw"]
        a[i], b[i] = (m0 - m1) / 2, (m0 + m1) / 2
    # crosstalk check: predicted vs measured single-qubit values on the alternating patterns
    worst = 0.0
    for v, bits in (("alt01", [i % 2 for i in range(n)]), ("alt10", [(i + 1) % 2 for i in range(n)])):
        r = ro[ro.variant == v].iloc[0]
        for i in range(n):
            worst = max(worst, abs(r[f"Z_{i}_hw"] - (a[i] * (-1) ** bits[i] + b[i])))
    return a, b, worst


def correct(df, n, a, b):
    out = df.copy()
    for i in range(n):
        for P in "XYZ":
            out[f"{P}_{i}_hw"] = (df[f"{P}_{i}_hw"] - b[i]) / a[i]
    for i, j in itertools.combinations(range(n), 2):
        zi, zj = out[f"Z_{i}_hw"], out[f"Z_{j}_hw"]
        m = df[f"ZZ_{i}_{j}_hw"]
        out[f"ZZ_{i}_{j}_hw"] = (m - a[i] * b[j] * zi - b[i] * a[j] * zj - b[i] * b[j]) / (a[i] * a[j])
    return out


def derived(r, n, kind):
    g = lambda nm: r[f"{nm}_{kind}"]
    pairs = list(itertools.combinations(range(n), 2))
    return np.array([np.mean([g(f"Z_{i}") for i in range(n)]),
                     np.mean([g(f"ZZ_{i}_{j}") for i, j in pairs]),
                     J * sum(g(f"ZZ_{i}_{i + 1}") for i in range(n - 1)) + HX * sum(g(f"X_{i}") for i in range(n))
                     + HZ * sum(g(f"Z_{i}") for i in range(n))])


def rmse(df, n, by):
    res = {}
    for key, g in df.groupby(by):
        e = np.array([derived(r, n, "hw") - derived(r, n, "ideal") for _, r in g.iterrows()])
        res[key] = np.sqrt((e ** 2).mean(0))
    return res


def ck(m, v): return f"{m}:{v}"


def width(stem):
    main = pd.read_csv(f"{stem}_results_main.csv")
    ro = pd.read_csv(f"{stem}_results_readout.csv")
    eps = pd.read_csv(f"{stem}_results_eps.csv")
    n = nq_from(main)
    a, b, xt = readout_params(ro, n)
    print(f"Width test: N = {n}; readout a in [{a.min():.3f}, {a.max():.3f}], crosstalk check max dev {xt:.3f}")
    out = {}
    for label, df in (("raw", main), ("readout-corrected", correct(main, n, a, b))):
        per_block = rmse(df, n, ["method", "variant", "block"])
        avg = {}
        for (m, v, blk), val in per_block.items():
            avg.setdefault(ck(m, v), []).append(val)
        avg = {k: np.mean(v, 0) for k, v in avg.items()}
        out[label] = (per_block, avg)
        print(f"\n[{label}] trajectory RMSE (mean of blocks A, B; |A-B| in brackets)")
        print(f"  {'condition':18s} {'Mz':>14s} {'Cij':>14s} {'E':>14s}")
        for k in sorted(avg):
            m, v = k.split(":")
            dA, dB = per_block[(m, v, "A")], per_block[(m, v, "B")]
            print(f"  {k:18s} " + " ".join(f"{avg[k][o]:.3f} [{abs(dA[o] - dB[o]):.3f}]" for o in range(3)))
    raw = out["raw"][1]
    mz = lambda k: raw[k][0]
    xy = mz("xy4:compiled")
    tests = {
        "W1a": mz("t4:compiled") - xy >= 0.05,
        "W1b": mz("t8:compiled") - xy >= 0.05,
        "W2a": abs(mz("t4:protected") - xy) <= 0.03,
        "W2b": abs(mz("t8:protected") - xy) <= 0.03,
        "W3": mz("ur6:compiled") - mz("ur6:protected") >= 0.02,
    }
    vals = {"W1a": mz("t4:compiled") - xy, "W1b": mz("t8:compiled") - xy, "W2a": mz("t4:protected") - xy,
            "W2b": mz("t8:protected") - xy, "W3": mz("ur6:compiled") - mz("ur6:protected")}
    # pulse trains (Z only): angle = arccos(corrected <Z_i>)
    ang = {}
    for fam, K in (("same64", 64), ("same", 128), ("twin", 128)):
        r = eps[(eps.method == f"eps_{fam[:4]}") & (eps.step == K)].iloc[0]
        z = np.array([(r[f"Z_{i}_hw"] - b[i]) / a[i] for i in range(n)])
        y = np.array([(r[f"Y_{i}_hw"] - b[i]) / a[i] for i in range(n)])
        ang[fam] = np.abs(np.arctan2(-y, z))          # rotation in the Y-Z plane, as in Fig. 7(b)
    tests["W5"] = (np.mean((ang["same"] > 0.1) | (ang["same64"] > 0.1)) >= 0.5) and bool(np.all(ang["twin"] < 0.1))
    print("\nPulse-train angle (rad): same K=64", np.round(ang["same64"], 3), "\n  same K=128",
          np.round(ang["same"], 3), "\n  twin K=128", np.round(ang["twin"], 3))
    print("\nPre-specified tests (raw, block mean):")
    for k, ok in tests.items():
        print(f"  {k}: {'PASS' if ok else 'FAIL'}" + (f"  (value {vals[k]:+.3f})" if k in vals else ""))
    stmt = {"W1a": "Mz: t4 compiled - xy4 compiled >= 0.05", "W1b": "Mz: t8 compiled - xy4 compiled >= 0.05",
            "W2a": "Mz: |t4 protected - xy4 compiled| <= 0.03", "W2b": "Mz: |t8 protected - xy4 compiled| <= 0.03",
            "W3": "Mz: ur6 compiled - ur6 protected >= 0.02",
            "W5": "trains: same-sign > 0.1 rad (K=64 or 128) on >= half; twin < 0.1 rad at K=128 on all"}
    ad = Path(f"{stem}_analysis"); ad.mkdir(exist_ok=True)
    with (ad / "prediction_tests.csv").open("w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["test", "statement", "value", "result"])
        for k, ok in tests.items():
            v = vals.get(k, max(ang["twin"]))
            w.writerow([k, stmt[k], f"{v:+.4f}", "PASS" if ok else "FAIL"])
    with (ad / "condition_summary.csv").open("w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["condition", "correction", "Mz_RMSE", "Cij_RMSE", "energy_RMSE",
                    "Mz_absdiff_AB", "Cij_absdiff_AB", "energy_absdiff_AB"])
        for label, (pb, avg) in out.items():
            for k in sorted(avg):
                m_, v_ = k.split(":")
                d = np.abs(pb[(m_, v_, "A")] - pb[(m_, v_, "B")])
                w.writerow([k, label, *[f"{x:.6f}" for x in avg[k]], *[f"{x:.6f}" for x in d]])
    with (ad / "pulse_trains.csv").open("w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["qubit_index", "same_K64_rad", "same_K128_rad", "twin_K128_rad"])
        for i in range(n):
            w.writerow([i, f"{ang['same64'][i]:.4f}", f"{ang['same'][i]:.4f}", f"{ang['twin'][i]:.4f}"])
    print("wrote", ad)
    return out, tests


def mitigated(stem):
    res = {}
    for mode in ("raw", "zne"):
        f = Path(f"{stem}_{mode}_results_main.csv")
        if not f.exists():
            print(f"(mitigated arm: {f.name} not found)"); continue
        df = pd.read_csv(f)
        n = nq_from(df)
        r = rmse(df, n, ["method", "variant"])
        res[mode] = {ck(*k): v for k, v in r.items()}
        print(f"\nMitigated arm [{mode}] RMSE Mz / Cij / E")
        for k in sorted(res[mode]):
            print(f"  {k:18s} " + " ".join(f"{x:.3f}" for x in res[mode][k]))
    t = {}
    if "raw" in res:
        t["M1"] = res["raw"]["t4:compiled"][0] - res["raw"]["xy4:compiled"][0] >= 0.05
    if "zne" in res:
        z = res["zne"]
        t["M2"] = z["t4:compiled"][0] - z["xy4:compiled"][0] >= 0.05
        t["M3"] = abs(z["t4:protected"][0] - z["xy4:compiled"][0]) <= 0.03
        t["M4"] = z["t8:compiled"][0] - z["t8:protected"][0] >= 0.05
    stmt = {"M1": "raw: Mz t4 compiled - xy4 compiled >= 0.05", "M2": "zne: Mz t4 compiled - xy4 compiled >= 0.05",
            "M3": "zne: |Mz t4 protected - xy4 compiled| <= 0.03", "M4": "zne: Mz t8 compiled - t8 protected >= 0.05"}
    val = {}
    if "raw" in res:
        val["M1"] = res["raw"]["t4:compiled"][0] - res["raw"]["xy4:compiled"][0]
    if "zne" in res:
        z = res["zne"]
        val["M2"] = z["t4:compiled"][0] - z["xy4:compiled"][0]
        val["M3"] = z["t4:protected"][0] - z["xy4:compiled"][0]
        val["M4"] = z["t8:compiled"][0] - z["t8:protected"][0]
    for k, ok in t.items():
        print(f"  {k}: {'PASS' if ok else 'FAIL'}  (value {val[k]:+.3f})")
    for mode, keys in (("raw", ["M1"]), ("zne", ["M2", "M3", "M4"])):
        if mode not in res:
            continue
        ad = Path(f"{stem}_{mode}_analysis"); ad.mkdir(exist_ok=True)
        with (ad / "prediction_tests.csv").open("w", newline="") as fh:
            w = csv.writer(fh); w.writerow(["test", "statement", "value", "result"])
            for k in keys:
                w.writerow([k, stmt[k], f"{val[k]:+.4f}", "PASS" if t[k] else "FAIL"])
        with (ad / "condition_summary.csv").open("w", newline="") as fh:
            w = csv.writer(fh); w.writerow(["condition", "Mz_RMSE", "Cij_RMSE", "energy_RMSE"])
            for k in sorted(res[mode]):
                w.writerow([k, *[f"{x:.6f}" for x in res[mode][k]]])
        print("wrote", ad)
    return res, t


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--width-stem")
    ap.add_argument("--mitigated-stem")
    a = ap.parse_args()
    if a.width_stem:
        width(a.width_stem)
    if a.mitigated_stem:
        mitigated(a.mitigated_stem)


if __name__ == "__main__":
    main()
