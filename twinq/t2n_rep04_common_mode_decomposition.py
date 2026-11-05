#!/usr/bin/env python3
"""
Replicate-04 common-mode decomposition for IBM Heron T2n.

NO QPU submission.
NO job modification.

Purpose:
  1. Compute the across-condition common error at each time point.
  2. Remove that common component from each condition.
  3. Quantify raw RMSE vs residual RMSE.
  4. Report the fraction of squared error explained by the
     time-dependent common component.
  5. Repeat the analysis for:
       - all 8 conditions
       - RQ1 only: Bare, XY4, T4(0), T8
       - RQ2 nonzero-delta conditions
  6. Produce machine-readable CSV/JSON outputs.

Input:
  hardware_rq1_rq2_fractional_rep04_ibm_fez_2048shots_results_recovered.csv
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd


INPUT = Path(
    "hardware_rq1_rq2_fractional_rep04_ibm_fez_2048shots_results_recovered.csv"
)

OUT_COMMON = Path(
    "hardware_rq1_rq2_rep04_common_mode_by_time.csv"
)

OUT_COND = Path(
    "hardware_rq1_rq2_rep04_common_mode_condition_residuals.csv"
)

OUT_JSON = Path(
    "hardware_rq1_rq2_rep04_common_mode_analysis.json"
)

OBSERVABLES = {
    "energy": ("energy_error", "energy_stderr"),
    "mz": ("mz_error", "mz_stderr"),
    "cij": ("cij_error", "cij_stderr"),
}

RQ1_KEYS = {
    ("bare", 0.0),
    ("xy4", 0.0),
    ("t4", 0.0),
    ("t8", 0.0),
}

RQ2_NONZERO_KEYS = {
    ("t4", -0.2),
    ("t4", -0.1),
    ("t4", 0.1),
    ("t4", 0.2),
}


def norm_key(method, delta):
    return (str(method).lower(), round(float(delta), 10))


def rmse(x):
    x = np.asarray(x, dtype=float)
    return float(np.sqrt(np.mean(x ** 2)))


def analyse_subset(df: pd.DataFrame, subset_name: str, allowed_keys=None):
    work = df.copy()
    work["key"] = [
        norm_key(m, d)
        for m, d in zip(work["method"], work["delta"])
    ]

    if allowed_keys is not None:
        allowed = {norm_key(m, d) for m, d in allowed_keys}
        work = work[work["key"].isin(allowed)].copy()

    if work.empty:
        raise RuntimeError(f"No rows available for subset: {subset_name}")

    # Require a complete condition x time grid.
    n_conditions = work["key"].nunique()
    n_times = work["time"].nunique()
    expected = n_conditions * n_times

    if len(work) != expected:
        raise RuntimeError(
            f"{subset_name}: incomplete grid. "
            f"rows={len(work)}, expected={expected}, "
            f"conditions={n_conditions}, times={n_times}"
        )

    time_common = (
        work.groupby("time", as_index=False)
        .agg(
            n_conditions=("key", "nunique"),
            common_energy=("energy_error", "mean"),
            common_mz=("mz_error", "mean"),
            common_cij=("cij_error", "mean"),
            sd_energy=("energy_error", "std"),
            sd_mz=("mz_error", "std"),
            sd_cij=("cij_error", "std"),
        )
        .sort_values("time")
    )

    # std() is NaN for a single condition; not expected here, but normalize.
    time_common = time_common.fillna(0.0)

    merged = work.merge(
        time_common[
            [
                "time",
                "common_energy",
                "common_mz",
                "common_cij",
            ]
        ],
        on="time",
        how="left",
        validate="many_to_one",
    )

    merged["energy_residual"] = (
        merged["energy_error"] - merged["common_energy"]
    )
    merged["mz_residual"] = (
        merged["mz_error"] - merged["common_mz"]
    )
    merged["cij_residual"] = (
        merged["cij_error"] - merged["common_cij"]
    )

    # For an unbiased descriptive decomposition, the variance contribution
    # is based on squared errors relative to zero:
    # explained = 1 - SSE(residual) / SSE(raw)
    #
    # This is NOT a statistical R^2 and should not be interpreted as such.
    summary = []

    for key, g in merged.groupby("key", sort=False):
        method, delta = key

        row = {
            "subset": subset_name,
            "method": method,
            "delta": float(delta),
            "n_points": int(len(g)),
        }

        for obs in ("energy", "mz", "cij"):
            raw_col, _ = OBSERVABLES[obs]
            residual_col = f"{obs}_residual"

            raw = g[raw_col].to_numpy(dtype=float)
            resid = g[residual_col].to_numpy(dtype=float)

            raw_rmse = rmse(raw)
            residual_rmse = rmse(resid)

            raw_sse = float(np.sum(raw ** 2))
            residual_sse = float(np.sum(resid ** 2))

            if raw_sse > 0:
                explained = 1.0 - residual_sse / raw_sse
            else:
                explained = float("nan")

            row[f"{obs}_raw_rmse"] = raw_rmse
            row[f"{obs}_residual_rmse"] = residual_rmse
            row[f"{obs}_common_explained_fraction"] = explained

        summary.append(row)

    summary_df = pd.DataFrame(summary)

    # Aggregate common-mode metrics across all conditions in this subset.
    common_summary = {
        "subset": subset_name,
        "n_conditions": int(n_conditions),
        "n_times": int(n_times),
    }

    for obs in ("energy", "mz", "cij"):
        col = f"common_{obs}"
        arr = time_common[col].to_numpy(dtype=float)

        common_summary[f"{obs}_common_rmse_over_time"] = rmse(arr)
        common_summary[f"{obs}_common_mean"] = float(np.mean(arr))
        common_summary[f"{obs}_common_min"] = float(np.min(arr))
        common_summary[f"{obs}_common_max"] = float(np.max(arr))

    return time_common, merged, summary_df, common_summary


def main():
    if not INPUT.exists():
        raise FileNotFoundError(f"Missing input: {INPUT}")

    df = pd.read_csv(INPUT)

    required = {
        "method",
        "delta",
        "step",
        "time",
        "energy_error",
        "energy_stderr",
        "mz_error",
        "mz_stderr",
        "cij_error",
        "cij_stderr",
    }
    missing = sorted(required - set(df.columns))
    if missing:
        raise RuntimeError(f"Missing columns: {missing}")

    print("=" * 100)
    print("REPLICATE 04 COMMON-MODE DECOMPOSITION")
    print("=" * 100)
    print(f"Input rows: {len(df)}")
    print()

    subsets = [
        ("ALL_8", None),
        ("RQ1_4_METHODS", RQ1_KEYS),
        ("RQ2_NONZERO_DELTA", RQ2_NONZERO_KEYS),
    ]

    all_common = []
    all_residuals = []
    all_summary = []
    common_summary = []

    for subset_name, allowed_keys in subsets:
        tc, merged, summary, csum = analyse_subset(
            df,
            subset_name,
            allowed_keys,
        )

        tc.insert(0, "subset", subset_name)
        merged.insert(0, "subset", subset_name)

        all_common.append(tc)
        all_residuals.append(merged)
        all_summary.append(summary)
        common_summary.append(csum)

    common_df = pd.concat(all_common, ignore_index=True)
    residual_df = pd.concat(all_residuals, ignore_index=True)
    summary_df = pd.concat(all_summary, ignore_index=True)

    common_df.to_csv(OUT_COMMON, index=False)
    residual_df.to_csv(OUT_COND, index=False)

    result = {
        "input": str(INPUT),
        "rows": int(len(df)),
        "subsets": common_summary,
        "condition_summary": summary_df.to_dict(orient="records"),
        "interpretation_note": (
            "The common-mode explained fraction is a descriptive "
            "squared-error reduction after subtracting the across-condition "
            "mean error at each time. It is not a statistical R^2."
        ),
    }

    OUT_JSON.write_text(
        json.dumps(result, indent=2, default=str)
    )

    # ------------------------------------------------------------------
    # Print time-wise common mode
    # ------------------------------------------------------------------
    print("TIME-WISE COMMON MODE")
    print("-" * 100)

    for subset_name, tc in common_df.groupby("subset", sort=False):
        print()
        print(subset_name)

        for _, r in tc.iterrows():
            print(
                f"t={r['time']:>4.1f} "
                f"Ecommon={r['common_energy']:+.6f} "
                f"Mzcommon={r['common_mz']:+.6f} "
                f"Cijcommon={r['common_cij']:+.6f} "
                f"SD(E)={r['sd_energy']:.6f} "
                f"SD(Mz)={r['sd_mz']:.6f} "
                f"SD(Cij)={r['sd_cij']:.6f}"
            )

    # ------------------------------------------------------------------
    # Print common-mode summary
    # ------------------------------------------------------------------
    print()
    print("=" * 100)
    print("COMMON-MODE SUMMARY")
    print("=" * 100)

    for r in common_summary:
        print(
            f"{r['subset']:20s} "
            f"E_common_RMSE={r['energy_common_rmse_over_time']:.6f} "
            f"Mz_common_RMSE={r['mz_common_rmse_over_time']:.6f} "
            f"Cij_common_RMSE={r['cij_common_rmse_over_time']:.6f}"
        )

    # ------------------------------------------------------------------
    # Print condition-specific residual summary
    # ------------------------------------------------------------------
    print()
    print("=" * 100)
    print("RAW RMSE vs COMMON-MODE-REMOVED RMSE")
    print("=" * 100)

    for _, r in summary_df.iterrows():
        print(
            f"{r['subset']:20s} "
            f"{r['method']:>4s} "
            f"delta={r['delta']:+.2f} | "
            f"E {r['energy_raw_rmse']:.6f} -> "
            f"{r['energy_residual_rmse']:.6f} "
            f"(explained={r['energy_common_explained_fraction']:.3f}) | "
            f"Mz {r['mz_raw_rmse']:.6f} -> "
            f"{r['mz_residual_rmse']:.6f} "
            f"(explained={r['mz_common_explained_fraction']:.3f}) | "
            f"Cij {r['cij_raw_rmse']:.6f} -> "
            f"{r['cij_residual_rmse']:.6f} "
            f"(explained={r['cij_common_explained_fraction']:.3f})"
        )

    # ------------------------------------------------------------------
    # Identify strongest common-mode times
    # ------------------------------------------------------------------
    print()
    print("=" * 100)
    print("LARGEST COMMON-MODE EXCURSIONS")
    print("=" * 100)

    for subset_name, tc in common_df.groupby("subset", sort=False):
        print(f"\n{subset_name}")

        for obs, col in [
            ("Energy", "common_energy"),
            ("Mz", "common_mz"),
            ("Cij", "common_cij"),
        ]:
            idx = tc[col].abs().idxmax()
            r = tc.loc[idx]
            print(
                f"{obs:6s}: t={r['time']:.1f}, "
                f"common={r[col]:+.6f}"
            )

    print()
    print("=" * 100)
    print("FILES")
    print("=" * 100)
    print("Common-mode CSV :", OUT_COMMON)
    print("Residual CSV    :", OUT_COND)
    print("Analysis JSON   :", OUT_JSON)


if __name__ == "__main__":
    main()
