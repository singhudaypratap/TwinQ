#!/usr/bin/env python3
"""
t2n_protected_twin_analysis_v1.py

Analysis of the protected-twin job(s) produced by hardware_t2n_protected_twin_v1.py.

  python t2n_protected_twin_analysis_v1.py --replicate 11 [--replicate 12]
  python t2n_protected_twin_analysis_v1.py --design reduced --replicate 13 --backend ibm_marrakesh

Outputs (per replicate, in <tag>_analysis/):
  condition_summary.csv     RMSE of X/Y/Z means, C_ij, NN-ZZ, energy vs ideal; % vs Bare
  prediction_tests.csv      the pre-registered predictions and PASS/FAIL
  eps_fit.csv               pulse-area error per qubit from the RX(pi)^N trains
  readout_assignment.csv    16x16 assignment matrix and correlation diagnostics
Prints a compact report. No QPU access.

Pre-registered predictions (written before the data were taken):
  P1  Mz RMSE: T4 protected < T4 compiled, and T4 protected within the
      self-inverting band [min, max] of {XY4 compiled, XY4 designed, T4(+0.001)} +/- 0.03
  P2  same for T8 protected vs T8 compiled
  P3  same for T6 protected vs T6 compiled
  P4  Cij RMSE: protected T4/T8/T6 below their compiled versions
  P5  XY4 designed within 0.03 of XY4 compiled for Mz and Cij
  P6  eps trains: |<Y>| of the RX(pi)^N train grows with N, the twin train stays flat
"""
import argparse, json, math, itertools
from pathlib import Path
import numpy as np, pandas as pd

NQ = 4; J, HX, HZ = 0.2, 1.0, 0.1
PAIRS = [(0, 1), (1, 2), (2, 3), (0, 2), (1, 3), (0, 3)]
NN = [(0, 1), (1, 2), (2, 3)]
BAND = 0.03


def tag(rep, backend, shots, design="full"):
    suffix = "protected_twin_v1" if design == "full" else "protected_twin_v1_reduced"
    return f"hardware_t2n_rep{rep}_{backend}_{shots}shots_{suffix}"


def derived(df, suf):
    out = pd.DataFrame(index=df.index)
    out["X_mean"] = df[[f"X{i}_{suf}" for i in range(NQ)]].mean(axis=1)
    out["Y_mean"] = df[[f"Y{i}_{suf}" for i in range(NQ)]].mean(axis=1)
    out["Z_mean"] = df[[f"Z{i}_{suf}" for i in range(NQ)]].mean(axis=1)
    out["Cij_mean"] = df[[f"ZZ{i}{j}_{suf}" for i, j in PAIRS]].mean(axis=1)
    out["NN_ZZ_mean"] = df[[f"ZZ{i}{j}_{suf}" for i, j in NN]].mean(axis=1)
    out["energy"] = (HX * df[[f"X{i}_{suf}" for i in range(NQ)]].sum(axis=1)
                     + HZ * df[[f"Z{i}_{suf}" for i in range(NQ)]].sum(axis=1)
                     + J * df[[f"ZZ{i}{j}_{suf}" for i, j in NN]].sum(axis=1))
    return out


def condition_summary(main):
    hw, ideal = derived(main, "hw"), derived(main, "ideal")
    err = hw - ideal
    err["cond"] = main["method"] + ":" + main["variant"] + ":" + main["delta"].map(lambda d: f"{d:+.3f}")
    rows = []
    for c, g in err.groupby("cond"):
        r = {"condition": c, "n_points": len(g)}
        for o in ["X_mean", "Y_mean", "Z_mean", "Cij_mean", "NN_ZZ_mean", "energy"]:
            r[f"{o}_RMSE"] = float(np.sqrt(np.mean(g[o] ** 2)))
            r[f"{o}_bias"] = float(g[o].mean())
        rows.append(r)
    s = pd.DataFrame(rows).set_index("condition")
    b = s.loc["bare:compiled:+0.000"]
    for o in ["Z_mean", "Cij_mean", "energy"]:
        s[f"{o}_pct_vs_bare"] = 100 * (s[f"{o}_RMSE"] / b[f"{o}_RMSE"] - 1)
    return s


def predictions(s, design="full"):
    """Pre-registered tests. In the reduced design (no XY4-designed, T4(+0.001)
    or T6 conditions) the band is XY4 compiled +/- BAND and P3/P5 are N/A."""
    g = lambda k, o: float(s.loc[k, f"{o}_RMSE"])
    ref = (["xy4:compiled:+0.000", "xy4:designed:+0.000", "t4:compiled:+0.001"] if design == "full"
           else ["xy4:compiled:+0.000"])
    methods = ("t4", "t8", "t6") if design == "full" else ("t4", "t8")
    rows = []
    na = lambda test, lab, stmt: dict(test=test, observable=lab, statement=stmt, compiled=np.nan,
                                      protected=np.nan, band="", result="N/A (not in reduced design)")
    for o, lab in (("Z_mean", "Mz"), ("Cij_mean", "Cij")):
        lo, hi = min(g(k, o) for k in ref) - BAND, max(g(k, o) for k in ref) + BAND
        for i, m in enumerate(methods, start=1):
            comp, prot = g(f"{m}:compiled:+0.000", o), g(f"{m}:protected:+0.000", o)
            if lab == "Mz":
                ok = prot < comp and lo <= prot <= hi
                rows.append(dict(test=f"P{i}", observable=lab, statement=f"{m.upper()} protected drops into self-inverting band",
                                 compiled=comp, protected=prot, band=f"[{lo:.3f}, {hi:.3f}]", result="PASS" if ok else "FAIL"))
            else:
                rows.append(dict(test="P4", observable=lab, statement=f"{m.upper()} protected below compiled",
                                 compiled=comp, protected=prot, band="", result="PASS" if prot < comp else "FAIL"))
        if design != "full":
            rows.append(na("P3" if lab == "Mz" else "P4", lab, "T6 protected (not run)"))
            rows.append(na("P5", lab, "XY4 designed ~ XY4 compiled"))
            continue
        d = abs(g("xy4:designed:+0.000", o) - g("xy4:compiled:+0.000", o))
        rows.append(dict(test="P5", observable=lab, statement="XY4 designed ~ XY4 compiled",
                         compiled=g("xy4:compiled:+0.000", o), protected=g("xy4:designed:+0.000", o),
                         band=f"|diff|={d:.3f} <= {BAND}", result="PASS" if d <= BAND else "FAIL"))
    return pd.DataFrame(rows)


def eps_fit(eps):
    rows = []
    for q in range(NQ):
        for fam in ("eps_same", "eps_twin"):
            g = eps[eps.method == fam].sort_values("step")
            N = g["step"].to_numpy(float)
            Y = g[f"Y{q}_hw"].to_numpy(); Z = g[f"Z{q}_hw"].to_numpy()
            # rotation angle of the Bloch vector in the Y-Z plane, unwrapped:
            # RX(theta)|0>: <Z> = cos theta, <Y> = -sin theta  ->  theta = atan2(-Y, Z)
            ang = np.unwrap(np.arctan2(-Y, Z))
            slope = float(np.polyfit(N, ang, 1)[0])        # rad per pulse
            rows.append(dict(qubit=q, family=fam, rad_per_pulse=slope,
                             eps_estimate=slope / math.pi, Y_at_Nmax=float(Y[-1]), Z_at_Nmax=float(Z[-1]),
                             bloch_length_Nmax=float(np.hypot(Y[-1], Z[-1]))))
    return pd.DataFrame(rows)


def readout(ro):
    zcols = [c for c in ro.columns if c.startswith("Z_") and c.endswith("_hw")]
    A = np.zeros((16, 16))
    for _, r in ro.iterrows():
        b = int(r["step"])   # basis-state index (variant column may be parsed as int)
        for x in range(16):
            p = 1.0
            for c in zcols:
                qs = [int(ch) for ch in c[2:-3]]
                sgn = (-1) ** sum((x >> q) & 1 for q in qs)
                p += sgn * r[c]
            A[x, b] = p / 16
    marg = np.zeros((NQ, 2, 2))
    for q in range(NQ):
        for b in range(16):
            for x in range(16):
                marg[q, (x >> q) & 1, (b >> q) & 1] += A[x, b] / 8
    prod = np.zeros((16, 16))
    for b in range(16):
        for x in range(16):
            prod[x, b] = np.prod([marg[q, (x >> q) & 1, (b >> q) & 1] for q in range(NQ)])
    return A, marg, float(np.abs(A - prod).max())


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replicate", action="append", required=True)
    ap.add_argument("--backend", default="ibm_fez")
    ap.add_argument("--shots", type=int, default=2048)
    ap.add_argument("--design", default="full", choices=["full", "reduced"])
    a = ap.parse_args()
    for rep in a.replicate:
        t = tag(rep, a.backend, a.shots, a.design)
        out = Path(f"{t}_analysis"); out.mkdir(exist_ok=True)
        main_df = pd.read_csv(f"{t}_results_main.csv")
        s = condition_summary(main_df); s.to_csv(out/"condition_summary.csv")
        p = predictions(s, a.design); p.to_csv(out/"prediction_tests.csv", index=False)
        e = eps_fit(pd.read_csv(f"{t}_results_eps.csv")); e.to_csv(out/"eps_fit.csv", index=False)
        A, marg, corr = readout(pd.read_csv(f"{t}_results_readout.csv"))
        pd.DataFrame(A, index=[f"meas_{x:04b}" for x in range(16)],
                     columns=[f"prep_{b:04b}" for b in range(16)]).to_csv(out/"readout_assignment.csv")
        pd.set_option("display.width", 200)
        print("=" * 90); print(f"PROTECTED-TWIN ANALYSIS  rep{rep}"); print("=" * 90)
        cols = ["X_mean_RMSE", "Y_mean_RMSE", "Z_mean_RMSE", "Cij_mean_RMSE", "energy_RMSE",
                "Z_mean_pct_vs_bare", "Cij_mean_pct_vs_bare", "energy_pct_vs_bare"]
        print(s[cols].round(3).to_string())
        print("\nPre-registered predictions:"); print(p.round(3).to_string(index=False))
        print("\nPulse-area error from pulse trains (eps_same is the measurement, eps_twin the control):")
        print(e.round(5).to_string(index=False))
        print("\nReadout: P(correct) per qubit:", [round(0.5 * (marg[q, 0, 0] + marg[q, 1, 1]), 4) for q in range(NQ)],
              f"; max |A - product of marginals| = {corr:.4f} (0 = no correlated readout error)")
        (out/"summary.json").write_text(json.dumps({"replicate": rep, "predictions": p.to_dict("records"),
                                                     "readout_max_correlated_deviation": corr}, indent=2))
        print(f"\nOutputs in {out}/")


if __name__ == "__main__":
    main()
