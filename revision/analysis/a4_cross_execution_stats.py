#!/usr/bin/env python3
"""Reviewer R1.4, R1.5, R1.6, R1.8, R2.3, R2.4, R2.7, R3.2, R3.3.

(1) Per-run RMSE and change vs same-run Bare for runs 1-4 with per-run 95%
    shot-noise intervals (parametric bootstrap on Estimator SEs) and, separately,
    95% intervals from paired resampling of the ten trajectory points.
(2) Cross-execution table: all executions with all eight conditions
    (runs 1-3, run 4, Rep05, Rep06, Rep09, Rep10), relative change vs same-execution Bare.
(3) Two-class test: compiled windows that are exactly self-inverting under a
    common pulse-area error (XY4, every fractional T4) vs not (T4 d=0, T8).
(4) Pauli-sector decomposition of the energy error (Rep05/Rep06).
(5) Fairness/exposure table per window.
Outputs in revision/outputs/.
"""
import numpy as np, pandas as pd, json
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]; OUT = ROOT/"revision/outputs"
rng = np.random.default_rng(20261105); B = 10000
RUNS = {"Run 1": ROOT/"twin/fractional_rep1_results.csv", "Run 2": ROOT/"twin/fractional_rep2_results.csv",
        "Run 3": ROOT/"twin/fractional_rep3_results.csv",
        "Run 4": ROOT/"twinq/hardware_rq1_rq2_fractional_rep04_ibm_fez_2048shots_results_recovered.csv"}
OBS = [("energy", "Energy"), ("mz", "Mz"), ("cij", "Cij")]
def lab(m, d): return {"bare": "Bare", "xy4": "XY4", "t4": "T4", "t8": "T8", "t6": "T6"}[m] + ("" if (m != "t4" or abs(d) < 1e-12) else f"({d:+.3g})")
rmse = lambda e: np.sqrt(np.mean(e**2, axis=-1))

# ---------- (1) per-run tables ----------
rows = []
for run, f in RUNS.items():
    df = pd.read_csv(f).sort_values(["method", "delta", "step"])
    g = {(m, round(d, 4)): x for (m, d), x in df.groupby(["method", "delta"])}
    bare = g[("bare", 0.0)]
    for key, x in g.items():
        rec = dict(run=run, condition=lab(*key), method=key[0], delta=key[1])
        for o, O in OBS:
            e = x[f"{o}_error"].to_numpy(); se = x[f"{o}_stderr"].to_numpy()
            eb = bare[f"{o}_error"].to_numpy(); seb = bare[f"{o}_stderr"].to_numpy()
            r = rmse(e); rb = rmse(eb)
            dr = e + rng.normal(0, 1, (B, 10))*se; drb = eb + rng.normal(0, 1, (B, 10))*seb
            bs, bsb = rmse(dr), rmse(drb)
            # shot-noise interval centred on observed value (basic percentile of deviation)
            lo, hi = np.percentile(bs - bs.mean(), [2.5, 97.5]) + r
            d = bs - bsb; dlo, dhi = np.percentile(d - d.mean(), [2.5, 97.5]) + (r - rb)
            # trajectory-point resampling (paired with Bare at the same time points)
            idx = rng.integers(0, 10, (B, 10))
            rel_t = 100*(rmse(e[idx])/rmse(eb[idx]) - 1)
            rec.update({f"{O}_RMSE": r, f"{O}_shot_lo": lo, f"{O}_shot_hi": hi,
                        f"{O}_diff_vs_bare": r - rb, f"{O}_diff_shot_lo": dlo, f"{O}_diff_shot_hi": dhi,
                        f"{O}_rel_pct": 100*(r/rb - 1),
                        f"{O}_rel_time_lo": np.percentile(rel_t, 2.5), f"{O}_rel_time_hi": np.percentile(rel_t, 97.5),
                        f"{O}_mean_SE": se.mean()})
        rows.append(rec)
per_run = pd.DataFrame(rows); per_run.to_csv(OUT/"per_run_rmse_intervals.csv", index=False)

# ---------- (2) cross-execution ----------
ce = []
for run in RUNS:
    for _, r in per_run[per_run.run == run].iterrows():
        ce.append(dict(execution=run, condition=r.condition, method=r.method, delta=r.delta,
                       E=r.Energy_RMSE, Mz=r.Mz_RMSE, Cij=r.Cij_RMSE))
for rep in ["05", "06", "09", "10"]:
    s = pd.read_csv(ROOT/f"twinq/hardware_t2n_rep{rep}_ibm_fez_2048shots_mechdiag_v3_analysis/condition_sector_summary.csv")
    s = s[s.method != "t6"]   # T6 only in Rep09/Rep10; reported separately (a5)
    for _, r in s.iterrows():
        ce.append(dict(execution=f"Rep{rep}", condition=lab(r.method, r.delta), method=r.method, delta=round(r.delta, 4),
                       E=r.Energy_RMSE, Mz=r.Zmean_RMSE, Cij=r.ZZmean_RMSE))
ce = pd.DataFrame(ce)
for O in ["E", "Mz", "Cij"]:
    ce[f"d{O}_pct"] = ce.apply(lambda r: 100*(r[O]/ce[(ce.execution == r.execution) & (ce.method == "bare")][O].iloc[0] - 1), axis=1)
ce["class"] = ce.apply(lambda r: "Bare" if r.method == "bare" else ("B: not self-inverting (T4 d=0, T8)" if (r.method == "t8" or (r.method == "t4" and abs(r.delta) < 1e-12)) else "A: self-inverting (XY4, fractional T4)"), axis=1)
ce.to_csv(OUT/"cross_execution_rmse.csv", index=False)
print("=== Cross-execution RMSE change vs same-execution Bare (%) ===")
piv = ce[ce.method != "bare"].pivot_table(index="condition", columns="execution", values=["dE_pct", "dMz_pct", "dCij_pct"]).round(1)
print(piv.to_string())
# ---------- (3) two-class summary ----------
print("\n=== Class means per execution (RMSE) ===")
cl = ce.groupby(["execution", "class"])[["E", "Mz", "Cij"]].agg(["mean", "min", "max"]).round(3)
print(cl.to_string()); cl.to_csv(OUT/"two_class_summary.csv")
sep = []
for ex, x in ce.groupby("execution"):
    A = x[x["class"].str.startswith("A:")]; Bc = x[x["class"].str.startswith("B:")]
    for O in ["E", "Mz", "Cij"]:
        sep.append(dict(execution=ex, observable=O, classB_min=Bc[O].min(), classB_max=Bc[O].max(), classA_min=A[O].min(), classA_max=A[O].max(),
                        separated=("B>A" if Bc[O].min() > A[O].max() else "B<A" if Bc[O].max() < A[O].min() else "overlap")))
sep = pd.DataFrame(sep); sep.to_csv(OUT/"two_class_separation.csv", index=False)
print("\n=== Is every class-B value above/below every class-A value? ==="); print(sep.round(3).to_string(index=False))

# sign consistency counts
print("\n=== Sign consistency of change vs Bare across executions ===")
sc = []
for cond, x in ce[ce.method != "bare"].groupby("condition"):
    for O in ["E", "Mz", "Cij"]:
        v = x[f"d{O}_pct"]; sc.append(dict(condition=cond, observable=O, n=len(v), n_lower=int((v < 0).sum()), n_higher=int((v > 0).sum()), min_pct=v.min(), max_pct=v.max()))
sc = pd.DataFrame(sc); sc.to_csv(OUT/"sign_consistency.csv", index=False); print(sc.round(1).to_string(index=False))

# ---------- (4) energy sector decomposition ----------
J, HX, HZ = 0.2, 1.0, 0.1
dec = []
for rep in ["05", "06", "09", "10"]:
    t = pd.read_csv(ROOT/f"twinq/hardware_t2n_rep{rep}_ibm_fez_2048shots_mechdiag_v3_analysis/time_resolved_sector_data.csv")
    for (m, d), x in t.groupby(["method", "delta"]):
        eX = HX*4*(x.Xmean_hw - x.Xmean_ideal).to_numpy(); eZ = HZ*4*(x.Zmean_hw - x.Zmean_ideal).to_numpy(); eZZ = J*3*(x.ZZ_NN_hw - x.ZZ_NN_ideal).to_numpy()
        eE = (x.Energy_hw - x.Energy_ideal).to_numpy()
        assert np.allclose(eX + eZ + eZZ, eE, atol=1e-9), "sector sum != energy"
        mse = np.mean(eE**2)
        dec.append(dict(execution=f"Rep{rep}", condition=lab(m, round(d, 4)), E_RMSE=np.sqrt(mse),
                        RMS_X_term=np.sqrt(np.mean(eX**2)), RMS_Z_term=np.sqrt(np.mean(eZ**2)), RMS_ZZ_term=np.sqrt(np.mean(eZZ**2)),
                        share_X=np.mean(eX**2)/mse, share_Z=np.mean(eZ**2)/mse, share_ZZ=np.mean(eZZ**2)/mse,
                        share_cross=1 - (np.mean(eX**2) + np.mean(eZ**2) + np.mean(eZZ**2))/mse,
                        bias_X=eX.mean(), bias_Z=eZ.mean(), bias_ZZ=eZZ.mean(),
                        Ymean_RMSE=np.sqrt(np.mean((x.Ymean_hw - x.Ymean_ideal)**2))))
dec = pd.DataFrame(dec); dec.to_csv(OUT/"energy_sector_decomposition.csv", index=False)
print("\n=== Energy error by Hamiltonian sector (Rep05/Rep06) ==="); print(dec.round(3).to_string(index=False))

# ---------- (5) fairness / exposure table ----------
cal = json.load(open(ROOT/"twinq/hardware_t2n_rep05_ibm_fez_2048shots_mechdiag_v3_calibration_snapshot.json"))["properties"]["gates"]
e1 = np.mean([[p["value"] for p in g["parameters"] if p["name"] == "gate_error"][0] for g in cal if g["gate"] == "x" and g["qubits"] in ([0], [1], [2], [3])])
fair = []
for name, n, gaps, zw, selfinv in [("Bare", 0, [200], 1.0, "n/a"), ("XY4", 4, [36, 35, 35, 35, 35], .18, "yes"), ("T4 (d=0, XXXX)", 4, [36, 35, 35, 35, 35], .18, "no"),
                                   ("T4 (d!=0)", 4, [36, 35, 35, 35, 35], None, "yes"), ("T6", 6, [24, 24, 24, 23, 23, 23, 23], .12, "not checked (no QPY)"), ("T8", 8, [17]*8 + [16], .08, "no")]:
    fair.append(dict(window=name, pulses=n, pulse_time_ns=24*n, free_time_ns=4*sum(gaps), mean_gap_ns=4*np.mean(gaps),
                     first_order_Zdetuning_weight=zw, compiled_self_inverting_under_pulse_area_error=selfinv,
                     pulses_per_qubit_k40=40*n, summed_calibrated_1q_error_k40=40*n*e1))
fair = pd.DataFrame(fair); fair.to_csv(OUT/"fairness_exposure_table.csv", index=False)
print(f"\nmean calibrated 1q gate error q0-q3 (Rep05) = {e1:.2e}"); print(fair.to_string(index=False))
