#!/usr/bin/env python3
"""
t2n_injection_analysis_v1.py

Analysis of hardware_t2n_injection_v1.py jobs (no QPU access).

  python t2n_injection_analysis_v1.py --replicate 14 [--backend ibm_fez] [--no-model]

Outputs in <tag>_analysis/: condition_summary.csv, eps_fit.csv, dose_response.csv,
prediction_tests.csv, summary.json; a compact report is printed.

Pre-registered predictions (fixed before data):
 P1a every same-sign injected window (eta = 0.005, 0.010, 0.020) has an Mz excess over
     XY4 > 0.05 (a nonzero net rotation acts on every qubit).
 P1b paired: at eta = 0.010 and 0.020 the same-sign window exceeds the twin window with the
     same pulse magnitude by > 0.05 in Mz RMSE (same pulses, only the signs differ).
 P1c the model (executed gate lists, per-qubit eps measured by the pulse trains of the same
     job, 50-kHz quasi-static detuning) ranks the four same-sign conditions (compiled XXXX and
     eta = 0.005, 0.010, 0.020) like the hardware: Spearman >= 0.8.
 P1-mono (informative only, not a pass/fail criterion): monotonic ordering in the mean-field
     dose |4*pi*(eta - eps_eff)|. This is not expected to hold when the per-qubit eps have
     mixed signs or when the accumulated rotation over 40 windows exceeds pi; the offline
     synthetic test fails it even on model-generated data, so it is reported, not tested.
 P2 twin-injection windows (eta = 0.010, 0.020): Mz RMSE within XY4 +/- 0.03.
 P3 optimization-level-0 T4 and T8: Mz RMSE within XY4 +/- 0.03.
 P4 N = 6: compiled T4 Mz excess over XY4 > 0.05, protected T4 within XY4 +/- 0.03.
"""
Design "gapfill" (--design gapfill; second-device run, file tag injection_v1_gapfill):
 G1 N=4: compiled T4 and T8 Mz excess over XY4 > 0.05; protected T4, T8, T6 within XY4 +/- 0.03
 G2 N=4: T8 inject_protected (designed T8 phases, pulses (1-0.02)pi) within XY4 +/- 0.03
 G3 N=6: compiled T8 excess > 0.05; protected T6 and T8 within XY4 +/- 0.03;
    compiled T6 reported (informative; predicted intermediate)
 G4 (informative, two-sided) sign of the compiled-T4/T8 Cij change vs Bare, compared with
    Rep13 on the same device ('reproduced' if the same sign)
 G5 readout: per-qubit assignment fidelity and max |A - product of marginals| from the full
    16x16 matrix; readout-corrected Cij (each pair's measured 2-qubit distribution, from
    Z_i, Z_j, Z_iZ_j, is corrected with the pair's 4x4 assignment matrix marginalized from
    the measured 16x16 matrix, spectator states averaged uniformly; exact for pair
    observables when spectator dependence is weak) and whether the sign of the compiled
    T4/T8 Cij change vs Bare survives the correction.
"""
import argparse, itertools, json, math, sys
from pathlib import Path
import numpy as np, pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "revision" / "analysis"))
sys.path.insert(0, str(HERE))
J, HX, HZ = 0.2, 1.0, 0.1
BAND = 0.03


def tag(rep, backend, shots):
    return f"hardware_t2n_rep{rep}_{backend}_{shots}shots_injection_v1"


def derived(df, n, suf):
    X = df[[f"X{i}_{suf}" for i in range(n)]]
    Z = df[[f"Z{i}_{suf}" for i in range(n)]]
    pairs = list(itertools.combinations(range(n), 2))
    nn = [(i, i + 1) for i in range(n - 1)]
    out = pd.DataFrame(index=df.index)
    out["X_mean"] = X.mean(axis=1)
    out["Y_mean"] = df[[f"Y{i}_{suf}" for i in range(n)]].mean(axis=1)
    out["Z_mean"] = Z.mean(axis=1)
    out["Cij_mean"] = df[[f"ZZ{i}{j}_{suf}" for i, j in pairs]].mean(axis=1)
    out["energy"] = HX * X.sum(axis=1) + HZ * Z.sum(axis=1) + J * df[[f"ZZ{i}{j}_{suf}" for i, j in nn]].sum(axis=1)
    return out


def ckey(r):
    return f"N{int(r['n'])}:{r['method']}:{r['variant']}:eta={float(r['eta']):+.4f}"


def summary(df, n):
    err = derived(df, n, "hw") - derived(df, n, "ideal")
    df = df.assign(n=n)
    err["cond"] = df.apply(ckey, axis=1)
    rows = []
    for c, g in err.groupby("cond"):
        r = {"condition": c, "n_points": len(g)}
        for o in ["X_mean", "Y_mean", "Z_mean", "Cij_mean", "energy"]:
            r[f"{o}_RMSE"] = float(np.sqrt(np.mean(g[o] ** 2)))
        rows.append(r)
    s = pd.DataFrame(rows).set_index("condition")
    b = s.loc[f"N{n}:bare:compiled:eta=+0.0000"]
    for o in ["Z_mean", "Cij_mean", "energy"]:
        s[f"{o}_pct_vs_bare"] = 100 * (s[f"{o}_RMSE"] / b[f"{o}_RMSE"] - 1)
    return s


def eps_fit(eps):
    rows = []
    for q in range(4):
        for fam in ("eps_same", "eps_twin"):
            g = eps[eps.method == fam].sort_values("step")
            N = g["step"].to_numpy(float)
            ang = np.unwrap(np.arctan2(-g[f"Y{q}_hw"].to_numpy(), g[f"Z{q}_hw"].to_numpy()))
            slope = float(np.polyfit(N, ang, 1)[0])
            rows.append(dict(qubit=q, family=fam, rad_per_pulse=slope, eps_estimate=slope / math.pi))
    return pd.DataFrame(rows)


def model_predictions(qpy_path, chain4, eps_q, sigma, samples):
    """Simulate the executed N = 4 circuits with the measured per-qubit eps (simulation only)."""
    from qiskit import qpy
    import inj_sim
    cat = inj_sim.catalog(4)
    want = {("xy4", "compiled"), ("t4", "compiled"), ("t4", "inject_same"), ("t4", "inject_twin"),
            ("t4", "protected"), ("t4", "opt0"), ("t8", "opt0"), ("bare", "compiled")}
    rows = []
    for c in qpy.load(open(qpy_path, "rb")):
        m = c.metadata
        if m.get("kind") != "main4" or (m["method"], m["variant"]) not in want:
            continue
        sim = inj_sim.run_circuit(c, chain4, eps_q, sigma, samples)
        o = sim.expect(cat)
        rows.append({"method": m["method"], "variant": m["variant"], "eta": m["eta"], "step": m["step"],
                     **{f"{k}_model": v for k, v in o.items()}})
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replicate", required=True)
    ap.add_argument("--backend", default="ibm_fez")
    ap.add_argument("--shots", type=int, default=2048)
    ap.add_argument("--no-model", action="store_true")
    ap.add_argument("--sigma", type=float, default=5e4, help="model quasi-static detuning (Hz)")
    ap.add_argument("--samples", type=int, default=100)
    a = ap.parse_args()
    t = tag(a.replicate, a.backend, a.shots)
    out = Path(f"{t}_analysis"); out.mkdir(exist_ok=True)
    man = json.loads(Path(f"{t}_manifest.json").read_text())
    m4 = pd.read_csv(f"{t}_results_main4.csv"); m6 = pd.read_csv(f"{t}_results_main6.csv")
    s4, s6 = summary(m4, 4), summary(m6, 6)
    pd.concat([s4, s6]).to_csv(out / "condition_summary.csv")
    e = eps_fit(pd.read_csv(f"{t}_results_eps.csv")); e.to_csv(out / "eps_fit.csv", index=False)
    eps_q = e[e.family == "eps_same"].sort_values("qubit").eps_estimate.to_numpy()
    eps_eff = float(np.mean(eps_q))

    g = lambda s, k, o="Z_mean": float(s.loc[k, f"{o}_RMSE"])
    xy4 = g(s4, "N4:xy4:compiled:eta=+0.0000")
    dose = [{"condition": "N4:t4:compiled:eta=+0.0000", "eta": 0.0, "net_rad": 4 * math.pi * abs(eps_eff)}]
    for eta in (0.005, 0.010, 0.020):
        dose.append({"condition": f"N4:t4:inject_same:eta={eta:+.4f}", "eta": eta,
                     "net_rad": 4 * math.pi * abs(eta - eps_eff)})
    dose = pd.DataFrame(dose)
    dose["rms_net_rad_per_qubit"] = [4 * math.pi * float(np.sqrt(np.mean((eps_q if e_ == 0 else (e_ - eps_q)) ** 2)))
                                     for e_ in dose.eta]
    dose["Mz_excess_hw"] = [g(s4, c) - xy4 for c in dose.condition]

    if not a.no_model:
        mod = model_predictions(f"{t}_circuits.qpy", man["chain4"], eps_q, a.sigma, a.samples)
        ref = json.loads(Path(f"{t}_target_ideal_reference_N4.json").read_text())
        mod["Z_mean_model"] = mod[[f"Z{i}_model" for i in range(4)]].mean(axis=1)
        mod["Z_mean_ideal"] = [np.mean([ref[str(k)]["observables"][f"Z{i}"] for i in range(4)]) for k in mod.step]
        mrmse = {(r.method, r.variant, round(r.eta, 4)): float(np.sqrt(np.mean((g_.Z_mean_model - g_.Z_mean_ideal) ** 2)))
                 for r, g_ in [(gg.iloc[0], gg) for _, gg in mod.groupby(["method", "variant", "eta"])]}
        mxy4 = mrmse[("xy4", "compiled", 0.0)]
        keys = [("t4", "compiled", 0.0)] + [("t4", "inject_same", e_) for e_ in (0.005, 0.010, 0.020)]
        dose["Mz_excess_model"] = [mrmse[k] - mxy4 for k in keys]
    dose.to_csv(out / "dose_response.csv", index=False)

    tests = []
    same = [g(s4, f"N4:t4:inject_same:eta={e_:+.4f}") - xy4 for e_ in (0.005, 0.010, 0.020)]
    tests.append(dict(test="P1a", statement="every same-sign injected window: Mz excess over XY4 > 0.05",
                      value=" ".join(f"{x:+.3f}" for x in same), result="PASS" if min(same) > 0.05 else "FAIL"))
    for e_ in (0.010, 0.020):
        dpair = g(s4, f"N4:t4:inject_same:eta={e_:+.4f}") - g(s4, f"N4:t4:inject_twin:eta={e_:+.4f}")
        tests.append(dict(test="P1b", statement=f"same-sign minus twin at eta={e_} > 0.05 (Mz RMSE)",
                          value=f"{dpair:+.3f}", result="PASS" if dpair > 0.05 else "FAIL"))
    if "Mz_excess_model" in dose:
        rho = pd.Series(dose.Mz_excess_hw.values).rank().corr(pd.Series(dose.Mz_excess_model.values).rank())
        tests.append(dict(test="P1c", statement="model ranks the 4 same-sign conditions like hardware (Spearman >= 0.8)",
                          value=f"{rho:.2f}; max |hw-model| = {np.max(np.abs(dose.Mz_excess_hw - dose.Mz_excess_model)):.3f}",
                          result="PASS" if rho >= 0.8 else "FAIL"))
    d = dose.sort_values("net_rad")
    mono = bool(all(b_ >= a_ - 0.02 for a_, b_ in zip(d.Mz_excess_hw, d.Mz_excess_hw.iloc[1:])))
    tests.append(dict(test="P1-mono", statement="(informative) monotonic in mean-field dose |4pi(eta-eps_eff)|",
                      value=" ".join(f"{x:.3f}" for x in d.Mz_excess_hw), result="yes" if mono else "no (expected; see docstring)"))
    for eta in (0.010, 0.020):
        v = g(s4, f"N4:t4:inject_twin:eta={eta:+.4f}")
        tests.append(dict(test="P2", statement=f"twin injection eta={eta} within XY4 +/- {BAND}",
                          value=f"{v:.3f} vs {xy4:.3f}", result="PASS" if abs(v - xy4) <= BAND else "FAIL"))
    for mth in ("t4", "t8"):
        v = g(s4, f"N4:{mth}:opt0:eta=+0.0000")
        tests.append(dict(test="P3", statement=f"{mth.upper()} at optimization level 0 within XY4 +/- {BAND}",
                          value=f"{v:.3f} vs {xy4:.3f}", result="PASS" if abs(v - xy4) <= BAND else "FAIL"))
    x6 = g(s6, "N6:xy4:compiled:eta=+0.0000")
    c6, p6 = g(s6, "N6:t4:compiled:eta=+0.0000"), g(s6, "N6:t4:protected:eta=+0.0000")
    tests.append(dict(test="P4a", statement="N=6 compiled T4 Mz excess over XY4 > 0.05",
                      value=f"{c6 - x6:+.3f}", result="PASS" if c6 - x6 > 0.05 else "FAIL"))
    tests.append(dict(test="P4b", statement=f"N=6 protected T4 within XY4 +/- {BAND}",
                      value=f"{p6:.3f} vs {x6:.3f}", result="PASS" if abs(p6 - x6) <= BAND else "FAIL"))
    tests = pd.DataFrame(tests); tests.to_csv(out / "prediction_tests.csv", index=False)
    (out / "summary.json").write_text(json.dumps({"replicate": a.replicate, "backend": a.backend,
                                                  "eps_per_qubit": eps_q.tolist(), "eps_eff": eps_eff,
                                                  "tests": tests.to_dict("records")}, indent=2))
    pd.set_option("display.width", 220)
    cols = ["X_mean_RMSE", "Y_mean_RMSE", "Z_mean_RMSE", "Cij_mean_RMSE", "energy_RMSE", "Z_mean_pct_vs_bare"]
    print("=" * 96); print(f"INJECTION ANALYSIS rep{a.replicate} ({a.backend})"); print("=" * 96)
    print(pd.concat([s4, s6])[cols].round(3).to_string())
    print("\nPulse-area error (eps_same = measurement, eps_twin = control):"); print(e.round(5).to_string(index=False))
    print(f"eps_eff (mean of chain) = {eps_eff:+.5f}")
    print("\nDose response:"); print(dose.round(4).to_string(index=False))
    print("\nPre-registered predictions:"); print(tests.to_string(index=False))
    print(f"\nOutputs in {out}/")


if __name__ == "__main__":
    main()
