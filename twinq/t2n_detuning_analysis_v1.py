#!/usr/bin/env python3
"""
t2n_detuning_analysis_v1.py

Analysis of hardware_t2n_detuning_v1.py jobs (no QPU access).

  python t2n_detuning_analysis_v1.py --replicate 15 [--backend ibm_fez] [--no-model]

Sign convention (same for programmed and intrinsic detuning D):
  U(t) = exp(-i*pi*D*t*Z) = RZ(2*pi*D*t);  Ramsey on |+>: phase atan2(<Y>,<X>) = +2*pi*D*tau.

Outputs in <tag>_analysis/: ramsey_fit.csv, condition_summary.csv, slopes.csv,
prediction_tests.csv, summary.json.

Pre-registered predictions (fixed before data):
 P1 Bare X-sector bias (mean over the five trajectory points of hx*sum_i (<X_i>_hw - <X_i>_ideal))
    is monotonic in the programmed detuning D_prog (-10, -5, 0, +5, +10 kHz), and its linear
    slope is within a factor 2 of the detuning model (executed circuits, intrinsic detuning
    measured by Part B of the same job); offline reference value ~ +0.045 per kHz.
 P2 XY4 slope (D_prog = -10, 0, +10 kHz) smaller in magnitude than the Bare slope by > 2x.
 P3 the D_prog at which the Bare X-sector bias crosses zero lies within +/-5 kHz of
    -(mean intrinsic detuning measured by Ramsey): the programmed detuning compensates the
    intrinsic one. The model-predicted crossing is reported alongside. The Ramsey fit uses
    only the leading points with contrast > 0.3; if fewer than 3 remain on any qubit,
    P3 is reported INCONCLUSIVE (not PASS/FAIL).
 P4 control: echo phases (taus read from the results; default 16, 32 us) |phase| < 0.3 rad on every qubit.
"""
import argparse, json, math, sys
from pathlib import Path
import numpy as np, pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "revision" / "analysis"))
J, HX, HZ = 0.2, 1.0, 0.1
NN = [(0, 1), (1, 2), (2, 3)]
PAIRS = [(0, 1), (1, 2), (2, 3), (0, 2), (1, 3), (0, 3)]
MODEL_REF_SLOPE = 0.045
MIN_CONTRAST = 0.3


def tag(rep, backend, shots):
    return f"hardware_t2n_rep{rep}_{backend}_{shots}shots_detuning_v1"


def ramsey_fit(r):
    rows, d_int = [], []
    ram = r[r.kind == "ramsey"].sort_values("step")
    tau = ram["tau_us"].astype(float).to_numpy() * 1e-6
    for q in range(4):
        X, Y = ram[f"X{q}_hw"].to_numpy(), ram[f"Y{q}_hw"].to_numpy()
        ok = np.hypot(X, Y) > MIN_CONTRAST           # fit only points with usable Ramsey contrast
        ok = np.cumprod(ok).astype(bool)              # stop at the first point below threshold
        if ok.sum() >= 3:
            ph = np.unwrap(np.arctan2(Y[ok], X[ok]))
            slope, icpt = np.polyfit(tau[ok], ph, 1)
            d = slope / (2 * math.pi)
        else:
            slope, icpt, d = float("nan"), float("nan"), float("nan")
        d_int.append(d)
        echo = r[r.kind == "echo"].sort_values("step")
        eph = np.arctan2(echo[f"Y{q}_hw"], echo[f"X{q}_hw"]).to_numpy()
        etau = [int(round(float(t))) for t in echo["tau_us"]]      # echo grid read from the results
        rows.append(dict(qubit=q, detuning_khz=d / 1e3, intercept_rad=icpt, n_points_fit=int(ok.sum()),
                         contrast_tau_max=float(np.hypot(X[-1], Y[-1])),
                         **{f"echo_phase_tau{t}": float(v) for t, v in zip(etau, eph)}))
    return pd.DataFrame(rows), np.array(d_int)


def sector(df, suf):
    X = df[[f"X{i}_{suf}" for i in range(4)]].sum(axis=1)
    Z = df[[f"Z{i}_{suf}" for i in range(4)]].sum(axis=1)
    ZZ = df[[f"ZZ{i}{j}_{suf}" for i, j in NN]].sum(axis=1)
    return HX * X, HZ * Z, J * ZZ


def condition_summary(m):
    eXh, eZh, eZZh = sector(m, "hw")
    eXi, eZi, eZZi = sector(m, "ideal")
    m = m.assign(dEX=eXh - eXi, dE=(eXh + eZh + eZZh) - (eXi + eZi + eZZi),
                 dMz=m[[f"Z{i}_hw" for i in range(4)]].mean(axis=1) - m[[f"Z{i}_ideal" for i in range(4)]].mean(axis=1))
    rows = []
    for (meth, d), g in m.groupby(["method", "d_khz"]):
        rows.append(dict(method=meth, d_khz=d, X_sector_bias=g.dEX.mean(), energy_RMSE=float(np.sqrt(np.mean(g.dE ** 2))),
                         Mz_RMSE=float(np.sqrt(np.mean(g.dMz ** 2))), energy_bias=g.dE.mean()))
    return pd.DataFrame(rows).sort_values(["method", "d_khz"])


def model_bias(tagname, d_int, sigma=0.0, S=1):
    """X-sector bias predicted by the detuning model for every main condition."""
    import detune_sim as DS
    from qiskit import qpy
    ref = json.loads(Path(f"{tagname}_target_ideal_reference.json").read_text())
    rows = []
    for c in qpy.load(open(f"{tagname}_circuits.qpy", "rb")):
        md = c.metadata
        if md["kind"] != "main":
            continue
        o = DS.observables(DS.run(c, md["physical_chain"], d_int, sigma, S))
        ideal = ref[str(md["step"])]["observables"]
        rows.append(dict(method=md["method"], d_khz=float(md["d_khz"]), step=int(md["step"]),
                         dEX=HX * sum(o[f"X{i}"] - ideal[f"X{i}"] for i in range(4))))
    return pd.DataFrame(rows).groupby(["method", "d_khz"]).dEX.mean().reset_index().rename(columns={"dEX": "model_X_sector_bias"})


def crossing(d, b):
    s, i = np.polyfit(d, b, 1)
    return s, (-i / s if abs(s) > 1e-12 else float("nan"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replicate", required=True)
    ap.add_argument("--backend", default="ibm_fez")
    ap.add_argument("--shots", type=int, default=2048)
    ap.add_argument("--no-model", action="store_true")
    a = ap.parse_args()
    t = tag(a.replicate, a.backend, a.shots)
    out = Path(f"{t}_analysis"); out.mkdir(exist_ok=True)
    main_df = pd.read_csv(f"{t}_results_main.csv")
    ram_df = pd.read_csv(f"{t}_results_ramsey.csv")
    rf, d_int = ramsey_fit(ram_df); rf.to_csv(out / "ramsey_fit.csv", index=False)
    cs = condition_summary(main_df)
    if not a.no_model:
        cs = cs.merge(model_bias(t, np.nan_to_num(d_int)), on=["method", "d_khz"], how="left")
    cs.to_csv(out / "condition_summary.csv", index=False)
    bare, xy4 = cs[cs.method == "bare"], cs[cs.method == "xy4"]
    s_b, x0_b = crossing(bare.d_khz, bare.X_sector_bias)
    s_x, _ = crossing(xy4.d_khz, xy4.X_sector_bias)
    s_bm, x0_bm = crossing(bare.d_khz, bare.model_X_sector_bias) if "model_X_sector_bias" in cs else (MODEL_REF_SLOPE, float("nan"))
    diffs = np.diff(bare.sort_values("d_khz").X_sector_bias.to_numpy())
    mono = bool(np.all(diffs > 0) or np.all(diffs < 0))
    ratio = s_b / s_bm if s_bm else float("nan")
    mean_dint_khz = float(np.nanmean(d_int) / 1e3) if np.any(np.isfinite(d_int)) else float("nan")
    echo_max = float(np.max(np.abs(rf[[c for c in rf.columns if c.startswith("echo_phase_tau")]].to_numpy())))
    tests = pd.DataFrame([
        dict(test="P1", statement="Bare X-sector bias monotonic in D_prog; slope within 2x of model",
             value=f"monotonic={mono}, slope={s_b:+.4f}/kHz, model={s_bm:+.4f}/kHz, ratio={ratio:.2f}",
             result="PASS" if mono and 0.5 <= ratio <= 2.0 else "FAIL"),
        dict(test="P2", statement="|XY4 slope| < |Bare slope| / 2",
             value=f"XY4 {s_x:+.4f}/kHz vs Bare {s_b:+.4f}/kHz (ratio {abs(s_x / s_b) if s_b else float('nan'):.2f})",
             result="PASS" if abs(s_x) < abs(s_b) / 2 else "FAIL"),
        dict(test="P3", statement="Bare zero crossing within +/-5 kHz of -(mean Ramsey detuning)",
             value=f"crossing {x0_b:+.2f} kHz, -(mean D_int) {-mean_dint_khz:+.2f} kHz, model crossing {x0_bm:+.2f} kHz",
             result=("INCONCLUSIVE (Ramsey contrast < 0.3 on some qubit)" if not np.all(np.isfinite(d_int))
                     else "PASS" if abs(x0_b + mean_dint_khz) <= 5.0 else "FAIL")),
        dict(test="P4", statement="echo control |phase| < 0.3 rad on every qubit",
             value=f"max |echo phase| = {echo_max:.3f} rad", result="PASS" if echo_max < 0.3 else "FAIL"),
    ])
    tests.to_csv(out / "prediction_tests.csv", index=False)
    pd.DataFrame([dict(bare_slope_per_khz=s_b, xy4_slope_per_khz=s_x, model_bare_slope_per_khz=s_bm,
                       bare_zero_crossing_khz=x0_b, model_zero_crossing_khz=x0_bm,
                       mean_intrinsic_detuning_khz=mean_dint_khz)]).to_csv(out / "slopes.csv", index=False)
    (out / "summary.json").write_text(json.dumps({"replicate": a.replicate, "tests": tests.to_dict("records"),
                                                  "intrinsic_detuning_khz": (d_int / 1e3).tolist()}, indent=2))
    pd.set_option("display.width", 200)
    print("=" * 90); print(f"DETUNING TEST ANALYSIS  rep{a.replicate}  ({t})"); print("=" * 90)
    print("Ramsey (intrinsic detuning, convention U = RZ(2*pi*D*t)):"); print(rf.round(4).to_string(index=False))
    print("\nConditions:"); print(cs.round(4).to_string(index=False))
    print("\nPre-registered predictions:"); print(tests.to_string(index=False))
    print(f"\nOutputs in {out}/")


if __name__ == "__main__":
    main()
