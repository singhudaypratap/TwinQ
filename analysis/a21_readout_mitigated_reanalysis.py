#!/usr/bin/env python3
"""
a21: readout-mitigated re-analysis of every archived execution that carries a full 16-state
readout calibration (Rep11, Rep12, Rep13 on four qubits; Rep16, Rep18 four-qubit block). Offline.

Readout model. For each prepared basis state b the calibration circuits give the measured
Z-string expectations m_S(b) for all 15 non-empty subsets S of the chain. With t_T(b) =
prod_{i in T} (-1)^{b_i} the ideal values, the readout channel acts linearly on Z-strings,
m = Lambda t, and Lambda = M W^{-1} is obtained exactly from the 16 calibration states
(this includes correlated readout and readout crosstalk). The main circuits only carry Z-strings of
weight <= 2, so the correction inverts Lambda restricted to the 11 strings of weight <= 2 (the
neglected couplings to weight-3 and weight-4 strings are reported as 'max_dropped_coupling').
X_i and Y_i are measured after a basis rotation with the same readout and are corrected with the
single-qubit block of Lambda.
Outputs, per execution and condition: Mz, Cij (mean of the six ZZ pairs) and energy trajectory
RMSE, raw and readout-corrected, plus the compiled-minus-XY4 and compiled-minus-protected
differences. The raw values are checked against the archived condition_summary.csv.
Writes outputs/readout_mitigated_reanalysis.csv
"""
import csv
import itertools
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TQ = ROOT / "twinq"
OUT = ROOT / "outputs"
J, HX, HZ = 0.2, 1.0, 0.1
NQ = 4
PAIRS = [(0, 1), (1, 2), (2, 3), (0, 2), (1, 3), (0, 3)]
NN = [(0, 1), (1, 2), (2, 3)]
RUNS = {
    "Rep11 (fez)": ("hardware_t2n_rep11_ibm_fez_2048shots_protected_twin_v1", "results_main.csv"),
    "Rep12 (fez)": ("hardware_t2n_rep12_ibm_fez_2048shots_protected_twin_v1", "results_main.csv"),
    "Rep13 (marrakesh)": ("hardware_t2n_rep13_ibm_marrakesh_2048shots_protected_twin_v1_reduced", "results_main.csv"),
    "Rep16 (marrakesh)": ("hardware_t2n_rep16_ibm_marrakesh_2048shots_injection_v1_gapfill", "results_main4.csv"),
    "Rep18 (marrakesh)": ("hardware_t2n_rep18_ibm_marrakesh_2048shots_injection_v1_gapfill", "results_main4.csv"),
}
SUBSETS = [()] + [s for k in range(1, NQ + 1) for s in itertools.combinations(range(NQ), k)]


def lam_from_calibration(ro):
    M = np.zeros((16, 16)); W = np.zeros((16, 16))
    for col, (_, r) in enumerate(ro.iterrows()):
        bits = str(r["variant"]).zfill(NQ)
        b = [int(bits[NQ - 1 - i]) for i in range(NQ)]          # rightmost character is qubit 0
        for si, S in enumerate(SUBSETS):
            W[si, col] = np.prod([(-1) ** b[i] for i in S]) if S else 1.0
            M[si, col] = 1.0 if not S else float(r["Z_" + "".join(map(str, S)) + "_hw"])
    return M @ np.linalg.inv(W)


def correct_rows(df, Lam):
    low = [i for i, S in enumerate(SUBSETS) if len(S) <= 2]
    high = [i for i, S in enumerate(SUBSETS) if len(S) > 2]
    L = Lam[np.ix_(low, low)]
    dropped = np.abs(Lam[np.ix_(low, high)]).max()
    Linv = np.linalg.inv(L)
    out = df.copy()
    for idx, r in df.iterrows():
        m = []
        for i in low:
            S = SUBSETS[i]
            if not S: m.append(1.0)
            elif len(S) == 1: m.append(r[f"Z{S[0]}_hw"])
            else: m.append(r[f"ZZ{S[0]}{S[1]}_hw"])
        t = Linv @ np.array(m)
        for k, i in enumerate(low):
            S = SUBSETS[i]
            if len(S) == 1: out.at[idx, f"Z{S[0]}_hw"] = t[k]
            elif len(S) == 2: out.at[idx, f"ZZ{S[0]}{S[1]}_hw"] = t[k]
        for q in range(NQ):
            iq = SUBSETS.index((q,))
            a, b0 = Lam[iq, iq], Lam[iq, 0]
            for P in "XY":
                out.at[idx, f"{P}{q}_hw"] = (r[f"{P}{q}_hw"] - b0) / a
    return out, dropped


def derived(r, kind):
    g = lambda n: r[f"{n}_{kind}"]
    return dict(Mz=np.mean([g(f"Z{i}") for i in range(NQ)]),
                Cij=np.mean([g(f"ZZ{i}{j}") for i, j in PAIRS]),
                E=J * sum(g(f"ZZ{i}{j}") for i, j in NN) + HX * sum(g(f"X{i}") for i in range(NQ))
                + HZ * sum(g(f"Z{i}") for i in range(NQ)))


def rmse_table(df):
    keycols = [c for c in ("method", "variant", "delta", "eta") if c in df.columns]
    res = {}
    for key, g in df.groupby(keycols):
        if "eta" in keycols and abs(float(key[keycols.index("eta")])) > 1e-12:
            continue
        d = [(derived(r, "hw"), derived(r, "ideal")) for _, r in g.iterrows()]
        k = f"{key[0]}:{key[1]}:{float(key[2]):+.3f}"
        res[k] = {o: float(np.sqrt(np.mean([(h[o] - i[o]) ** 2 for h, i in d]))) for o in ("Mz", "Cij", "E")}
    return res


def main():
    OUT.mkdir(exist_ok=True)
    rows = []
    for run, (stem, mainf) in RUNS.items():
        df = pd.read_csv(TQ / f"{stem}_{mainf}")
        df = df[df["kind"].astype(str).str.startswith("main")]
        ro = pd.read_csv(TQ / f"{stem}_results_readout.csv", dtype={"variant": str})
        Lam = lam_from_calibration(ro)
        dfc, dropped = correct_rows(df, Lam)
        raw, cor = rmse_table(df), rmse_table(dfc)
        # check raw against the archived summary
        summ = pd.read_csv(TQ / f"{stem}_analysis" / "condition_summary.csv")
        chk = []
        for _, s in summ.iterrows():
            parts = str(s["condition"]).split(":")
            if parts[0] in ("N4", "N6"):
                if parts[0] == "N6":
                    continue
                parts = parts[1:]
            if len(parts) < 3 or "eta" in parts[2] and "+0.0000" not in parts[2]:
                continue
            if "eta" in parts[2]:
                k = f"{parts[0]}:{parts[1]}:+0.000"
            else:
                k = f"{parts[0]}:{parts[1]}:{float(parts[2].replace('delta=', '')):+.3f}"
            if k in raw and "Z_mean_RMSE" in s:
                chk.append(abs(raw[k]["Mz"] - s["Z_mean_RMSE"]))
        print(f"\n{run}: max |raw Mz RMSE - archived| = {max(chk) if chk else float('nan'):.1e}; "
              f"largest dropped readout coupling {dropped:.4f}")
        ref = "xy4:compiled:+0.000"
        for k in sorted(raw):
            r = dict(run=run, condition=k, max_dropped_coupling=dropped)
            for o in ("Mz", "Cij", "E"):
                r[f"{o}_raw"], r[f"{o}_corr"] = raw[k][o], cor[k][o]
                r[f"{o}_raw_minus_xy4"] = raw[k][o] - raw[ref][o]
                r[f"{o}_corr_minus_xy4"] = cor[k][o] - cor[ref][o]
            rows.append(r)
            print(f"  {k:24s} Mz {raw[k]['Mz']:.3f}->{cor[k]['Mz']:.3f} (vs XY4 {r['Mz_raw_minus_xy4']:+.3f}->{r['Mz_corr_minus_xy4']:+.3f})"
                  f"  Cij {raw[k]['Cij']:.3f}->{cor[k]['Cij']:.3f}  E {raw[k]['E']:.3f}->{cor[k]['E']:.3f}")
    with (OUT / "readout_mitigated_reanalysis.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


if __name__ == "__main__":
    main()
