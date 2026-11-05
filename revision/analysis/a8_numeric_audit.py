#!/usr/bin/env python3
"""Independent numeric audit (revision task D). Recomputes, from the lowest-level
archived data available, the numbers quoted in the revised manuscript.
Sources: runs 1-4 result CSVs; Rep05/Rep06 raw recovered job JSON (evs) mapped
through the recorded interleave order; Rep09/Rep10 raw result CSVs; Rep11/Rep12
raw result CSVs (main, eps, readout); job audit files. Prints a report."""
import json, math, itertools, re
from pathlib import Path
import numpy as np, pandas as pd
R = Path(__file__).resolve().parents[2]; TQ = R/"twinq"; TW = R/"twin"
J, HX, HZ = 0.2, 1.0, 0.1
PAIRS = [(0, 1), (1, 2), (2, 3), (0, 2), (1, 3), (0, 3)]; NN = PAIRS[:3]
NAMES = [f"X{i}" for i in range(4)] + [f"Y{i}" for i in range(4)] + [f"Z{i}" for i in range(4)] + [f"ZZ{i}{j}" for i, j in PAIRS]
rmse = lambda e: float(np.sqrt(np.mean(np.asarray(e)**2)))
out = []
def P(*a): s = " ".join(str(x) for x in a); print(s); out.append(s)

def derive(d):
    """d: dict name->array. returns dict of derived arrays"""
    X = np.mean([d[f"X{i}"] for i in range(4)], 0); Y = np.mean([d[f"Y{i}"] for i in range(4)], 0)
    Z = np.mean([d[f"Z{i}"] for i in range(4)], 0)
    C = np.mean([d[f"ZZ{i}{j}"] for i, j in PAIRS], 0); NNm = np.mean([d[f"ZZ{i}{j}"] for i, j in NN], 0)
    EX = HX*sum(d[f"X{i}"] for i in range(4)); EZ = HZ*sum(d[f"Z{i}"] for i in range(4)); EZZ = J*sum(d[f"ZZ{i}{j}"] for i, j in NN)
    return dict(X=X, Y=Y, Mz=Z, Cij=C, NN=NNm, E=EX+EZ+EZZ, EX=EX, EZ=EZ, EZZ=EZZ)

# ---------------- runs 1-4 ----------------
runs = {"Run 1": TW/"fractional_rep1_results.csv", "Run 2": TW/"fractional_rep2_results.csv", "Run 3": TW/"fractional_rep3_results.csv",
        "Run 4": TQ/"hardware_rq1_rq2_fractional_rep04_ibm_fez_2048shots_results_recovered.csv"}
lab = lambda m, d: {"bare": "Bare", "xy4": "XY4", "t4": "T4", "t8": "T8", "t6": "T6"}[m] + ("" if (m != "t4" or abs(d) < 1e-12) else f"({d:+.3g})")
rows = []
for run, f in runs.items():
    df = pd.read_csv(f)
    for (m, d), g in df.groupby(["method", "delta"]):
        g = g.sort_values("step")
        # recompute errors from hw - ref (not the stored error column)
        rows.append(dict(execution=run, cond=lab(m, round(d, 4)), method=m, delta=round(d, 4),
                         E=rmse(g.energy_hw-g.energy_ref), Mz=rmse(g.mz_hw-g.mz_ref), Cij=rmse(g.cij_hw-g.cij_ref),
                         Ebias=float((g.energy_hw-g.energy_ref).mean()), Emae=float(np.mean(abs(g.energy_hw-g.energy_ref)))))
# ---------------- Rep05/06 from raw evs ----------------
def tref(path):
    t = json.load(open(path)); return {int(k): v["observables"] for k, v in t.items()}
for rep, jid in (("05", "daqok4qkqcdc73ab2080"), ("06", "dar1q9db46qs73a1vvdg")):
    raw = json.load(open(TQ/f"hardware_t2n_rep{rep}_ibm_fez_2048shots_mechdiag_v3_job_{jid}_raw_recovered.json"))["results"]
    order = json.load(open(TQ/f"hardware_t2n_rep{rep}_ibm_fez_2048shots_mechdiag_v3_interleave_order.json"))
    flat = [(b["step"], c["method"], round(c["delta"], 4)) for b in order for c in b["condition_order"]]
    ref = tref(TQ/f"hardware_t2n_rep{rep}_ibm_fez_2048shots_mechdiag_v3_target_ideal_reference.json")
    data = {}
    for (step, m, d), r in zip(flat, sorted(raw, key=lambda x: x["pub_index"])):
        data.setdefault((m, d), []).append((step, dict(zip(NAMES, r["evs"]))))
    for (m, d), lst in data.items():
        lst.sort()
        hw = {n: np.array([v[n] for _, v in lst]) for n in NAMES}; idl = {n: np.array([ref[s][n] for s, _ in lst]) for n in NAMES}
        H, I = derive(hw), derive(idl)
        rows.append(dict(execution=f"Rep{rep}", cond=lab(m, d), method=m, delta=d, **{k: rmse(H[k]-I[k]) for k in ("E", "Mz", "Cij", "X", "Y", "NN")},
                         Ebias=float((H["E"]-I["E"]).mean()),
                         sec=dict(EX=H["EX"]-I["EX"], EZ=H["EZ"]-I["EZ"], EZZ=H["EZZ"]-I["EZZ"], E=H["E"]-I["E"])))
# ---------------- Rep09/10 raw csv ----------------
for rep in ("09", "10"):
    df = pd.read_csv(TQ/f"hardware_t2n_rep{rep}_ibm_fez_2048shots_mechdiag_v3_results.csv")
    for (m, d), g in df.groupby(["method", "delta"]):
        g = g.sort_values("step")
        hw = {n: g[f"{n}_hw"].to_numpy() for n in NAMES}; idl = {n: g[f"{n}_target_ideal"].to_numpy() for n in NAMES}
        H, I = derive(hw), derive(idl)
        rows.append(dict(execution=f"Rep{rep}", cond=lab(m, round(d, 4)), method=m, delta=round(d, 4),
                         **{k: rmse(H[k]-I[k]) for k in ("E", "Mz", "Cij", "X", "Y", "NN")}, Ebias=float((H["E"]-I["E"]).mean()),
                         sec=dict(EX=H["EX"]-I["EX"], EZ=H["EZ"]-I["EZ"], EZZ=H["EZZ"]-I["EZZ"], E=H["E"]-I["E"])))
ce = pd.DataFrame(rows)
for O in ("E", "Mz", "Cij"):
    ce[f"d{O}"] = ce.apply(lambda r: 100*(r[O]/ce[(ce.execution == r.execution) & (ce.method == "bare")][O].iloc[0]-1), axis=1)
EX8 = ["Run 1", "Run 2", "Run 3", "Run 4", "Rep05", "Rep06", "Rep09", "Rep10"]
P("=== Table 20a recomputed (% vs Bare) ===")
for c in ["T4", "T8", "XY4", "T4(-0.2)", "T4(+0.2)", "T4(-0.001)", "T4(+0.001)", "T4(-0.1)", "T4(+0.1)", "T6"]:
    x = ce[ce.cond == c].set_index("execution")
    for O in ("E", "Mz", "Cij"):
        v = [x.loc[e, f"d{O}"] if e in x.index else np.nan for e in EX8]
        vv = [a for a in v if not np.isnan(a)]
        P(f"{c:11s} {O:3s} " + " ".join("   ---" if np.isnan(a) else f"{a:+6.1f}" for a in v),
          f"| lower/higher {sum(a < 0 for a in vv)}/{sum(a > 0 for a in vv)} range [{min(vv):+.1f},{max(vv):+.1f}]")
# group statements
B = ce[(ce.method.isin(["t8"])) | ((ce.method == "t4") & (ce.delta == 0))]
A = ce[(ce.method == "xy4") | ((ce.method == "t4") & (ce.delta != 0))]
P("\n=== Statement checks ===")
P("T4/T8 Mz range", B.dMz.min().round(1), B.dMz.max().round(1), "Cij range", B.dCij.min().round(1), B.dCij.max().round(1), "n", len(B))
P("group A Mz all lower:", int((A.dMz < 0).sum()), "/", len(A), " A Cij range", A.dCij.min().round(1), A.dCij.max().round(1))
for e in EX8:
    a, b = A[A.execution == e], B[B.execution == e]
    P(f"{e}: Mz B>A {b.Mz.min() > a.Mz.max()}  Cij B>A {b.Cij.min() > a.Cij.max()}  E B<A {b.E.max() < a.E.min()}  "
      f"Estep T4(0) {ce[(ce.execution==e)&(ce.cond=='T4')].E.iloc[0]:.3f} vs fracT4 [{a[a.method=='t4'].E.min():.3f},{a[a.method=='t4'].E.max():.3f}]")
bare = ce[ce.method == "bare"].set_index("execution")
P("Bare energy RMSE by execution:", {e: round(bare.loc[e, "E"], 3) for e in EX8})
P("T4(0) E change all execs:", sorted(ce[ce.cond == "T4"].dE.round(1).tolist()), " T8:", sorted(ce[ce.cond == "T8"].dE.round(1).tolist()))
# primary-runs table values
p3 = ce[ce.execution.isin(["Run 1", "Run 2", "Run 3"])]
P("\n=== Primary runs (Tables 3,5,11) ===")
for c in ["Bare", "XY4", "T4", "T8", "T4(-0.2)", "T4(-0.1)", "T4(+0.1)", "T4(+0.2)"]:
    g = p3[p3.cond == c]
    P(f"{c:9s} E {g.E.mean():.4f}±{g.E.std(ddof=1):.4f} Mz {g.Mz.mean():.4f}±{g.Mz.std(ddof=1):.4f} Cij {g.Cij.mean():.4f}±{g.Cij.std(ddof=1):.4f}"
      f" | dE {g.dE.mean():+.2f}±{g.dE.std(ddof=1):.2f} dMz {g.dMz.mean():+.2f}±{g.dMz.std(ddof=1):.2f} dCij {g.dCij.mean():+.2f}±{g.dCij.std(ddof=1):.2f}")
r4 = ce[ce.execution == "Run 4"].set_index("cond")
P("Run 4:", {c: (round(r4.loc[c, "E"], 3), round(r4.loc[c, "Mz"], 3), round(r4.loc[c, "Cij"], 3), round(r4.loc[c, "dE"], 1)) for c in r4.index})
P("hardware T4(0)-XY4 excess runs1-3 mean: Mz", round(p3[p3.cond=='T4'].Mz.mean()-p3[p3.cond=='XY4'].Mz.mean(), 3),
  "Cij", round(p3[p3.cond=='T4'].Cij.mean()-p3[p3.cond=='XY4'].Cij.mean(), 3), "E", round(p3[p3.cond=='T4'].E.mean()-p3[p3.cond=='XY4'].E.mean(), 3))
# ---------------- Table 20 (Rep09/10) ----------------
P("\n=== Table 20 (Rep09/Rep10, target reference) X Y Mz NN E ===")
for c in ["Bare", "T4", "T6", "T8", "XY4"]:
    s = [ce[(ce.execution == e) & (ce.cond == c)].iloc[0] for e in ("Rep09", "Rep10")]
    P(f"{c:4s} " + " | ".join(f"{k} {s[0][k]:.4f}/{s[1][k]:.4f}" for k in ("X", "Y", "Mz", "NN", "E")))
# ---------------- Table 20b sector decomposition ----------------
P("\n=== Table 20b / 5.14 sector decomposition ===")
for e in ("Rep05", "Rep06", "Rep09", "Rep10"):
    for c in ["Bare", "XY4", "T4", "T4(-0.001)", "T4(+0.001)", "T4(-0.2)", "T4(+0.2)", "T8", "T6"]:
        x = ce[(ce.execution == e) & (ce.cond == c)]
        if not len(x): continue
        x = x.iloc[0]; s = x.sec; mse = np.mean(s["E"]**2)
        assert np.allclose(s["EX"]+s["EZ"]+s["EZZ"], s["E"])
        cross = 1-(np.mean(s["EX"]**2)+np.mean(s["EZ"]**2)+np.mean(s["EZZ"]**2))/mse
        P(f"{e} {c:10s} RMS EX {rmse(s['EX']):.3f} EZ {rmse(s['EZ']):.3f} EZZ {rmse(s['EZZ']):.3f} E {rmse(s['E']):.3f} cross {cross:+.2f} Y {x.Y:.3f} Xmean {x.X:.3f}"
          f" bias EX {s['EX'].mean():+.3f} EZ {s['EZ'].mean():+.3f} EZZ {s['EZZ'].mean():+.3f}")
# ---------------- Rep11/12 ----------------
P("\n=== Rep11/Rep12 ===")
for rep in ("11", "12"):
    t = TQ/f"hardware_t2n_rep{rep}_ibm_fez_2048shots_protected_twin_v1"
    m = pd.read_csv(f"{t}_results_main.csv")
    res = {}
    for (meth, var, d), g in m.groupby(["method", "variant", "delta"]):
        g = g.sort_values("step")
        H = derive({n: g[f"{n}_hw"].to_numpy() for n in NAMES}); I = derive({n: g[f"{n}_ideal"].to_numpy() for n in NAMES})
        res[f"{meth}:{var}:{d:+.3f}"] = {k: rmse(H[k]-I[k]) for k in ("X", "Y", "Mz", "Cij", "E")}
    b = res["bare:compiled:+0.000"]
    for k, v in sorted(res.items()):
        P(f"Rep{rep} {k:22s} " + " ".join(f"{o} {v[o]:.3f}" for o in ("X", "Y", "Mz", "Cij", "E")) + f"  dMz {100*(v['Mz']/b['Mz']-1):+.1f}% dE {100*(v['E']/b['E']-1):+.1f}%")
    ref3 = [res[k]["Mz"] for k in ("xy4:compiled:+0.000", "xy4:designed:+0.000", "t4:compiled:+0.001")]
    P(f"Rep{rep} Mz band [{min(ref3)-0.03:.3f},{max(ref3)+0.03:.3f}]")
    e = pd.read_csv(f"{t}_results_eps.csv")
    for q in range(4):
        for fam in ("eps_same", "eps_twin"):
            g = e[e.method == fam].sort_values("step")
            ang = np.unwrap(np.arctan2(-g[f"Y{q}_hw"], g[f"Z{q}_hw"])); sl = np.polyfit(g.step, ang, 1)[0]
            P(f"Rep{rep} q{q} {fam}: {sl:+.4f} rad/pulse eps {100*sl/math.pi:+.2f}%")
    ro = pd.read_csv(f"{t}_results_readout.csv")
    A_ = np.zeros((16, 16))
    for _, r in ro.iterrows():
        bb = int(r["step"])
        for x in range(16):
            p = 1.0
            for c in [c for c in ro.columns if c.startswith("Z_") and c.endswith("_hw")]:
                qs = [int(ch) for ch in c[2:-3]]; p += (-1)**sum((x >> q) & 1 for q in qs)*r[c]
            A_[x, bb] = p/16
    fid = [np.mean([sum(A_[x, bb] for x in range(16) if ((x >> q) & 1) == ((bb >> q) & 1)) for bb in range(16)]) for q in range(4)]
    marg = np.zeros((4, 2, 2))
    for q in range(4):
        for bb in range(16):
            for x in range(16): marg[q, (x >> q) & 1, (bb >> q) & 1] += A_[x, bb]/8
    prod = np.array([[np.prod([marg[q, (x >> q) & 1, (bb >> q) & 1] for q in range(4)]) for bb in range(16)] for x in range(16)])
    P(f"Rep{rep} readout fidelity {np.round(fid, 4).tolist()} max|A-prod| {np.abs(A_-prod).max():.4f}")
    P(f"Rep{rep} audit:", (Path(f"{t}_audit.txt").read_text().split("provider_usage")[0]).replace("\n", " "),
      "usage", re.search(r"'usage': (\d+)", Path(f"{t}_audit.txt").read_text()).group(1))
# calibration numbers
cal = json.load(open(TQ/"hardware_t2n_rep11_ibm_fez_2048shots_protected_twin_v1_calibration_snapshot.json"))["properties"]
P("Rep11 RX errors", [[p["value"] for p in g["parameters"] if p["name"] == "gate_error"][0] for q in range(4) for g in cal["gates"] if g["gate"] == "rx" and g["qubits"] == [q]])
c5 = json.load(open(TQ/"hardware_t2n_rep05_ibm_fez_2048shots_mechdiag_v3_calibration_snapshot.json"))["properties"]
rx5 = [[p["value"] for p in g["parameters"] if p["name"] == "gate_error"][0] for q in range(4) for g in c5["gates"] if g["gate"] == "rx" and g["qubits"] == [q]]
P("Rep05 RX errors", np.round(rx5, 6).tolist(), "mean", f"{np.mean(rx5):.3e}", "exposure 160/240/320 pulses:", [round(n*np.mean(rx5), 3) for n in (160, 240, 320)])
P("Rep05 T1", [round([p["value"] for p in c5["qubits"][q] if p["name"] == "T1"][0], 1) for q in range(4)])
# hardware T6 ratios for 5.15
for e in ("Rep09", "Rep10"):
    g = ce[ce.execution == e].set_index("cond")
    P(f"{e} T6 Mz excess/T4 excess over XY4: {(g.loc['T6','Mz']-g.loc['XY4','Mz'])/(g.loc['T4','Mz']-g.loc['XY4','Mz']):.2f}")
Path(R/"revision/outputs/a8_numeric_audit_stdout.txt").write_text("\n".join(out)+"\n")
