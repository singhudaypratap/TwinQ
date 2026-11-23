#!/usr/bin/env python3
"""
a14: regenerate Table 4 (RQ1 nominal RMSE) and Figures 2-5 from the archived
results of the three primary executions, without hardware access.

Inputs : twin/fractional_rep{1,2,3}_results.csv  (per point: hardware value, ideal
         reference; jobs dao3868pqrnc7399ej8g, dao3d4lr85ps73fenutg, dao3g8o2fm4c73f4t7jg)
Outputs: revision/outputs/table4_rq1_regenerated.csv
         revision/manuscript/media/figure{2,3,4,5}_*.pdf/.png
Checks : every Table 4 entry is compared with the value printed in the manuscript.

Metric : trajectory RMSE over the ten time points (t2n_metrics_canonical.trajectory_rmse);
         relative change = 100 (RMSE_cond - RMSE_Bare) / RMSE_Bare within the same run;
         run-to-run sample SD (ddof=1); [95% t] interval with 2 d.f.
Run from the repository root:  python3 revision/analysis/a14_figures2to5_table4.py
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[2]
RUNS = [ROOT / f"twin/fractional_rep{r}_results.csv" for r in (1, 2, 3)]
OUT = ROOT / "revision/outputs"
MEDIA = ROOT / "revision/manuscript/media"
T975_2DF = 4.302652729911275
OBS = [("energy", "Energy"), ("mz", r"$M_z$"), ("cij", r"$C_{ij}$")]
NOMINAL = ["bare", "xy4", "t4", "t8"]
LABEL = {"bare": "Bare", "xy4": "XY4", "t4": r"T$_4$", "t8": r"T$_8$"}

BLUE, ORANGE, AQUA, YELLOW = "#2a78d6", "#eb6834", "#1baf7a", "#eda100"
GRAY, INK, INK2 = "#6b6a66", "#0b0b0b", "#52514e"
COL = {"bare": GRAY, "xy4": BLUE, "t4": ORANGE, "t8": YELLOW}
MK = ["o", "s", "^"]
plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "legend.fontsize": 7, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                     "axes.labelcolor": INK, "lines.linewidth": 1.4, "pdf.fonttype": 42})

# Table 4 as printed in the manuscript (mean, SD) for the check
PRINTED = {
    ("bare", "energy"): (0.4380, 0.0394), ("bare", "mz"): (0.2174, 0.0101), ("bare", "cij"): (0.2395, 0.0083),
    ("xy4", "energy"): (0.4824, 0.0536), ("xy4", "mz"): (0.1553, 0.0064), ("xy4", "cij"): (0.2238, 0.0061),
    ("t4", "energy"): (0.2415, 0.0379), ("t4", "mz"): (0.3150, 0.0091), ("t4", "cij"): (0.3016, 0.0025),
    ("t8", "energy"): (0.2682, 0.0133), ("t8", "mz"): (0.3152, 0.0070), ("t8", "cij"): (0.3021, 0.0024),
}
PRINTED_CHANGE = {
    ("xy4", "energy"): 10.05, ("xy4", "mz"): -28.51, ("xy4", "cij"): -6.52,
    ("t4", "energy"): -45.02, ("t4", "mz"): 45.25, ("t4", "cij"): 25.97,
    ("t8", "energy"): -38.61, ("t8", "mz"): 45.22, ("t8", "cij"): 26.23,
}


def load():
    frames = []
    for i, f in enumerate(RUNS, start=1):
        d = pd.read_csv(f)
        d["run"] = i
        frames.append(d)
    d = pd.concat(frames, ignore_index=True)
    d["delta"] = d["delta"].round(3)
    return d


def rmse(g, o):
    return float(np.sqrt(np.mean((g[f"{o}_hw"] - g[f"{o}_ref"]) ** 2)))


def per_run_rmse(d):
    rows = []
    for (run, m, dl), g in d.groupby(["run", "method", "delta"]):
        g = g.sort_values("time")
        assert len(g) == 10, (run, m, dl, len(g))
        rows.append(dict(run=run, method=m, delta=dl, **{o: rmse(g, o) for o, _ in OBS}))
    return pd.DataFrame(rows)


def table4(R):
    nom = R[R.delta == 0.0]
    rows, fails = [], []
    for m in NOMINAL:
        rec = {"condition": m}
        for o, _ in OBS:
            v = nom[nom.method == m].sort_values("run")[o].to_numpy()
            mean, sd = v.mean(), v.std(ddof=1)
            rec[f"{o}_rmse_mean"], rec[f"{o}_rmse_sd"] = mean, sd
            pm, ps = PRINTED[(m, o)]
            if abs(round(mean, 4) - pm) > 1e-4 or abs(round(sd, 4) - ps) > 1e-4:
                fails.append(f"{m} {o} RMSE: regenerated {mean:.4f}+/-{sd:.4f}, printed {pm}+/-{ps}")
            if m != "bare":
                b = nom[nom.method == "bare"].sort_values("run")[o].to_numpy()
                ch = 100 * (v - b) / b
                cm, cs = ch.mean(), ch.std(ddof=1)
                hw = T975_2DF * cs / np.sqrt(3)
                rec.update({f"{o}_change_mean": cm, f"{o}_change_sd": cs,
                            f"{o}_change_ci_lo": cm - hw, f"{o}_change_ci_hi": cm + hw})
                if abs(round(cm, 2) - PRINTED_CHANGE[(m, o)]) > 0.011:
                    fails.append(f"{m} {o} change: regenerated {cm:.2f}, printed {PRINTED_CHANGE[(m, o)]}")
        rows.append(rec)
    T = pd.DataFrame(rows)
    T.to_csv(OUT / "table4_rq1_regenerated.csv", index=False, float_format="%.6f")
    return T, fails


def save(fig, name):
    fig.savefig(MEDIA / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(MEDIA / f"{name}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def fig2(R, d):
    nom = R[R.delta == 0.0]
    fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.3), dpi=300)
    ref = d[(d.run == 1) & (d.method == "bare") & (d.delta == 0.0)].sort_values("time")
    for ax, (o, lab) in zip(axs, OBS):
        for i, m in enumerate(NOMINAL):
            v = nom[nom.method == m].sort_values("run")[o].to_numpy()
            ax.bar(i, v.mean(), 0.62, color=COL[m], alpha=0.85, zorder=1)
            ax.errorbar(i, v.mean(), v.std(ddof=1), color=INK, capsize=2.5, lw=0.9, zorder=2)
            for k, x in enumerate(v):
                ax.plot(i + (k - 1) * 0.14, x, MK[k], ms=3.2, mfc="white", mec=INK, mew=0.7, zorder=3)
        mixed = float(np.sqrt(np.mean(ref[f"{o}_ref"] ** 2)))
        ax.axhline(mixed, color=INK2, ls=":", lw=1.0, zorder=0)
        ax.set_xticks(range(4), [LABEL[m] for m in NOMINAL])
        ax.set_title(lab, fontsize=8)
        ax.set_ylim(0, None)
    axs[0].set_ylabel("Trajectory RMSE")
    fig.tight_layout()
    save(fig, "figure2_RQ1_RMSE")


def fig3(R):
    nom = R[R.delta == 0.0]
    fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.2), dpi=300, sharey=False)
    for ax, (o, lab) in zip(axs, OBS):
        b = nom[nom.method == "bare"].sort_values("run")[o].to_numpy()
        for i, m in enumerate(NOMINAL[1:]):
            v = nom[nom.method == m].sort_values("run")[o].to_numpy()
            ch = 100 * (v - b) / b
            hw = T975_2DF * ch.std(ddof=1) / np.sqrt(3)
            ax.errorbar(i, ch.mean(), hw, fmt="o", color=COL[m], ms=5, capsize=3, lw=1.1, zorder=3)
            for k, x in enumerate(ch):
                ax.plot(i + 0.22, x, MK[k], ms=3.2, mfc="white", mec=COL[m], mew=0.8, zorder=2)
        ax.axhline(0, color=INK2, lw=0.8)
        ax.set_xticks(range(3), [LABEL[m] for m in NOMINAL[1:]])
        ax.set_xlim(-0.5, 2.6)
        ax.set_title(lab, fontsize=8)
    axs[0].set_ylabel("RMSE change vs Bare (%)")
    fig.tight_layout()
    save(fig, "figure3_within_run_change")


def fig4(d):
    nom = d[d.delta == 0.0]
    fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.4), dpi=300)
    for ax, (o, lab) in zip(axs, OBS):
        ref = nom[(nom.run == 1) & (nom.method == "bare")].sort_values("time")
        ax.plot(ref["time"], ref[f"{o}_ref"], color=INK, lw=1.3, label="Ideal", zorder=1)
        for j, m in enumerate(NOMINAL):
            g = nom[nom.method == m].groupby("time")[f"{o}_hw"]
            mu, sd = g.mean(), g.std(ddof=1)
            ax.errorbar(mu.index + (j - 1.5) * 0.06, mu.values, sd.values, fmt="o-", ms=2.8, lw=0.9,
                        capsize=1.5, color=COL[m], label=LABEL[m], zorder=2)
        ax.set_xlabel("Time $t$")
        ax.set_title(lab, fontsize=8)
    axs[0].set_ylabel("Expectation value")
    h, l = axs[0].get_legend_handles_labels()
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    fig.legend(h, l, frameon=False, loc="lower center", ncol=5, bbox_to_anchor=(0.5, 0.0))
    save(fig, "figure4_time_resolved")


def fig5(R):
    fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.3), dpi=300)
    t4 = R[R.method == "t4"]
    nom = R[R.delta == 0.0]
    for ax, (o, lab) in zip(axs, OBS):
        for k, (run, g) in enumerate(t4.groupby("run")):
            g = g.sort_values("delta")
            ax.plot(g["delta"], g[o], "-", marker=MK[k], ms=2.5, lw=0.6, color=ORANGE, alpha=0.55)
        s = t4.groupby("delta")[o]
        ax.errorbar(s.mean().index, s.mean().values, s.std(ddof=1).values, fmt="o-", lw=2.0, ms=4,
                    capsize=2.5, color=ORANGE, label=r"T$_4(\delta)$", zorder=3)
        ax.axhline(nom[nom.method == "bare"][o].mean(), color=GRAY, ls="--", lw=1.0, label="Bare")
        ax.axhline(nom[nom.method == "xy4"][o].mean(), color=BLUE, ls="-.", lw=1.0, label="XY4")
        ax.set_xlabel(r"Angle offset $\delta$")
        ax.set_xticks([-0.2, -0.1, 0, 0.1, 0.2])
        ax.set_title(lab, fontsize=8)
    axs[0].set_ylabel("Trajectory RMSE")
    axs[2].legend(frameon=False, loc="best")
    fig.tight_layout()
    save(fig, "figure5_RQ2_sweep")


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    d = load()
    R = per_run_rmse(d)
    R.to_csv(OUT / "rq1_rq2_per_run_rmse_regenerated.csv", index=False, float_format="%.6f")
    T, fails = table4(R)
    print(T.round(4).to_string(index=False))
    print("\nTable 4 check:", "ALL 21 ENTRIES MATCH THE MANUSCRIPT" if not fails else "MISMATCHES:")
    for f in fails:
        print("  ", f)
    fig2(R, d); fig3(R); fig4(d); fig5(R)
    print("Figures 2-5 written to", MEDIA)
