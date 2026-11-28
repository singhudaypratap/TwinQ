#!/usr/bin/env python3
"""
a15: dated pre-registration record for the hardware tests of Rep11-Rep24.

For each execution it lists the provider job ID and creation time (from the archived
results JSON, provider-recorded), the analysis script that defines the pass/fail tests,
the git commit that first contained those definitions and its commit time, and checks
  (1) the defining commit is older than the job, and
  (2) every test statement and numeric threshold of the defining version is still
      present, unchanged, in the version that produced the archived results.
It then recounts the outcomes from the archived prediction_tests.csv files.

Needs a git clone of the repository (a release archive has no .git history; the
committed output outputs/preregistration_record.csv is the record for that case).
Commit times are those recorded in the repository; provider job times come from IBM.
Run from the repository root:  python3 analysis/a15_preregistration_record.py
"""
import json, re, subprocess
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TQ = ROOT / "twinq"
OUT = ROOT / "outputs"

# experiment -> (analysis script, commit that first fixed its tests, executions)
EXPERIMENTS = [
    ("protected twin", "twinq/t2n_protected_twin_analysis_v1.py", "f0fd721",
     ["rep11_ibm_fez_2048shots_protected_twin_v1", "rep12_ibm_fez_2048shots_protected_twin_v1"]),
    ("protected twin, reduced design", "twinq/t2n_protected_twin_analysis_v1.py", "1ab640f",
     ["rep13_ibm_marrakesh_2048shots_protected_twin_v1_reduced"]),
    ("error injection", "twinq/t2n_injection_analysis_v1.py", "f07b2c1",
     ["rep14_ibm_fez_2048shots_injection_v1", "rep20_ibm_fez_2048shots_injection_v1"]),
    ("error injection, gap-fill design", "twinq/t2n_injection_analysis_v1.py", "234b49b",
     ["rep16_ibm_marrakesh_2048shots_injection_v1_gapfill", "rep18_ibm_marrakesh_2048shots_injection_v1_gapfill"]),
    ("detuning and Ramsey", "twinq/t2n_detuning_analysis_v1.py", "0e8ede0",
     ["rep15_ibm_fez_2048shots_detuning_v1"]),
    ("detuning and Ramsey, amended grid", "twinq/t2n_detuning_analysis_v1.py", "234b49b",
     ["rep17_ibm_marrakesh_2048shots_detuning_v1", "rep19_ibm_marrakesh_2048shots_detuning_v1",
      "rep21_ibm_fez_2048shots_detuning_v1"]),
    ("width, N = 12", "twinq/hardware_t2n_width_v1.py", "ccc6b94",
     ["rep22_ibm_fez_2048shots_N12_width_v1", "rep23_ibm_marrakesh_2048shots_N12_width_v1"]),
    ("standard gates, unmitigated", "twinq/hardware_t2n_mitigated_v1.py", "ccc6b94",
     ["rep24_ibm_fez_2048shots_mitigated_v1_raw"]),
    ("standard gates, ZNE", "twinq/hardware_t2n_mitigated_v1.py", "ccc6b94",
     ["rep24_ibm_fez_2048shots_mitigated_v1_zne"]),
]
# Amendments made before the jobs they apply to (criteria and thresholds unchanged).
AMENDMENTS = {
    "protected twin, reduced design":
        "reduced condition set for the second device; tests on conditions not run marked N/A",
    "error injection, gap-fill design": "new tests G1-G5 for the gap-filling design",
    "detuning and Ramsey, amended grid":
        "after Rep15 lost Ramsey contrast on q0, the Ramsey grid was shortened and the P4 echo "
        "delays changed from 16/32 us to 8/16 us; the P4 criterion |phase| < 0.3 rad is unchanged",
    "standard gates, ZNE":
        "the single 30-PUB job failed in Runtime (out of memory, error 1336, not billed); the same circuits "
        "and options were resubmitted as five jobs of one trajectory point each (commit b47796e); tests unchanged",
}
TEST_LINE = re.compile(r'^\s*"?(P\d+[a-z]?|G\d+|W\d+[a-z]?|M\d+)"?\b.*\S')
CONST_LINE = re.compile(r"^[A-Z][A-Z0-9_]*\s*=\s*[-+]?[\d.]+(e[-+]?\d+)?\s*(#.*)?$")


def git(*a):
    return subprocess.run(["git", *a], cwd=ROOT, capture_output=True, text=True, check=True).stdout


def definitions(commit, path):
    src = git("show", f"{commit}:{path}").splitlines()
    # a test is identified by its statement with parenthetical remarks removed
    tests = {re.sub(r"\s+", " ", re.sub(r"\([^()]*\)", "", l)).strip() for l in src if TEST_LINE.match(l)}
    consts = {re.sub(r"\s+", " ", l.split("#")[0].strip()) for l in src if CONST_LINE.match(l)}
    return tests, consts


def outcome(res):
    r = str(res).upper()
    if r.startswith("PASS") or r == "YES" or r.startswith("NO (EXPECTED"):
        return "pass"
    if r.startswith("FAIL"):
        return "fail"
    if "INCONC" in r:
        return "inconclusive"
    return "excluded"   # N/A (condition not run) or informative, two-sided reporting rows


rows = []
for name, script, commit, tags in EXPERIMENTS:
    commit_time = pd.Timestamp(git("show", "-s", "--format=%cI", commit).strip()).tz_convert("UTC")
    t0, c0 = definitions(commit, script)
    for tag in tags:
        res = json.loads((TQ / f"hardware_t2n_{tag}_results.json").read_text())
        pu = res.get("provider_usage") or {}
        m = pu.get("metrics") or pu.get("job_metrics") or {}
        ms = m if isinstance(m, list) else [m]          # chunked submissions store one entry per job
        created = min(pd.Timestamp(x["timestamps"]["created"]).tz_convert("UTC") for x in ms)
        head_t, head_c = definitions("HEAD", script)
        preds = pd.read_csv(TQ / f"hardware_t2n_{tag}_analysis" / "prediction_tests.csv")
        oc = preds["result"].map(outcome).value_counts()
        rows.append(dict(
            experiment=name, execution=tag.split("_")[0].replace("rep", "Rep"), backend=res.get("backend"),
            job_id=res.get("job_id"), job_created_utc=created.isoformat(timespec="seconds"),
            analysis_script=script, defining_commit=commit,
            defining_commit_utc=commit_time.isoformat(timespec="seconds"),
            lead_minutes=round((created - commit_time).total_seconds() / 60, 1),
            fixed_before_job=bool(commit_time < created),
            tests_and_thresholds_unchanged=bool(t0 <= head_t and c0 <= head_c),
            amendment_before_job=AMENDMENTS.get(name, ""),
            n_test_lines=len(t0), n_thresholds=len(c0),
            tests=int(oc.get("pass", 0) + oc.get("fail", 0) + oc.get("inconclusive", 0)),
            passed=int(oc.get("pass", 0)), failed=int(oc.get("fail", 0)),
            inconclusive=int(oc.get("inconclusive", 0)), excluded_rows=int(oc.get("excluded", 0))))

R = pd.DataFrame(rows)
OUT.mkdir(parents=True, exist_ok=True)
R.to_csv(OUT / "preregistration_record.csv", index=False)
print(R[["execution", "job_id", "job_created_utc", "defining_commit", "defining_commit_utc", "lead_minutes",
         "fixed_before_job", "tests_and_thresholds_unchanged", "tests", "passed", "failed",
         "inconclusive"]].to_string(index=False))
print(f"\nTotal: {R.tests.sum()} tests, {R.passed.sum()} passed, {R.failed.sum()} failed, "
      f"{R.inconclusive.sum()} inconclusive; all fixed before their job: {R.fixed_before_job.all()}; "
      f"definitions unchanged: {R.tests_and_thresholds_unchanged.all()}")

# ---- LaTeX table for the supplement (Supplementary Table S43)
dev = {"ibm_fez": "fez", "ibm_marrakesh": "marr."}
L = [r"\begin{table*}[!t]", r"\centering",
     r"\caption{Dated pre-registration record for Rep11--Rep24 (generated by \texttt{a15\_preregistration\_record.py}). "
     r"Job creation times are provider-recorded; commit times are those recorded in the repository for the commit "
     r"that fixed the test statements and thresholds. ``Lead'' is job creation minus commit time. In every row the "
     r"commit precedes the job and no test statement or threshold of that commit changed afterwards. Amendments "
     r"(a)--(d), each committed before the jobs it applies to: (a) reduced condition set for the second device, "
     r"tests on conditions not run are N/A; (b) new gap-filling tests G1--G5; (c) after Rep15 lost Ramsey contrast on "
     r"q\textsubscript{0}, shorter Ramsey grid, echo-control delays of P4 changed from 16/32~$\mu$s to 8/16~$\mu$s, "
     r"pass condition unchanged; (d) the mitigated Rep24 job failed in Runtime (out of memory, not billed) and the same "
     r"circuits and options were resubmitted as five jobs of one trajectory point each (job ID of the first shown). "
     r"Rep24 is listed twice: unmitigated (M1) and with zero-noise extrapolation (M2--M4). Tests: passed/failed/inconclusive; N/A and informative reporting rows are not counted.}",
     r"\label{stab:prereg}", r"\footnotesize", r"\setlength{\tabcolsep}{4pt}",
     r"\begin{tabular}{@{}lllllllrc@{}}", r"\toprule",
     r"{\bfseries Exec.} & {\bfseries Device} & {\bfseries Job ID} & {\bfseries Job created (UTC)} & "
     r"{\bfseries Commit} & {\bfseries Commit time (UTC)} & {\bfseries Amend.} & {\bfseries Lead (min)} & "
     r"{\bfseries Tests P/F/I} \\", r"\midrule"]
amend = {"protected twin, reduced design": "(a)", "error injection, gap-fill design": "(b)",
         "detuning and Ramsey, amended grid": "(c)", "standard gates, ZNE": "(d)"}
Rs = R.assign(n=R.execution.str[3:].astype(int)).sort_values("n")
for r in Rs.itertuples():
    jid = r.job_id if "," not in r.job_id else f"{r.job_id.split(',')[0]} (+{r.job_id.count(',')})"
    L.append(f"{r.execution} & {dev.get(r.backend, r.backend)} & \\texttt{{{jid}}} & "
             f"{r.job_created_utc[:16].replace('T', ' ')} & \\texttt{{{r.defining_commit}}} & "
             f"{r.defining_commit_utc[:16].replace('T', ' ')} & {amend.get(r.experiment, '---')} & "
             f"{r.lead_minutes:.1f} & {r.passed}/{r.failed}/{r.inconclusive} \\\\")
L += [r"\midrule",
      f"Total & & & & & & & & {R.passed.sum()}/{R.failed.sum()}/{R.inconclusive.sum()} \\\\",
      r"\bottomrule", r"\end{tabular}", r"\end{table*}"]
(OUT / "table_preregistration_record.tex").write_text("\n".join(L) + "\n")
print("wrote", OUT / "table_preregistration_record.tex")
